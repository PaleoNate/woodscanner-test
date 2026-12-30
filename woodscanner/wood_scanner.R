# =============================================================================
# WOOD SCANNER
# Compare an unknown wood (fossil or modern) with the InsideWood database
# =============================================================================
#
# WHAT THIS SCRIPT DOES
# Part 1  Compares a query based on the query wood sample with every extant genus
#         in InsideWood and lists the most similar FAMILIES. Multiple record 
#         matches per family count as "votes" for that family.
#         It also lists the most similar fossil-genera with no known family ("orphans").
# Part 2  You choose one family from that list.
#         The script then returns:
#           a) A list of characters with phylogenetic signal base on a permutation test
#           b) A list of the most similar GENERA in that family.
#           c) The tree of the family, with the characters that have signal.
#           d) A chart of the characters in which those genera differ from
#              the query.
#
# HOW TO USE THIS SCRIPT
#   1. Fill in the SETTINGS below, leaving CHOSEN_GROUP as "". Run the script.
#   2. Look at the list of families.
#   3. Write a family or genus in CHOSEN_GROUP and run the script again.
#
# FILES NEEDED (in the same project as this script)
#   characters.csv        the characters compared, and the InsideWood feature
#                         numbers behind each one
#   data/AllMH.tsv        InsideWood export, all modern hardwoods
#   data/AllFH.tsv        InsideWood export, all fossil hardwoods
#   data/genus_tree.tre   tree of living genera (see make_genus_tree.R)
#
# PACKAGES: install.packages(c("ape", "phytools", "dplyr", "ggplot2"))

library(ape)        # reads and trims the phylogenetic tree
library(phytools)   # phylogenetic signal
library(dplyr)      # tables
library(ggplot2)    # figures
options(width = 130)   # wide tables in the console


# =============================================================================
# SETTINGS to edit
# =============================================================================

# First, name your query
UNKNOWN_NAME <- "Robinia zirkelii"

# Describe the query wood with IAWA feature codes, separated by spaces:
#     13     present
#     13v    variable
#     13a    looked for, and absent
#     13?    not sure (the same as leaving it out)
#
# List what you SEE. You need few absences, because:
#   - if you give one class of a set (for example ray width 98), the script
#     knows the other ray-width classes do not apply. If you hesitate between
#     two classes, give both (97 98);
#   - if you give one type of axial parenchyma, the types you do not list are
#     taken as absent (write 89? if you are not sure about a type);
#   - any other feature that you leave out is "not recorded" and is ignored.
#     If you checked and it is not there, say so: 36a = no helical thickenings.

UNKNOWN_FEATURES <- "1 3 11 13 22 30 36 43 52 56 61 65 79 83 89 98 102v 104 106v 115 120"

# Below you can enter the target family or group for Part 2.
# Leave "" to run Part 1 only.
#   "Fabaceae"                          one family
#   "Robinia"                           one genus (compares its records)
#   c("Anacardiaceae", "Burseraceae")   several families and/or genera
CHOSEN_GROUP <- "Fabaceae"

# Is the specific wood record already in InsideWood? You can omit its own
# records out of the comparison here. Otherwise leave "".
LEAVE_OUT <- "Robinia zirkelii"

# InsideWood records some features for modern woods only (vestured pits, silica,
# fibre wall thickness...). FALSE = do not use them: best for fossils, because
# every wood is then compared on the same characters. TRUE = use them: best
# for a modern wood.
USE_MODERN_ONLY_FEATURES <- FALSE

CLOSEST_GENERA <- 20    # Part 1: the closest genera that "vote" for their family
MIN_CHARACTERS <- 10    # two woods sharing fewer characters are not compared
SHOW_FAMILIES  <- 10    # Number of families (and orphan fossil genera) shown
SHOW_GENERA    <- 10    # Number of genera shown in Part 2
SHUFFLES       <- 1000  # phylogenetic signal test: the real tree + 999 shuffles
                        # (phytools counts the real tree as the first of the 1000)

# =============================================================================
# STEP 1.  READ THE CHARACTER TABLE
# =============================================================================
# characters.csv stores information to convert InsideWood's numbered features 
# into the characters used for the similarity calculations in this script. 
# There are four kinds:
#
#   ordered     Classes with an order, such as ray width: uniseriate < 1-3 <
#               4-10 < over 10 cells. All the classes together are ONE character.
#   unordered   Classes without an order: ray composition. All the classes together
#               are ONE character.
#   feature     Something present or absent, such as tile cells.
#   parenchyma  The types of axial parenchyma. Each is present or absent, but
#               they are recorded as a set (see Step 2).
#
# One character can use several InsideWood features. For example "Rays storied"
# is present if 303 (fossil woods) or 118 or 119 (modern woods) is present.
#
# To leave a character out of the comparison, delete its rows in characters.csv.

characters <- read.csv("characters.csv", colClasses = "character")
if (!USE_MODERN_ONLY_FEATURES) {
  characters <- filter(characters, menu == "all woods")
}
character_names <- unique(characters$character)

# Split one cell of the table into its feature numbers:
# "118 119 303" becomes "118", "119", "303"
feature_numbers <- function(text) strsplit(text, " ")[[1]]

# List every InsideWood feature used by any character, without repeats.
# These are the columns we need from the InsideWood files.
all_numbers   <- unlist(lapply(characters$features, feature_numbers))
features_used <- unique(all_numbers)

# Three fossil features are GENERAL: they say that something is there, but not
# which type. If a wood has the general feature and none of the specific ones, we
# do not know the type, so the characters concerned are MISSING (see Step 2d).
general_features <- list(
  list(general    = "301",                                 # parenchyma in bands
       specific   = "85 86 89",
       characters = c("Parenchyma bands over 3 cells wide", "Parenchyma bands up to 3 cells wide",
                      "Parenchyma in marginal bands")),
  list(general    = "302",                                 # rays heterocellular
       specific   = "105 106 107 108",
       characters = "Ray composition"),
  list(general    = "304",                                 # oil/mucilage cells
       specific   = "124 125 126",
       characters = c("Oil/mucilage cells in rays", "Oil/mucilage cells in axial parenchyma",
                      "Oil/mucilage cells among fibres")))
features_used <- c(features_used, "301", "302", "304")

# The characters whose classes have no order
unordered_characters <- unique(characters$character[characters$kind == "unordered"])


# =============================================================================
# STEP 2.  RULES FOR TURNING A DESCRIPTION INTO NUMBERS
# =============================================================================
# Every character becomes one number from 0 to 1:
#
#   feature or parenchyma type:  absent = 0, variable = 0.5, present = 1
#                                (variable = multistate: both absent and present)
#   ordered, with 4 classes:     0, 0.33, 0.67, 1 (smallest to largest class)
#   wood with two classes:       their average (1-3 and 4-10 cells = 0.5)
#   missing:                     NA, and the character is ignored
#
# The exception is an unordered character. Its number is only a LABEL for the
# class or classes present (see 2d), and is never used as a quantity.
#
# The hard part is the EMPTY cell. InsideWood lists what is present, and marks
# features of unknown state with "?". So an empty cell usually means "absent", but
# a small proportion may be features that nobody described. Our rules:
#
#   ordered,    Every wood has a ray width. If no class is recorded, the
#   unordered   character is MISSING. (Bars per perforation plate apply only to
#               woods with scalariform plates, and are MISSING in the others.)
#   parenchyma  If at least one type is recorded, the empty types are ABSENT.
#               If none is recorded, they are all MISSING.
#   feature     Empty = ABSENT in InsideWood records.
#               Empty = MISSING in your description.
#
# InsideWood's "?" (unknown) is always treated as not recorded.

# --- 2a. One score for a group of features -------------------------------------
# Some characters used here come from several InsideWood features. 
# This function sets the rules to score each wood for
# the character based on what is in the related InsideWood features. 
# A SCORE is a word: how a feature was recorded in one wood. A VALUE is the number
# from 0 to 1 that we calculate from the scores in 2d.
# `scores` is a table of words (one row per wood, one column per feature):
# "present", "variable", "absent", "unsure", or "" for an empty cell.
# When a character uses several features, one score is kept, in this order:
# present, then variable, then unsure, then absent.
combine_features <- function(scores, features) {
  cells  <- scores[, feature_numbers(features), drop = FALSE]
  result <- rep("", nrow(cells))
  for (score in c("absent", "unsure", "variable", "present")) {
    result[rowSums(cells == score) > 0] <- score
  }
  result
}

# --- 2b. The scores for each class of one character ----------------------------
# One row per wood, one column per class (a feature has a single column).
class_scores <- function(scores, name) {
  classes <- filter(characters, character == name)
  sapply(classes$features, function(f) combine_features(scores, f)) |>
    matrix(nrow = nrow(scores), dimnames = list(NULL, classes$class))
}

# --- 2c. Which classes of an ordered or unordered character does each wood have?
# The classes scored present or variable. Absences are used only if they leave a
# single class: "14a" (no scalariform plates) means simple plates.
classes_present <- function(m) {
  has <- m == "present" | m == "variable"
  one_class_left <- rowSums(has) == 0 & rowSums(m != "absent") == 1
  has[one_class_left, ] <- m[one_class_left, ] != "absent"
  has
}

# --- 2d. Descriptions -> numbers ----------------------------------------------
# empty_feature is what an empty cell means for a "feature": 0 or NA.
code_woods <- function(scores, empty_feature) {
  
  # Which woods have at least one type of parenchyma recorded?
  parenchyma_features <- characters$features[characters$kind == "parenchyma"]
  has_parenchyma <- combine_features(scores, paste(parenchyma_features, collapse = " ")) %in%
    c("present", "variable")
  
  values <- sapply(character_names, function(name) {
    kind <- characters$kind[characters$character == name][1]
    m    <- class_scores(scores, name)
    
    if (kind == "ordered") {
      has      <- classes_present(m)
      position <- seq(0, 1, length.out = ncol(m))      # 0 = first class, 1 = last
      value    <- as.vector(has %*% position) / rowSums(has)
      value[rowSums(has) == 0] <- NA
    } else if (kind == "unordered") {
      # A label: the classes count 1, 2, 4, 8, 16, so every combination of
      # classes has its own sum. Classes 1 and 3 together = 1 + 4 = 5.
      has      <- classes_present(m)
      value    <- as.vector(has %*% 2^(seq_len(ncol(m)) - 1))
      value[rowSums(has) == 0] <- NA
    } else {
      value <- rep(NA_real_, nrow(scores))
      value[m == "present"]  <- 1
      value[m == "variable"] <- 0.5
      value[m == "absent"]   <- 0
      if (kind == "feature")    value[m == ""] <- empty_feature
      if (kind == "parenchyma") value[m == "" & has_parenchyma] <- 0
    }
    value
  })
  values <- matrix(values, nrow = nrow(scores), dimnames = list(NULL, character_names))
  
  # General feature recorded, but no specific one: the type is missing (Step 1)
  is_there <- function(features) combine_features(scores, features) %in% c("present", "variable")
  for (rule in general_features) {
    type_unknown <- is_there(rule$general) & !is_there(rule$specific)
    affected     <- intersect(rule$characters, character_names)
    values[type_unknown, affected] <- NA
  }
  values
}

# --- 2e. The same information in words, for one wood (used in tables, charts) -
describe_wood <- function(scores, values) {
  sapply(character_names, function(name) {
    value <- values[1, name]
    if (is.na(value)) return("missing")
    if (characters$kind[characters$character == name][1] %in% c("ordered", "unordered")) {
      m <- class_scores(scores, name)
      return(paste(colnames(m)[classes_present(m)[1, ]], collapse = " / "))
    }
    c("absent", "variable", "present")[value * 2 + 1]
  })
}


# =============================================================================
# STEP 3.  READ THE INSIDEWOOD RECORDS
# =============================================================================

# Old family names in InsideWood -> the names used here
new_family_name <- c(
  Leguminosae = "Fabaceae",     Caesalpinioideae = "Fabaceae", Mimosoideae  = "Fabaceae",
  Guttiferae  = "Clusiaceae",   Sterculiaceae    = "Malvaceae", Tiliaceae   = "Malvaceae",
  Sonneratiaceae = "Lythraceae", Alangiaceae     = "Cornaceae", Adoxaceae   = "Viburnaceae",
  Scytopetalaceae = "Lecythidaceae")

read_insidewood <- function(file, wood_type) {
  raw <- read.delim(file, colClasses = "character", check.names = FALSE,
                    encoding = "UTF-8", na.strings = character(0))
  
  # --- Names. Example: "LEGUMINOSAE PAPILIONOIDEAE Robinia zirkelii|Synonym: ..."
  taxon  <- trimws(sub("\\|.*", "", raw$Taxa))                   # drop synonyms
  family <- sub("\\?", "", sub(" .*", "", taxon))                # first word
  family <- paste0(substr(family, 1, 1), tolower(substring(family, 2)))
  family <- ifelse(family %in% names(new_family_name), new_family_name[family], family)
  
  # Remove the family, the subfamily and words such as "cf." before the genus
  name <- gsub("^(([A-Z]+AE|FAMILY|INCERTAE\\.SEDIS|LPWG|S\\.|STR\\.)\\?? *)+", "", taxon)
  name <- gsub("^group (FOSSIL )?", "", name)
  name <- gsub("^(cf|aff)\\. ?|\"|\\?", "", name)
  
  # The genus is the first word of the name. The exception is fossils with an
  # informal name ("Page Group IX", "Post Oregon Unknown I"): kept whole.
  latin    <- grepl("^[A-Z][a-z-]+( [a-z(].*)?$", name)
  informal <- grepl("(dicot|dicotwood|indet\\.?|unknown|wood|vine)( |$|-)", name, ignore.case = TRUE)
  genus    <- ifelse(wood_type == "living" | (latin & !informal), sub(" .*", "", name), name)
  
  # --- Features. A header such as "118MH - All rays storied" is feature 118.
  number <- sub("^([0-9]+).*", "\\1", names(raw))
  cells  <- as.matrix(raw[, match(features_used, number)])
  scores <- matrix("present", nrow(cells), ncol(cells), dimnames = list(NULL, features_used))
  scores[grepl("v$",   cells)] <- "variable"
  scores[grepl("\\?$", cells)] <- "unsure"
  scores[cells == ""]          <- ""
  
  # --- Numbers (Step 2). An empty "feature" cell means absent (0) ...
  values <- code_woods(scores, empty_feature = 0)
  # ... except that modern-only features are never recorded for fossils.
  if (wood_type == "fossil") {
    values[, character_names %in% characters$character[characters$menu == "modern only"]] <- NA
  }
  
  woods <- data.frame(name, genus, family, wood_type, taxon = raw$Taxa)
  keep  <- genus != "" & (wood_type == "fossil" | grepl("ceae$", family))
  if (LEAVE_OUT != "") keep <- keep & !grepl(LEAVE_OUT, raw$Taxa, ignore.case = TRUE)
  list(woods = woods[keep, ], scores = scores[keep, ], values = values[keep, ])
}

modern <- read_insidewood("data/AllMH.tsv", "living")
fossil <- read_insidewood("data/AllFH.tsv", "fossil")

# Put modern and fossil woods together. The same row number is the same wood in
# all three tables: woods (names), scores (words) and values (numbers).
woods  <- rbind(modern$woods, fossil$woods)
scores <- rbind(modern$scores, fossil$scores)
values <- rbind(modern$values, fossil$values)

# Orphans: fossils that InsideWood does not place in any family
woods$orphan <- !grepl("ceae$", woods$family)
# "Robinia" (living) and "Robinia (fossil)" are listed separately
woods$genus_label <- ifelse(woods$wood_type == "fossil", paste(woods$genus, "(fossil)"), woods$genus)

cat("\nInsideWood:", sum(woods$wood_type == "living"), "modern and",
    sum(woods$wood_type == "fossil"), "fossil records;",
    length(character_names), "characters compared.\n")


# =============================================================================
# STEP 4.  RARE STATES COUNT MORE
# =============================================================================
# Two woods that both have tile cells have more in common than two woods that
# both have simple perforation plates, because tile cells are rare and simple
# plates are not. So each state gets a weight from its rarity:
#
#     weight = -log2(share of living genera with that state)
#
#   A state found in half of the genera has weight 1, in a quarter 2, in an
#   eighth 3, and so on. A state found in nearly every genus has a weight near 0.
#
#   - Each genus counts once, however many records it has: if 1 of its 4 records
#     has the state, it counts as a quarter of a genus.
#   - "Variable" is MULTISTATE: the wood has both states. It counts towards the
#     genera with "present" AND the genera with "absent", and its weight is the
#     average of the weights of those two states.
#   - Two classes together (ray width 1-3 and 4-10 cells) count as a state of
#     their own.
#   - Fossils never change the weights.

living_rows  <- which(woods$wood_type == "living")
living_genus <- paste(woods$family, woods$genus)[living_rows]

rarity_weights <- function(some_values) {
  weights <- some_values
  for (name in character_names) {
    state    <- round(values[living_rows, name], 3)
    recorded <- !is.na(state)
    state    <- state[recorded]
    # one genus = 1, divided equally among its records
    genus_part <- 1 / ave(state, living_genus[recorded], FUN = length)
    all_genera <- sum(genus_part)
    # The added 0.5 and 1 keep the weight finite when no living genus has the state
    weight_of  <- function(count) -log2((count + 0.5) / (all_genera + 1))
    
    if (characters$kind[characters$character == name][1] %in% c("feature", "parenchyma")) {
      # Present or absent. Variable records (0.5) are counted in both.
      present_weight <- weight_of(sum(genus_part[state > 0]))
      absent_weight  <- weight_of(sum(genus_part[state < 1]))
      # value 1 gives the present weight, 0 the absent weight, 0.5 their average
      value <- some_values[, name]
      weights[, name] <- value * present_weight + (1 - value) * absent_weight
    } else {
      # Ordered or unordered. Each class, or combination of classes, is a state.
      genera_with_state <- tapply(genus_part, state, sum)
      wanted <- round(some_values[, name], 3)
      count  <- as.vector(genera_with_state[as.character(wanted)])
      count[is.na(count)] <- 0                         # a state no living genus has
      weights[, name] <- ifelse(is.na(wanted), NA, weight_of(count))
    }
  }
  weights
}
weights <- rarity_weights(values)


# =============================================================================
# STEP 5. READ THE QUERY
# =============================================================================

read_description <- function(text) {
  entries <- strsplit(trimws(text), "[ ,;\n\t]+")[[1]]
  wrong   <- entries[!grepl("^[0-9]+[pav?]?$", entries)]
  if (length(wrong) > 0) stop("UNKNOWN_FEATURES: cannot read ", paste(wrong, collapse = ", "))
  
  number <- sub("[pav?]$", "", entries)
  letter <- sub("^[0-9]+", "", entries)
  if (anyDuplicated(number)) {
    stop("UNKNOWN_FEATURES: listed twice: ", paste(unique(number[duplicated(number)]), collapse = ", "))
  }
  not_used <- setdiff(number, features_used)
  if (length(not_used) > 0) {
    cat("\nFeatures in description that are not used:", paste(not_used, collapse = ", "), "\n")
  }
  
  scores <- matrix("", 1, length(features_used), dimnames = list(NULL, features_used))
  used  <- number %in% features_used
  scores[1, number[used]] <- c(p = "present", v = "variable", a = "absent",
                               "?" = "unsure")[ifelse(letter == "", "p", letter)[used]]
  scores
}

unknown_scores  <- read_description(UNKNOWN_FEATURES)
unknown_values <- code_woods(unknown_scores, empty_feature = NA)   # empty = not recorded
unknown_words  <- describe_wood(unknown_scores, unknown_values)

# Show how the description was understood. CHECK THIS LIST.
results_folder <- file.path("results", gsub("[^A-Za-z0-9]+", "_", UNKNOWN_NAME))
dir.create(results_folder, recursive = TRUE, showWarnings = FALSE)
save_table  <- function(table, file) write.csv(table, file.path(results_folder, file), row.names = FALSE)
save_figure <- function(figure, file, width, height) {
  print(figure)
  ggsave(file.path(results_folder, file), figure, width = width, height = height, bg = "white")
}

# Query's weights (Step 4) and the percentage of living genera that share its
# state. A small percentage means a rare, and therefore useful, character.
# "Variable" is two states, so it has no single percentage (NA).
unknown_weights <- rarity_weights(unknown_values)
as_read <- data.frame(Character = character_names, State = unknown_words,
                      Percent_of_genera = round(100 * 2^-unknown_weights[1, ]))
as_read$Percent_of_genera[as_read$State == "variable"] <- NA
cat("\n=== ", UNKNOWN_NAME, ": how query description was read ===\n", sep = "")
print(filter(as_read, State != "missing"), row.names = FALSE, right = FALSE)
cat("\nMissing, so ignored:", paste(as_read$Character[as_read$State == "missing"], collapse = "; "), "\n")
save_table(as_read, "1_description_as_read.csv")

if (sum(!is.na(unknown_values)) < MIN_CHARACTERS) 
  stop("Too few characters: describe at least ", MIN_CHARACTERS, ".")

# =============================================================================
# STEP 6.  SIMILARITY
# =============================================================================
# For each InsideWood record:
#   1. take the characters recorded in BOTH woods;
#   2. for each one, the difference between the two numbers (0 to 1).
#      Unordered characters: 1 - (classes shared / all classes in either wood);
#   3. its weight = the weight of the rarer of the two states (Step 4);
#   4. similarity = 1 - the weighted average of the differences.
# 1 = the same in every character compared; 0 = opposite in every one.

# Turn the label of an unordered character back into its classes: 5 -> 1 and 3
classes_in <- function(label) which(bitwAnd(as.integer(label), as.integer(2^(0:9))) > 0)

# Differences between one wood and every record (rows), for every character
differences_from <- function(wood_values, record_values) {
  wood_values <- drop(wood_values)
  difference  <- abs(sweep(record_values, 2, wood_values))
  for (name in unordered_characters) {
    if (is.na(wood_values[name])) next                     # already NA
    mine   <- classes_in(wood_values[name])
    labels <- unique(record_values[, name])
    result <- sapply(labels, function(label) {
      if (is.na(label)) return(NA)
      theirs <- classes_in(label)
      1 - length(intersect(mine, theirs)) / length(union(mine, theirs))
    })
    difference[, name] <- result[match(record_values[, name], labels)]
  }
  difference
}

similarity_to <- function(wood_values, wood_weights, record_values, record_weights) {
  difference <- differences_from(wood_values, record_values)
  weight     <- pmax(record_weights, rep(wood_weights, each = nrow(record_values)))
  weight[is.na(difference)] <- NA
  compared   <- rowSums(!is.na(difference))
  similarity <- 1 - rowSums(difference * weight, na.rm = TRUE) / rowSums(weight, na.rm = TRUE)
  similarity[compared < MIN_CHARACTERS] <- NA
  data.frame(similarity, compared)
}

woods[, c("similarity", "compared")] <-
  similarity_to(unknown_values, unknown_weights, values, weights)
woods$row <- seq_len(nrow(woods))

# A genus is represented by its most similar record
closest_records <- function(table) {
  table |>
    filter(!is.na(similarity)) |>
    arrange(desc(similarity), desc(compared)) |>
    distinct(genus_label, family, .keep_all = TRUE)
}


# =============================================================================
# PART 1.  WHICH FAMILIES ARE MOST SIMILAR?
# =============================================================================
# The 20 living genera most similar to the query each give one vote to their
# family. Families are listed by number of votes; ties are broken by the
# family's most similar genus.
# (Ranking families by their single closest genus was slightly less reliable:
# see validation.R.)

living_genera <- closest_records(filter(woods, wood_type == "living")) |>
  mutate(votes = ifelse(row_number() <= CLOSEST_GENERA, 1, 0))

families <- living_genera |>
  group_by(family) |>
  summarise(votes = sum(votes), closest_genus = first(genus), similarity = first(similarity),
            compared = first(compared), genera_in_InsideWood = n()) |>
  arrange(desc(votes), desc(similarity)) |>
  mutate(rank = row_number(), .before = 1)

# Orphan fossil genera are ranked by similarity. They cannot be ranked by votes
# because each one is a single genus.
orphans <- closest_records(filter(woods, orphan)) |>
  mutate(rank = row_number()) |>
  select(rank, genus, similarity, compared, closest_record = name)

cat("\n=== PART 1: families most similar to", UNKNOWN_NAME, "===\n")
print(as.data.frame(head(families, SHOW_FAMILIES)), row.names = FALSE, digits = 2)
cat("\n=== PART 1: most similar fossil genera with no family ===\n")
print(head(orphans, SHOW_FAMILIES), row.names = FALSE, digits = 2)

save_table(families, "2_families.csv")
save_table(orphans,  "2_orphan_fossil_genera.csv")
save_table(select(living_genera, genus, family, similarity, compared, closest_record = name), "2_living_genera.csv")

# Figure: families by votes
family_plot <- head(filter(families, votes > 0), SHOW_FAMILIES)
save_figure(
  ggplot(family_plot, aes(votes, reorder(family, -rank))) +
    geom_col(fill = "grey70", colour = "black", width = 0.7) +
    geom_text(aes(label = sprintf("%s %.2f", closest_genus, similarity)), hjust = -0.05, size = 3.5) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.45))) +
    labs(title = paste("Families most similar to", UNKNOWN_NAME),
         subtitle = "Beside each bar: the family's closest genus and its similarity",
         x = paste("Number of genera among the", CLOSEST_GENERA, "most similar"), y = NULL) +
    theme_classic(base_size = 12) + theme(plot.title.position = "plot"),
  "2_families.pdf", width = 7.5, height = 1.5 + 0.35 * nrow(family_plot))

# Figure: orphan fossil genera by similarity
orphan_plot <- head(orphans, SHOW_FAMILIES) |>
  mutate(genus = ifelse(nchar(genus) > 50, paste0(substr(genus, 1, 47), "..."), genus))
save_figure(
  ggplot(orphan_plot, aes(similarity, reorder(genus, -rank))) +
    geom_col(fill = "white", colour = "black", width = 0.7) +
    geom_text(aes(label = sprintf("%.2f (%d characters)", similarity, compared)), hjust = -0.05, size = 3.5) +
    scale_x_continuous(limits = c(0, 1.45), breaks = seq(0, 1, 0.25), expand = c(0, 0)) +
    labs(title = paste("Fossil genera with no family, most similar to", UNKNOWN_NAME),
         x = "Similarity", y = NULL) +
    theme_classic(base_size = 12) + theme(plot.title.position = "plot"),
  "2_orphan_fossil_genera.pdf", width = 7.5, height = 1.5 + 0.35 * nrow(orphan_plot))


# Print the records behind the family shortlist. Each living genus is represented by
# its record most similar to your wood, and the closest genera (20, unless you
# changed CLOSEST_GENERA) each give one vote to their family.
shortlist_records <- head(living_genera, CLOSEST_GENERA) |>
  mutate(rank = row_number()) |>
  select(rank, family, genus, similarity, compared, record = name)

cat("\n=== PART 1: the", nrow(shortlist_records), "records used to make the family shortlist ===\n")
print(as.data.frame(shortlist_records), row.names = FALSE, digits = 2, right = FALSE)

# =============================================================================
# PART 2.  A CLOSER LOOK AT ONE GROUP
# =============================================================================
if (all(CHOSEN_GROUP == "")) {
  cat("\nPart 1 is done. Choose a family or genus, 
      write it in CHOSEN_GROUP and run the script again.\n")
} else {
  
  unknown_group <- setdiff(CHOSEN_GROUP, c(woods$family, woods$genus))
  if (length(unknown_group) > 0) stop("CHOSEN_GROUP not found in InsideWood: ", 
                                      paste(unknown_group, collapse = ", "))
  group      <- filter(woods, family %in% CHOSEN_GROUP | genus %in% CHOSEN_GROUP)
  group_name <- paste(CHOSEN_GROUP, collapse = " + ")
  
  # If you chose a single genus, compare its records instead of genera
  if (n_distinct(group$genus) == 1) 
    group$genus_label <- make.unique(paste0(group$name, ifelse(group$wood_type == "fossil", " (fossil)", "")))
  
  cat("\n=== PART 2:", group_name, "-", sum(group$wood_type == "living"), "modern and",
      sum(group$wood_type == "fossil"), "fossil records ===\n")
  
  # ---------------------------------------------------------------------------
  # STEP 7.  PHYLOGENETIC SIGNAL
  # ---------------------------------------------------------------------------
  # Answers the Question: do closely related genera share states for this character?
  # If they do, a mismatch in it is a stronger argument against a close 
  # relationship genus than a mismatch in a character that changed frequently
  #
  #   - Each living genus gets the average of its records, for each character.
  #   - Signal is measured with Blomberg's K (Blomberg et al. 2003). K near 0 =
  #     relatives are no more alike than any two genera; K = 1 = as alike as
  #     expected from evolution along the tree by random change.
  #   - The p value comes from shuffling the genera on the tree 999 times,
  #     and is adjusted for testing many characters (false discovery rate).
  #   - Genera that are not in the tree are left out of this step only.
  #   - Ray composition is not tested, because its classes have no order.
  #
  # The signal does NOT change the similarity. It is used to order the chart in
  # Step 10, so that you know which mismatches to look at first.
  
  living       <- filter(group, wood_type == "living")
  genus_means  <- apply(values[living$row, , drop = FALSE], 2,
                        function(x) tapply(x, living$genus, mean, na.rm = TRUE))
  genus_tree   <- read.tree("data/genus_tree.tre")
  tree_genera  <- intersect(genus_tree$tip.label, unique(living$genus))
  signal       <- data.frame(character = character_names, genera = NA, K = NA_real_, p = NA_real_, p_adjusted = NA_real_)
  
  if (length(tree_genera) < 10) {
    cat("\nPhylogenetic signal needs at least 10 living genera in the tree;", length(tree_genera), "found. Step skipped.\n")
  } else {
    set.seed(1)   # the same shuffles every time the script is run
    for (i in seq_along(character_names)) {
      if (character_names[i] %in% unordered_characters) next
      x <- genus_means[tree_genera, i]
      x <- x[!is.na(x)]
      signal$genera[i] <- length(x)
      # A character needs 10 genera, and at least 2 that differ from the rest
      if (length(x) < 10 || length(x) - max(table(x)) < 2) next
      test <- phylosig(keep.tip(genus_tree, names(x)), x, method = "K", test = TRUE, nsim = SHUFFLES)
      signal$K[i] <- test$K
      signal$p[i] <- test$P
    }
    signal$p_adjusted  <- p.adjust(signal$p, method = "fdr")
    signal$significant <- !is.na(signal$p_adjusted) & signal$p_adjusted < 0.05
    signal <- arrange(signal, p_adjusted, desc(K))
    save_table(signal, "3_phylogenetic_signal.csv")
    
    cat("\nTree:", length(tree_genera), "of", n_distinct(living$genus), "living genera.",
        sum(signal$significant), "of", sum(!is.na(signal$K)), "characters have phylogenetic signal (adjusted p < 0.05):\n")
    print(filter(signal, significant), row.names = FALSE, digits = 2)
    
    signal_plot <- filter(signal, !is.na(K))
    save_figure(
      ggplot(signal_plot, aes(K, reorder(character, K), fill = significant)) +
        geom_segment(aes(x = 0, xend = K, yend = character), colour = "grey70") +
        geom_point(shape = 21, size = 3) +
        scale_fill_manual(values = c(`TRUE` = "black", `FALSE` = "white"),
                          labels = c(`TRUE` = "Significant", `FALSE` = "Not significant"), name = NULL) +
        labs(title = paste("Phylogenetic signal of wood characters in", group_name),
             subtitle = paste(length(tree_genera), "living genera"), x = "Blomberg's K", y = NULL) +
        theme_classic(base_size = 11) + theme(legend.position = "bottom", plot.title.position = "plot"),
      "3_phylogenetic_signal.pdf", width = 7.5, height = 2 + 0.2 * nrow(signal_plot))
  }
  
  # ---------------------------------------------------------------------------
  # STEP 8.  THE MOST SIMILAR GENERA
  # ---------------------------------------------------------------------------
  # Each genus is represented by its most similar record, as in Part 1.
  # Living and fossil genera are in the same list.
  genera <- closest_records(group) |> mutate(rank = row_number())
  if (nrow(genera) == 0) stop("No record in ", group_name, " shares ", MIN_CHARACTERS, " characters with query.")
  
  cat("\n=== Genera of", group_name, "most similar to", UNKNOWN_NAME, "===\n")
  genus_table <- select(genera, rank, genus = genus_label, family, similarity, compared, closest_record = name)
  print(head(genus_table, SHOW_GENERA), row.names = FALSE, digits = 2)
  save_table(genus_table, "4_genera.csv")
  
  top <- head(genera, SHOW_GENERA)
  save_figure(
    ggplot(top, aes(similarity, reorder(genus_label, -rank), fill = wood_type)) +
      geom_col(colour = "black", width = 0.7) +
      geom_text(aes(label = sprintf("%.2f (%d characters)", similarity, compared)), hjust = -0.05, size = 3.5) +
      scale_fill_manual(values = c(living = "grey70", fossil = "white"), name = NULL) +
      scale_x_continuous(limits = c(0, 1.45), breaks = seq(0, 1, 0.25), expand = c(0, 0)) +
      labs(title = paste("Most similar to", UNKNOWN_NAME, "in", group_name), x = "Similarity", y = NULL) +
      theme_classic(base_size = 12) + theme(legend.position = "bottom", plot.title.position = "plot"),
    "4_genera.pdf", width = 7.5, height = 2 + 0.35 * nrow(top))
  
  # ---------------------------------------------------------------------------
  # STEP 9.  THE TREE, WITH THE CHARACTERS THAT HAVE PHYLOGENETIC SIGNAL
  # ---------------------------------------------------------------------------
  # One row per living genus in the tree, one column per character with signal
  # (Step 7), strongest signal on the left. The shade is the genus average used
  # in Step 7: pale = 0 (absent, or the first class), dark = 1
  # (present, or the last class), no box = missing. The first and last class
  # are written beside the name of each ordered character.
  # The top row is the query. The genera listed in Step 8 are in red.
  
  signal_characters <- signal |> filter(p_adjusted < 0.05) |> arrange(desc(K)) |> pull(character)
  
  if (length(signal_characters) == 0) {
    cat("\nNo tree figure: no character with phylogenetic signal.\n")
  } else {
    tree   <- ladderize(keep.tip(genus_tree, tree_genera))
    n_tips <- length(tree$tip.label)
    n_cols <- length(signal_characters)
    
    # Column titles; an ordered character also shows its first and last class
    column_titles <- sapply(signal_characters, function(name) {
      rows <- filter(characters, character == name)
      if (rows$kind[1] != "ordered") return(name)
      paste0(name, " (", first(rows$class), " to ", last(rows$class), ")")
    })
    shade <- function(value) gray(0.93 - 0.83 * value)         # pale to dark
    
    draw_tree <- function() {
      # Sizes in inches: tree 2.5, genus names 1.4, each column 0.2
      par(mai = c(0.2, 0.2, 2.8, 0.2))
      inch    <- max(node.depth.edgelength(tree)) / 2.5         # one inch, in tree units
      plot(tree, cex = 0.6, label.offset = 0.05 * inch, y.lim = c(1, n_tips + 2),
           x.lim = c(0, (3.9 + 0.2 * n_cols) * inch),
           tip.color = ifelse(tree$tip.label %in% top$genus[top$wood_type == "living"], "red3", "black"))
      tip_height <- get("last_plot.phylo", envir = .PlotPhyloEnv)$yy[1:n_tips]
      
      for (i in seq_len(n_cols)) {
        name   <- signal_characters[i]
        x      <- (3.9 + 0.2 * (i - 0.5)) * inch                # middle of the column
        value  <- c(genus_means[tree$tip.label, name], unknown_values[1, name])
        height <- c(tip_height, n_tips + 2)                     # query is the top row
        known  <- !is.na(value)
        rect(x - 0.08 * inch, height[known] - 0.45, x + 0.08 * inch, height[known] + 0.45,
             col = shade(value[known]), border = "grey60", lwd = 0.3)
        text(x, n_tips + 3.2, column_titles[i], srt = 90, adj = 0, cex = 0.6, xpd = NA)
      }
      text(3.8 * inch, n_tips + 2, UNKNOWN_NAME, adj = 1, cex = 0.7, font = 2)
    }
    
    pdf(file.path(results_folder, "5_tree_with_signal.pdf"),
        width = 4.4 + 0.2 * n_cols, height = 3 + 0.12 * (n_tips + 2))
    draw_tree()
    dev.off()
    # Large trees may not fit in the RStudio Plots pane; the PDF is always complete
    if (interactive()) try(draw_tree(), silent = TRUE)
  }
  
  # ---------------------------------------------------------------------------
  # STEP 10. WHERE DO THEY DIFFER FROM THE QUERY?
  # ---------------------------------------------------------------------------
  # One column per genus (its closest record), one row per character in which at
  # least one of them differs from the query. The colour is the size of the
  # difference and the words are the state in that genus. Characters with
  # phylogenetic signal (*) come first, strongest signal at the top.
  chart <- bind_rows(lapply(seq_len(nrow(top)), function(i) {
    row <- top$row[i]
    data.frame(genus = top$genus_label[i], rank = i, character = character_names,
               query_wood  = unknown_words,
               this_genus = describe_wood(scores[row, , drop = FALSE], values[row, , drop = FALSE]),
               difference = differences_from(unknown_values, values[row, , drop = FALSE])[1, ],
               weight     = pmax(weights[row, ], unknown_weights[1, ]))
  })) |>
    filter(!is.na(unknown_values[1, character])) |>          # recorded in query
    group_by(character) |>
    filter(any(difference > 0, na.rm = TRUE)) |>             # at least one mismatch
    ungroup() |>
    left_join(select(signal, character, K, any_of("significant")), by = "character")
  if (!"significant" %in% names(chart)) chart$significant <- FALSE
  
  if (nrow(chart) == 0) {
    cat("\nThe closest records do not differ from the query in any character compared.\n")
  } else {
    save_table(filter(chart, difference > 0), "6_mismatches.csv")
    
    chart <- chart |>
      mutate(row_label = paste0(character, ifelse(significant, " *", ""), "\n[", query_wood, "]"),
             row_order = ifelse(significant, 1000, 0) + coalesce(K, 0),
             cell = ifelse(is.na(difference), "?", ifelse(difference == 0, "", gsub(" / ", " /\n", this_genus))))
    save_figure(
      ggplot(chart, aes(reorder(genus, rank), reorder(row_label, row_order), fill = difference)) +
        geom_tile(colour = "white") +
        geom_text(aes(label = cell), size = 2.6, lineheight = 0.85) +
        scale_fill_gradient(low = "grey95", high = "#d6604d", limits = c(0, 1), na.value = "white",
                            name = "Difference") +
        scale_x_discrete(position = "top") +
        labs(title = paste("How the most similar", if (n_distinct(group$genus) == 1) "records" else "genera",
                           "differ from", UNKNOWN_NAME),
             subtitle = paste0("[ ] = state in ", UNKNOWN_NAME, ".  * = phylogenetic signal in ", group_name,
                               ".  Blank cell = same state.  ? = missing."),
             x = NULL, y = NULL) +
        theme_minimal(base_size = 11) +
        theme(panel.grid = element_blank(), axis.text.x.top = element_text(angle = 45, hjust = 0, vjust = 0, face = "italic"),
              plot.title.position = "plot", plot.margin = margin(5, 45, 5, 5)),
      "6_mismatches.pdf", width = 4 + 0.8 * nrow(top), height = 2.2 + 0.38 * n_distinct(chart$character))
  }
}

cat("\nTables and figures are in", results_folder, "\n")

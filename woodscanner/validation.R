# =============================================================================
# VALIDATION  -  how often does the Wood Scanner find the right answer?
# =============================================================================
# Uses LIVING woods, because we know what they are. No fossil is tested.
#
#   Test 1 (families)  One record of a genus is treated as an unknown. The whole
#                      genus is removed from the data. Is its family near the
#                      top of the list in Part 1?
#   Test 2 (genera)    One record is treated as an unknown and its whole species
#                      is removed. Is its genus near the top of the list for its
#                      family in Part 2? (Families with 10 or more genera.)
#
# Each test is done twice: with the COMPLETE record of the test wood, and with a
# FOSSILIZED copy of it, from which information is removed as in a real fossil
# (see "FOSSILIZE THE TEST WOODS" below). Both are repeated with equal weights,
# to see how much the rarity weights help. The query is not used.
#
# The rarity weights are not recalculated for each test: one genus out of about
# 2,800 hardly changes them.
#
# Run wood_scanner.R first, then this script in the same session (about 10 minutes).

if (!exists("unknown_values")) source("wood_scanner.R")

is_living <- woods$wood_type == "living"
test_woods  <- woods[is_living, c("name", "genus", "family")]
test_values <- values[is_living, ]
test_weights <- weights[is_living, ]
equal_weights <- test_weights; equal_weights[] <- 1       # to test the effect of the rarity weights
test_woods$species     <- sub("^(\\S+ \\S+).*", "\\1", test_woods$name)   # first two words
test_woods$genus_key   <- paste(test_woods$family, test_woods$genus)
genera_per_family      <- tapply(test_woods$genus_key, test_woods$family, n_distinct)
test_woods$family_size <- as.vector(genera_per_family[test_woods$family])

# One random record from every genus whose family has at least one other genus
set.seed(1)
tested <- tapply(seq_len(nrow(test_woods)), test_woods$genus_key, function(rows) rows[sample.int(length(rows), 1)])
tested <- as.vector(tested[test_woods$family_size[tested] >= 2])

# =============================================================================
# FOSSILIZE THE TEST WOODS
# =============================================================================
# A record of a living wood is more complete than the description of a fossil.
# We remove information in two steps:
#
#   1. Describe the wood as a user would. Only the features that are present are
#      listed, so a feature that is not listed is MISSING, not absent. This is
#      the rule for a query in wood_scanner.R (Step 2).
#   2. Pick one fossil record from InsideWood at random for each test wood, and
#      remove every character that is missing in that fossil. The gaps are then
#      those of real fossils: septate fibres are often lost, porosity rarely.
#
# Only the gaps of the fossil are used, never its name, family or characters, so
# it does not matter if some fossils in InsideWood are misidentified.
#
# Only the test wood is fossilized. The records it is compared with stay complete.

complete_values   <- test_values
fossilized_values <- code_woods(scores[is_living, ], empty_feature = NA)      # step 1

fossil_gaps <- is.na(values[woods$wood_type == "fossil", ])                   # step 2
set.seed(1)
random_fossil <- sample(nrow(fossil_gaps), nrow(fossilized_values), replace = TRUE)
fossilized_values[fossil_gaps[random_fossil, ]] <- NA

characters_left <- rowSums(!is.na(fossilized_values[tested, ]))
cat("Characters per test wood (median): complete", median(rowSums(!is.na(complete_values[tested, ]))),
    "- fossilized", median(characters_left), "\n")
cat(sum(characters_left < MIN_CHARACTERS), "fossilized woods have fewer than", MIN_CHARACTERS,
    "characters and are not tested.\n")


# =============================================================================
# RUN THE TESTS
# =============================================================================

# The position of the right answer in a ranked list
position_of <- function(answer, ranked) match(answer, ranked)

# Test one wood. `unknown_woods` holds the complete or the fossilized values, and
# `w` the weights
test_one <- function(i, unknown_woods, w) {
  unknown <- unknown_woods[i, ]
  if (sum(!is.na(unknown)) < MIN_CHARACTERS) return(NULL)
  found <- cbind(test_woods, similarity_to(unknown, w[i, ], test_values, w))
  found <- found[order(-found$similarity, -found$compared), ]       # most similar first
  found <- found[!is.na(found$similarity), ]
  me    <- test_woods[i, ]

  # Test 1: remove the genus, keep the closest record of each other genus
  genera <- found[found$genus_key != me$genus_key, ]
  genera <- genera[!duplicated(genera$genus_key), ]
  by_closest <- unique(genera$family)                               # families by closest genus
  votes      <- table(factor(genera$family[1:CLOSEST_GENERA], levels = by_closest))
  by_votes   <- by_closest[order(-votes)]                           # ties: closest genus first

  # Test 2: remove the species, stay inside the family
  relatives <- found[found$family == me$family & found$species != me$species, ]
  relatives <- unique(relatives$genus_key)
  genus_position <- if (me$family_size >= 10) position_of(me$genus_key, relatives) else NA

  data.frame(genus = me$genus, family = me$family, family_size = me$family_size,
             votes = coalesce(position_of(me$family, by_votes), 999L),
             closest = coalesce(position_of(me$family, by_closest), 999L),
             genus_position)
}

run_test <- function(test_wood, unknown_woods, rarity_weights, w) {
  cat("Testing", length(tested), "genera:", test_wood, "- rarity weights:", rarity_weights, "\n")
  cbind(test_wood, rarity_weights,
        bind_rows(lapply(tested, test_one, unknown_woods = unknown_woods, w = w)))
}
results <- rbind(run_test("complete",   complete_values,   "yes", test_weights),
                 run_test("complete",   complete_values,   "no",  equal_weights),
                 run_test("fossilized", fossilized_values, "yes", test_weights),
                 run_test("fossilized", fossilized_values, "no",  equal_weights))

# Percentage of tests with the right answer in the first 1, 3, 5 and 10
in_top <- function(position) {
  position <- position[!is.na(position)]
  data.frame(tests = length(position), top_1 = mean(position <= 1), top_3 = mean(position <= 3),
             top_5 = mean(position <= 5), top_10 = mean(position <= 10)) |>
    mutate(across(starts_with("top"), ~ round(100 * .x)))
}

test_1 <- results |> group_by(test_wood, rarity_weights) |> group_modify(~ bind_rows(
  "votes of the closest genera" = in_top(.x$votes),
  "single closest genus"               = in_top(.x$closest), .id = "families_ranked_by"))
# For comparison: always naming the largest families, whatever the wood looks like
size_rank <- rank(-genera_per_family, ties.method = "first")
by_size   <- cbind(families_ranked_by = "always the largest families",
                   in_top(size_rank[test_woods$family[tested]]))

test_1_size <- results |>
  filter(rarity_weights == "yes") |>
  mutate(genera_in_family = cut(family_size, c(1, 5, 20, 60, Inf), labels = c("2-5", "6-20", "21-60", "over 60"))) |>
  group_by(test_wood, genera_in_family) |> group_modify(~ in_top(.x$votes))
test_2 <- results |> group_by(test_wood, rarity_weights) |> group_modify(~ in_top(.x$genus_position))

cat("\nTEST 1. Right FAMILY in the list, genus removed (% of tests)\n")
print(as.data.frame(bind_rows(test_1, by_size)), row.names = FALSE)
cat("\nTEST 1, by size of the family\n");  print(as.data.frame(test_1_size), row.names = FALSE)
cat("\nTEST 2. Right GENUS in the list for its family, species removed (% of tests)\n")
print(as.data.frame(test_2), row.names = FALSE)

save_table(bind_rows(test_1, by_size), "validation_families.csv")
save_table(test_1_size,                "validation_families_by_size.csv")
save_table(test_2,                     "validation_genera.csv")

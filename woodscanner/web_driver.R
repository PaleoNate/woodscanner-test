# =============================================================================
# WEB DRIVER  -  runs wood_scanner.R inside a web page (webR)
# =============================================================================
# The page runs wood_scanner.R itself, not a copy of its method. This file only
#   1. replaces the SETTINGS with what the visitor typed;
#   2. runs Part 1 and Part 2 separately, so that Part 1 is not repeated each
#      time another family is chosen;
#   3. collects the printed text, which the page shows with the figures.
# To update the page after changing wood_scanner.R, upload the new wood_scanner.R.

# phytools is large, and the script uses one of its functions. This does the same
# calculation as phytools::phylosig(method = "K", test = TRUE), with the same
# shuffles (Blomberg et al. 2003; Revell 2012). All the shuffles are calculated
# together, one per column, because that is much faster in a browser.
phylosig <- function(tree, x, method = "K", test = TRUE, nsim = 1000) {
  C    <- vcv.phylo(tree)
  x    <- x[rownames(C)]
  n    <- nrow(C)
  invC <- solve(C)
  shuffled <- matrix(x, n, nsim)                     # column 1 = the real data
  for (i in seq_len(nsim)[-1]) shuffled[, i] <- sample(shuffled[, i - 1])
  sample(x)      # phytools makes one more shuffle; this keeps the random numbers in step
  root <- colSums(invC %*% shuffled) / sum(invC)     # estimated state at the root
  d    <- sweep(shuffled, 2, root)
  K    <- colSums(d^2) / colSums(d * (invC %*% d)) / ((sum(diag(C)) - n / sum(invC)) / (n - 1))
  list(K = K[1], P = sum(K >= K[1]) / nsim)
}

script      <- as.list(parse("wood_scanner.R", encoding = "UTF-8"))
is_setting  <- function(e) is.call(e) && identical(e[[1]], as.name("<-")) && is.name(e[[2]]) &&
  as.character(e[[2]]) %in% c("UNKNOWN_NAME", "UNKNOWN_FEATURES", "CHOSEN_GROUP", "LEAVE_OUT",
                              "USE_MODERN_ONLY_FEATURES")
is_phytools <- function(e) identical(e, quote(library(phytools)))
script      <- Filter(function(e) !is_setting(e) && !is_phytools(e), script)
part_2      <- which(sapply(script, function(e) is.call(e) && identical(e[[1]], as.name("if")) &&
                              "CHOSEN_GROUP" %in% all.names(e[[2]])))[1]
if (is.na(part_2)) stop("web_driver.R cannot find where Part 2 starts in wood_scanner.R")

# Run some lines of the script. The printed text goes to output.txt. The result is
# "" or the error message.
run_lines <- function(lines) {
  options(device = function(...) pdf(NULL))          # figures go to files only
  sink("output.txt")
  on.exit({ sink(); graphics.off() })
  tryCatch({
    for (e in lines) eval(e, globalenv())
    ""
  }, error = function(e) {
    text <- conditionMessage(e)
    text <- gsub("UNKNOWN_FEATURES", "Features", text)
    gsub("CHOSEN_GROUP", "Family or genus", text)
  })
}

run_part_1 <- function(name, features, leave_out, modern_only) {
  unlink("results", recursive = TRUE)
  assign("UNKNOWN_NAME",     if (nzchar(trimws(name))) trimws(name) else "Unknown wood", globalenv())
  assign("UNKNOWN_FEATURES", features, globalenv())
  # The script reads LEAVE_OUT as a search pattern: make brackets, dots etc. literal
  assign("LEAVE_OUT", gsub("([][{}()+*^$|\\\\?.])", "\\\\\\1", trimws(leave_out)), globalenv())
  assign("USE_MODERN_ONLY_FEATURES", modern_only, globalenv())
  assign("CHOSEN_GROUP", "", globalenv())
  run_lines(script[seq_len(part_2 - 1)])
}

run_part_2 <- function(group) {
  unlink(list.files("results", "^[3-6]_", recursive = TRUE, full.names = TRUE))
  group <- trimws(strsplit(group, "[,;+]")[[1]])
  group <- group[group != ""]
  if (length(group) == 0) return("Write a family or genus.")
  # Accept any capitals: "fabaceae" -> "Fabaceae"
  known <- unique(c(woods$family, woods$genus))
  found <- known[match(tolower(group), tolower(known))]
  assign("CHOSEN_GROUP", ifelse(is.na(found), group, found), globalenv())
  run_lines(script[part_2])
}

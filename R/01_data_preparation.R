# Loads labsup, checks its structure and saves the analysis sample.

source("R/00_setup.R")

if (file.exists(PATHS$raw_data)) {
  load(PATHS$raw_data)
} else if (requireNamespace("wooldridge", quietly = TRUE)) {
  labsup <- wooldridge::labsup
} else {
  stop("labsup not found. See data/README.md for the expected file or the package to install.")
}

missing_vars <- setdiff(ANALYSIS_VARIABLES, names(labsup))
if (length(missing_vars) > 0)
  stop("Missing variables in labsup: ", paste(missing_vars, collapse = ", "))
d <- labsup[ANALYSIS_VARIABLES]

checks <- data.frame(
  check = c("number of rows", "missing values", "twins at second birth (multi2nd = 1)",
            "agesq equals age^2", "weeks = 0 exactly when worked = 0",
            "hours = 0 exactly when worked = 0", "binary variables take values in {0, 1}"),
  observed = c(nrow(d), sum(is.na(d)), sum(d$multi2nd), all(d$agesq == d$age^2),
               all((d$weeks == 0) == (d$worked == 0)), all((d$hours == 0) == (d$worked == 0)),
               all(unlist(d[c("morekids", "samesex", "multi2nd", "worked", "black", "hispan", "boy1st", "boy2nd")]) %in% 0:1)),
  expected = c(N_EXPECTED, 0, N_TWINS_EXPECTED, TRUE, TRUE, TRUE, TRUE),
  stringsAsFactors = FALSE)
checks$passed <- as.character(checks$observed) == as.character(checks$expected)
print(checks, row.names = FALSE)
if (!all(checks$passed)) stop("The sample does not match the expected structure.")

# Same-sex indicator: 1 when the first two children have the same sex
stopifnot(all(d$samesex == (d$boy1st == d$boy2nd)))

saveRDS(d, PATHS$sample)
write_table(checks, "data_checks.csv")

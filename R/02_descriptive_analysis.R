# Descriptive statistics of the analysis sample.

source("R/00_setup.R")
d <- load_sample()

descriptive <- data.frame(
  variable = ANALYSIS_VARIABLES,
  t(sapply(ANALYSIS_VARIABLES, function(v)
    c(mean = mean(d[[v]]), sd = sd(d[[v]]), min = min(d[[v]]), max = max(d[[v]])))),
  row.names = NULL)

by_morekids <- data.frame(
  outcome = OUTCOMES,
  t(sapply(OUTCOMES, function(v)
    c(mean_morekids0 = mean(d[[v]][d$morekids == 0]), mean_morekids1 = mean(d[[v]][d$morekids == 1]),
      n0 = sum(d$morekids == 0), n1 = sum(d$morekids == 1)))),
  row.names = NULL)

print(descriptive, digits = 4, row.names = FALSE)
print(by_morekids, digits = 4, row.names = FALSE)
write_table(descriptive, "descriptive_statistics.csv")
write_table(by_morekids, "outcomes_by_morekids.csv")

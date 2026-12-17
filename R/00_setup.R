# Project configuration. Every script sources this file first and must be
# run from the repository root.

if (!file.exists("R/00_setup.R"))
  stop("Run the scripts from the repository root (the folder that contains R/).")

# Packages -------------------------------------------------------------------
# The analysis only needs base R and 'parallel' (shipped with R).
# 'ggplot2' is used for figures; without it the scripts skip the figures.
HAS_GGPLOT <- requireNamespace("ggplot2", quietly = TRUE)
if (!HAS_GGPLOT)
  message("Package 'ggplot2' not installed: figures will be skipped.")

# Paths ----------------------------------------------------------------------
PATHS <- list(
  raw_data   = file.path("data", "raw", "labsup.RData"),
  sample     = file.path("data", "processed", "sample.rds"),
  design     = file.path("data", "processed", "mc_design.rds"),
  tables     = file.path("results", "tables"),
  figures    = file.path("results", "figures"),
  simulation = file.path("results", "simulation"),
  replicates = file.path("data", "processed", "replications")
)
for (p in PATHS[c("tables", "figures", "simulation", "replicates")])
  dir.create(p, recursive = TRUE, showWarnings = FALSE)

# Sample ---------------------------------------------------------------------
N_EXPECTED       <- 31857L
N_TWINS_EXPECTED <- 276L

ANALYSIS_VARIABLES <- c("morekids", "samesex", "multi2nd", "worked", "weeks", "hours",
                        "age", "agesq", "agefstm", "educ", "black", "hispan",
                        "boy1st", "boy2nd")

# Control sets used in the empirical analysis. 'reference' is the main one.
CONTROL_SETS <- list(
  reference    = c("age", "agesq", "agefstm", "educ", "black", "hispan"),
  with_boys    = c("age", "agesq", "agefstm", "educ", "black", "hispan", "boy1st", "boy2nd"),
  without_educ = c("age", "agesq", "agefstm", "black", "hispan")
)
CONTROLS_REFERENCE <- CONTROL_SETS$reference
OUTCOMES <- c("worked", "weeks", "hours")

# Inference ------------------------------------------------------------------
CRIT_95    <- qnorm(0.975)
J_CRITICAL <- qchisq(0.95, 1)

# Monte Carlo ----------------------------------------------------------------
# Seed of the master random stream (L'Ecuyer-CMRG generator).
MC_SEED <- 20261122L
# Number of replications per configuration (override with MC_REPS).
MC_REPS <- as.integer(Sys.getenv("MC_REPS", "5000"))
# Number of worker processes (override with MC_CORES). Results do not depend on it.
MC_CORES <- max(1L, as.integer(Sys.getenv("MC_CORES", "1")))
# Optional comma-separated subset of configuration identifiers (override with MC_CELLS).
MC_CELLS <- Sys.getenv("MC_CELLS", "")
# Outcome-equation constants of the data-generating process.
# MC_SIGMA: residual standard deviation of 'worked' given the controls
#           (sqrt of the mean of p(1 - p) for the binary outcome).
# MC_TAU:   joint 2SLS estimate of the effect of morekids on 'worked'
#           (empirical analysis, reference controls).
MC_SIGMA <- 0.4728
MC_TAU   <- -0.106

source("R/functions/estimation_functions.R")
source("R/functions/diagnostic_functions.R")
source("R/functions/simulation_functions.R")

load_sample <- function() {
  if (!file.exists(PATHS$sample))
    stop("Missing ", PATHS$sample, ". Run R/01_data_preparation.R first.")
  readRDS(PATHS$sample)
}

write_table <- function(x, name, dir = PATHS$tables)
  write.csv(x, file.path(dir, name), row.names = FALSE)

# Monte Carlo replications for every configuration.
# One L'Ecuyer-CMRG stream per configuration and one substream per replication: results do not depend on the number of workers or on the subset of configurations run.

source("R/00_setup.R")
if (!file.exists(PATHS$design)) stop("Missing ", PATHS$design, ". Run R/06_monte_carlo_design.R first.")
design <- readRDS(PATHS$design)
dgp <- design$dgp; PAR <- design$PAR; CELLS <- design$CELLS

cell_ids <- if (nzchar(MC_CELLS)) strsplit(MC_CELLS, ",")[[1]] else CELLS$id
if (!all(cell_ids %in% CELLS$id)) stop("Unknown configuration: ", paste(setdiff(cell_ids, CELLS$id), collapse = ", "))
cat("Replications per configuration:", MC_REPS, "| workers:", MC_CORES, "| configurations:", length(cell_ids), "\n")

suppressWarnings(RNGkind("L'Ecuyer-CMRG"))
set.seed(MC_SEED); master_seed <- .Random.seed

# Streams are assigned by position in the full grid, whatever subset is run.
stream <- master_seed; streams <- list()
for (id in CELLS$id) { stream <- parallel::nextRNGStream(stream); streams[[id]] <- stream }

object_for <- function(id) {
  row <- CELLS[id, ]; cell <- cell_as_list(row)
  kernel <- cell_kernel(dgp, cell, if (isTRUE(cell$orth)) PAR$orth else PAR$cst)
  replication_object(dgp, PAR, row, kernel)
}

# Same seeds must give the same results whatever the execution order.
test_seeds <- replication_seeds(8, master_seed); co_test <- object_for("A")
forward <- run_cell(co_test, test_seeds)$mat
backward <- do.call(rbind, lapply(rev(test_seeds), run_replication, co = co_test))[8:1, REPLICATION_OUTPUTS]
if (!identical(unname(forward), unname(backward))) stop("Simulation is not reproducible for equal seeds.")
cat("Reproducibility check with equal seeds: passed\n")

cluster <- NULL
if (MC_CORES > 1) {
  cluster <- parallel::makeCluster(MC_CORES); on.exit(parallel::stopCluster(cluster), add = TRUE)
  invisible(parallel::clusterEvalQ(cluster, {
    source("R/functions/estimation_functions.R"); source("R/functions/simulation_functions.R") }))
}

failure_causes <- list()
for (id in cell_ids) {
  file <- file.path(PATHS$replicates, sprintf("%s_R%d.rds", id, MC_REPS))
  started <- Sys.time()
  raw <- if (file.exists(file)) readRDS(file) else {
    res <- run_cell(object_for(id), replication_seeds(MC_REPS, streams[[id]]), cluster, MC_CORES)
    saveRDS(res, file); res
  }
  causes <- raw$cause[raw$cause != ""]
  if (length(causes)) failure_causes[[id]] <- data.frame(cell = id, as.data.frame(table(cause = causes), responseName = "n"))
  cat(sprintf("  %-10s R = %d | failures = %d | mean twins = %.1f | %.1f s\n", id, MC_REPS,
              sum(raw$mat[, "failed"]), mean(raw$mat[, "n_twins"], na.rm = TRUE),
              as.numeric(difftime(Sys.time(), started, units = "secs"))))
}
failure_table <- if (length(failure_causes)) do.call(rbind, failure_causes) else
  data.frame(cell = character(), cause = character(), n = integer())
write_table(failure_table, "failure_causes.csv", PATHS$simulation)

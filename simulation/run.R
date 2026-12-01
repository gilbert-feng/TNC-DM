# RStudio: source this file from the project directory, then call run_simulation().
simulation_root <- if (sys.nframe() == 0L) {
  script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  normalizePath(file.path(dirname(script), ".."))
} else {
  normalizePath(".")
}
if (!file.exists(file.path(simulation_root, "R", "cli.R"))) {
  stop("Set the working directory to the Network_Dimension_R project before using source().")
}
source(file.path(simulation_root, "R", "cli.R"))
load_common(simulation_root)
source(file.path(simulation_root, "simulation", "design.R"))
source(file.path(simulation_root, "simulation", "estimate.R"))

run_simulation <- function(..., args = character()) {
  opts <- parse_options(list(profile = "smoke", reps = NULL, n = "400,800,1200",
                             degrees = "log,sqrt,power", errors = "homo,hetero",
                             scales = "1,3,5", methods = "SBM,SBM-MLE",
                             labels = "known", alpha = "0.05", draws = "1",
                             seed = "271828", workers = "1", batch = "25", solver = "auto",
                             out = NULL), args = args, overrides = list(...))
  if (!opts$profile %in% names(simulation_profiles)) stop("Choose smoke, pilot or formal.")
  config <- list(
    reps = if (is.null(opts$reps)) unname(simulation_profiles[opts$profile]) else integer_option(opts$reps),
    n = unique(number_list(opts$n, integer = TRUE)),
    degrees = unique(strsplit(opts$degrees, ",", fixed = TRUE)[[1L]]),
    errors = unique(strsplit(opts$errors, ",", fixed = TRUE)[[1L]]),
    scales = sort(unique(number_list(opts$scales))),
    methods = unique(strsplit(opts$methods, ",", fixed = TRUE)[[1L]]),
    labels = opts$labels, alpha = number_list(opts$alpha),
    draws = integer_option(opts$draws), seed = integer_option(opts$seed, 0L),
    solver = match.arg(opts$solver, c("auto", "base", "rspectra")),
    design = "four-block-fixed-design", specs = simulation_specs()
  )
  if (any(config$n < 16L) || !all(config$degrees %in% names(degree_grid(16))) ||
      !all(config$errors %in% c("homo", "hetero")) ||
      !all(config$methods %in% c("SBM", "SBM-MLE")) ||
      !config$labels %in% c("known", "estimated") || any(config$scales <= 0) ||
      length(config$alpha) != 1L || config$alpha <= 0 || config$alpha >= 1) stop("Invalid simulation options.")
  if (config$solver == "auto") {
    config$solver <- if (requireNamespace("RSpectra", quietly = TRUE)) "rspectra" else "base"
  }
  workers <- integer_option(opts$workers)
  batch_size <- integer_option(opts$batch)
  out <- if (is.null(opts$out)) file.path(simulation_root, "outputs", opts$profile) else opts$out
  dir.create(file.path(out, "cells"), recursive = TRUE, showWarnings = FALSE)
  metadata <- file.path(out, "settings.rds")
  if (file.exists(metadata) && !identical(readRDS(metadata), config)) {
    stop("Output contains a different scientific configuration. Use a separate --out directory.")
  }
  if (!file.exists(metadata)) {
    saveRDS(config, metadata)
    writeLines(capture.output(str(config)), file.path(out, "settings.txt"))
    writeLines(capture.output(sessionInfo()), file.path(out, "session.txt"))
  }

  cluster <- if (workers > 1L) parallel::makeCluster(workers) else NULL
  if (!is.null(cluster)) {
    on.exit(parallel::stopCluster(cluster), add = TRUE)
    invisible(parallel::clusterCall(cluster, function(path) {
      for (f in c("R/network.R", "R/inference.R",
                  "simulation/design.R", "simulation/estimate.R")) {
        source(file.path(path, f), local = .GlobalEnv)
      }
      NULL
    }, simulation_root))
  }
  for (n in config$n) {
    # One population per sample size. Changing the degree only rescales P.
    set.seed((config$seed + 104729 * n) %% (.Machine$integer.max - 1))
    base_degree <- degree_grid(n)[["log"]]
    baseline <- simulation_population(n, base_degree)
    alternatives <- local_alternatives(baseline, config$scales)
    for (regime in config$degrees) {
      degree <- unname(degree_grid(n)[regime])
      destination <- file.path(out, "cells", sprintf("n%d_%s.csv", n, regime))
      if (file.exists(destination)) {
        message("Completed previously: n=", n, ", degree=", regime)
        next
      }
      pop <- baseline
      if (degree != base_degree) {
        degree_ratio <- degree / base_degree
        pop$P <- baseline$P * degree_ratio
        pop$spectrum <- baseline$spectrum * degree_ratio
        pop$expected_degree <- baseline$expected_degree * degree_ratio
        if (max(pop$P) > 1) stop("The target degree gives link probabilities larger than one.")
      }
      cell <- data.frame(n = n, degree_regime = regime, target_degree = degree,
                         expected_degree = pop$expected_degree)
      message("Running n=", n, ", degree=", regime, ", graphs=", config$reps,
              ", expected degree=", round(pop$expected_degree, 2))
      graph_seed <- (config$seed + 104729 * n + 32452843 * match(regime, names(degree_grid(n)))) %%
        (.Machine$integer.max - config$reps - 1)
      jobs <- seq_len(config$reps)
      batches <- split(jobs, ceiling(jobs / batch_size))
      replications <- vector("list", config$reps)
      for (batch in batches) {
        if (is.null(cluster)) {
          replications[batch] <- lapply(batch, run_one_graph, pop = pop, config = config,
                                      alternatives = alternatives, specifications = config$specs, cell_seed = graph_seed)
        } else {
          replications[batch] <- parallel::parLapply(cluster, batch, run_one_graph, pop = pop, config = config,
                                                   alternatives = alternatives, specifications = config$specs, cell_seed = graph_seed)
        }
        message("  finished ", max(batch), "/", config$reps, " graphs")
      }
      write_atomic_csv(summarize_cell(replications, cell), destination)
      message("Saved ", destination)
    }
  }
  message("Simulation complete. Results in ", out)
  invisible(out)
}

if (sys.nframe() == 0L) run_simulation(args = commandArgs(TRUE))

# Summarize completed design cells and optionally plot their power curves.
report_root <- if (sys.nframe() == 0L) {
  script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  normalizePath(file.path(dirname(script), ".."))
} else {
  normalizePath(".")
}
if (!file.exists(file.path(report_root, "R", "cli.R"))) {
  stop("Set the working directory to the Network_Dimension_R project before using source().")
}
source(file.path(report_root, "R", "cli.R"))

report_simulation <- function(..., args = character()) {
  opts <- parse_options(list(out = file.path(report_root, "outputs", "smoke"), plots = "yes"),
                        args = args, overrides = list(...))
  if (!opts$plots %in% c("yes", "no")) stop("Use --plots=yes or --plots=no.")
  paths <- list.files(file.path(opts$out, "cells"), pattern = "^n[0-9]+_.+\\.csv$", full.names = TRUE)
  if (!length(paths)) stop("No completed cells at the supplied output path.")
  x <- do.call(rbind, lapply(paths, utils::read.csv, stringsAsFactors = FALSE))
  x <- x[order(x$n, match(x$degree_regime, c("log", "sqrt", "power")),
               x$error, x$direction, x$amplitude, x$method, x$spec), ]
  tables <- file.path(opts$out, "tables")
  dir.create(tables, recursive = TRUE, showWarnings = FALSE)
  write_atomic_csv(x, file.path(tables, "summary.csv"))
  write_atomic_csv(x[x$direction == "null", ], file.path(tables, "size.csv"))
  write_atomic_csv(x[x$direction != "null", ], file.path(tables, "local_power.csv"))
  write_atomic_csv(x[x$direction != "null" & x$amplitude == max(x$amplitude),
                    c("n", "degree_regime", "method", "spec", "error", "direction",
                      "amplitude", "mean_df", "mean_z", "lambda", "lambda_oracle",
                      "E_euclidean", "D_euclidean", "rejection_rate", "limit_rejection",
                      "graphs", "testable_graphs", "insufficient_rank",
                      "delta_ref", "delta_sbm", "max_row_sq", "min_s", "label_purity")],
                   file.path(tables, "mechanisms.csv"))

  if (opts$plots == "yes") {
    config <- readRDS(file.path(opts$out, "settings.rds"))
    dir.create(file.path(opts$out, "figures"), showWarnings = FALSE)
    grDevices::pdf(file.path(opts$out, "figures", "local_power.pdf"), width = 11, height = 4.4)
    on.exit(grDevices::dev.off(), add = TRUE)
    graphics::par(mfrow = c(1, 3), mar = c(4.1, 4.1, 3, 0.8), oma = c(0, 0, 2, 0))
    primary <- list(overlap = "high_r", stable = "high_K", rank = "low_K", mixed = "low_K_low_r")
    levels <- c("log", "sqrt", "power")
    for (size in sort(unique(x$n))) for (error_type in unique(x$error)) {
      for (direction in names(primary)) {
        s <- x[x$n == size & x$error == error_type & x$spec %in% c("reference", primary[[direction]]) &
                 x$direction %in% c("null", direction), ]
        s <- s[s$testable_graphs > 0L, ]
        combos <- unique(s[, c("method", "spec")])
        for (panel in seq_along(levels)) {
          regime <- levels[panel]
          part <- s[s$degree_regime == regime, ]
          graphics::plot(NA_real_, NA_real_, xlim = c(0, max(x$amplitude)), ylim = c(0, 1),
                         xlab = "Local amplitude", ylab = "Rejection probability", main = regime)
          graphics::abline(h = config$alpha, lty = 3, col = "grey50")
          for (j in seq_len(nrow(combos))) {
            v <- part[part$method == combos$method[j] & part$spec == combos$spec[j], ]
            if (!nrow(v)) next
            v <- v[order(v$amplitude), ]
            color <- if (combos$method[j] == "SBM") "#15547f" else "#be5823"
            line <- if (combos$spec[j] == "reference") 1L else 2L
            graphics::lines(v$amplitude, v$rejection_rate, col = color, lty = line, type = "b", pch = 19)
          }
          if (panel == 1L && nrow(combos)) graphics::legend(
            "topleft", legend = paste(combos$method, combos$spec),
            col = ifelse(combos$method == "SBM", "#15547f", "#be5823"),
            lty = ifelse(combos$spec == "reference", 1L, 2L), cex = 0.65, bty = "n"
          )
        }
        graphics::mtext(sprintf("n = %d | %s errors | %s-direction alternative", size, error_type, direction),
                        side = 3, outer = TRUE, line = 0.2)
      }
    }
  }
  message("Wrote reporting tables to ", tables)
  invisible(tables)
}

if (sys.nframe() == 0L) report_simulation(args = commandArgs(TRUE))

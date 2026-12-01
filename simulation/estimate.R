# One independent graph is the Monte Carlo unit. Methods, specifications,
# alternatives and variance designs share the graph and standard error draws.

run_one_graph <- function(replication, pop, config, alternatives, specifications, cell_seed) {
  set.seed(cell_seed + replication)
  A <- net.gen.from.P(pop$P)
  fits <- prepare_network_inputs(A, max(specifications$K), config$methods,
                                 groups = if (config$labels == "known") pop$blocks else NULL,
                                 n_groups = 4L, solver = config$solver)
  z <- matrix(stats::rnorm(nrow(A) * config$draws), ncol = config$draws)
  h <- alternatives$h
  cases <- alternatives$cases
  residual_errors <- lapply(pop$sigma2, function(var) residualize(pop$fit, z * sqrt(var)))
  oracle_U <- alternatives$true_U
  oracle_scores <- crossprod(oracle_U, h)
  oracle_lambda <- lapply(pop$sigma2, function(var) {
    oracle_V <- crossprod(oracle_U, oracle_U * var)
    colSums(forwardsolve(t(chol(oracle_V)), oracle_scores)^2)
  })
  out <- vector("list", length(fits) * nrow(specifications) * length(config$errors))
  key <- 0L

  for (method in names(fits)) {
    net <- fits[[method]]
    label_purity <- if (!is.null(net$sbm)) {
      sum(apply(table(pop$blocks, net$sbm$groups), 2L, max)) / nrow(A)
    } else NA_real_
    cutoffs <- unique(specifications$K)
    bases <- setNames(lapply(cutoffs, function(K) prepare_residual_basis(net, pop$fit, K)), cutoffs)
    for (i in seq_len(nrow(specifications))) {
      spec <- specifications[i, ]
      space <- select_score_space(bases[[as.character(spec$K)]], pop$fit, spec$r)
      for (error_type in config$errors) {
        key <- key + 1L
        var <- pop$sigma2[[error_type]]
        errors <- residual_errors[[error_type]]
        diagnostics <- signal_diagnostics(space, h, var)
        rate <- rep(NA_real_, ncol(h))
        singular <- integer(ncol(h))
        if (space$status == "ok") {
          cutoff <- stats::qchisq(1 - config$alpha, space$d)
          diagnostics$limit_rejection <- stats::pchisq(
            cutoff, df = space$d, ncp = diagnostics$lambda, lower.tail = FALSE
          )
          for (j in seq_len(ncol(h))) {
            tests <- lapply(seq_len(config$draws), function(draw) {
              wald_from_residual(space, errors[, draw] + h[, j], config$alpha)
            })
            rate[j] <- mean(vapply(tests, `[[`, logical(1), "reject"))
            singular[j] <- sum(vapply(tests, `[[`, character(1), "status") == "singular_covariance")
          }
        }
        out[[key]] <- cbind(cases, data.frame(
          method = method, labels = net$label_source, spec = spec$spec,
          K = spec$K, r = spec$r, error = error_type, degree_realized = mean(rowSums(A)),
          d = space$d, z = space$z, max_row_sq = if (space$status == "ok") space$max_row_sq else NA_real_,
          min_s = if (space$status == "ok") min(space$s) else NA_real_,
          status = space$status, rate = rate, singular_draws = singular,
          label_purity = label_purity, lambda_oracle = oracle_lambda[[error_type]]
        ), diagnostics)
      }
    }
  }

  rows <- do.call(rbind, out)
  id <- paste(rows$method, rows$error, rows$alternative)
  ref <- rows$spec == "reference"
  rows$delta_ref <- rows$rate - rows$rate[which(ref)[match(id, id[ref])]]
  if (all(c("SBM", "SBM-MLE") %in% config$methods)) {
    ids <- paste(rows$spec, rows$error, rows$alternative)
    raw <- rows$method == "SBM"
    rows$delta_sbm <- ifelse(raw, NA_real_, rows$rate - rows$rate[which(raw)[match(ids, ids[raw])]])
  } else rows$delta_sbm <- NA_real_
  rows
}

summarize_cell <- function(replications, cell) {
  records <- do.call(rbind, replications)
  identifier <- c("method", "labels", "spec", "K", "r", "error", "direction", "amplitude")
  keys <- do.call(paste, c(records[identifier], sep = "|"))
  blocks <- split(seq_len(nrow(records)), factor(keys, levels = unique(keys)))
  average <- function(x) if (any(!is.na(x))) mean(x, na.rm = TRUE) else NA_real_
  mcse <- function(x) {
    x <- x[!is.na(x)]
    if (length(x) >= 2L) stats::sd(x) / sqrt(length(x)) else NA_real_
  }
  do.call(rbind, lapply(blocks, function(index) {
    x <- records[index, , drop = FALSE]
    cbind(cell, x[1L, identifier, drop = FALSE], data.frame(
      graphs = nrow(x), testable_graphs = sum(!is.na(x$rate)),
      insufficient_rank = sum(x$status == "insufficient_network_rank"),
      zero_df_graphs = sum(x$status == "no_test_space"), singular_draws = sum(x$singular_draws),
      rejection_rate = average(x$rate), mcse = mcse(x$rate),
      delta_ref = average(x$delta_ref), delta_ref_mcse = mcse(x$delta_ref),
      delta_sbm = average(x$delta_sbm), delta_sbm_mcse = mcse(x$delta_sbm),
      mean_df = average(x$d), mean_z = average(x$z), realized_degree = average(x$degree_realized),
      max_row_sq = average(x$max_row_sq), min_s = average(x$min_s),
      lambda = average(x$lambda), lambda_oracle = average(x$lambda_oracle),
      E_euclidean = average(x$E), D_euclidean = average(x$D),
      limit_rejection = average(x$limit_rejection), label_purity = average(x$label_purity)
    ))
  }))
}

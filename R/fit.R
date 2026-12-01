# Reusable analysis entry point for aligned matrix inputs.
fit_network_tests <- function(A, X, y, specifications, methods = c("SBM", "SBM-MLE"),
                              groups = NULL, n_groups = 8L, alpha = 0.05,
                              solver = "auto", ids = seq_len(nrow(A))) {
  fit <- prepare_covariates(X)
  if (nrow(A) != fit$n || length(y) != fit$n || !is.numeric(y) || any(!is.finite(y)) ||
      length(ids) != fit$n || anyNA(ids) || anyDuplicated(ids)) {
    stop("A, X, y and unique ids must have the same node ordering.")
  }
  if (!all(c("K", "r") %in% names(specifications)) || !nrow(specifications) ||
      anyDuplicated(specifications[, c("K", "r")]) || any(!is.finite(as.matrix(specifications[, c("K","r")]))) ||
      length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 || alpha >= 1) {
    stop("Supply unique finite K, r pairs and a valid alpha.")
  }
  y <- as.numeric(y)
  e <- residualize(fit, y)
  K <- unique(specifications$K)
  inputs <- prepare_network_inputs(A, max(K), methods, groups, n_groups, solver)
  results <- list()
  rows <- list()
  for (method in names(inputs)) {
    net <- inputs[[method]]
    bases <- setNames(lapply(K, function(k) prepare_residual_basis(net, fit, k)), K)
    for (i in seq_len(nrow(specifications))) {
      pair <- specifications[i, ]
      space <- select_score_space(bases[[as.character(pair$K)]], fit, pair$r)
      test <- wald_from_residual(space, e, alpha, coefficients = TRUE)
      key <- sprintf("%s_K%d_r%d", method, space$K, space$r)
      if (!is.null(test$network_effect)) {
        test$network_effect <- setNames(test$network_effect, ids)
        test$joint_control_coefficients <- setNames(qr.coef(fit$qr, y - test$network_effect), colnames(X))
      }
      results[[key]] <- list(test = test, retained_s = space$s, singular_values = space$singular_values)
      rows[[key]] <- data.frame(method = method, labels = net$label_source, K = space$K, r = space$r,
                               d = space$d, z = space$z, statistic = test$statistic,
                               p_value = test$p_value, reject = test$reject, status = test$status,
                               min_s = if (space$status == "ok") min(space$s) else NA_real_,
                               max_row_sq = if (space$status == "ok") space$max_row_sq else NA_real_,
                               max_leverage_X = fit$max_leverage)
    }
  }
  blocks <- lapply(inputs, function(network) if (!is.null(network$sbm)) {
    model <- network$sbm
    list(B = model$B, group = setNames(as.character(model$groups), ids),
         singleton_blocks = model$unidentified_diagonal_blocks)
  })
  list(summary = do.call(rbind, rows), tests = results, blocks = blocks)
}

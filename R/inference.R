# Residualized spectral projection and heteroskedastic network-effect test.

prepare_covariates <- function(X) {
  if (!is.matrix(X) || !is.numeric(X) || !all(is.finite(X)) ||
      ncol(X) < 1L || ncol(X) >= nrow(X)) stop("X must be a finite n by p matrix with 1 <= p < n.")
  decomposition <- qr(X)
  if (decomposition$rank != ncol(X)) stop("The covariate design is rank deficient.")
  Q <- qr.Q(decomposition)
  list(X = X, qr = decomposition, Q = Q, n = nrow(X), p = ncol(X),
       max_leverage = max(rowSums(Q^2)))
}

# Apply M = I - Pi_X without allocating an n by n projector.
residualize <- function(fit, value) {
  value - fit$Q %*% crossprod(fit$Q, value)
}

# Equation (2): singular values sorted from near-shared to network-specific.
# An absolute tolerance at rounding scale identifies numerical zeros.
prepare_residual_basis <- function(network, fit, K, zero_tol = fit$n * .Machine$double.eps) {
  if (length(K) != 1L || !is.finite(K) || K < 1L ||
      K != as.integer(K) || K > fit$n) stop("K must be an integer from 1 to n.")
  if (K > ncol(network$W)) return(list(status = "insufficient_network_rank", K = K))
  W <- network$W[, seq_len(K), drop = FALSE]
  sv <- svd(residualize(fit, W), nu = K, nv = K)
  i <- rev(seq_len(K))
  s <- sv$d[i]
  list(status = "ok", K = K, s = s, positive = s > zero_tol,
       U = sv$u[, i, drop = FALSE], omega = W %*% sv$v[, i, drop = FALSE])
}

select_score_space <- function(basis, fit, r) {
  K <- basis$K
  if (length(r) != 1L || !is.finite(r) || r < 0L || r > min(K, fit$p) ||
      r != as.integer(r)) stop("r must be an integer in [0, min(K,p)].")
  if (basis$status != "ok") return(c(basis, list(r = r, d = NA_integer_, z = NA_integer_)))
  keep <- seq_len(K) > r & basis$positive
  U <- basis$U[, keep, drop = FALSE]
  d <- ncol(U)
  z <- sum(!basis$positive)
  stopifnot(d == K - max(r, z))
  list(status = if (d) "ok" else "no_test_space", K = K, r = r, d = d, z = z,
       U = U, raw_U = basis$U[, basis$positive, drop = FALSE],
       omega = basis$omega[, keep, drop = FALSE], singular_values = basis$s,
       s = basis$s[keep], max_row_sq = if (d) max(rowSums(U^2)) else NA_real_)
}

# Equations (3)-(6). The Cholesky solve avoids forming an explicit inverse.
wald_from_residual <- function(space, e, alpha = 0.05, coefficients = FALSE) {
  invalid <- function(status, T = NA_real_, p = NA_real_, reject = NA) {
    list(status = status, statistic = T, p_value = p, reject = reject)
  }
  if (space$status != "ok") return(invalid(space$status))
  U <- space$U
  score <- drop(crossprod(U, e))
  Vhat <- crossprod(U, U * as.numeric(e)^2)
  if (min(eigen(Vhat, symmetric = TRUE, only.values = TRUE)$values) <= 0) {
    return(invalid("singular_covariance", 0, 1, FALSE))
  }
  whitened <- forwardsolve(t(chol(Vhat)), score)
  T <- sum(whitened^2)
  p <- stats::pchisq(T, space$d, lower.tail = FALSE)
  out <- invalid("ok", T, p, p < alpha)
  if (coefficients) {
    n <- nrow(U)
    out$gamma <- score / (sqrt(n) * space$s)
    out$gamma_covariance <- Vhat / (n * outer(space$s, space$s))
    out$network_effect <- drop(sqrt(n) * space$omega %*% out$gamma)
  }
  out
}

# Known design and error variances are used only in Monte Carlo diagnostics.
# Under general variances the loss in equation (7) is not a Wald loss.
signal_diagnostics <- function(space, h, sigma2) {
  h <- as.matrix(h)
  na <- rep(NA_real_, ncol(h))
  if (space$status == "insufficient_network_rank") {
    return(data.frame(lambda = na, E = na, D = na, limit_rejection = na))
  }
  raw_energy <- colSums(crossprod(space$raw_U, h)^2)
  selected_energy <- colSums(crossprod(space$U, h)^2)
  energy <- colSums(h^2)
  if (space$d) {
    V <- crossprod(space$U, space$U * sigma2)
    mean_score <- crossprod(space$U, h)
    lambda <- colSums(forwardsolve(t(chol(V)), mean_score)^2)
  } else lambda <- rep(0, ncol(h))
  data.frame(lambda = lambda, E = pmax(energy - raw_energy, 0),
             D = pmax(raw_energy - selected_energy, 0), limit_rejection = na)
}

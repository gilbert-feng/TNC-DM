# Fixed population designs and local alternatives.

simulation_profiles <- c(smoke = 1L, pilot = 30L, formal = 1000L)

simulation_specs <- function() {
  data.frame(
    spec = c("reference", "low_r", "high_r", "low_K", "high_K",
             "low_K_low_r", "high_K_low_r", "high_K_high_r"),
    K = c(4L, 4L, 4L, 3L, 6L, 3L, 6L, 6L),
    r = c(2L, 1L, 3L, 2L, 2L, 1L, 1L, 3L)
  )
}

degree_grid <- function(n) c(log = 2 * log(n), sqrt = sqrt(n), power = n^(2/3))

simulation_population <- function(n, target_degree) {
  if (n < 16L) stop("Use n >= 16 for the four-block design.")
  model <- BlockModel.Gen(lambda = target_degree, n = n, beta = 0.2, K = 4L)
  P <- model$P
  if (length(unique(model$g)) != 4L || min(P) < 0 || max(P) > 1) {
    stop("The population requires four nonempty blocks and valid link probabilities.")
  }
  population <- spectral_basis(P, 4L, "base")
  W <- population$W
  if (ncol(W) != 4L) stop("The population probability matrix must have rank four.")
  # Orient each eigenvector by its first entry of near-maximal magnitude.
  anchor <- apply(W, 2L, function(v) which(abs(v) >= max(abs(v)) - 1e-12)[1L])
  W <- sweep(W, 2L, sign(W[cbind(anchor, seq_len(4L))]), "*")

  X <- matrix(stats::rnorm(n * 4L), nrow = n)
  X[, 3:4] <- scale(X[, 3:4, drop = FALSE]) * sqrt(n / (n - 1))
  X[, 1:2] <- sqrt(n) * W[, 1:2]
  colnames(X) <- paste0("x", seq_len(4L))
  list(P = P, X = X, fit = prepare_covariates(X), W = W, blocks = model$g,
       spectrum = population$values,
       expected_degree = mean(rowSums(P) - diag(P)),
       sigma2 = list(homo = rep(1, n), hetero = 0.5 + 0.5 * X[, 2L]^2))
}

local_alternatives <- function(pop, scales) {
  B <- residualize(pop$fit, pop$W[, 3:4, drop = FALSE])
  decomp <- svd(B)
  # Largest and smallest residual singular directions of the two
  # network-specific population eigenvectors.
  stable <- decomp$u[, 1L] * sign(decomp$v[which.max(abs(decomp$v[, 1L])), 1L])
  overlap <- decomp$u[, 2L] * sign(decomp$v[which.max(abs(decomp$v[, 2L])), 2L])
  rank <- B[, 2L] / sqrt(sum(B[, 2L]^2))
  unit_directions <- cbind(overlap = overlap, stable = stable, rank = rank,
                           mixed = (overlap + stable) / sqrt(2))
  h <- cbind(null = rep(0, nrow(B)), do.call(cbind, lapply(scales, function(a) a * unit_directions)))
  cases <- data.frame(direction = c("null", rep(colnames(unit_directions), length(scales))),
                      amplitude = c(0, rep(scales, each = ncol(unit_directions))))
  cases$alternative <- paste(cases$direction, cases$amplitude, sep = "_")
  colnames(h) <- cases$alternative
  list(h = h, cases = cases, true_U = decomp$u)
}

# Verify the important identities independently of the Monte Carlo engine.
root <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE),
                                                                value = TRUE))), ".."))
source(file.path(root, "R", "cli.R"))
load_common(root)
source(file.path(root, "simulation", "design.R"))

close <- function(x, y, tol = 1e-9) stopifnot(isTRUE(all.equal(x, y, tolerance = tol,
                                                           check.attributes = FALSE)))
n <- 80L
set.seed(64)
degree <- degree_grid(n)[["sqrt"]]
pop <- simulation_population(n, degree)
h <- local_alternatives(pop, 3)
close(crossprod(pop$X, h$h), matrix(0, 4, 5))
close(colSums(h$h^2), c(0, rep(9, 4)))
close(mean(rowSums(pop$P)), degree)
close(mean(rowSums(pop$P) - diag(pop$P)), pop$expected_degree)
close(colSums(pop$X^2), rep(n, 4))
close(pop$X[, 1:2] / sqrt(n), pop$W[, 1:2])
close(pop$sigma2$hetero, 0.5 + 0.5 * pop$X[, 2]^2)
stopifnot(qr(cbind(rep(1, n), pop$X))$rank == 5L)
set.seed(64)
close(simulation_population(n, degree)$P, pop$P)
set.seed(23)
A1 <- net.gen.from.P(pop$P)
A2 <- net.gen.from.P(pop$P)
stopifnot(any(A1 != A2))
validate_adjacency(A1)
validate_adjacency(A2)

truth <- list(W = pop$W)
S4 <- prepare_residual_basis(truth, pop$fit, 4)
reference <- select_score_space(S4, pop$fit, 2)
close(crossprod(reference$U), diag(2))
stopifnot(reference$d == 2L, reference$z == 2L)
close(crossprod(reference$U, pop$X), matrix(0, 2, 4))
close(residualize(pop$fit, reference$omega), sweep(reference$U, 2, reference$s, "*"))
close(signal_diagnostics(reference, h$h, rep(1, n))$lambda, c(0, rep(9, 4)))
high_r <- select_score_space(S4, pop$fit, 3)
close(signal_diagnostics(high_r, h$h, rep(1, n))$lambda[c(1L, 2L, 3L, 5L)],
      c(0, 0, 9, 4.5))
low_K <- select_score_space(prepare_residual_basis(truth, pop$fit, 3), pop$fit, 2)
v3_resid <- residualize(pop$fit, pop$W[, 3L])
close(tcrossprod(low_K$U), tcrossprod(v3_resid / sqrt(sum(v3_resid^2))))
stopifnot(select_score_space(S4, pop$fit, 1)$d == reference$d)
inputs <- prepare_network_inputs(A1, 6L, groups = pop$blocks, solver = "base")
mle <- inputs[["SBM-MLE"]]
stopifnot(ncol(mle$W) <= 4L)
close(unname(mle$sbm$B), SBM.estimate(A1, pop$blocks)$B)
close(tcrossprod(sweep(mle$W, 2L, mle$values, "*"), mle$W), SBM.estimate(A1, pop$blocks)$Phat)
stopifnot(prepare_residual_basis(mle, pop$fit, 6L)$status == "insufficient_network_rank")
# Near-common positive singular values are retained when r = 0.
delta <- 1e-6
near <- list(W = cbind(sqrt(1 - delta^2) * pop$W[, 1] + delta * reference$U[, 1], reference$U[, 2]))
near_space <- select_score_space(prepare_residual_basis(near, pop$fit, 2), pop$fit, 0)
stopifnot(near_space$d == 2L, near_space$z == 0L)
close(min(near_space$s), delta)
singular <- wald_from_residual(reference, rep(0, n))
stopifnot(singular$status == "singular_covariance", singular$p_value == 1)
bad_rank <- select_score_space(prepare_residual_basis(truth, pop$fit, 6), pop$fit, 1)
stopifnot(bad_rank$status == "insufficient_network_rank", is.na(bad_rank$d))

# Two groups, sizes two and three. There is one within and two between edges.
A <- matrix(0, 5, 5)
A[cbind(c(1, 1, 2), c(2, 3, 4))] <- 1
A <- A + t(A)
compressed <- prepare_sbm_input(A, c("a", "a", "b", "b", "b"), 2)
sbm <- compressed$sbm
close(sbm$B, matrix(c(1, 1/3, 1/3, 0), 2))
close(tcrossprod(sweep(compressed$W, 2, compressed$values, "*"), compressed$W),
      sbm$Z %*% sbm$B %*% t(sbm$Z))

set.seed(11)
y <- h$h[, "rank_3"] + rnorm(n, sd = sqrt(pop$sigma2$hetero))
e <- residualize(pop$fit, y)
tested <- wald_from_residual(reference, e, coefficients = TRUE)
Xj <- cbind(pop$X, sqrt(n) * reference$omega)
joint <- lm.fit(Xj, y)$coefficients
close(tail(joint, reference$d), tested$gamma)
u <- reference$U
z <- crossprod(u, y)
close(tested$statistic, drop(crossprod(z, solve(t(u) %*% diag(drop(e)^2) %*% u, z))))
close(tested$statistic, drop(crossprod(tested$gamma, solve(tested$gamma_covariance, tested$gamma))))
cat("Passed rank, overlap, spectral MLE, centered signal, OLS and robust Wald checks.\n")

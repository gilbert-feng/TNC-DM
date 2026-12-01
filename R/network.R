# Network generation, block probability estimation, and spectral inputs.

# Draw independent Bernoulli edges from a probability matrix.
net.gen.from.P <- function(P,mode="undirected"){
  n <- nrow(P)
  if(mode=="undirected"){
    upper.index <- which(upper.tri(P))
    upper.p <- P[upper.index]
    upper.u <- runif(n=length(upper.p))
    upper.A <- rep(0,length(upper.p))
    upper.A[upper.u < upper.p] <- 1
    
    
    A <- matrix(0,n,n)
    A[upper.index] <- upper.A
    A <- A + t(A)
    
  }else{
    A <- matrix(0,n,n)
    R <- matrix(runif(n^2),n,n)
    A[R<P] <- 1
    diag(A) <- 0
  }
  return(A)
}

# Conditional maximum likelihood estimates of the block probabilities.
SBM.estimate <- function(A,g){
  n <- nrow(A)
  K <- length(unique(g))
  B <- matrix(0,K,K)
  M <- matrix(0,n,K)
  for(i in 1:K){
    for(j in i:K){
      if(i!=j){
        B[j,i] <- B[i,j] <- mean(A[which(g==i),which(g==j)])
      }else{
        n.i <- length(which(g==i))
        if(n.i>1){
          B[i,i] <- sum(A[which(g==i),which(g==i)])/(n.i^2 - n.i)
        }else{
          B[i,i] <- 0
        }
      }
    }
  }
  M[matrix(c(1:n,g),ncol=2)] <- 1
  P <- M%*%B%*%t(M)
  return(list(B=B,Phat=P,g=g))
}

# Population block probabilities and an independent graph draw.
BlockModel.Gen <- function(lambda,n,beta=0,K=3,w=rep(1,K),Pi=rep(1,K)/K,rho=0,simple=TRUE,power=TRUE,alpha=5,degree.seed=NULL){
  P0 <- diag(w)
  if(beta > 0){
    P0 <- matrix(1,K,K)
    diag(P0) <- w/beta
  }
  Pi.vec <- matrix(Pi,ncol=1)
  P <- P0
  
  M <- matrix(0,n,K)
  membership <- sample(x=K,size=n,replace=TRUE,prob=Pi)
  M[cbind(1:n,membership)] <- 1
  A.bar <- M%*%P%*%t(M)
  node.degree <- rep(1,n)
  if(rho>0){
    if(simple){
      node.degree[runif(n)<rho] <- 0.2
    }else{
      if(power==FALSE){
        node.degree <- runif(n)*0.8 + 0.2
      }else{
        MM <- ceiling(n/300)
        if(is.null(degree.seed)){
          degree.seed <- rplcon(300,1,alpha)
        }### sample fixed number of values from power law and then randomly assign to be degrees. Easier to control noises across different sample sizes.
        node.degree <- sample(degree.seed,size=n,replace=TRUE)
      }
    }}
  A.bar <- t(t(A.bar*node.degree)*node.degree)
  A.bar <- A.bar*lambda/mean(colSums(A.bar))
  #diag(A.bar) <- 0
  #avg.d <- mean(colSums(A.bar))
  #A.bar <- A.bar*lambda/avg.d
  upper.index <- which(upper.tri(A.bar))
  upper.p <- A.bar[upper.index]
  upper.u <- runif(n=length(upper.p))
  upper.A <- rep(0,length(upper.p))
  upper.A[upper.u < upper.p] <- 1
  A <- matrix(0,n,n)
  A[upper.index] <- upper.A
  A <- A + t(A)
  diag(A) <- 0
  return(list(A=A,g=membership,P=A.bar,theta=node.degree))
}

validate_adjacency <- function(A) {
  if (!is.matrix(A) || !is.numeric(A) && !is.logical(A) ||
      nrow(A) != ncol(A) || nrow(A) < 2L ||
      anyNA(A) || any(A != 0 & A != 1) ||
      !isSymmetric(unname(A), tol = 0) || any(diag(A) != 0)) {
    stop("A must be a symmetric binary adjacency matrix with zero diagonal.")
  }
  invisible(A)
}

# Compute eigenvectors in decreasing absolute eigenvalue order. The optional
# iterative solver changes computation, with the same eigenvalue ordering.
spectral_basis <- function(A, k, solver = c("auto", "base", "rspectra")) {
  solver <- match.arg(solver)
  if (length(k) != 1L || !is.finite(k) || k != as.integer(k) ||
      k < 1L || k > nrow(A)) stop("Invalid spectral dimension.")
  iterative <- solver != "base" && k < nrow(A) && requireNamespace("RSpectra", quietly = TRUE)
  if (solver == "rspectra" && !iterative) stop("RSpectra is unavailable or k = n.")
  fit <- if (iterative) RSpectra::eigs_sym(A, k, which = "LM") else eigen(A, symmetric = TRUE)
  if (length(fit$values) < k) stop("The eigensolver did not return the requested directions.")
  index <- order(-abs(fit$values), -fit$values)[seq_len(k)]
  values <- fit$values[index]
  # Numerical zero, relative to the spectrum. We never fill unused rank with
  # arbitrary null-space eigenvectors.
  positive_rank <- abs(values) > nrow(A) * .Machine$double.eps * max(abs(values))
  list(values = values[positive_rank], W = fit$vectors[, index[positive_rank], drop = FALSE])
}

# Plug-in labels for empirical use when no grouping is supplied. Block means
# computed below are conditional likelihood estimates given these labels.
estimate_sbm_labels <- function(raw, groups, nstart = 20L) {
  if (ncol(raw$W) < 1L) stop("The adjacency has no nonzero spectral directions.")
  embedding <- sweep(raw$W, 2L, sqrt(abs(raw$values)), "*")
  if (nrow(unique(embedding)) < groups) stop("Too few distinct rows to cluster into the requested groups.")
  max_iterations <- 100L
  km <- stats::kmeans(embedding, centers = groups, nstart = nstart,
                      iter.max = max_iterations, algorithm = "Lloyd")
  if (km$iter > max_iterations || any(km$size == 0L) || any(!is.finite(km$withinss))) {
    stop("SBM label clustering did not converge.")
  }
  km$cluster
}

# Fit block probabilities and return the spectral input.
# Relabeling permits character IDs and nonconsecutive numeric group IDs.
prepare_sbm_input <- function(A, groups, k) {
  if (length(groups) != nrow(A) || anyNA(groups)) stop("One nonmissing group per node is required.")
  f <- factor(groups)
  membership <- as.integer(f)
  Z <- outer(membership, seq_len(nlevels(f)), "==") * 1
  sizes <- colSums(Z)
  B <- SBM.estimate(A, membership)$B
  dimnames(B) <- list(levels(f), levels(f))
  sbm <- list(B = B, groups = f, sizes = sizes, Z = Z,
              unidentified_diagonal_blocks = sum(sizes == 1))
  # Z B Z' = Q H Q', where Q = Z diag(sizes^(-1/2)).
  # The smaller eigendecomposition preserves the full matrix's spectrum.
  scales <- sqrt(sizes)
  H <- B * outer(scales, scales)
  q <- length(sizes)
  small <- spectral_basis(H, min(k, q), solver = "base")
  list(values = small$values, W = sweep(Z, 2L, scales, "/") %*% small$W,
       sbm = sbm)
}

# Build each input only once. In simulated labeled SBMs, the user can pass the
# generating partition; in applications it can be supplied or estimated.
prepare_network_inputs <- function(A, max_K, methods = c("SBM", "SBM-MLE"),
                                   groups = NULL, n_groups = NULL, solver = "auto") {
  validate_adjacency(A)
  if (!length(methods) || any(!methods %in% c("SBM", "SBM-MLE"))) stop("Unknown method.")
  need_labels <- "SBM-MLE" %in% methods && is.null(groups)
  if (need_labels && (length(n_groups) != 1L || !is.finite(n_groups) ||
                      n_groups != as.integer(n_groups) || n_groups < 2L || n_groups > nrow(A))) {
    stop("Supply block labels or an integer n_groups between 2 and n for SBM-MLE.")
  }
  raw <- NULL
  if ("SBM" %in% methods || need_labels) {
    raw <- spectral_basis(A, if (need_labels) max(max_K, n_groups) else max_K, solver)
  }
  result <- list()
  if ("SBM" %in% methods) result$SBM <- c(raw, list(label_source = "none", sbm = NULL))
  if ("SBM-MLE" %in% methods) {
    label_source <- if (need_labels) "estimated" else "supplied"
    if (need_labels) groups <- estimate_sbm_labels(raw, n_groups)
    result[["SBM-MLE"]] <- c(prepare_sbm_input(A, groups, max_K),
                            list(label_source = label_source))
  }
  result[unique(methods)]
}

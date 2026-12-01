# Example: Rscript empirical/run.R --nodes=data/nodes.csv --edges=data/edges.csv
root <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE),
                                                                value = TRUE))), ".."))
source(file.path(root, "R", "cli.R"))
load_common(root)
opts <- parse_options(list(nodes = NULL, edges = NULL, formula = "y~x1+x2-1",
                           id = "node_id", block = NULL, groups = "4",
                           K = "3,4,6", r = "1,2,3", methods = "SBM,SBM-MLE",
                           alpha = "0.05", seed = "271828", solver = "auto",
                           out = file.path(root, "outputs", "empirical"), demo = "no"))
if (!opts$demo %in% c("yes", "no")) stop("Use --demo=yes or --demo=no.")
set.seed(integer_option(opts$seed, 0L))
dir.create(opts$out, recursive = TRUE, showWarnings = FALSE)

if (opts$demo == "yes") {
  source(file.path(root, "simulation", "design.R"))
  pop <- simulation_population(160L, 30)
  A <- net.gen.from.P(pop$P)
  mids <- sprintf("node%03d", seq_len(nrow(A)))
  nodes <- data.frame(node_id = mids, x1 = pop$X[, 2], x2 = rnorm(nrow(A)),
                      block = pop$blocks)
  nodes$y <- nodes$x1 + 3 * pop$W[, 4] + rnorm(nrow(A))
  links <- which(A == 1 & upper.tri(A), arr.ind = TRUE)
  edges <- data.frame(from = mids[links[, 1]], to = mids[links[, 2]])
  write_atomic_csv(nodes, file.path(opts$out, "demo_nodes.csv"))
  write_atomic_csv(edges, file.path(opts$out, "demo_edges.csv"))
} else {
  if (is.null(opts$nodes) || is.null(opts$edges)) stop("Supply --nodes and --edges or use --demo=yes.")
  fields <- names(utils::read.csv(opts$nodes, nrows = 0, check.names = FALSE))
  types <- setNames(rep(NA_character_, length(fields)), fields)
  if (!opts$id %in% fields) stop("Node ID column is absent.")
  types[opts$id] <- "character"
  if (!is.null(opts$block) && opts$block %in% fields) types[opts$block] <- "character"
  nodes <- utils::read.csv(opts$nodes, colClasses = types, check.names = FALSE, stringsAsFactors = FALSE)
  edges <- utils::read.csv(opts$edges, colClasses = "character", stringsAsFactors = FALSE)
}
if (!opts$id %in% names(nodes) || !all(c("from", "to") %in% names(edges))) stop("Required ID columns are absent.")
ids <- as.character(nodes[[opts$id]])
if (anyNA(ids) || any(ids == "") || anyDuplicated(ids)) stop("Node IDs must be unique and nonmissing.")
from <- match(edges$from, ids)
to <- match(edges$to, ids)
if (anyNA(from) || anyNA(to)) stop("An edge endpoint is missing from node data.")
if (any(from == to)) stop("Self-loops are outside the undirected simple-graph design.")
if (anyDuplicated(paste(pmin(from, to), pmax(from, to)))) stop("Duplicate undirected edges detected.")
A <- matrix(0, length(ids), length(ids))
A[cbind(from, to)] <- 1
A <- A + t(A)

form <- stats::as.formula(opts$formula)
frame <- stats::model.frame(form, data = nodes, na.action = stats::na.fail)
X <- stats::model.matrix(form, frame)
y <- stats::model.response(frame)
if (!is.numeric(y) || is.matrix(y) || any(!is.finite(y))) stop("A finite numeric outcome vector is required.")
if (!is.null(opts$block) && !opts$block %in% names(nodes)) stop("Block column is absent.")
K <- unique(number_list(opts$K, integer = TRUE))
r <- unique(number_list(opts$r, integer = TRUE))
if (min(K) < 1L || max(K) > nrow(X) || min(r) < 0L) stop("Invalid working dimensions.")
grid <- expand.grid(K = K, r = r)
grid <- grid[grid$r <= pmin(grid$K, ncol(X)), , drop = FALSE]
if (!nrow(grid)) stop("The dimension grid contains no admissible pairs.")
alpha <- number_list(opts$alpha)
if (length(alpha) != 1L || alpha <= 0 || alpha >= 1) stop("Invalid alpha.")
methods <- unique(strsplit(opts$methods, ",", fixed = TRUE)[[1L]])
fitted <- fit_network_tests(A, X, y, grid, methods,
                            groups = if (!is.null(opts$block)) nodes[[opts$block]] else NULL,
                            n_groups = integer_option(opts$groups), alpha = alpha,
                            solver = opts$solver, ids = ids)
write_atomic_csv(fitted$summary, file.path(opts$out, "network_tests.csv"))
fitted$settings <- opts
saveRDS(fitted, file.path(opts$out, "fits.rds"))
writeLines(capture.output(sessionInfo()), file.path(opts$out, "session.txt"))
message("Wrote empirical fits to ", opts$out)

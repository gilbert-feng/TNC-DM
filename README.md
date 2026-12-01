# Testing for Network Cohesion under Dimension Misspecification

This experiment examines two causes of power loss: discarding directions
that carry a network effect and testing extra directions that carry little
signal. The simulation and empirical scripts use the same
heteroskedasticity-robust Wald test.

## Run the experiment

Use R 4.1 or later. The code runs with base R. Install `RSpectra` for faster
eigendecompositions of the adjacency matrices:

```r
install.packages("RSpectra")
```

In the RStudio Console, set the working directory to the unzipped
`Network_Dimension_R` folder, then run:

```r
source("simulation/run.R")
source("simulation/report.R")

run_simulation(profile = "pilot", workers = 2, out = "outputs/pilot30")
report_simulation(out = "outputs/pilot30")
```

The pilot uses 30 independent adjacency and error draws per design cell.
There are nine cells, so it draws 270 graphs in total. Once you have
checked the pilot tables, run:

```r
run_simulation(profile = "formal", workers = 2, out = "outputs/formal")
report_simulation(out = "outputs/formal")
```

The formal profile uses 1,000 draws per cell. The smoke profile uses one.
Each profile accepts a custom `reps` value. For a smaller pilot, add
`n = 400, degrees = "sqrt"` and use a separate output directory. Change
`workers` to suit your machine. If a run stops, repeat the same command to
skip completed cells. Use a new output directory when changing the design
or the number of replications.

The command-line scripts support the same options:

```sh
Rscript validation/check.R
Rscript simulation/run.R --profile=pilot --workers=2 --out=outputs/pilot30
Rscript simulation/report.R --out=outputs/pilot30
```

Other run options include `n`, `degrees` (`log`, `sqrt`, `power`), `errors`
(`homo`, `hetero`), `scales`, `methods` (`SBM`, `SBM-MLE`), `labels`
(`known`, `estimated`), `seed`, `draws`, `batch`, and `solver`
(`auto`, `base`, `rspectra`). Use vectors in R and comma-separated lists
on the command line. The default seed is 271828. The seed for each
population depends on the sample size, and the graph seeds also depend on
the degree regime and replicate index. Worker processes use the same
design and graph seeds as serial runs.

## Data-generating process

### Networks and fixed covariates

For each sample size (400, 800, or 1,200), `BlockModel.Gen` generates a
four-block population with `beta = 0.2`, equal
membership probabilities, and no degree correction. The diagonal block
weights are five and the off-diagonal weights are one. At a given sample
size, the same block assignment and covariate matrix are used for all
degree regimes, and the probability matrix is rescaled exactly as in the
generator. In each cell, both the resulting probability matrix and the
covariates are fixed. `net.gen.from.P` draws a new undirected, loopless
adjacency matrix in each replicate.

| Degree regime | Target used by the generator |
| --- | --- |
| `log` | $2\log n$ |
| `sqrt` | $\sqrt n$ |
| `power` | $n^{2/3}$ |

The generator scales the probability matrix with its diagonal included.
The summary records this nominal target in `target_degree`, the exact
expected average degree of the loopless graph in `expected_degree`, and
the average observed degree in `realized_degree`.

The four covariates start as independent standard normal draws. The
first two columns are replaced by the first two unit eigenvectors of
the probability matrix, multiplied by the square root of the sample size.
These columns are kept uncentered to preserve their exact membership in
the network space. The remaining Gaussian columns are centered and
scaled to the same norm. There is no intercept. The population network
rank is four and the true intersection between the covariate and network
spaces has dimension two.

### Outcomes and alternatives

The simulation uses the response after projecting out the covariates.
This removes the covariate and shared contributions. The innovation is
standard normal in the homoskedastic design. In the heteroskedastic
design, its standard deviation for node $i$ is
$\sqrt{0.5+0.5X_{i2}^2}$. The same graph and Gaussian draw are reused
across methods, working specifications, and signal strengths. The
default is one error draw per graph. With additional error draws, reported
Monte Carlo standard errors still use the graph as the independent unit.

Let $M$ denote residualization against the four covariates, and let
$w_3,w_4$ be the last two population eigenvectors. The signal is zero
under the null. The alternative signals have norms $a=1,3,5$.

| Direction | Signal before multiplication by $a$ | What it examines |
| --- | --- | --- |
| `overlap` | Left singular vector of $M(w_3,w_4)$ for the smaller singular value | Signal discarded when the population overlap cutoff rises from two to three |
| `rank` | $Mw_4/\lVert Mw_4\rVert$ | Loss from omitting the last population eigenvector |
| `stable` | Left singular vector for the larger singular value | Signal retained when the population overlap cutoff rises |
| `mixed` | Normalized sum of the two left singular vectors | Partial signal loss |

The rank alternative is the residual of the fourth eigenvector. Its
projection on the residual of the third eigenvector can be nonzero because
residualization need not preserve orthogonality. Estimated network
directions can also differ from their population analogues.

### Network inputs and working dimensions

`SBM` estimates the network space from the sampled adjacency matrix.
`SBM-MLE` applies `SBM.estimate()` to that same adjacency matrix.
The main experiment uses the generating labels. The option
`labels = "estimated"` instead clusters the adjacency embedding and then
fits the block probabilities. Both methods order eigenvectors by absolute
eigenvalue. The MLE spectrum is computed from the equivalent four-by-four
matrix of block probabilities and group sizes.

| Specification | Working $(K,r)$ |
| --- | --- |
| `reference` | (4, 2) |
| `low_r` / `high_r` | (4, 1) / (4, 3) |
| `low_K` / `high_K` | (3, 2) / (6, 2) |
| `low_K_low_r` | (3, 1) |
| `high_K_low_r` / `high_K_high_r` | (6, 1) / (6, 3) |

A four-block fitted matrix has rank at most four. For SBM-MLE, the rows
requesting $K=6$ record `insufficient_rank` and leave rejection rates
blank. The $K=6$ power comparison uses the raw adjacency matrix. At
$K=4$, a full-rank SBM-MLE fit with the generating labels still spans
the four-dimensional block space, so the two shared directions remain
exactly shared. At $K=3$, truncating the fitted block space can change
its overlap with the covariates.

## Read the results

The run saves one summary per cell under `cells/`. The report collects
the summaries and writes the files below. `settings.txt`, `settings.rds`,
and `session.txt` record the run configuration and R environment.

| Output | Use |
| --- | --- |
| `tables/summary.csv` | Full results, including both degree and signal strength |
| `tables/size.csv` | Null rejection rates at the nominal 5% level |
| `tables/local_power.csv` | Rejection rates at each nonzero signal amplitude |
| `tables/mechanisms.csv` | Degrees of freedom, retained signal, and losses at the largest amplitude |
| `figures/local_power.pdf` | Power by amplitude with the three degree regimes side by side |

Start with `size.csv`. The null uses `amplitude = 0` and retains the
network. Check `rejection_rate`, its Monte Carlo standard error `mcse`,
and `testable_graphs`. A rank failure contributes to
`insufficient_rank`, and a space with zero degrees of freedom contributes
to `zero_df_graphs`. Both are excluded from the rejection-rate
denominator. A singular estimated covariance is counted as a non-rejection
and recorded in `singular_draws`.

To understand power, keep the direction, amplitude, error design, sample
size, and degree regime fixed. Compare `mean_df` and `lambda` across
working specifications. The first is the mean effective degrees of
freedom, calculated using the number of exactly shared directions in each
draw. The second is the mean noncentrality computed using the known
simulation variances. `lambda_oracle` uses the true residual network
space. `limit_rejection` averages the corresponding noncentral
chi-square right-tail probabilities using the degrees of freedom of each
draw. `E_euclidean` measures signal outside the working residual network
space, and `D_euclidean` measures signal discarded by the overlap
cutoff. Under unit variance these quantities decompose noncentrality
loss. For heterogeneous variances, use `lambda` for the actual Wald
noncentrality and the Euclidean quantities to describe the geometry.

`delta_ref` is the paired change in rejection probability relative to
the reference specification. `delta_sbm` compares MLE smoothing with the
raw adjacency input on the same graph and specification. The corresponding
`_mcse` columns give paired errors.

## Use your own data

Prepare a node CSV with unique `node_id`, outcome `y`, and covariate
columns. Add a `block` column if labels are available. The edge CSV has
`from,to` and lists each undirected edge once. Keep isolated nodes in
the node file. Both ID columns are read as text.

```sh
Rscript empirical/run.R --nodes=data/nodes.csv --edges=data/edges.csv --formula="y~x1+x2-1" --block=block --K=3,4,6 --r=1,2 --out=outputs/application
```

Use `--groups=4` in place of `--block=block` to estimate four groups, or
`--methods=SBM` to use only the adjacency input. For a working example:

```sh
Rscript empirical/run.R --demo=yes --block=block --out=outputs/demo
```

The empirical script writes `network_tests.csv` and `fits.rds`. The
former lists each specification's statistic, p-value, effective degrees
of freedom, and status. The latter includes estimated coefficients and
covariances, fitted network contributions, and block probabilities.
For aligned R objects, call the same estimator directly:

```r
source("R/cli.R")
load_common(getwd())
result <- fit_network_tests(
  A, X, y, data.frame(K = c(3L, 4L), r = c(2L, 2L)),
  groups = block_labels
)
result$summary
```

## Files

| Path | Role |
| --- | --- |
| `R/network.R` | SBM generation, Bernoulli edge draws, block MLE, and spectral inputs |
| `R/inference.R` | Covariate residualization, direction selection, Wald tests, and signal diagnostics |
| `R/fit.R` | Network tests from aligned adjacency, covariate, and response objects |
| `R/cli.R` | Script options and file utilities |
| `simulation/design.R` | Population design, working dimensions, and local alternatives |
| `simulation/estimate.R` | Paired comparisons and Monte Carlo summaries |
| `simulation/run.R` | Serial and parallel simulation |
| `simulation/report.R` | Simulation tables and figures |
| `empirical/run.R` | Empirical CSV workflow |
| `validation/check.R` | Checks for the population rank, overlap, block MLE, and Wald statistic |

In `R/network.R`, `BlockModel.Gen()` builds the population probability
matrix and `net.gen.from.P()` draws a graph from it. `SBM.estimate()`
fits the block probabilities. `prepare_sbm_input()` converts group
labels to consecutive integers, calls `SBM.estimate()`, and computes
the spectral input through the smaller block matrix.
`estimate_sbm_labels()` supplies groups when they are unavailable
in an application. All network functions are defined in this file.

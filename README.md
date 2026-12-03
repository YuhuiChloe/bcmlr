# bcmlr

## When did the series change, and what changed with it?

`bcmlr` is R software for detecting and interpreting changepoints in univariate
or multivariate series. It implements generalized Bayesian multiple changepoint
analysis with multinomial log loss. Posterior summaries describe the locations
of changes and the covariates distinguishing neighboring segments.

- **Detect changes:** Fit a specified number of changepoints or select the number
  using held-out AUC confidence intervals.
- **Quantify uncertainty:** Examine uncertainty in the number and locations of
  changepoints, together with posterior coefficient summaries.
- **Interpret changes:** Examine coefficient and fitted log-probability
  differences between neighboring segments.

> **Status:** R package in development. The current sampler includes corrections
> to earlier research scripts, so results from older runs may differ. Record the
> package commit and analysis settings when reporting results.

## Installation

The package requires R 4.1.0 or later. Install it from GitHub:

``` r
if (!requireNamespace("remotes", quietly = TRUE)) {
  install.packages("remotes")
}
remotes::install_github(
  "YuhuiChloe/bcmlr",
  dependencies = NA,
  upgrade = "never"
)
library(bcmlr)
```

### Installation troubleshooting

If `remotes::install_github()` fails with **HTTP error 401: Bad credentials**,
GitHub has rejected the authentication credentials sent by the installation
request. A common cause is an invalid, expired, or revoked personal access
token (PAT) saved in the user's R/Git environment. This error occurs before
the package is downloaded and compiled; changing the package's R
functions will not resolve it.

`bcmlr` is public. Users can either update their saved credentials or
install from the public ZIP archive without a token.

#### Option 1: Replace the saved token

[Create a new token in your own GitHub account](https://docs.github.com/en/authentication/keeping-your-account-and-data-secure/managing-your-personal-access-tokens),
then run these commands in an interactive R session:

``` r
if (!requireNamespace("gitcreds", quietly = TRUE)) {
  install.packages("gitcreds")
}
gitcreds::gitcreds_set(url = "https://github.com")
```

Choose **Replace these credentials** if prompted, and enter the new token.
This updates the saved GitHub credential, which may also be used by other
GitHub tools on your computer. Enter the token only at the prompt; do not
put it in example scripts, README files, or issue reports. `gitcreds` requires
Git to be installed.

If you previously defined `GITHUB_PAT` or `GITHUB_TOKEN` in `.Renviron` or
another startup file, remove or update the obsolete entry there as well.
Otherwise, R may continue to use that token instead of the replacement in
the credential store. These commands show only whether the variables are
set and then clear them for the current R session:

``` r
nzchar(Sys.getenv(c("GITHUB_PAT", "GITHUB_TOKEN")))
Sys.unsetenv(c("GITHUB_PAT", "GITHUB_TOKEN"))
```

`Sys.unsetenv()` does not edit startup files. After correcting any saved
settings, restart R/RStudio and retry installation:

``` r
remotes::install_github(
  "YuhuiChloe/bcmlr",
  dependencies = NA,
  force = TRUE,
  upgrade = "never"
)
```

See the [gitcreds documentation](https://gitcreds.r-lib.org/reference/gitcreds_get.html)
for details about credential storage and environment variables.

#### Option 2: Install from the public ZIP archive

This method downloads the source archive directly and avoids the GitHub API
authentication used by `install_github()`:

``` r
remotes::install_url(
  "https://github.com/YuhuiChloe/bcmlr/archive/refs/heads/main.zip",
  dependencies = NA,
  force = TRUE,
  upgrade = "never"
)
```

GitHub generates this ZIP from the `main` branch. R downloads and extracts
it into temporary storage, then builds and installs the package. No manual
download or token is required for this route, and the stored credentials
are not changed.

If R cannot download the archive, [download the ZIP in your browser](https://github.com/YuhuiChloe/bcmlr/archive/refs/heads/main.zip),
then run the following and select the downloaded ZIP:

``` r
remotes::install_local(
  file.choose(),
  dependencies = NA,
  force = TRUE,
  upgrade = "never"
)
```

After either installation succeeds, load the package and its prepared data:

``` r
library(bcmlr)
data("DJIA_networks", package = "bcmlr")
dim(DJIA_networks$net_stats)  # 158 3
```

## Input data

Supply a finite numeric matrix with observations in chronological rows and
covariates in columns. Use a one-column matrix for a univariate series. This
format works with both fitting functions; `bcmlr()` also accepts a numeric
vector. Convert categorical covariates to numeric indicator columns first.

The fitting functions center and standardize the columns internally; no
intercept is added. During selection, training means and sample standard
deviations are applied to both training and held-out observations. The full-data
refit uses full-series moments. Constant columns are centered to zero.

### The prepared DJIA dataset

The DJIA application uses 158 weekly network-statistic observations from
negative-correlation networks on 29 stocks, labelled from January 1, 2007
through January 4, 2010. Load the original counts and aligned dates with:

``` r
data("DJIA_networks", package = "bcmlr")
X <- DJIA_networks$net_stats
date_list <- DJIA_networks$date_list

dim(X)             # 158 3
colnames(X)        # "Edges" "Triangles" "Homophily"
length(date_list)  # 158
```

| Component   | Contents                                                               |
|-------------|------------------------------------------------------------------------|
| `net_stats` | A numeric 158-by-3 matrix of original counts, ordered chronologically. |
| `date_list` | A Date vector with one weekly label per row of `net_stats`.            |

The columns count undirected edges, triangles, and edges joining stocks with
the same risk-orientation label. Each network uses four consecutive weekly
return rows, with edges defined by strictly negative correlations. A stock is
labelled H if its cumulative degree across all 158 networks is strictly above
the median; all other stocks are labelled M. Homophily counts within-label
edges for both groups.

The underlying returns are `DJIA` in the [ecp package](https://CRAN.R-project.org/package=ecp).
The original construction uses source rows `i:(i + 3)` and labels the network
with `dates[i]`. Because the source dates are reverse chronological, these
windows extend toward earlier dates. The prepared statistic series is ordered
chronologically and preserves those labels. See `?DJIA_networks` and
[data-raw/DJIA.R](data-raw/DJIA.R) for details.

## Fit the method

The following examples use the DJIA statistic matrix `X` loaded above.
Choose either a specified-count fit or automatic selection.

### A specified number of changepoints

Use `bcmlr()` when the number of changepoints is specified. For example,
fit three changepoints:

``` r
set.seed(2026)
fixed_fit <- bcmlr::bcmlr(data = X, num_CP = 3, min_size = 10)
date_list[fixed_fit$Kappa_mode]
```

`num_CP` must be positive. The returned locations are observation indices;
indexing `date_list` maps them to the associated dates.

### An unknown number of changepoints

Use `bcmlr_model_select()` when the number is unknown. Here, `max_num_cp = 10`
sets the initial number fitted for selection, not the final number returned:

``` r
set.seed(2026)
fit <- bcmlr::bcmlr_model_select(data = X, max_num_cp = 10, min_size = 10)
fit$num_cp
fit$probs_num_cp
```

The procedure selects the modal number of fitted boundaries supported by
held-out AUC comparisons. A positive selected count triggers an automatic
refit to the full series. If zero is selected, only selection summaries are
returned, and conditional location and interpretation plots should be skipped.

Both calls use the default 5,000 MCMC iterations and discard the first 2,500.
Other arguments use their defaults. See
[DJIA_example.R](Simulations_RealApp/DJIA_example.R) for the longer application
runs and plotting workflow.

### Main arguments

The examples above specify only the data, changepoint count or selection limit,
and segment-length setting. These are the main options you may want to adjust:

| Argument                 | Default                              | Meaning                                                                                 |
|--------------------------|--------------------------------------|-----------------------------------------------------------------------------------------|
| `data`                   | Required                             | Numeric observations in rows and covariates in columns.                                 |
| `num_CP`                 | Required for `bcmlr()`               | Specified positive number of changepoints.                                              |
| `max_num_cp`             | `5`                                  | Initial count and upper limit for `bcmlr_model_select()`.                               |
| `min_size`               | `30`                                 | Segment-length bound; every fitting segment must be longer than the working bound.      |
| `num_iter`, `num_warmup` | `5000`, `2500`                       | Total MCMC iterations and initial iterations discarded, for each fitting stage.         |
| `prior_beta`             | `"Gaussian"`                         | Coefficient prior; `"horseshoe"` is also available.                                     |
| `thinning`               | `1` for `bcmlr()`; `5` for selection | Observation holdout spacing, not thinning of posterior draws.                           |
| `alpha_f`, `threshold`   | `0.1`, `0.5`                         | Selection uses 90% AUC intervals by default and requires the lower bound to exceed 0.5. |

With holdout spacing k \> 1, the working segment bound is
`round(min_size * (1 - 1/k))` on the training series. Selection requires
k \>= 2 and `min_size >= 2 * thinning`; the series must also accommodate all
requested segments. These constraints matter when changing the defaults.

See `?bcmlr` and `?bcmlr_model_select` for initialization, other prior settings,
and advanced options.

### Main outputs

| Component             | Contents                                                                          |
|-----------------------|-----------------------------------------------------------------------------------|
| `num_cp`              | Selected count; returned by model selection.                                      |
| `num_cp_dist`         | Number of AUC-supported boundaries in each retained selection-stage draw.         |
| `probs_num_cp`        | Named empirical proportions for counts `0:max_num_cp`.                            |
| `max_cps`             | Marginal changepoint modes from the initial upper-bound fit.                      |
| `Kappa_mode`          | Marginal posterior modes of changepoint locations; ties select the smaller index. |
| `Kappa`               | Posterior changepoint-location draws on the original observation scale.           |
| `Beta`                | Posterior coefficient draws for interpreting adjacent segments.                   |
| `P`                   | Posterior class-probability draws for the observations used in fitting.           |
| `Beta_mean`, `P_mean` | Corresponding posterior means.                                                    |

When `num_cp = 0`, only the first four selection summaries are returned.
Conditional output is returned by `bcmlr()` and by the positive-count refit.
A changepoint index identifies the last observation in the preceding segment.

Let M be the number of retained draws, p the number of covariates, N the number
of fitted observations, and K the positive number of changepoints.

| Component | One changepoint                               | Multiple changepoints |
|-----------|-----------------------------------------------|-----------------------|
| `Kappa`   | Length-M vector                               | M-by-K matrix         |
| `Beta`    | M-by-p matrix                                 | M-by-p-by-(K+1) array |
| `P`       | M-by-N matrix of second-segment probabilities | M-by-N-by-(K+1) array |

For one changepoint, the first segment is the zero reference class, so the
coefficient matrix is the later-minus-earlier contrast. For multiple
changepoints, the last segment is the zero reference class. The plotting
functions accept both current formats without manual sign conversion.

In a direct fit with `thinning > 1`, `P` covers training rows only while
`Kappa` uses original-series indices. Use the full-data selection refit or
a direct fit with `thinning = 1` for the log-probability plots below.

## What changed, and how certain are we?

The plotting functions summarize complementary aspects of the analysis:

| Question                                                             | Function                                                     |
|----------------------------------------------------------------------|--------------------------------------------------------------|
| How uncertain is the number of changepoints?                         | `plot_histogram()`                                           |
| Where are the changepoints, and how uncertain are their locations?   | `plot_changepoints()` or its helper `plot_netstats_cp_cis()` |
| Which covariate coefficients change?                                 | `plot_beta_diff_CIs()`                                       |
| How do fitted log probabilities differ between neighboring segments? | `plot_log_prob_diff()`                                       |

### Number and locations of changepoints

``` r
p_num_cp <- bcmlr::plot_histogram(fit$num_cp_dist, max_num = 10)
print(p_num_cp)

if (fit$num_cp > 0) {
  print(date_list[fit$Kappa_mode])
  p_cp <- bcmlr::plot_changepoints(
    fit$Kappa, X = X, dates = date_list,
    kappa_mode = fit$Kappa_mode
  )
  print(p_cp)
}
```

The location plot overlays the original series with changepoint modes and
95% credible intervals. The wrapper accepts either `X` or its alias `S`;
supply only one. Optional competitor estimates go in the named
list `other_cps`; the comparison panel requires `patchwork`.

### Coefficient and fitted-value differences

``` r
if (fit$num_cp > 0) {
  p_beta <- bcmlr::plot_beta_diff_CIs(
    fit$Beta, coef_labels = colnames(X), ci_level = 0.95
  )
  p_log <- bcmlr::plot_log_prob_diff(fit$P, fit$Kappa_mode)
  print(p_beta)
  print(p_log)
}
```

The coefficient plot shows posterior means and 95% credible intervals for
`beta_next - beta_current`, calculated within each draw. The fitted-value
plot similarly summarizes `log(q_next) - log(q_current)`, which equals the
standardized covariate vector multiplied by that coefficient difference.
It does not take the log ratio of posterior mean probabilities.

Each log-probability panel covers the two neighboring segments defined by
the supplied changepoint modes; its bands are 95% pointwise credible intervals.
Add `dates = date_list` for a date axis. The boundaries must be strictly
increasing; if marginal modes fail this condition, supply a valid joint
changepoint draw. Zero class probabilities produce infinite log differences;
see `?plot_log_prob_diff` before explicitly opting into approximate clipping.

The intervals condition on the fitted count. If several counts receive
substantial support, repeat the conditional analysis with `bcmlr()` for the
positive counts of interest. For the fixed-count example above, use
`fixed_fit` directly in the location, coefficient, and log-probability calls;
there is no `fixed_fit$num_cp` field or count histogram from that direct fit.

### Save or combine plots

These plots return ggplot objects, except that the optional competing-method
panel returns a patchwork object. Save a plot with:

``` r
if (fit$num_cp > 0) {
  ggplot2::ggsave("DJIA-log-probability-differences.pdf", p_log,
                width = 10, height = 3.8)
}
```

To combine the coefficient and fitted-value plots, install the suggested
package `patchwork` if needed:

``` r
if (fit$num_cp > 0) {
  combined <- patchwork::wrap_plots(p_beta, p_log, ncol = 1) +
    patchwork::plot_annotation(tag_levels = "a")
  print(combined)
}
```

## Reproduce the DJIA application

See [DJIA_example.R](Simulations_RealApp/DJIA_example.R) for the fitting and
plotting workflow, and [data-raw/DJIA.R](data-raw/DJIA.R) for preparation.
The latter packages the supplied statistic counts with their dates and can
reconstruct the counts from `ecp::DJIA` for comparison. Run it from the
repository root when rebuilding the packaged dataset.

Record the data version, preprocessing convention, package commit, random
seed, MCMC settings, and `sessionInfo()`. Assess convergence before interpreting
posterior summaries. A seed alone does not guarantee identical results across
software versions, and the examples do not assert exact reproduction of the
historical figures.

## Citation, related work, and license

Wang, Y., Thomas, A. M., and Jauch, M. (2026).
*A generalized Bayesian approach to multiple changepoint analysis*.
[arXiv:2603.25668](https://arxiv.org/abs/2603.25668).

For the installed software's citation, run `citation("bcmlr")`. For analyses
of adjacency-matrix sequences, see the companion
[bcmlrNET package](https://github.com/YuhuiChloe/bcmlrNET).

The DJIA construction follows the
[Kei et al. workflow](https://github.com/allenkei/CPDstergm_demo/blob/main/experiment_real.R)
using returns from `ecp`. Credit source data and comparison methods separately.
The software is licensed under GPL-3, as declared in [DESCRIPTION](DESCRIPTION);
see [LICENSE](LICENSE).

## Questions and issues

Report problems through [GitHub Issues](https://github.com/YuhuiChloe/bcmlr/issues).
Include a minimal example, the error message, the package version or commit,
and the output of `sessionInfo()`. Function help pages describe additional
arguments and output details.

# coverage

Tools to compute and visualise coverage probabilities and confidence
intervals for the difference between two binomial proportions.

This package implements eleven commonly used CI methods (Wald, Newcombe,
Agresti–Caffo, Exact, Logit, Arcsine, Mee, Score, Tail-Area Likelihood,
etc.), plus plotting utilities and quick example workflows.

## Installation

From local source (developer):

```powershell
cd 'C:\Users\tranh\OneDrive\coverage'
# Build source tarball
R CMD build .
# Install from the tarball (replace version as needed)
R CMD INSTALL coverage_0.1.0.tar.gz
```

Or install from the folder using `devtools` inside R:

```r
# In R
install.packages('devtools')
devtools::install_local('C:/Users/tranh/OneDrive/coverage')
```

## Quick examples

After installation, load the package and run a quick CI comparison:

```r
library(coverage)
# Compute all CI methods for x1=9/10 vs x2=3/10
res <- compute_diff_ci(9, 10, 3, 10)
print_diff_ci_summary(res)
plot_diff_ci_comparison(res)
```

For coverage probability plots (example using coverage vs p1):

```r
# Compute coverage across a grid of p1 values (small n_sim for a quick run)
coverage_df <- compute_coverage_vs_p1(p2_fixed = 0.3, n = 20,
									 p1_min = 0.01, p1_max = 0.99,
									 p1_steps = 30, n_sim = 200,
									 methods = "recommended")
plot_coverage_vs_p1(coverage_df, p2_fixed = 0.3, n = 20)
```

## Functions overview

- `compute_diff_ci(x1, n1, x2, n2, ...)`: Compute a table of confidence
	intervals (all implemented methods by default) for the difference `p1 - p2`.
- `print_diff_ci_summary(results)`: Nicely print the CI results returned by
	`compute_diff_ci()`.
- `plot_diff_ci_comparison(results)`: Visual comparison of CI intervals and
	point estimates.
- `plot_coverage_comparison()` / `plot_coverage_all_methods()` / `plot_coverage_multi_panel()`:
	High-level plotting helpers for coverage probability curves (fast or
	simulated modes).

## Building vignettes and documentation

To build package vignettes locally run:

```r
devtools::build_vignettes()
```

To generate Rd files and namespace (from the package root):

```powershell
Rscript -e "devtools::document('.')"
```

## Testing and checks

Run package checks locally before publishing:

```powershell
R CMD build .
R CMD check coverage_0.1.0.tar.gz --as-cran
```

Keep vignette chunks that require long simulations set to `eval = FALSE`
so checks remain fast by default.

## Vignettes

This repository includes two vignettes in `vignettes/`: an introduction
(`coverage-intro.Rmd`) and a worked examples vignette
(`coverage-examples.Rmd`). Build them with:

```r
# In R
devtools::build_vignettes()
```

## License

MIT + file `LICENSE`

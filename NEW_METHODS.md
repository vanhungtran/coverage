# New Methods Added to Coverage Package

## Summary

Four additional confidence interval methods have been added to the `coverage` package, expanding the total from 11 to **15 methods**.

## New Methods

### 1. Brown-Li Jeffreys (BLJ) Interval

**Type:** Bayesian approach using Jeffreys prior with improved adjustment

**Algorithm:**
- Adds 0.5 to number of successes (x)
- Adds 1 to sample size (n)
- Computes standard Wald-type interval with adjusted values

**When to use:**
- Zero counts or near-zero proportions
- Extreme proportions (p < 0.05 or p > 0.95)
- Small samples with sparse data
- When Bayesian approach is preferred

**Advantages:**
- Natural handling of zero counts
- Good balance between coverage and precision
- Theoretically grounded in Bayesian framework

**Example:**
```r
res <- compute_diff_ci(
  x1 = 3, n1 = 20,
  x2 = 0, n2 = 20,
  methods = "Brown-Li Jeffreys"
)
```

---

### 2. Hauck-Anderson (HA) Interval

**Type:** Score-based method with continuity correction

**Algorithm:**
- Uses modified variance estimator
- Adds 0.5/n to each variance component
- Score-based confidence limits

**When to use:**
- Moderate to extreme proportions
- When variance stabilization is needed
- Clinical trials with unbalanced designs

**Advantages:**
- Better coverage for extreme proportions
- Variance correction improves stability
- Score-based (more robust than Wald)

**Example:**
```r
res <- compute_diff_ci(
  x1 = 2, n1 = 50,
  x2 = 0, n2 = 50,
  methods = "Hauck-Anderson"
)
```

---

### 3. Haldane Interval

**Type:** Classic zero-correction method

**Algorithm:**
- Adds 0.5 to successes (x)
- Adds 0.5 to failures (n - x)
- Equivalent to adding 0.5 to x and 1 to n
- Computes Wald-type interval

**When to use:**
- Zero counts in one or both groups
- Simple, interpretable correction needed
- Small samples with boundary issues

**Advantages:**
- Simplest zero-correction method
- Symmetric correction to all cells
- Easy to implement and explain
- Fast computation

**Example:**
```r
res <- compute_diff_ci(
  x1 = 1, n1 = 10,
  x2 = 0, n2 = 10,
  methods = "Haldane"
)
```

---

### 4. Jeffreys-Perks (JP) Interval

**Type:** Bayesian interval using Jeffreys-Perks prior

**Algorithm:**
- Adds 0.5 to successes (x) only
- Sample size (n) unchanged
- More conservative than other corrections

**When to use:**
- Conservative estimates needed
- Bayesian approach preferred
- Rare events with small samples

**Advantages:**
- Conservative (wider intervals)
- Theoretically grounded in Bayesian statistics
- Handles zero counts naturally

**Example:**
```r
res <- compute_diff_ci(
  x1 = 2, n1 = 30,
  x2 = 0, n2 = 30,
  methods = "Jeffreys-Perks"
)
```

---

## Method Comparison Table

| Method | Type | Zero Handling | Complexity | Coverage | When to Use |
|--------|------|---------------|------------|----------|-------------|
| **Brown-Li Jeffreys** | Bayesian | Excellent | Low | Good | General zero-correction |
| **Hauck-Anderson** | Score | Very Good | Medium | Good | Variance stabilization |
| **Haldane** | Correction | Excellent | Very Low | Good | Simplest approach |
| **Jeffreys-Perks** | Bayesian | Excellent | Low | Conservative | Need conservative CIs |

## New Method Groups

The `get_method_selections()` function now includes two new groups:

### 1. `"bayesian"` Group
```r
compute_diff_ci(x1, n1, x2, n2, methods = "bayesian")
```
Includes:
- Brown-Li Jeffreys
- Jeffreys-Perks
- Haldane

### 2. `"zero_correction"` Group
```r
compute_diff_ci(x1, n1, x2, n2, methods = "zero_correction")
```
Includes:
- Agresti-Caffo
- Haldane
- Brown-Li Jeffreys
- Jeffreys-Perks
- Hauck-Anderson

## Complete Method List (15 Methods)

### Original 11 Methods:
1. Wald
2. Wald-CC
3. Agresti-Caffo
4. Newcombe
5. Miettinen-Nurminen
6. Score
7. Tail-Area Likelihood
8. Exact
9. Arcsine
10. Logit
11. Mee

### New 4 Methods:
12. Brown-Li Jeffreys
13. Hauck-Anderson
14. Haldane
15. Jeffreys-Perks

## Usage Examples

### Test All New Methods
```r
# Source the implementation
source("R/chapter4_master_implementation.R")
source("R/method_selections.R")

# Compare new methods on challenging data
res <- compute_diff_ci(
  x1 = 3, n1 = 20,
  x2 = 0, n2 = 20,
  methods = c("Brown-Li Jeffreys", "Hauck-Anderson",
              "Haldane", "Jeffreys-Perks")
)
print_diff_ci_summary(res)
```

### Compare with Original Methods
```r
# Original recommended
res_orig <- compute_diff_ci(3, 20, 0, 20,
                           methods = c("Newcombe", "Exact", "Logit"))

# New methods
res_new <- compute_diff_ci(3, 20, 0, 20,
                          methods = c("Brown-Li Jeffreys", "Haldane"))

# Compare widths
res_orig$Width
res_new$Width
```

### Test Zero-Correction Methods
```r
# Load test module
source("R/test_new_methods.R")

# Run comprehensive tests
test_new_methods()

# Compare new vs original
compare_new_vs_original()
```

## Technical Implementation

All four methods are implemented in:
- **File:** `R/chapter4_master_implementation.R`
- **Lines:** 239-337
- **Functions:** `blj_diff_ci()`, `hauck_anderson_diff_ci()`, `haldane_diff_ci()`, `jeffreys_perks_diff_ci()`

Updated files:
- ✅ `R/chapter4_master_implementation.R` - Added 4 new method functions
- ✅ `R/method_selections.R` - Added new method groups
- ✅ `R/test_new_methods.R` - Created comprehensive test suite
- ✅ `vignettes/coverage-intro.Rmd` - Updated documentation and examples

## References

1. Brown, L. D., Cai, T. T., & DasGupta, A. (2001). Interval estimation for a binomial proportion. *Statistical Science*, 16(2), 101-133.

2. Hauck, W. W., & Anderson, S. (1986). A proposal for interpreting and reporting negative studies. *Statistics in Medicine*, 5(3), 203-209.

3. Haldane, J. B. S. (1956). The estimation and significance of the logarithm of a ratio of frequencies. *Annals of Human Genetics*, 20(4), 309-311.

4. Jeffreys, H. (1946). An invariant form for the prior probability in estimation problems. *Proceedings of the Royal Society of London A*, 186(1007), 453-461.

## Recommendations

**For most applications with zero counts:** Use **Brown-Li Jeffreys** or **Haldane**

**For conservative estimates:** Use **Jeffreys-Perks**

**For variance stabilization:** Use **Hauck-Anderson**

**For simplicity:** Use **Haldane** (easiest to explain)

**For Bayesian framework:** Use **Brown-Li Jeffreys** or **Jeffreys-Perks**

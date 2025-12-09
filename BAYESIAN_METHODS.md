# Bayesian Methods for Difference of Proportions

## Overview

The `coverage` package now includes two formal Bayesian methods for computing credible intervals for the difference between two independent proportions. These methods provide a probabilistic framework for inference with explicit prior specification.

**Methods Added:**
1. **Bayes-Tail**: Equal-tailed Bayesian credible interval
2. **Bayes-HPD**: Highest Posterior Density (HPD) interval

**Source:** Based on methods from the [PropCIs R package](https://cran.r-project.org/web/packages/PropCIs/)

---

## Method 16: Bayes-Tail (Equal-Tailed Credible Interval)

### Description

Bayesian credible interval using beta-binomial conjugate analysis with equal probability in each tail.

### Algorithm

1. **Prior Specification**: Beta priors for each proportion
   - Group 1: p₁ ~ Beta(a₁, b₁)
   - Group 2: p₂ ~ Beta(a₂, b₂)
   - Default: Jeffreys non-informative prior (a = b = 0.5)

2. **Posterior Distributions**: Updated with observed data
   - p₁ | data ~ Beta(a₁ + x₁, b₁ + n₁ - x₁)
   - p₂ | data ~ Beta(a₂ + x₂, b₂ + n₂ - x₂)

3. **Difference Distribution**: Simulate from posteriors
   - Draw p₁⁽ⁱ⁾ ~ Beta(a₁ + x₁, b₁ + n₁ - x₁)
   - Draw p₂⁽ⁱ⁾ ~ Beta(a₂ + x₂, b₂ + n₂ - x₂)
   - Compute δ⁽ⁱ⁾ = p₁⁽ⁱ⁾ - p₂⁽ⁱ⁾
   - Repeat for i = 1, ..., n_sim (default: 100,000)

4. **Credible Interval**: Equal-tailed quantiles
   - Lower limit: 2.5th percentile of δ⁽ⁱ⁾
   - Upper limit: 97.5th percentile of δ⁽ⁱ⁾
   - Point estimate: Posterior mean of δ⁽ⁱ⁾

### Function Signature

```r
bayes_tail_diff_ci(x1, n1, x2, n2, alpha = 0.05,
                   a1 = 0.5, b1 = 0.5, a2 = 0.5, b2 = 0.5,
                   n_sim = 100000)
```

### Parameters

- `x1, n1`: Successes and sample size for group 1
- `x2, n2`: Successes and sample size for group 2
- `alpha`: Significance level (default 0.05 for 95% credible interval)
- `a1, b1`: Beta prior parameters for group 1 (default: 0.5, 0.5)
- `a2, b2`: Beta prior parameters for group 2 (default: 0.5, 0.5)
- `n_sim`: Number of posterior samples (default: 100,000)

### Advantages

✓ **Probabilistic interpretation**: Direct statements about parameter probability
✓ **Natural for zero counts**: Beta priors handle boundary cases elegantly
✓ **Prior incorporation**: Can include historical data or expert knowledge
✓ **No asymptotic approximations**: Exact posterior inference via simulation
✓ **Flexible**: Easy to adjust priors for different scenarios

### When to Use

- **Regulatory submissions**: FDA increasingly accepts Bayesian methods
- **Zero counts or rare events**: Handles boundary cases naturally
- **Incorporating prior information**: Use informative priors from previous studies
- **Probabilistic interpretation desired**: Make direct probability statements
- **Small samples**: No reliance on large-sample approximations

### Example 1: Non-Informative Prior (Default)

```r
# Zero counts scenario
res <- compute_diff_ci(
  x1 = 3, n1 = 20,
  x2 = 0, n2 = 20,
  methods = "Bayes-Tail"
)
print_diff_ci_summary(res)

# Interpretation: 95% probability that true difference is in [LL, UL]
```

### Example 2: Informative Prior

```r
# Historical data suggests p1 ≈ 0.4, p2 ≈ 0.3
# Use Beta(4, 6) and Beta(3, 7) as informative priors
# (equivalent to 10 historical observations each)

# Note: Cannot specify custom priors through compute_diff_ci()
# Must call function directly:
res_informed <- bayes_tail_diff_ci(
  x1 = 12, n1 = 30,
  x2 = 8, n2 = 30,
  alpha = 0.05,
  a1 = 4, b1 = 6,  # Prior for group 1
  a2 = 3, b2 = 7   # Prior for group 2
)
```

### Prior Selection Guide

| Prior Type | Parameters | When to Use |
|------------|------------|-------------|
| **Jeffreys (default)** | a = 0.5, b = 0.5 | Non-informative, general use |
| **Uniform** | a = 1, b = 1 | Flat prior, no prior knowledge |
| **Informative** | a = α₀, b = β₀ | Have historical data or expert knowledge |
| **Haldane** | a = 0, b = 0 | Improper prior (use with caution) |

**Effective sample size of prior**: a + b
**Prior mean**: a / (a + b)

---

## Method 17: Bayes-HPD (Highest Posterior Density Interval)

### Description

Shortest Bayesian credible interval containing (1 - α) probability mass. Every point inside the HPD has higher posterior density than points outside.

### Algorithm

1. **Posterior simulation**: Same as Bayes-Tail
   - Generate n_sim samples from difference distribution

2. **HPD calculation**: Find shortest interval
   - Sort samples: δ₍₁₎ ≤ δ₍₂₎ ≤ ... ≤ δ₍ₙ₎
   - Determine interval size: k = ⌊(1 - α) × n_sim⌋
   - Sliding window: Find i that minimizes δ₍ᵢ₊ₖ₎ - δ₍ᵢ₎
   - HPD interval: [δ₍ᵢ₎, δ₍ᵢ₊ₖ₎]

3. **Properties**:
   - Shortest possible credible interval
   - Optimal for skewed posteriors
   - May not be symmetric around the mode

### Function Signature

```r
bayes_hpd_diff_ci(x1, n1, x2, n2, alpha = 0.05,
                  a1 = 0.5, b1 = 0.5, a2 = 0.5, b2 = 0.5,
                  n_sim = 100000)
```

### Advantages

✓ **Shortest interval**: Maximizes precision for given coverage
✓ **Optimal for asymmetry**: Better than equal-tailed when posterior is skewed
✓ **Density-based**: All points inside have higher density than outside
✓ **More informative**: Tighter bounds when posterior is non-symmetric

### When to Use

- **Skewed posteriors**: When difference distribution is asymmetric
- **Extreme proportions**: Often produces asymmetric posteriors
- **Maximizing precision**: Want shortest possible interval
- **Zero in one group**: Often leads to skewed posterior

### Bayes-Tail vs Bayes-HPD

| Feature | Bayes-Tail | Bayes-HPD |
|---------|------------|-----------|
| **Symmetry** | Always symmetric (equal tails) | May be asymmetric |
| **Width** | Wider for skewed posteriors | Shortest possible |
| **Computation** | Faster (simple quantiles) | Slower (optimization) |
| **Interpretation** | Equal probability in tails | Highest density region |
| **When to use** | Symmetric posteriors | Skewed posteriors |

### Example: Comparing Tail vs HPD

```r
# Asymmetric scenario: 1 vs 0 successes (very skewed posterior)
res_both <- compute_diff_ci(
  x1 = 1, n1 = 10,
  x2 = 0, n2 = 10,
  methods = c("Bayes-Tail", "Bayes-HPD")
)
print_diff_ci_summary(res_both)

# Expected: HPD will be narrower (shorter width) than Tail
# HPD may be shifted toward higher density region
```

---

## Comparison with Frequentist Methods

### Conceptual Differences

| Aspect | Frequentist CI | Bayesian Credible Interval |
|--------|----------------|----------------------------|
| **Interpretation** | "If we repeated this experiment many times, 95% of intervals would contain the true value" | "95% probability that true value is in this interval" |
| **Parameters** | Fixed but unknown | Random with posterior distribution |
| **Probability** | About the procedure, not the parameter | Direct probability about parameter |
| **Prior information** | Cannot incorporate | Naturally incorporates via priors |
| **Coverage** | Long-run frequency property | Posterior probability |

### Practical Differences

1. **Zero counts**:
   - Frequentist: May produce undefined or degenerate intervals
   - Bayesian: Always produces valid interval (prior stabilizes)

2. **Small samples**:
   - Frequentist: Relies on asymptotic approximations
   - Bayesian: Exact posterior inference via simulation

3. **Prior information**:
   - Frequentist: Ignored (cannot use historical data)
   - Bayesian: Incorporated via informative priors

4. **Interpretation**:
   - Frequentist: "The interval [0.05, 0.25] covers the true difference" (no probability statement)
   - Bayesian: "There is a 95% probability the true difference is in [0.05, 0.25]"

### When Each is Appropriate

**Use Frequentist methods when:**
- Regulatory requirement (though this is changing)
- No prior information available or desired
- Want coverage guarantees (exact method)
- Established standard in field

**Use Bayesian methods when:**
- Prior information available from historical data
- Want probabilistic interpretation
- Dealing with zero counts or extreme proportions
- Regulatory agency accepts Bayesian approach
- Need to incorporate expert knowledge

---

## Practical Examples

### Example 1: Rare Adverse Events

```r
# Clinical trial: Comparing adverse event rates
# Treatment: 2 events out of 500 patients
# Control: 0 events out of 500 patients

res_ae <- compute_diff_ci(
  x1 = 2, n1 = 500,
  x2 = 0, n2 = 500,
  methods = c("Exact", "Bayes-Tail", "Bayes-HPD", "Logit")
)
print_diff_ci_summary(res_ae)

# Bayesian interpretation: Direct probability statement
# "95% probability that treatment increases AE rate by [LL, UL]"
```

### Example 2: Vaccine Efficacy with Historical Data

```r
# Current trial: 15 infections / 1000 vaccinated vs 80 / 1000 unvaccinated
# Historical data suggests p_vax ≈ 0.02, p_unvax ≈ 0.10

# Use informative priors based on historical effective sample size of 100
# p_vax ~ Beta(2, 98) [prior mean = 0.02]
# p_unvax ~ Beta(10, 90) [prior mean = 0.10]

res_vax <- bayes_tail_diff_ci(
  x1 = 15, n1 = 1000,
  x2 = 80, n2 = 1000,
  a1 = 2, b1 = 98,    # Historical data for vaccinated
  a2 = 10, b2 = 90    # Historical data for unvaccinated
)

# Posterior incorporates both current and historical data
print(sprintf("95%% Credible Interval: [%.4f, %.4f]", res_vax$LL, res_vax$UL))
print(sprintf("Posterior Mean: %.4f", res_vax$delta))
```

### Example 3: Non-Inferiority with Bayesian Approach

```r
# Non-inferiority trial: New drug vs standard
# New: 67/100 successes
# Standard: 70/100 successes
# NI margin: -0.10 (new should not be >10% worse)

res_ni <- compute_diff_ci(
  x1 = 67, n1 = 100,
  x2 = 70, n2 = 100,
  methods = c("Bayes-Tail", "Miettinen-Nurminen")
)

# Bayesian conclusion: Probability that difference > -0.10
# Can compute: P(p1 - p2 > -0.10 | data)
# This requires accessing posterior samples (future enhancement)
```

### Example 4: Prior Sensitivity Analysis

```r
# Test robustness to prior specification
# Use three different priors: non-informative, weakly informative, informative

priors <- list(
  noninformative = list(a1 = 0.5, b1 = 0.5, a2 = 0.5, b2 = 0.5),
  weakly_informative = list(a1 = 1, b1 = 1, a2 = 1, b2 = 1),
  informative = list(a1 = 10, b1 = 10, a2 = 10, b2 = 10)
)

results <- lapply(priors, function(p) {
  bayes_tail_diff_ci(
    x1 = 5, n1 = 20,
    x2 = 3, n2 = 20,
    a1 = p$a1, b1 = p$b1,
    a2 = p$a2, b2 = p$b2
  )
})

# Compare intervals across priors to assess sensitivity
```

---

## Computational Considerations

### Simulation Size

Default: **n_sim = 100,000** provides good precision

- Increase to 500,000 or 1,000,000 for publication-quality estimates
- Decrease to 10,000 for quick exploratory analysis
- Precision scales as 1/√n_sim

### Computation Time

- **Bayes-Tail**: Fast (~0.1 seconds)
  - Simulation + quantile calculation

- **Bayes-HPD**: Moderate (~0.2 seconds)
  - Simulation + sorting + sliding window optimization

### Reproducibility

The functions use `set.seed(NULL)` to ensure different samples each call. For reproducibility:

```r
set.seed(12345)  # Set seed before calling
res <- compute_diff_ci(x1 = 5, n1 = 20, x2 = 3, n2 = 20, methods = "Bayes-Tail")
```

---

## Theoretical Background

### Beta-Binomial Conjugacy

The beta distribution is conjugate to the binomial likelihood:

- **Prior**: p ~ Beta(a, b)
- **Likelihood**: x | p ~ Binomial(n, p)
- **Posterior**: p | x ~ Beta(a + x, b + n - x)

This conjugacy allows **exact** posterior inference without approximation.

### Jeffreys Prior

Default prior: Beta(0.5, 0.5)

- **Properties**:
  - Non-informative (minimal influence on posterior)
  - Invariant under reparameterization
  - Proper (integrates to 1)
- **Justification**: Jeffreys rule for binomial parameter

### Highest Posterior Density

HPD interval [L, U] satisfies:

1. P(L ≤ θ ≤ U | data) = 1 - α
2. f(L | data) = f(U | data) (equal density at endpoints)
3. U - L is minimized (shortest interval)

For unimodal posteriors, HPD is unique and optimal.

---

## Limitations and Cautions

### 1. Prior Specification

⚠️ **Informative priors require careful justification**

- Document source of prior information
- Perform sensitivity analysis
- Be transparent about prior elicitation

### 2. Computational

⚠️ **Simulation-based methods have Monte Carlo error**

- Use large n_sim for final analyses (≥100,000)
- Results vary slightly between runs (use set.seed for reproducibility)
- HPD calculation requires sorting (memory intensive for very large n_sim)

### 3. Interpretation

⚠️ **Bayesian and frequentist interpretations differ**

- A 95% credible interval ≠ 95% confidence interval (conceptually different)
- Posterior probability conditional on specific dataset
- Not a frequentist coverage guarantee

### 4. Coverage Properties

⚠️ **Bayesian credible intervals do not guarantee frequentist coverage**

- With non-informative priors, coverage typically good
- With strong informative priors, frequentist coverage may differ from nominal
- If frequentist coverage guarantee needed, use frequentist methods

---

## References

### PropCIs Package
- Scherer, R. (2018). *PropCIs: Various Confidence Interval Methods for Proportions*. R package version 0.3-0. https://CRAN.R-project.org/package=PropCIs

### Bayesian Methods
- Box, G. E. P., & Tiao, G. C. (1973). *Bayesian Inference in Statistical Analysis*. Wiley.

- Chen, M. H., & Shao, Q. M. (1999). Monte Carlo estimation of Bayesian credible and HPD intervals. *Journal of Computational and Graphical Statistics*, 8(1), 69-92.

- Gelman, A., Carlin, J. B., Stern, H. S., Dunson, D. B., Vehtari, A., & Rubin, D. B. (2013). *Bayesian Data Analysis* (3rd ed.). CRC Press.

### Beta-Binomial Conjugacy
- Jeffreys, H. (1946). An invariant form for the prior probability in estimation problems. *Proceedings of the Royal Society of London A*, 186(1007), 453-461.

- Robert, C. P. (2007). *The Bayesian Choice* (2nd ed.). Springer.

### Difference of Proportions
- Agresti, A., & Caffo, B. (2000). Simple and effective confidence intervals for proportions and differences of proportions result from adding two successes and two failures. *The American Statistician*, 54(4), 280-288.

- Newcombe, R. G. (1998). Interval estimation for the difference between independent proportions: comparison of eleven methods. *Statistics in Medicine*, 17(8), 873-890.

---

## Summary

The two new Bayesian methods provide:

✅ **Formal Bayesian inference** with explicit prior specification
✅ **Probabilistic interpretation** of results
✅ **Natural handling** of zero counts and extreme proportions
✅ **Flexibility** to incorporate prior information
✅ **Shortest intervals** (Bayes-HPD) for skewed posteriors
✅ **No asymptotic approximations** - exact posterior inference

Use **Bayes-Tail** for general Bayesian analysis with symmetric interpretation.
Use **Bayes-HPD** when posterior is skewed and you want the shortest interval.

---

**Total Methods: 17** (11 classical + 4 zero-correction + 2 Bayesian)

**Package Version**: Updated 2025-12-09
**Based on**: PropCIs R package methods

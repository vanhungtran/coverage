# PropCIs Package Analysis for Coverage Package Enhancement

## Overview

Analysis of the [PropCIs R package](https://cran.r-project.org/web/packages/PropCIs/index.html) to identify additional confidence interval methods for difference of two proportions that could enhance the `coverage` package.

## Current Coverage Package Methods (15 Total)

### Original 11 Methods:
1. Wald
2. Wald-CC (Continuity Correction)
3. Agresti-Caffo
4. Newcombe (Hybrid Score)
5. Miettinen-Nurminen
6. Score
7. Tail-Area Likelihood
8. Exact
9. Arcsine
10. Logit
11. Mee

### Recently Added (4 Methods):
12. Brown-Li Jeffreys (BLJ)
13. Hauck-Anderson (HA)
14. Haldane
15. Jeffreys-Perks (JP)

---

## PropCIs Package Methods Analysis

### Methods for Independent Proportions

#### 1. **wald2ci** - Wald with Agresti-Caffo Adjustment ✓ ALREADY HAVE
- **Status**: Already implemented as "Agresti-Caffo" and "Wald"
- **Description**: Offers both standard Wald and AC-adjusted version
- **Algorithm**:
  - Standard: `p̂ = x/n`
  - AC version: `p̂ = (x+1)/(n+2)`
- **Conclusion**: No action needed

#### 2. **diffscoreci** - Mee 1984 Score Interval ✓ SIMILAR TO EXISTING
- **Status**: Similar to existing "Miettinen-Nurminen" method
- **Description**: Score interval using Mee 1984 with M-N modification
- **Algorithm**: Binary search using score statistic
- **Conclusion**: Already covered by M-N method

#### 3. **diffci.bayes** - Bayesian Tail-Interval ⭐ NEW METHOD
- **Status**: **NEW - Not implemented**
- **Description**: Bayesian credible interval using beta priors with equal-tailed approach
- **Algorithm**:
  - Prior: Beta(a, b) for p1, Beta(c, d) for p2
  - Posterior: Beta(a + x1, b + n1 - x1) and Beta(c + x2, d + n2 - x2)
  - Simulate from posteriors to get difference distribution
  - Extract equal-tailed quantiles (e.g., 2.5% and 97.5% for 95% CI)
- **Advantages**:
  - Formally incorporates prior information
  - Natural handling of zero counts
  - Probabilistic interpretation
  - Can use informative or non-informative priors
- **When to use**: Bayesian analysis, incorporating prior knowledge, regulatory scenarios requiring Bayesian methods
- **Implementation complexity**: Medium (requires numerical integration)

#### 4. **diffci.bayes.hpd** - Bayesian HPD Interval ⭐ NEW METHOD
- **Status**: **NEW - Not implemented**
- **Description**: Highest Posterior Density (HPD) interval for difference
- **Algorithm**:
  - Same posterior as diffci.bayes
  - Find shortest interval containing (1-α)×100% posterior probability
  - HPD constraint: density equal at both endpoints
  - Uses numerical optimization to find optimal bounds
- **Advantages**:
  - Shortest possible Bayesian credible interval
  - Optimal for skewed posteriors
  - More informative than equal-tailed intervals
  - Better for non-symmetric posterior distributions
- **When to use**: Bayesian analysis with asymmetric posteriors, maximizing precision
- **Implementation complexity**: High (requires density evaluation and optimization)

#### 5. **diffpropci.mp** - Mid-P Adjusted Wald ⚠️ MATCHED PAIRS ONLY
- **Status**: For matched pairs (dependent samples)
- **Description**: Adjusted Wald for matched/paired data
- **Conclusion**: Not applicable (coverage package focuses on independent samples)

#### 6. **diffpropci.Wald.mp** - Wald for Matched Pairs ⚠️ MATCHED PAIRS ONLY
- **Status**: For matched pairs (dependent samples)
- **Conclusion**: Not applicable

#### 7. **scoreci.mp** - Tango's Score for Matched Pairs ⚠️ MATCHED PAIRS ONLY
- **Status**: For matched pairs (dependent samples)
- **Conclusion**: Not applicable

---

## Recommended New Methods to Add

### Priority 1: Bayesian Methods (2 new methods)

#### Method 16: Bayesian Tail-Interval (diffci.bayes)
- **Type**: Bayesian equal-tailed credible interval
- **Complexity**: Medium
- **Value**: Provides formal Bayesian inference framework
- **Use cases**:
  - Incorporating prior information
  - Regulatory submissions requiring Bayesian approach
  - Clinical trials with historical data
  - Zero counts with informative priors

#### Method 17: Bayesian HPD Interval (diffci.bayes.hpd)
- **Type**: Bayesian highest posterior density interval
- **Complexity**: High
- **Value**: Shortest credible interval, optimal for asymmetric posteriors
- **Use cases**:
  - Maximizing precision in Bayesian analysis
  - Skewed posterior distributions
  - Reporting most informative interval

---

## Implementation Plan

### Phase 1: Add Bayesian Tail-Interval Method

**Function signature:**
```r
bayes_tail_diff_ci <- function(x1, n1, x2, n2, alpha = 0.05,
                                a1 = 0.5, b1 = 0.5, a2 = 0.5, b2 = 0.5,
                                n_sim = 100000)
```

**Algorithm steps:**
1. Define beta posteriors: Beta(a1 + x1, b1 + n1 - x1) and Beta(a2 + x2, b2 + n2 - x2)
2. Simulate from both posteriors
3. Compute differences
4. Extract α/2 and 1-α/2 quantiles
5. Return credible interval

**Default priors:** Jeffreys prior (a = b = 0.5) - non-informative

### Phase 2: Add Bayesian HPD Interval Method

**Function signature:**
```r
bayes_hpd_diff_ci <- function(x1, n1, x2, n2, alpha = 0.05,
                               a1 = 0.5, b1 = 0.5, a2 = 0.5, b2 = 0.5,
                               n_sim = 100000)
```

**Algorithm steps:**
1. Define beta posteriors (same as tail-interval)
2. Simulate from both posteriors to get difference distribution
3. Sort differences
4. Find shortest interval containing (1-α) probability mass
5. Use sliding window to identify minimum-width interval
6. Return HPD interval

### Phase 3: Update Package Infrastructure

1. **Update `compute_diff_ci()`** in `chapter4_master_implementation.R`
   - Add methods 16-17 to `all_methods` list

2. **Update `method_selections.R`**
   - Add to "bayesian" group
   - Create new "bayesian_hpd" subgroup
   - Update "all" group to include 17 methods

3. **Update vignettes**
   - Add Example for Bayesian methods
   - Show prior sensitivity analysis
   - Compare tail vs HPD intervals

4. **Create documentation**
   - Add BAYESIAN_METHODS.md
   - Reference PropCIs package
   - Explain prior selection
   - Provide prior elicitation guidance

---

## Method Comparison Table

| Method | Package | Type | Zero Handling | Asymmetric | Priors | Complexity |
|--------|---------|------|---------------|------------|--------|------------|
| **Current Methods** | coverage | - | - | - | - | - |
| Brown-Li Jeffreys | coverage | Bayesian-inspired | Excellent | No | Implicit | Low |
| Haldane | coverage | Frequentist | Excellent | No | None | Very Low |
| Jeffreys-Perks | coverage | Bayesian-inspired | Excellent | No | Implicit | Low |
| **New Methods** | PropCIs | - | - | - | - | - |
| Bayesian Tail | PropCIs | Bayesian | Excellent | No | Explicit | Medium |
| Bayesian HPD | PropCIs | Bayesian | Excellent | Yes | Explicit | High |

---

## Benefits of Adding Bayesian Methods

### Scientific Benefits:
1. **Formal prior incorporation**: Can use historical data, expert knowledge
2. **Probabilistic interpretation**: Direct probability statements about parameters
3. **Natural for zero counts**: Beta priors naturally handle boundary cases
4. **Flexible framework**: Can adjust priors based on context

### Practical Benefits:
1. **Regulatory acceptance**: FDA increasingly accepts Bayesian methods
2. **Prior sensitivity**: Can test robustness to prior assumptions
3. **Informative**: HPD provides shortest, most informative intervals
4. **Adaptive**: Can update with new data in sequential trials

### Educational Benefits:
1. **Comparison framework**: Shows frequentist vs Bayesian approaches side-by-side
2. **Complete toolkit**: Package becomes comprehensive reference
3. **Method education**: Demonstrates when each approach is appropriate

---

## Total Methods After Implementation

**Current: 15 methods**
**After adding PropCIs methods: 17 methods**

### Method Categories (17 total):

1. **Frequentist Asymptotic (6)**: Wald, Wald-CC, Agresti-Caffo, Score, Hauck-Anderson, Mee
2. **Hybrid Score-based (2)**: Newcombe, Miettinen-Nurminen
3. **Exact Methods (1)**: Exact
4. **Transformation-based (2)**: Arcsine, Logit
5. **Likelihood-based (1)**: Tail-Area Likelihood
6. **Bayesian-inspired Corrections (3)**: Brown-Li Jeffreys, Haldane, Jeffreys-Perks
7. **Formal Bayesian (2)** ⭐ NEW: Bayesian Tail-Interval, Bayesian HPD

---

## References

### PropCIs Package:
- CRAN: https://cran.r-project.org/web/packages/PropCIs/
- GitHub: https://github.com/shearer/PropCIs/

### Key Papers:
1. Agresti, A., & Caffo, B. (2000). Simple and effective confidence intervals for proportions and differences of proportions result from adding two successes and two failures. *The American Statistician*, 54(4), 280-288.

2. Mee, R. W. (1984). Confidence bounds for the difference between two probabilities. *Biometrics*, 40(4), 1175-1176.

3. Miettinen, O., & Nurminen, M. (1985). Comparative analysis of two rates. *Statistics in Medicine*, 4(2), 213-226.

4. Tango, T. (1998). Equivalence test and confidence interval for the difference in proportions for the paired-sample design. *Statistics in Medicine*, 17(8), 891-908.

### Bayesian Methods:
5. Box, G. E. P., & Tiao, G. C. (1973). *Bayesian Inference in Statistical Analysis*. Addison-Wesley.

6. Chen, M. H., & Shao, Q. M. (1999). Monte Carlo estimation of Bayesian credible and HPD intervals. *Journal of Computational and Graphical Statistics*, 8(1), 69-92.

---

## Implementation Status

- ✅ Analysis complete
- ⏳ Implementation pending user approval
- ⏳ Testing pending
- ⏳ Documentation pending
- ⏳ Vignette update pending

---

**Last Updated:** 2025-12-09
**Analyst:** Coverage Package Enhancement Team

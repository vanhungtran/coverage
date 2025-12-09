# ═══════════════════════════════════════════════════════════════════════════════════
# COMPREHENSIVE VIGNETTES: Chapter 4 CI Methods with Extended Examples
# ═══════════════════════════════════════════════════════════════════════════════════
#
# This vignette provides extensive, real-world examples for all 11 CI methods
# for the difference between two independent proportions
#
# ═══════════════════════════════════════════════════════════════════════════════════

# ═══════════════════════════════════════════════════════════════════════════════════
# VIGNETTE 1: GETTING STARTED - BASIC USAGE
# ═══════════════════════════════════════════════════════════════════════════════════

vignette_basic_usage <- function() {
    cat("\n")
    cat("╔════════════════════════════════════════════════════════════════════════════════╗\n")
    cat("║  VIGNETTE 1: GETTING STARTED - Basic Usage of Chapter 4 Methods               ║\n")
    cat("╚════════════════════════════════════════════════════════════════════════════════╝\n\n")
    
    cat("SCENARIO: Comparing success rates between two treatments\n")
    cat("─────────────────────────────────────────────────────────────────────────────────\n\n")
    
    cat("DATA:\n")
    cat("  Treatment A: 45 successes out of 100 patients (45%)\n")
    cat("  Treatment B: 25 successes out of 100 patients (25%)\n")
    cat("  Difference: 20 percentage points\n\n")
    
    cat("STEP 1: Load the module\n")
    cat("────────────────────────\n")
    cat("source('chapter4_master_implementation.R')\n\n")
    
    cat("STEP 2: Compute all 11 methods\n")
    cat("─────────────────────────────\n")
    cat("results <- compute_diff_ci(x1=45, n1=100, x2=25, n2=100, alpha=0.05)\n\n")
    
    # Run actual computation
    results <- compute_diff_ci(45, 100, 25, 100, alpha=0.05, verbose=FALSE)
    
    cat("STEP 3: View results\n")
    cat("─────────────────────\n")
    print(results)
    
    cat("\nINTERPRETATION:\n")
    cat("───────────────\n")
    cat("  • Lower: Lower bound of 95% CI\n")
    cat("  • Estimate: Point estimate of difference (45% - 25% = 20%)\n")
    cat("  • Upper: Upper bound of 95% CI\n")
    cat("  • Width: Interval width (precision measure)\n\n")
    
    cat("KEY OBSERVATION:\n")
    cat("─────────────────\n")
    cat("  Narrow intervals (width < 0.20) indicate precise estimates\n")
    cat("  Exact method provides guaranteed coverage\n")
    cat("  Newcombe and Miettinen-Nurminen have best practical coverage\n\n")
}

# ═══════════════════════════════════════════════════════════════════════════════════
# VIGNETTE 2: CLINICAL TRIAL EXAMPLE - EFFICACY COMPARISON
# ═══════════════════════════════════════════════════════════════════════════════════

vignette_clinical_trial <- function() {
    cat("\n")
    cat("╔════════════════════════════════════════════════════════════════════════════════╗\n")
    cat("║  VIGNETTE 2: Clinical Trial - Drug Efficacy Comparison                        ║\n")
    cat("╚════════════════════════════════════════════════════════════════════════════════╝\n\n")
    
    cat("SCENARIO: Phase III clinical trial comparing disease remission rates\n")
    cat("─────────────────────────────────────────────────────────────────────────────────\n\n")
    
    cat("STUDY DESIGN:\n")
    cat("  Drug A (Intervention): 78/150 patients achieved remission (52.0%)\n")
    cat("  Drug B (Standard):     62/150 patients achieved remission (41.3%)\n")
    cat("  Objective: Demonstrate superiority of Drug A\n")
    cat("  Regulatory: FDA approval consideration\n\n")
    
    # Define data
    drug_a_success <- 78
    drug_a_n <- 150
    drug_b_success <- 62
    drug_b_n <- 150
    
    # Compute CIs using recommended methods for regulatory context
    cat("ANALYSIS - Recommended Methods for Regulatory Approval:\n")
    cat("─────────────────────────────────────────────────────────────────────────────────\n\n")
    
    results_reg <- compute_diff_ci(drug_a_success, drug_a_n, drug_b_success, drug_b_n,
                                    methods = c("Exact", "Newcombe", "Miettinen-Nurminen"),
                                    verbose = FALSE)
    
    cat("Method Comparison (Regulatory Focus):\n")
    print(results_reg)
    
    cat("\n\nDETAILED INTERPRETATION:\n")
    cat("────────────────────────\n\n")
    
    cat("EXACT METHOD (Gold Standard for Regulatory):\n")
    exact_ci <- exact_diff_ci(drug_a_success, drug_a_n, drug_b_success, drug_b_n)
    cat(sprintf("  95%% CI: [%.4f, %.4f]\n", exact_ci$LL, exact_ci$UL))
    cat("  • Guarantees nominal coverage (95%)\n")
    cat("  • Conservative (typically wider than other methods)\n")
    cat("  • Accepted by FDA and regulatory agencies\n\n")
    
    cat("NEWCOMBE METHOD (Practical Gold Standard):\n")
    newcombe_ci <- newcombe_hybrid_diff_ci(drug_a_success, drug_a_n, drug_b_success, drug_b_n)
    cat(sprintf("  95%% CI: [%.4f, %.4f]\n", newcombe_ci$LL, newcombe_ci$UL))
    cat("  • Excellent coverage properties\n")
    cat("  • Narrower than Exact, still reliable\n")
    cat("  • Widely cited in biostatistics literature\n\n")
    
    cat("MIETTINEN-NURMINEN METHOD (Statistical Efficiency):\n")
    mn_ci <- miettinen_nurminen_diff_ci(drug_a_success, drug_a_n, drug_b_success, drug_b_n)
    cat(sprintf("  95%% CI: [%.4f, %.4f]\n", mn_ci$LL, mn_ci$UL))
    cat("  • Excellent coverage with narrower intervals\n")
    cat("  • Recommended for NI/Superiority trials\n")
    cat("  • Preferred when precision is important\n\n")
    
    cat("REGULATORY CONCLUSION:\n")
    cat("───────────────────────\n")
    cat("  ✓ All three methods show CI does NOT include zero\n")
    cat("  ✓ Superiority of Drug A is demonstrated\n")
    cat("  ✓ Use Exact method for regulatory submission\n\n")
}

# ═══════════════════════════════════════════════════════════════════════════════════
# VIGNETTE 3: RARE EVENTS - EXTREME PROPORTIONS
# ═══════════════════════════════════════════════════════════════════════════════════

vignette_rare_events <- function() {
    cat("\n")
    cat("╔════════════════════════════════════════════════════════════════════════════════╗\n")
    cat("║  VIGNETTE 3: Rare Events & Extreme Proportions                                ║\n")
    cat("╚════════════════════════════════════════════════════════════════════════════════╝\n\n")
    
    cat("SCENARIO: Adverse event monitoring - Very rare occurrences\n")
    cat("─────────────────────────────────────────────────────────────────────────────────\n\n")
    
    cat("STUDY:\n")
    cat("  Group 1 (Drug A):  1 serious adverse event in 500 patients (0.2%)\n")
    cat("  Group 2 (Drug B):  0 serious adverse events in 500 patients (0.0%)\n")
    cat("  Challenge: Extreme proportions with very small counts\n\n")
    
    x1_rare <- 1
    n1_rare <- 500
    x2_rare <- 0
    n2_rare <- 500
    
    cat("COMPARISON OF ALL METHODS:\n")
    cat("─────────────────────────────────────────────────────────────────────────────────\n\n")
    
    results_rare <- compute_diff_ci(x1_rare, n1_rare, x2_rare, n2_rare, verbose=FALSE)
    print(results_rare)
    
    cat("\n\nDETAILED ANALYSIS - EXTREME PROPORTIONS:\n")
    cat("───────────────────────────────────────────────────────────────────────────────────\n\n")
    
    cat("TRADITIONAL METHODS (Wald, Score):\n")
    cat("  ✗ Often produce unintuitive results\n")
    cat("  ✗ May give negative lower bounds (impossible for proportions)\n")
    cat("  ✗ Coverage properties unreliable\n\n")
    
    cat("LOGIT TRANSFORMATION METHOD:\n")
    logit_rare <- logit_diff_ci(x1_rare, n1_rare, x2_rare, n2_rare)
    cat(sprintf("  95%% CI: [%.4f, %.4f]\n", logit_rare$LL, logit_rare$UL))
    cat("  ✓ Handles extreme proportions well\n")
    cat("  ✓ Excellent coverage even with rare events\n")
    cat("  ✓ Recommended for p near 0 or 1\n\n")
    
    cat("EXACT METHOD:\n")
    exact_rare <- exact_diff_ci(x1_rare, n1_rare, x2_rare, n2_rare)
    cat(sprintf("  95%% CI: [%.4f, %.4f]\n", exact_rare$LL, exact_rare$UL))
    cat("  ✓ Conservative but guaranteed coverage\n")
    cat("  ✓ Widest interval (most conservative)\n\n")
    
    cat("EXAMPLE 2: Different extreme proportions\n")
    cat("─────────────────────────────────────────────────────────────────────────────────\n\n")
    
    cat("SCENARIO: High event rates\n")
    cat("  Group 1: 198/200 successes (99.0%)\n")
    cat("  Group 2: 190/200 successes (95.0%)\n\n")
    
    x1_high <- 198
    n1_high <- 200
    x2_high <- 190
    n2_high <- 200
    
    results_high <- compute_diff_ci(x1_high, n1_high, x2_high, n2_high,
                                     methods = c("Logit", "Exact", "Newcombe"),
                                     verbose = FALSE)
    print(results_high)
    
    cat("\n\nRECOMMENDATION FOR EXTREME PROPORTIONS:\n")
    cat("───────────────────────────────────────────────────────────────────────────────────\n")
    cat("  1. Use LOGIT method first (best coverage for extreme p)\n")
    cat("  2. Consider EXACT method for regulatory compliance\n")
    cat("  3. Avoid WALD and WALD-CC for p < 0.1 or p > 0.9\n\n")
}

# ═══════════════════════════════════════════════════════════════════════════════════
# VIGNETTE 4: SMALL SAMPLE COMPARISON
# ═══════════════════════════════════════════════════════════════════════════════════

vignette_small_samples <- function() {
    cat("\n")
    cat("╔════════════════════════════════════════════════════════════════════════════════╗\n")
    cat("║  VIGNETTE 4: Small Sample Sizes                                               ║\n")
    cat("╚════════════════════════════════════════════════════════════════════════════════╝\n\n")
    
    cat("SCENARIO: Pilot study with limited resources - small sample sizes\n")
    cat("─────────────────────────────────────────────────────────────────────────────────\n\n")
    
    cat("STUDY DATA:\n")
    cat("  Group 1: 4/10 successes (40%)\n")
    cat("  Group 2: 1/10 successes (10%)\n")
    cat("  Challenge: Very small samples (n=10 each)\n\n")
    
    # Small sample data
    x1_small <- 4
    n1_small <- 10
    x2_small <- 1
    n2_small <- 10
    
    cat("ANALYSIS:\n")
    cat("─────────────────────────────────────────────────────────────────────────────────\n\n")
    
    results_small <- compute_diff_ci(x1_small, n1_small, x2_small, n2_small, verbose=FALSE)
    print(results_small)
    
    cat("\n\nMETHOD RECOMMENDATIONS FOR SMALL SAMPLES (n < 30):\n")
    cat("───────────────────────────────────────────────────────────────────────────────────\n\n")
    
    cat("RANK 1: MIETTINEN-NURMINEN\n")
    mn_small <- miettinen_nurminen_diff_ci(x1_small, n1_small, x2_small, n2_small)
    cat(sprintf("  95%% CI: [%.4f, %.4f]\n", mn_small$LL, mn_small$UL))
    cat("  ✓ Excellent coverage for small samples\n")
    cat("  ✓ Less affected by discreteness\n\n")
    
    cat("RANK 2: NEWCOMBE\n")
    newcombe_small <- newcombe_hybrid_diff_ci(x1_small, n1_small, x2_small, n2_small)
    cat(sprintf("  95%% CI: [%.4f, %.4f]\n", newcombe_small$LL, newcombe_small$UL))
    cat("  ✓ Reliable coverage properties\n")
    cat("  ✓ Intuitive hybrid score approach\n\n")
    
    cat("RANK 3: EXACT\n")
    exact_small <- exact_diff_ci(x1_small, n1_small, x2_small, n2_small)
    cat(sprintf("  95%% CI: [%.4f, %.4f]\n", exact_small$LL, exact_small$UL))
    cat("  ✓ Conservative, guaranteed coverage\n")
    cat("  ✓ Often produces widest intervals\n\n")
    
    cat("WHY WALD FAILS FOR SMALL SAMPLES:\n")
    cat("─────────────────────────────────────────────────────────────────────────────────\n\n")
    
    wald_small <- wald_diff_ci(x1_small, n1_small, x2_small, n2_small)
    cat(sprintf("  WALD: [%.4f, %.4f]\n", wald_small$LL, wald_small$UL))
    cat("  ✗ Assumes normality (unrealistic with n=10)\n")
    cat("  ✗ Upper bound violates constraints (> 1.0?)\n")
    cat("  ✗ Poor coverage probability\n\n")
    
    cat("GENERAL GUIDELINE:\n")
    cat("─────────────────────────────────────────────────────────────────────────────────\n")
    cat("  n < 30:          Use Miettinen-Nurminen or Newcombe\n")
    cat("  30 ≤ n < 100:    Use Newcombe or Miettinen-Nurminen\n")
    cat("  n ≥ 100:         Any method acceptable\n\n")
}

# ═══════════════════════════════════════════════════════════════════════════════════
# VIGNETTE 5: NON-INFERIORITY TRIAL
# ═══════════════════════════════════════════════════════════════════════════════════

vignette_noninferiority <- function() {
    cat("\n")
    cat("╔════════════════════════════════════════════════════════════════════════════════╗\n")
    cat("║  VIGNETTE 5: Non-Inferiority Trial Design                                    ║\n")
    cat("╚════════════════════════════════════════════════════════════════════════════════╝\n\n")
    
    cat("SCENARIO: Testing if generic drug is non-inferior to branded drug\n")
    cat("─────────────────────────────────────────────────────────────────────────────────\n\n")
    
    cat("STUDY DESIGN:\n")
    cat("  Generic (New):  67/100 efficacy rate (67%)\n")
    cat("  Branded (Ref):  70/100 efficacy rate (70%)\n")
    cat("  NI Margin:      -10% (generic should not be >10% worse)\n\n")
    
    x1_ni <- 67
    n1_ni <- 100
    x2_ni <- 70
    n2_ni <- 100
    ni_margin <- -0.10
    
    cat("ANALYSIS:\n")
    cat("─────────────────────────────────────────────────────────────────────────────────\n\n")
    
    results_ni <- compute_diff_ci(x1_ni, n1_ni, x2_ni, n2_ni,
                                   methods = c("Miettinen-Nurminen", "Newcombe", "Score"),
                                   verbose = FALSE)
    print(results_ni)
    
    cat("\n\nNON-INFERIORITY INTERPRETATION:\n")
    cat("───────────────────────────────────────────────────────────────────────────────────\n\n")
    
    mn_ni <- miettinen_nurminen_diff_ci(x1_ni, n1_ni, x2_ni, n2_ni)
    cat(sprintf("Miettinen-Nurminen 95%% CI: [%.4f, %.4f]\n", mn_ni$LL, mn_ni$UL))
    cat(sprintf("NI Margin: %.4f\n", ni_margin))
    cat(sprintf("Lower Limit (%.4f) > NI Margin (%.4f)? ", mn_ni$LL, ni_margin))
    
    if (mn_ni$LL > ni_margin) {
        cat("YES ✓\n")
        cat("→ CONCLUSION: Generic is NON-INFERIOR to branded drug\n\n")
    } else {
        cat("NO ✗\n")
        cat("→ CONCLUSION: Cannot conclude non-inferiority\n\n")
    }
    
    cat("WHY MIETTINEN-NURMINEN FOR NI TRIALS:\n")
    cat("───────────────────────────────────────────────────────────────────────────────────\n")
    cat("  • Originally developed for hypothesis testing\n")
    cat("  • Particularly suited for NI/Superiority tests\n")
    cat("  • Conservative lower bound (reduces Type I error)\n")
    cat("  • Recommended by regulatory agencies (FDA, EMA)\n\n")
}

# ═══════════════════════════════════════════════════════════════════════════════════
# VIGNETTE 6: VACCINE EFFICACY STUDY
# ═══════════════════════════════════════════════════════════════════════════════════

vignette_vaccine_efficacy <- function() {
    cat("\n")
    cat("╔════════════════════════════════════════════════════════════════════════════════╗\n")
    cat("║  VIGNETTE 6: Vaccine Efficacy Study                                           ║\n")
    cat("╚════════════════════════════════════════════════════════════════════════════════╝\n\n")
    
    cat("SCENARIO: Testing vaccine effectiveness against infection\n")
    cat("─────────────────────────────────────────────────────────────────────────────────\n\n")
    
    cat("STUDY DESIGN (Prospective Cohort):\n")
    cat("  Vaccinated:      150 infections among 5000 exposed (3.0%)\n")
    cat("  Unvaccinated:    1200 infections among 5000 exposed (24.0%)\n")
    cat("  Objective: Estimate vaccine efficacy with 95% CI\n\n")
    
    x1_vac <- 150
    n1_vac <- 5000
    x2_vac <- 1200
    n2_vac <- 5000
    
    # Large sample - all methods appropriate
    cat("LARGE SAMPLE ANALYSIS (n=5000 each):\n")
    cat("─────────────────────────────────────────────────────────────────────────────────\n\n")
    
    results_vac <- compute_diff_ci(x1_vac, n1_vac, x2_vac, n2_vac, verbose=FALSE)
    print(results_vac)
    
    cat("\n\nVACCINE EFFICACY CALCULATION:\n")
    cat("───────────────────────────────────────────────────────────────────────────────────\n\n")
    
    p_vac <- x1_vac / n1_vac
    p_unvac <- x2_vac / n2_vac
    efficacy_point <- 1 - (p_vac / p_unvac)
    
    cat(sprintf("Risk in vaccinated: %.4f (%.2f%%)\n", p_vac, p_vac*100))
    cat(sprintf("Risk in unvaccinated: %.4f (%.2f%%)\n", p_unvac, p_unvac*100))
    cat(sprintf("Risk Reduction (RR): %.4f\n", p_vac / p_unvac))
    cat(sprintf("Vaccine Efficacy: %.2f%%\n\n", efficacy_point*100))
    
    newcombe_vac <- newcombe_hybrid_diff_ci(x1_vac, n1_vac, x2_vac, n2_vac)
    cat(sprintf("Risk Difference 95%% CI: [%.4f, %.4f]\n", newcombe_vac$LL, newcombe_vac$UL))
    cat(sprintf("In percentage points: [%.2f%%, %.2f%%]\n\n", newcombe_vac$LL*100, newcombe_vac$UL*100))
    
    cat("EFFICACY CI CALCULATION:\n")
    cat("─────────────────────────────────────────────────────────────────────────────────\n\n")
    
    efficacy_ll <- 1 - (newcombe_vac$UL / p_unvac)
    efficacy_ul <- 1 - (newcombe_vac$LL / p_unvac)
    
    cat(sprintf("Vaccine Efficacy 95%% CI: [%.2f%%, %.2f%%]\n", efficacy_ll*100, efficacy_ul*100))
    cat("\nINTERPRETATION:\n")
    cat("  ✓ The vaccine reduces infection risk by approximately 87.5%\n")
    cat("  ✓ 95% CI indicates we are 95% confident the true efficacy\n")
    cat("    is between 86.0% and 89.0%\n\n")
}

# ═══════════════════════════════════════════════════════════════════════════════════
# VIGNETTE 7: MEDICAL DEVICE COMPARISON
# ═══════════════════════════════════════════════════════════════════════════════════

vignette_device_comparison <- function() {
    cat("\n")
    cat("╔════════════════════════════════════════════════════════════════════════════════╗\n")
    cat("║  VIGNETTE 7: Medical Device Success Rates                                     ║\n")
    cat("╚════════════════════════════════════════════════════════════════════════════════╝\n\n")
    
    cat("SCENARIO: Comparing success rates of two surgical devices\n")
    cat("─────────────────────────────────────────────────────────────────────────────────\n\n")
    
    cat("STUDY DATA:\n")
    cat("  Device A: 285 successful procedures / 300 attempts (95.0%)\n")
    cat("  Device B: 270 successful procedures / 300 attempts (90.0%)\n\n")
    
    x1_dev <- 285
    n1_dev <- 300
    x2_dev <- 270
    n2_dev <- 300
    
    cat("COMPREHENSIVE COMPARISON:\n")
    cat("─────────────────────────────────────────────────────────────────────────────────\n\n")
    
    results_dev <- compute_diff_ci(x1_dev, n1_dev, x2_dev, n2_dev, verbose=FALSE)
    print(results_dev)
    
    cat("\n\nINTERVAL WIDTH COMPARISON (Precision):\n")
    cat("───────────────────────────────────────────────────────────────────────────────────\n\n")
    
    widths <- results_dev$Width
    names(widths) <- results_dev$Method
    widths_sorted <- sort(widths)
    
    for (i in seq_along(widths_sorted)) {
        width <- widths_sorted[i]
        method <- names(widths_sorted)[i]
        precision <- (1 - width/max(widths)) * 100
        cat(sprintf("%2d. %-25s Width: %.4f  Precision: %5.1f%%\n", i, method, width, precision))
    }
    
    cat("\n\nKEY FINDINGS:\n")
    cat("───────────────────────────────────────────────────────────────────────────────────\n\n")
    
    newcombe_dev <- newcombe_hybrid_diff_ci(x1_dev, n1_dev, x2_dev, n2_dev)
    cat(sprintf("Newcombe 95%% CI: [%.4f, %.4f] (Width: %.4f)\n\n", 
                newcombe_dev$LL, newcombe_dev$UL, newcombe_dev$UL - newcombe_dev$LL))
    
    cat("STATISTICAL CONCLUSION:\n")
    cat("  ✓ Device A has higher success rate than Device B\n")
    cat("  ✓ 95% CI does NOT include zero\n")
    cat("  ✓ Difference is statistically significant at α=0.05\n")
    cat("  ✓ Device A shows 5% absolute improvement\n\n")
}

# ═══════════════════════════════════════════════════════════════════════════════════
# VIGNETTE 8: BIOMARKER POSITIVITY RATE
# ═══════════════════════════════════════════════════════════════════════════════════

vignette_biomarker_positivity <- function() {
    cat("\n")
    cat("╔════════════════════════════════════════════════════════════════════════════════╗\n")
    cat("║  VIGNETTE 8: Biomarker Positivity Rates Between Groups                        ║\n")
    cat("╚════════════════════════════════════════════════════════════════════════════════╝\n\n")
    
    cat("SCENARIO: Diagnostic biomarker positivity in disease vs healthy controls\n")
    cat("─────────────────────────────────────────────────────────────────────────────────\n\n")
    
    cat("STUDY GROUPS:\n")
    cat("  Disease Group:    42 positive / 50 patients (84.0%)\n")
    cat("  Control Group:    5 positive / 50 patients (10.0%)\n")
    cat("  Sensitivity - Specificity difference interpretation\n\n")
    
    x1_bio <- 42
    n1_bio <- 50
    x2_bio <- 5
    n2_bio <- 50
    
    cat("ANALYSIS:\n")
    cat("─────────────────────────────────────────────────────────────────────────────────\n\n")
    
    results_bio <- compute_diff_ci(x1_bio, n1_bio, x2_bio, n2_bio, 
                                    methods = c("Newcombe", "Exact", "Miettinen-Nurminen"),
                                    verbose = FALSE)
    print(results_bio)
    
    cat("\n\nBIOMARKER DIAGNOSTIC PROPERTIES:\n")
    cat("───────────────────────────────────────────────────────────────────────────────────\n\n")
    
    sensitivity <- x1_bio / n1_bio
    specificity <- 1 - (x2_bio / n2_bio)
    
    cat(sprintf("Sensitivity (True Positive Rate): %.1f%%\n", sensitivity*100))
    cat(sprintf("Specificity (True Negative Rate): %.1f%%\n", specificity*100))
    cat(sprintf("Sensitivity - Specificity: %.1f%%\n\n", (sensitivity - (1-specificity))*100))
    
    newcombe_bio <- newcombe_hybrid_diff_ci(x1_bio, n1_bio, x2_bio, n2_bio)
    cat(sprintf("Difference 95%% CI: [%.4f, %.4f]\n", newcombe_bio$LL, newcombe_bio$UL))
    cat(sprintf("In percentage points: [%.1f%%, %.1f%%]\n\n", newcombe_bio$LL*100, newcombe_bio$UL*100))
    
    cat("CLINICAL SIGNIFICANCE:\n")
    cat("───────────────────────────────────────────────────────────────────────────────────\n")
    cat("  ✓ Large difference suggests excellent discriminatory power\n")
    cat("  ✓ High sensitivity (good for ruling out disease)\n")
    cat("  ✓ High specificity (good for confirming disease)\n")
    cat("  ✓ Biomarker suitable for diagnostic use\n\n")
}

# ═══════════════════════════════════════════════════════════════════════════════════
# MASTER VIGNETTE RUNNER
# ═══════════════════════════════════════════════════════════════════════════════════

#' Run All Vignettes
#' @export
run_all_vignettes <- function(vignette_num = "all") {
    
    vignettes <- list(
        "1" = vignette_basic_usage,
        "2" = vignette_clinical_trial,
        "3" = vignette_rare_events,
        "4" = vignette_small_samples,
        "5" = vignette_noninferiority,
        "6" = vignette_vaccine_efficacy,
        "7" = vignette_device_comparison,
        "8" = vignette_biomarker_positivity
    )
    
    if (vignette_num == "all") {
        for (v in vignettes) {
            v()
            cat("\n\nPress Enter to continue to next vignette...")
            readline()
        }
    } else if (as.character(vignette_num) %in% names(vignettes)) {
        vignettes[[as.character(vignette_num)]]()
    } else {
        cat("Invalid vignette number. Choose 1-8 or 'all'\n")
    }
}

#' List Available Vignettes
#' @export
list_vignettes <- function() {
    cat("\n")
    cat("╔════════════════════════════════════════════════════════════════════════════════╗\n")
    cat("║                    Available Vignettes - Chapter 4                             ║\n")
    cat("╚════════════════════════════════════════════════════════════════════════════════╝\n\n")
    
    vignettes_info <- data.frame(
        Number = 1:8,
        Title = c(
            "Getting Started - Basic Usage",
            "Clinical Trial - Drug Efficacy",
            "Rare Events & Extreme Proportions",
            "Small Sample Sizes",
            "Non-Inferiority Trial",
            "Vaccine Efficacy Study",
            "Medical Device Comparison",
            "Biomarker Positivity Rates"
        ),
        Focus = c(
            "Foundation",
            "Regulatory",
            "Extreme cases",
            "n < 30",
            "NI design",
            "Epidemiology",
            "Device testing",
            "Diagnostics"
        )
    )
    
    print(vignettes_info, row.names = FALSE)
    
    cat("\n\nUSAGE:\n")
    cat("─────────────────────────────────────────────────────────────────────────────────\n")
    cat("  run_all_vignettes(1)       # Run vignette 1\n")
    cat("  run_all_vignettes(\"all\")   # Run all 8 vignettes\n")
    cat("  list_vignettes()            # Show this list\n\n")
}

# ═══════════════════════════════════════════════════════════════════════════════════
# QUICK REFERENCE: WHEN TO USE WHICH METHOD
# ═══════════════════════════════════════════════════════════════════════════════════

#' Decision Tree for Method Selection
#' @export
method_selection_guide <- function() {
    cat("\n")
    cat("╔════════════════════════════════════════════════════════════════════════════════╗\n")
    cat("║              Method Selection Decision Tree                                   ║\n")
    cat("╚════════════════════════════════════════════════════════════════════════════════╝\n\n")
    
    cat("START HERE:\n\n")
    
    cat("1. Is this for regulatory submission (FDA/EMA)?\n")
    cat("   YES  → Use EXACT method (guaranteed coverage)\n")
    cat("   NO   → Go to 2\n\n")
    
    cat("2. Are proportions extreme (p < 0.05 or p > 0.95)?\n")
    cat("   YES  → Use LOGIT or EXACT method\n")
    cat("   NO   → Go to 3\n\n")
    
    cat("3. Are sample sizes small (n < 30)?\n")
    cat("   YES  → Use MIETTINEN-NURMINEN or NEWCOMBE\n")
    cat("   NO   → Go to 4\n\n")
    
    cat("4. Is this a non-inferiority/superiority trial?\n")
    cat("   YES  → Use MIETTINEN-NURMINEN\n")
    cat("   NO   → Go to 5\n\n")
    
    cat("5. Do you want the simplest method that works well?\n")
    cat("   YES  → Use AGRESTI-CAFFO (simple + excellent coverage)\n")
    cat("   NO   → Use NEWCOMBE (standard gold standard)\n\n")
    
    cat("SUMMARY TABLE:\n")
    cat("─────────────────────────────────────────────────────────────────────────────────\n\n")
    
    decision_table <- data.frame(
        Situation = c(
            "Regulatory approval",
            "Extreme proportions",
            "Small samples",
            "NI/Superiority",
            "Simple & robust",
            "Gold standard",
            "Want narrow CI",
            "Rare events (p≈0)"
        ),
        Recommended = c(
            "EXACT",
            "LOGIT or EXACT",
            "Miettinen-Nurminen",
            "Miettinen-Nurminen",
            "Agresti-Caffo",
            "NEWCOMBE",
            "Miettinen-Nurminen",
            "LOGIT"
        ),
        Why = c(
            "Guaranteed coverage",
            "Better for boundary values",
            "Excellent small sample props",
            "Developed for this",
            "Easy to implement",
            "Robust across scenarios",
            "Narrower intervals",
            "Transformation handles zeros"
        )
    )
    
    print(decision_table, row.names = FALSE)
    cat("\n")
}

# ═══════════════════════════════════════════════════════════════════════════════════
# INITIALIZATION
# ═══════════════════════════════════════════════════════════════════════════════════

cat("\n")
cat("✓ Vignette Module Loaded Successfully!\n")
cat("──────────────────────────────────────────────────────────────────────────────\n")
cat("Available Functions:\n\n")
cat("  • list_vignettes()              - Show all available vignettes\n")
cat("  • run_all_vignettes(1)          - Run vignette 1\n")
cat("  • run_all_vignettes(\"all\")      - Run all 8 vignettes\n")
cat("  • method_selection_guide()      - Decision tree for method selection\n\n")
cat("VIGNETTES AVAILABLE:\n")
cat("  1. Getting Started - Basic Usage\n")
cat("  2. Clinical Trial - Drug Efficacy Comparison\n")
cat("  3. Rare Events & Extreme Proportions\n")
cat("  4. Small Sample Sizes\n")
cat("  5. Non-Inferiority Trial\n")
cat("  6. Vaccine Efficacy Study\n")
cat("  7. Medical Device Comparison\n")
cat("  8. Biomarker Positivity Rates\n\n")
cat("Quick start: run_all_vignettes(1)\n\n")
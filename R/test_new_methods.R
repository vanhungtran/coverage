# ═══════════════════════════════════════════════════════════════════════════════════
# TEST FILE: New Methods Demonstration
# ═══════════════════════════════════════════════════════════════════════════════════
#
# This file demonstrates the 4 new methods added to the package:
#   1. Brown-Li Jeffreys (BLJ)
#   2. Hauck-Anderson (HA)
#   3. Haldane
#   4. Jeffreys-Perks (JP)
#
# ═══════════════════════════════════════════════════════════════════════════════════

# Source the main implementation
# source("chapter4_master_implementation.R")

#' Test New Methods
#'
#' Demonstrates the 4 new CI methods with various scenarios
#' @export
test_new_methods <- function() {

    cat("\n")
    cat("╔════════════════════════════════════════════════════════════════════════════════╗\n")
    cat("║              Testing New CI Methods (15 Total Methods)                        ║\n")
    cat("╚════════════════════════════════════════════════════════════════════════════════╝\n\n")

    # Test 1: Standard scenario
    cat("TEST 1: Standard Scenario (balanced, moderate proportions)\n")
    cat("─────────────────────────────────────────────────────────────────────────────────\n")
    cat("Group 1: 45/100 successes (45%)\n")
    cat("Group 2: 30/100 successes (30%)\n\n")

    res1 <- compute_diff_ci(45, 100, 30, 100,
                           methods = c("Newcombe", "Brown-Li Jeffreys",
                                      "Hauck-Anderson", "Haldane", "Jeffreys-Perks"),
                           verbose = FALSE)
    print(res1)

    # Test 2: Small samples with zeros
    cat("\n\nTEST 2: Small Samples with Zero Counts\n")
    cat("─────────────────────────────────────────────────────────────────────────────────\n")
    cat("Group 1: 1/10 successes (10%)\n")
    cat("Group 2: 0/10 successes (0%)\n\n")

    res2 <- compute_diff_ci(1, 10, 0, 10,
                           methods = c("Brown-Li Jeffreys", "Hauck-Anderson",
                                      "Haldane", "Jeffreys-Perks", "Logit"),
                           verbose = FALSE)
    print(res2)

    # Test 3: Extreme proportions
    cat("\n\nTEST 3: Extreme Proportions (rare events)\n")
    cat("─────────────────────────────────────────────────────────────────────────────────\n")
    cat("Group 1: 2/500 successes (0.4%)\n")
    cat("Group 2: 0/500 successes (0.0%)\n\n")

    res3 <- compute_diff_ci(2, 500, 0, 500,
                           methods = c("Brown-Li Jeffreys", "Haldane",
                                      "Jeffreys-Perks", "Logit", "Exact"),
                           verbose = FALSE)
    print(res3)

    # Test 4: Compare all 15 methods
    cat("\n\nTEST 4: All 15 Methods Comparison\n")
    cat("─────────────────────────────────────────────────────────────────────────────────\n")
    cat("Group 1: 35/80 successes (43.75%)\n")
    cat("Group 2: 25/80 successes (31.25%)\n\n")

    res4 <- compute_diff_ci(35, 80, 25, 80, methods = "all", verbose = FALSE)
    print(res4)

    # Summary
    cat("\n\n")
    cat("╔════════════════════════════════════════════════════════════════════════════════╗\n")
    cat("║                      New Methods Summary                                      ║\n")
    cat("╚════════════════════════════════════════════════════════════════════════════════╝\n\n")

    cat("1. BROWN-LI JEFFREYS (BLJ):\n")
    cat("   • Bayesian approach with Jeffreys prior\n")
    cat("   • Adds 0.5 to x and 1 to n\n")
    cat("   • Good for zero counts and extreme proportions\n\n")

    cat("2. HAUCK-ANDERSON (HA):\n")
    cat("   • Score-based with continuity correction\n")
    cat("   • Modified variance estimator: adds 0.5/n\n")
    cat("   • Better coverage for extreme proportions\n\n")

    cat("3. HALDANE:\n")
    cat("   • Classic zero-correction method\n")
    cat("   • Adds 0.5 to all cells symmetrically\n")
    cat("   • Simple and effective for zero counts\n\n")

    cat("4. JEFFREYS-PERKS (JP):\n")
    cat("   • Bayesian with Jeffreys-Perks prior\n")
    cat("   • Adds 0.5 to successes only\n")
    cat("   • Conservative approach for sparse data\n\n")

    invisible(list(test1 = res1, test2 = res2, test3 = res3, test4 = res4))
}

#' Compare New Methods with Original Methods
#' @export
compare_new_vs_original <- function() {

    cat("\n")
    cat("╔════════════════════════════════════════════════════════════════════════════════╗\n")
    cat("║              Comparison: New Methods vs Original 11 Methods                   ║\n")
    cat("╚════════════════════════════════════════════════════════════════════════════════╝\n\n")

    # Scenario with challenging data
    cat("Challenging Scenario: x1=3, n1=20, x2=0, n2=20\n")
    cat("─────────────────────────────────────────────────────────────────────────────────\n\n")

    # Original recommended methods
    cat("Original Recommended Methods:\n")
    res_orig <- compute_diff_ci(3, 20, 0, 20,
                               methods = c("Newcombe", "Miettinen-Nurminen", "Exact", "Logit"),
                               verbose = FALSE)
    print(res_orig)

    cat("\n\nNew Bayesian/Zero-Correction Methods:\n")
    res_new <- compute_diff_ci(3, 20, 0, 20,
                              methods = c("Brown-Li Jeffreys", "Hauck-Anderson",
                                         "Haldane", "Jeffreys-Perks"),
                              verbose = FALSE)
    print(res_new)

    cat("\n\nKey Observations:\n")
    cat("─────────────────────────────────────────────────────────────────────────────────\n")
    cat("• New methods handle zero counts naturally\n")
    cat("• Brown-Li Jeffreys provides good balance\n")
    cat("• Haldane is simplest zero-correction\n")
    cat("• Hauck-Anderson adds variance correction\n")
    cat("• All methods avoid undefined estimates\n\n")

    invisible(list(original = res_orig, new = res_new))
}

# Initialize message
cat("\n")
cat("✓ New Methods Test Module Loaded!\n")
cat("──────────────────────────────────────────────────────────────────────────────\n")
cat("Available Functions:\n")
cat("  • test_new_methods()           - Comprehensive test of 4 new methods\n")
cat("  • compare_new_vs_original()    - Compare new vs original methods\n\n")
cat("Quick start: test_new_methods()\n\n")

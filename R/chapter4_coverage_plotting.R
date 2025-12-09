# ═══════════════════════════════════════════════════════════════════════════════════
# COVERAGE PROBABILITY ANALYSIS: Chapter 4 CI Methods
# ═══════════════════════════════════════════════════════════════════════════════════
#
# Functions to compute and visualize coverage probabilities for all 11 CI methods
# Coverage = proportion of simulations where true parameter falls within CI
#
# ═══════════════════════════════════════════════════════════════════════════════════

# ═══════════════════════════════════════════════════════════════════════════════════
# MODULE 1: COVERAGE PROBABILITY SIMULATION
# ═══════════════════════════════════════════════════════════════════════════════════

#' Compute Coverage Probability for a Single Method
#'
#' Compute the empirical coverage probability for a single CI method by
#' simulation. Returns the proportion of simulated datasets where the
#' confidence interval contains the true difference p1 - p2.
#'
#' @param method_func Function to compute CI (e.g., newcombe_hybrid_diff_ci)
#' @param p1_true True proportion in group 1
#' @param p2_true True proportion in group 2
#' @param n1 Sample size group 1
#' @param n2 Sample size group 2
#' @param alpha Significance level (default: 0.05 for 95% CI)
#' @param n_sim Number of simulations (default: 10000)
#'
#' @return Coverage probability (0-1)
#' @export
compute_coverage_single <- function(method_func, p1_true, p2_true, n1, n2, 
                                     alpha = 0.05, n_sim = 10000) {
    
    delta_true <- p1_true - p2_true
    coverage_count <- 0
    
    for (i in 1:n_sim) {
        # Generate binomial data
        x1 <- rbinom(1, n1, p1_true)
        x2 <- rbinom(1, n2, p2_true)
        
        # Compute CI
        tryCatch({
            ci <- method_func(x1, n1, x2, n2, alpha)
            
            # Check if true parameter is in CI
            if (ci$LL <= delta_true && delta_true <= ci$UL) {
                coverage_count <- coverage_count + 1
            }
        }, error = function(e) {
            # Skip simulations with errors
        })
    }
    
    coverage <- coverage_count / n_sim
    return(coverage)
}

#' Compute Coverage for All Methods
#'
#' @param p1_true True proportion in group 1
#' @param p2_true True proportion in group 2
#' @param n1 Sample size group 1
#' @param n2 Sample size group 2
#' @param alpha Significance level
#' @param n_sim Number of simulations
#' @param methods Methods to compute (default: "all")
#' @param verbose Print progress
#'
#' @return Data frame with coverage probabilities
#' @export
compute_coverage_all <- function(p1_true, p2_true, n1, n2, alpha = 0.05,
                                 n_sim = 10000, methods = "all", verbose = TRUE) {
    
    if (verbose) {
        cat("\n")
        cat("╔════════════════════════════════════════════════════════════════════════════════╗\n")
        cat("║  Computing Coverage Probabilities                                            ║\n")
        cat("╚════════════════════════════════════════════════════════════════════════════════╝\n\n")
        cat(sprintf("Parameters: p₁=%.3f, p₂=%.3f, n₁=%d, n₂=%d, α=%.3f\n", 
                    p1_true, p2_true, n1, n2, alpha))
        cat(sprintf("Simulations: %d per method\n", n_sim))
        cat(sprintf("Nominal Coverage Level: %.1f%%\n\n", (1-alpha)*100))
    }
    
    # Define all 17 methods (11 original + 4 corrections + 2 Bayesian)
    all_methods <- list(
        list(name = "Wald", func = wald_diff_ci),
        list(name = "Wald-CC", func = wald_cc_diff_ci),
        list(name = "Agresti-Caffo", func = agresti_caffo_diff_ci),
        list(name = "Newcombe", func = newcombe_hybrid_diff_ci),
        list(name = "Miettinen-Nurminen", func = miettinen_nurminen_diff_ci),
        list(name = "Score", func = score_diff_ci),
        list(name = "Tail-Area Likelihood", func = tail_area_likelihood_diff_ci),
        list(name = "Exact", func = exact_diff_ci),
        list(name = "Arcsine", func = arcsine_diff_ci),
        list(name = "Logit", func = logit_diff_ci),
        list(name = "Mee", func = mee_diff_ci),
        list(name = "Brown-Li Jeffreys", func = blj_diff_ci),
        list(name = "Hauck-Anderson", func = hauck_anderson_diff_ci),
        list(name = "Haldane", func = haldane_diff_ci),
        list(name = "Jeffreys-Perks", func = jeffreys_perks_diff_ci),
        list(name = "Bayes-Tail", func = bayes_tail_diff_ci),
        list(name = "Bayes-HPD", func = bayes_hpd_diff_ci)
    )
    
    # Select methods
    if (methods[1] == "all") {
        selected_methods <- all_methods
    } else {
        selected_methods <- all_methods[which(sapply(all_methods, function(m) m$name) %in% methods)]
    }
    
    # Compute coverage for each method
    results <- data.frame(Method = character(), Coverage = numeric(), 
                         Nominal = numeric(), Difference = numeric(),
                         stringsAsFactors = FALSE)
    
    nominal <- 1 - alpha
    
    for (method in selected_methods) {
        if (verbose) cat(sprintf("Computing: %-25s ", method$name))
        
        coverage <- compute_coverage_single(method$func, p1_true, p2_true, n1, n2, 
                                           alpha, n_sim)
        
        difference <- coverage - nominal
        
        results <- rbind(results, data.frame(
            Method = method$name,
            Coverage = round(coverage, 4),
            Nominal = round(nominal, 4),
            Difference = round(difference, 4),
            stringsAsFactors = FALSE
        ))
        
        if (verbose) cat(sprintf("Coverage: %.2f%% (diff: %+.2f%%)\n", 
                                coverage*100, difference*100))
    }
    
    return(results)
}

# ═══════════════════════════════════════════════════════════════════════════════════
# MODULE 2: COVERAGE VISUALIZATION
# ═══════════════════════════════════════════════════════════════════════════════════

#' Plot Coverage Probabilities - Barplot
#'
#' @param coverage_df Data frame from compute_coverage_all()
#' @param title Plot title
#' @param show_nominal Show nominal coverage line (default: TRUE)
#'
#' @export
plot_coverage_barplot <- function(coverage_df, title = "Coverage Probability by Method", 
                                   show_nominal = TRUE) {
    
    methods <- coverage_df$Method
    coverage <- coverage_df$Coverage
    nominal <- coverage_df$Nominal[1]
    
    # Create bar colors based on proximity to nominal
    colors <- sapply(coverage, function(c) {
        if (abs(c - nominal) < 0.01) "darkgreen"      # Excellent (within 1%)
        else if (abs(c - nominal) < 0.03) "green"     # Good (within 3%)
        else if (abs(c - nominal) < 0.05) "orange"    # Fair (within 5%)
        else "red"                                     # Poor (>5%)
    })
    
    par(mar = c(10, 5, 4, 2))
    
    bp <- barplot(coverage, names.arg = methods, ylim = c(0, 1),
                  col = colors, main = title,
                  ylab = "Coverage Probability",
                  xlab = "", las = 2, cex.names = 0.9)
    
    if (show_nominal) {
        abline(h = nominal, col = "red", lty = 2, lwd = 2)
        legend("topright", 
               c(sprintf("Nominal (%.0f%%)", nominal*100), 
                 "Excellent", "Good", "Fair", "Poor"),
               col = c("red", "darkgreen", "green", "orange", "red"),
               lty = c(2, 1, 1, 1, 1), lwd = c(2, 5, 5, 5, 5))
    }
    
    par(mar = c(5, 4, 4, 2))
}

#' Plot Coverage Across Sample Sizes
#'
#' @param p1_true True proportion in group 1
#' @param p2_true True proportion in group 2
#' @param alpha Significance level
#' @param n_sim Number of simulations per scenario
#' @param methods Methods to plot
#'
#' @export
plot_coverage_by_sample_size <- function(p1_true, p2_true, alpha = 0.05,
                                         n_sim = 5000, methods = "all") {
    
    sample_sizes <- c(10, 20, 50, 100, 200, 500)
    nominal <- 1 - alpha
    
    # Initialize storage
    coverage_matrix <- matrix(NA, nrow = length(sample_sizes), 
                             ncol = length(methods))
    rownames(coverage_matrix) <- paste0("n=", sample_sizes)
    colnames(coverage_matrix) <- methods
    
    cat("\nComputing coverage across sample sizes...\n\n")
    
    for (i in seq_along(sample_sizes)) {
        n <- sample_sizes[i]
        cat(sprintf("Sample size: n=%d... ", n))
        
        cov <- compute_coverage_all(p1_true, p2_true, n, n, alpha, n_sim,
                                    methods = methods, verbose = FALSE)
        
        for (j in seq_along(methods)) {
            coverage_matrix[i, j] <- cov$Coverage[j]
        }
        
        cat("Done\n")
    }
    
    # Plot
    matplot(sample_sizes, coverage_matrix, type = "b", 
            xlab = "Sample Size (per group)",
            ylab = "Coverage Probability",
            main = sprintf("Coverage vs Sample Size (p₁=%.2f, p₂=%.2f)", p1_true, p2_true),
            ylim = c(0.90, 1.0),
            lty = 1:length(methods),
            pch = 1:length(methods),
            col = 1:length(methods))
    
    abline(h = nominal, col = "red", lty = 2, lwd = 2)
    legend("bottomright", colnames(coverage_matrix), 
           lty = 1:length(methods), pch = 1:length(methods),
           col = 1:length(methods))
    
    return(coverage_matrix)
}

#' Plot Coverage Across Proportions
#'
#' @param p2_fixed Fixed proportion for group 2
#' @param n Sample size (per group)
#' @param alpha Significance level
#' @param n_sim Number of simulations per scenario
#' @param methods Methods to plot
#'
#' @export
plot_coverage_by_proportion <- function(p2_fixed = 0.5, n = 100, alpha = 0.05,
                                        n_sim = 5000, methods = "all") {
    
    p1_values <- seq(0.05, 0.95, by = 0.1)
    nominal <- 1 - alpha
    
    # Initialize storage
    coverage_matrix <- matrix(NA, nrow = length(p1_values),
                             ncol = length(methods))
    rownames(coverage_matrix) <- paste0("p₁=", round(p1_values, 2))
    colnames(coverage_matrix) <- methods
    
    cat("\nComputing coverage across proportions...\n\n")
    
    for (i in seq_along(p1_values)) {
        p1 <- p1_values[i]
        cat(sprintf("Proportion: p₁=%.2f... ", p1))
        
        cov <- compute_coverage_all(p1, p2_fixed, n, n, alpha, n_sim,
                                    methods = methods, verbose = FALSE)
        
        for (j in seq_along(methods)) {
            coverage_matrix[i, j] <- cov$Coverage[j]
        }
        
        cat("Done\n")
    }
    
    # Plot
    matplot(p1_values, coverage_matrix, type = "b",
            xlab = "Proportion p₁ (Group 1)",
            ylab = "Coverage Probability",
            main = sprintf("Coverage vs Proportion (p₂=%.2f, n=%d)", p2_fixed, n),
            ylim = c(0.90, 1.0),
            lty = 1:length(methods),
            pch = 1:length(methods),
            col = 1:length(methods))
    
    abline(h = nominal, col = "red", lty = 2, lwd = 2)
    legend("bottomright", colnames(coverage_matrix),
           lty = 1:length(methods), pch = 1:length(methods),
           col = 1:length(methods), cex = 0.8)
    
    return(coverage_matrix)
}

#' Heatmap of Coverage - Methods × Scenarios
#'
#' @param scenarios List of scenarios (each with p1, p2, n)
#' @param methods Methods to compare
#' @param alpha Significance level
#' @param n_sim Simulations per scenario
#'
#' @export
plot_coverage_heatmap <- function(scenarios, methods = "all", alpha = 0.05, n_sim = 5000) {
    
    nominal <- 1 - alpha
    
    # Define default scenarios if not provided
    if (is.null(scenarios)) {
        scenarios <- list(
            "Small n" = list(n1 = 20, n2 = 20, p1 = 0.4, p2 = 0.5),
            "Balanced" = list(n1 = 100, n2 = 100, p1 = 0.4, p2 = 0.5),
            "Large n" = list(n1 = 500, n2 = 500, p1 = 0.4, p2 = 0.5),
            "Extreme" = list(n1 = 100, n2 = 100, p1 = 0.05, p2 = 0.95),
            "Unequal" = list(n1 = 50, n2 = 200, p1 = 0.3, p2 = 0.6)
        )
    }
    
    # Compute coverage for all scenarios
    n_scenarios <- length(scenarios)
    n_methods <- 11
    
    coverage_heatmap <- matrix(NA, nrow = n_methods, ncol = n_scenarios)
    rownames(coverage_heatmap) <- c("Wald", "Wald-CC", "Agresti-Caffo", "Newcombe",
                                    "Miettinen-Nurminen", "Score", "Tail-Area Likelihood",
                                    "Exact", "Arcsine", "Logit", "Mee")
    colnames(coverage_heatmap) <- names(scenarios)
    
    cat("\nComputing coverage heatmap...\n\n")
    
    for (i in seq_along(scenarios)) {
        scenario <- scenarios[[i]]
        scenario_name <- names(scenarios)[i]
        cat(sprintf("Scenario %d/%d: %s... ", i, n_scenarios, scenario_name))
        
        cov <- compute_coverage_all(scenario$p1, scenario$p2, scenario$n1, scenario$n2,
                                    alpha, n_sim, methods = "all", verbose = FALSE)
        
        for (j in 1:n_methods) {
            coverage_heatmap[j, i] <- cov$Coverage[j]
        }
        
        cat("Done\n")
    }
    
    # Create heatmap
    colors <- c("red", "orange", "yellow", "lightgreen", "darkgreen")
    breaks <- c(0.85, 0.90, 0.93, 0.97, 1.00)
    
    heatmap(coverage_heatmap,
            Rowv = NA, Colv = NA,
            col = colors,
            main = "Coverage Probability Heatmap (95% nominal)",
            xlab = "Scenario",
            ylab = "Method",
            scale = "none",
            margins = c(12, 15))
    
    return(coverage_heatmap)
}

# ═══════════════════════════════════════════════════════════════════════════════════
# MODULE 3: DETAILED COVERAGE REPORTS
# ═══════════════════════════════════════════════════════════════════════════════════

#' Print Detailed Coverage Report
#'
#' @param coverage_df Data frame from compute_coverage_all()
#'
#' @export
print_coverage_report <- function(coverage_df) {
    
    cat("\n")
    cat("╔════════════════════════════════════════════════════════════════════════════════╗\n")
    cat("║                     Coverage Probability Report                                ║\n")
    cat("╚════════════════════════════════════════════════════════════════════════════════╝\n\n")
    
    nominal <- coverage_df$Nominal[1]
    
    cat("COVERAGE ANALYSIS:\n")
    cat("─────────────────────────────────────────────────────────────────────────────────\n")
    print(coverage_df)
    
    cat("\n\nSUMMARY:\n")
    cat("─────────────────────────────────────────────────────────────────────────────────\n\n")
    
    # Categorize methods
    excellent <- coverage_df[abs(coverage_df$Difference) < 0.01, ]
    good <- coverage_df[abs(coverage_df$Difference) >= 0.01 & 
                        abs(coverage_df$Difference) < 0.03, ]
    fair <- coverage_df[abs(coverage_df$Difference) >= 0.03 & 
                        abs(coverage_df$Difference) < 0.05, ]
    poor <- coverage_df[abs(coverage_df$Difference) >= 0.05, ]
    
    if (nrow(excellent) > 0) {
        cat("EXCELLENT (within 1%):\n")
        cat(paste0("  • ", paste(excellent$Method, collapse = ", "), "\n\n"))
    }
    
    if (nrow(good) > 0) {
        cat("GOOD (within 3%):\n")
        cat(paste0("  • ", paste(good$Method, collapse = ", "), "\n\n"))
    }
    
    if (nrow(fair) > 0) {
        cat("FAIR (within 5%):\n")
        cat(paste0("  • ", paste(fair$Method, collapse = ", "), "\n\n"))
    }
    
    if (nrow(poor) > 0) {
        cat("POOR (>5% deviation):\n")
        cat(paste0("  • ", paste(poor$Method, collapse = ", "), "\n\n"))
    }
    
    cat("\nRECOMMENDATION:\n")
    cat("─────────────────────────────────────────────────────────────────────────────────\n")
    if (nrow(excellent) > 0) {
        cat(sprintf("Use methods from EXCELLENT or GOOD categories.\n"))
        cat(sprintf("Recommended: %s\n", excellent$Method[1]))
    } else if (nrow(good) > 0) {
        cat(sprintf("Use methods from GOOD category for reliable coverage.\n"))
        cat(sprintf("Recommended: %s\n", good$Method[1]))
    }
    
    cat("\n")
}

# ═══════════════════════════════════════════════════════════════════════════════════
# MODULE 4: QUICK ANALYSIS FUNCTIONS
# ═══════════════════════════════════════════════════════════════════════════════════

#' Quick Coverage Analysis - Fast Approximation
#'
#' Uses 2000 simulations for quick assessment
#'
#' @export
quick_coverage_check <- function(p1, p2, n1, n2, alpha = 0.05) {
    
    cat("\n")
    cat("╔════════════════════════════════════════════════════════════════════════════════╗\n")
    cat("║              Quick Coverage Probability Check (n_sim=2000)                     ║\n")
    cat("╚════════════════════════════════════════════════════════════════════════════════╝\n\n")
    
    results <- compute_coverage_all(p1, p2, n1, n2, alpha, n_sim = 2000,
                                    methods = c("Newcombe", "Miettinen-Nurminen", "Exact"),
                                    verbose = TRUE)
    
    print_coverage_report(results)
    
    invisible(results)
}

#' Comprehensive Coverage Analysis
#'
#' Detailed analysis with multiple visualizations
#'
#' @export
comprehensive_coverage_analysis <- function(p1 = 0.4, p2 = 0.5, n = 100, alpha = 0.05) {
    
    cat("\n")
    cat("╔════════════════════════════════════════════════════════════════════════════════╗\n")
    cat("║         Comprehensive Coverage Probability Analysis                           ║\n")
    cat("╚════════════════════════════════════════════════════════════════════════════════╝\n\n")
    
    # Part 1: Main analysis
    cat("PART 1: Coverage for Given Scenario\n")
    cat("═════════════════════════════════════════════════════════════════════════════════\n\n")
    
    results_main <- compute_coverage_all(p1, p2, n, n, alpha, n_sim = 10000, verbose = TRUE)
    
    print_coverage_report(results_main)
    
    # Part 2: Visualization
    cat("\n\nPART 2: Coverage Barplot\n")
    cat("═════════════════════════════════════════════════════════════════════════════════\n\n")
    
    plot_coverage_barplot(results_main)
    
    cat("\n\nPress Enter to continue...\n")
    readline()
    
    # Part 3: By sample size
    cat("\n\nPART 3: Coverage by Sample Size\n")
    cat("═════════════════════════════════════════════════════════════════════════════════\n\n")
    
    plot_coverage_by_sample_size(p1, p2, alpha, n_sim = 5000,
                                 methods = c("Newcombe", "Miettinen-Nurminen", "Exact"))
    
    cat("\n\nAnalysis Complete!\n\n")
}

# ═══════════════════════════════════════════════════════════════════════════════════
# INITIALIZATION
# ═══════════════════════════════════════════════════════════════════════════════════

cat("\n")
cat("✓ Coverage Probability Module Loaded Successfully!\n")
cat("──────────────────────────────────────────────────────────────────────────────\n")
cat("Available Functions:\n\n")
cat("  SIMULATION & COMPUTATION:\n")
cat("    • compute_coverage_single()     - Coverage for one method\n")
cat("    • compute_coverage_all()        - Coverage for all methods\n\n")
cat("  VISUALIZATION:\n")
cat("    • plot_coverage_barplot()       - Barplot of coverages\n")
cat("    • plot_coverage_by_sample_size()- Line plot across n\n")
cat("    • plot_coverage_by_proportion() - Line plot across p\n")
cat("    • plot_coverage_heatmap()       - Heatmap comparison\n\n")
cat("  REPORTING:\n")
cat("    • print_coverage_report()       - Detailed coverage report\n")
cat("    • quick_coverage_check()        - Quick 3-method analysis\n")
cat("    • comprehensive_coverage_analysis() - Full analysis with plots\n\n")
cat("QUICK START:\n")
cat("  comprehensive_coverage_analysis(p1=0.4, p2=0.5, n=100)\n\n")
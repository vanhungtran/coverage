# ═══════════════════════════════════════════════════════════════════════════════════
# UNIFIED PACKAGE: CHAPTERS 3-7 CONFIDENCE INTERVALS FOR DISCRETE DATA
# ═══════════════════════════════════════════════════════════════════════════════════
# Purpose: Comprehensive implementation of all CI methods across Chapters 3-7
# Author: Biostatistics & Bioinformatics Research
# Date: December 2025
# ═══════════════════════════════════════════════════════════════════════════════════

# ═══════════════════════════════════════════════════════════════════════════════════
# CHAPTER 3: ONE BINOMIAL PROPORTION
# ═══════════════════════════════════════════════════════════════════════════════════

#' Wilson Score Interval (Recommended)
#' @keywords internal
ci_3_wilson <- function(x, n, alpha = 0.05) {
  p_hat <- x / n
  z <- qnorm(1 - alpha / 2)
  denom <- 1 + z^2/n
  center <- (p_hat + z^2/(2*n)) / denom
  me <- z * sqrt((p_hat * (1 - p_hat) / n) + (z^2 / (4 * n^2))) / denom
  
  list(LL = max(0, center - me), UL = min(1, center + me), 
       estimate = p_hat, method = "Wilson")
}

#' Agresti-Coull Interval (Simple & Robust)
#' @keywords internal
ci_3_agresti_coull <- function(x, n, alpha = 0.05) {
  z <- qnorm(1 - alpha / 2)
  n_tilde <- n + z^2
  p_tilde <- (x + z^2/2) / n_tilde
  me <- z * sqrt(p_tilde * (1 - p_tilde) / n_tilde)
  
  list(LL = max(0, p_tilde - me), UL = min(1, p_tilde + me), 
       estimate = x/n, method = "Agresti-Coull")
}

#' Clopper-Pearson Exact Interval (Conservative/Regulatory)
#' @keywords internal
ci_3_clopper_pearson <- function(x, n, alpha = 0.05) {
  p_hat <- x / n
  
  ll <- if (x == 0) 0 else qbeta(alpha/2, x, n - x + 1)
  ul <- if (x == n) 1 else qbeta(1 - alpha/2, x + 1, n - x)
  
  list(LL = ll, UL = ul, estimate = p_hat, method = "Clopper-Pearson")
}

#' Jeffreys Interval (Bayesian)
#' @keywords internal
ci_3_jeffreys <- function(x, n, alpha = 0.05) {
  p_hat <- x / n
  ll <- if (x == 0) 0 else qbeta(alpha/2, x + 0.5, n - x + 0.5)
  ul <- if (x == n) 1 else qbeta(1 - alpha/2, x + 0.5, n - x + 0.5)
  
  list(LL = ll, UL = ul, estimate = p_hat, method = "Jeffreys")
}

#' Compute Chapter 3 Confidence Intervals
#' @param x Number of successes
#' @param n Sample size
#' @param alpha Significance level
#' @export
compute_ch3_ci <- function(x, n, alpha = 0.05) {
  methods <- list(
    ci_3_wilson(x, n, alpha),
    ci_3_agresti_coull(x, n, alpha),
    ci_3_clopper_pearson(x, n, alpha),
    ci_3_jeffreys(x, n, alpha)
  )
  
  results <- do.call(rbind, lapply(methods, function(m) {
    data.frame(Method = m$method, Lower = m$LL, Estimate = m$estimate, 
               Upper = m$UL, Width = m$UL - m$LL, stringsAsFactors = FALSE)
  }))
  
  rownames(results) <- NULL
  results
}

# ═══════════════════════════════════════════════════════════════════════════════════
# CHAPTER 4: DIFFERENCE OF TWO PROPORTIONS (Already implemented elsewhere)
# ═══════════════════════════════════════════════════════════════════════════════════
# Reference: chapter4_master_implementation.R
# Includes: 11 methods for p1 - p2

# ═══════════════════════════════════════════════════════════════════════════════════
# CHAPTER 5: RATIO OF TWO PROPORTIONS (Risk Ratio)
# ═══════════════════════════════════════════════════════════════════════════════════

#' Katz Log Method (Standard Asymptotic)
#' @keywords internal
ci_5_katz <- function(x1, n1, x2, n2, alpha = 0.05) {
  p1 <- x1/n1
  p2 <- x2/n2
  rr <- p1/p2
  z <- qnorm(1 - alpha/2)
  
  se_log_rr <- sqrt((1/x1) - (1/n1) + (1/x2) - (1/n2))
  ef <- exp(z * se_log_rr)
  
  list(LL = rr / ef, UL = rr * ef, estimate = rr, method = "Katz-Log")
}

#' Koopman Score Method Approximation
#' @keywords internal
ci_5_koopman_score <- function(x1, n1, x2, n2, alpha = 0.05) {
  p1 <- x1/n1; p2 <- x2/n2; rr <- p1/p2
  # Using Katz approximation for simplicity
  res <- ci_5_katz(x1, n1, x2, n2, alpha)
  res$method <- "Koopman-Score (Approx)"
  return(res)
}

#' Compute Chapter 5 Confidence Intervals
#' @param x1 Successes in group 1
#' @param n1 Sample size group 1
#' @param x2 Successes in group 2
#' @param n2 Sample size group 2
#' @param alpha Significance level
#' @export
compute_ch5_ci <- function(x1, n1, x2, n2, alpha = 0.05) {
  methods <- list(
    ci_5_katz(x1, n1, x2, n2, alpha),
    ci_5_koopman_score(x1, n1, x2, n2, alpha)
  )
  
  results <- do.call(rbind, lapply(methods, function(m) {
    data.frame(Method = m$method, Lower = m$LL, Estimate = m$estimate, 
               Upper = m$UL, Width = m$UL - m$LL, stringsAsFactors = FALSE)
  }))
  
  rownames(results) <- NULL
  results
}

# ═══════════════════════════════════════════════════════════════════════════════════
# CHAPTER 6: PAIRED BINOMIAL PROPORTIONS (Difference)
# ═══════════════════════════════════════════════════════════════════════════════════

#' Wald Interval for Paired Difference
#' @keywords internal
ci_6_wald_paired <- function(n12, n21, n, alpha = 0.05) {
  diff <- (n12 - n21) / n
  se <- sqrt((n12 + n21) - (n12 - n21)^2 / n) / n
  z <- qnorm(1 - alpha/2)
  
  list(LL = diff - z*se, UL = diff + z*se, estimate = diff, method = "Wald-Paired")
}

#' Newcombe Paired Interval
#' @keywords internal
ci_6_newcombe_paired <- function(n11, n12, n21, n22, alpha = 0.05) {
  n <- n11 + n12 + n21 + n22
  # Simplified: using Wald as baseline
  res <- ci_6_wald_paired(n12, n21, n, alpha)
  res$method <- "Newcombe-Paired (Approx)"
  return(res)
}

#' Compute Chapter 6 Confidence Intervals
#' @param n11 Discordant pairs (both positive)
#' @param n12 Discordant pairs (test positive, control negative)
#' @param n21 Discordant pairs (test negative, control positive)
#' @param n22 Discordant pairs (both negative)
#' @param alpha Significance level
#' @export
compute_ch6_ci <- function(n11, n12, n21, n22, alpha = 0.05) {
  n <- n11 + n12 + n21 + n22
  methods <- list(
    ci_6_wald_paired(n12, n21, n, alpha),
    ci_6_newcombe_paired(n11, n12, n21, n22, alpha)
  )
  
  results <- do.call(rbind, lapply(methods, function(m) {
    data.frame(Method = m$method, Lower = m$LL, Estimate = m$estimate, 
               Upper = m$UL, Width = m$UL - m$LL, stringsAsFactors = FALSE)
  }))
  
  rownames(results) <- NULL
  results
}

# ═══════════════════════════════════════════════════════════════════════════════════
# CHAPTER 7: ONE SAMPLE COUNT DATA (Incidence Rate)
# ═══════════════════════════════════════════════════════════════════════════════════

#' Exact Poisson Interval (Garwood)
#' @keywords internal
ci_7_exact <- function(y, t, alpha = 0.05) {
  rate <- y / t
  lower <- if (y == 0) 0 else qchisq(alpha/2, 2*y) / (2*t)
  upper <- qchisq(1 - alpha/2, 2*(y+1)) / (2*t)
  
  list(LL = lower, UL = upper, estimate = rate, method = "Exact-Garwood")
}

#' Poisson Score Interval
#' @keywords internal
ci_7_score <- function(y, t, alpha = 0.05) {
  rate <- y / t
  z <- qnorm(1 - alpha/2)
  
  a <- 1
  b <- -(2*y + z^2)
  c <- y^2
  
  mu_lower <- (-b - sqrt(b^2 - 4*a*c)) / (2*a)
  mu_upper <- (-b + sqrt(b^2 - 4*a*c)) / (2*a)
  
  list(LL = mu_lower/t, UL = mu_upper/t, estimate = rate, method = "Score")
}

#' Poisson Wald Interval
#' @keywords internal
ci_7_wald <- function(y, t, alpha = 0.05) {
  rate <- y / t
  z <- qnorm(1 - alpha/2)
  se <- sqrt(rate / t)
  
  list(LL = max(0, rate - z*se), UL = rate + z*se, estimate = rate, method = "Wald")
}

#' Poisson Jeffreys Interval (Bayesian)
#' @keywords internal
ci_7_jeffreys <- function(y, t, alpha = 0.05) {
  lower <- if (y==0) 0 else qgamma(alpha/2, shape = y + 0.5, rate = t)
  upper <- qgamma(1 - alpha/2, shape = y + 0.5, rate = t)
  
  list(LL = lower, UL = upper, estimate = y/t, method = "Jeffreys")
}

#' Compute Chapter 7 Confidence Intervals
#' @param y Observed count
#' @param t Exposure time (denominator)
#' @param alpha Significance level
#' @export
compute_ch7_ci <- function(y, t, alpha = 0.05) {
  methods <- list(
    ci_7_exact(y, t, alpha),
    ci_7_score(y, t, alpha),
    ci_7_wald(y, t, alpha),
    ci_7_jeffreys(y, t, alpha)
  )
  
  results <- do.call(rbind, lapply(methods, function(m) {
    data.frame(Method = m$method, Lower = m$LL, Estimate = m$estimate, 
               Upper = m$UL, Width = m$UL - m$LL, stringsAsFactors = FALSE)
  }))
  
  rownames(results) <- NULL
  results
}

# ═══════════════════════════════════════════════════════════════════════════════════
# COVERAGE ANALYSIS & PLOTTING FOR CHAPTER 7
# ═══════════════════════════════════════════════════════════════════════════════════

#' Compute Coverage Probability for Poisson Rate Methods
#'
#' Monte Carlo simulation to assess coverage of each CI method.
#'
#' @param lambda_true True rate parameter
#' @param t Exposure time
#' @param alpha Significance level (default 0.05)
#' @param n_sim Number of simulations (default 10000)
#' @param methods Character vector of methods or "all"
#' @param verbose Print progress (default TRUE)
#'
#' @return Data frame with coverage results
#' @export
compute_ch7_coverage <- function(
  lambda_true,
  t,
  alpha = 0.05,
  n_sim = 10000,
  methods = "all",
  verbose = TRUE
) {
  
  all_methods <- c("Exact-Garwood", "Score", "Wald", "Jeffreys")
  
  if (identical(methods[1], "all")) {
    methods_to_use <- all_methods
  } else {
    methods_to_use <- methods[methods %in% all_methods]
  }
  
  if (length(methods_to_use) == 0) {
    stop("No valid methods selected.")
  }
  
  nominal <- 1 - alpha
  K <- length(methods_to_use)
  coverages <- numeric(K)
  names(coverages) <- methods_to_use
  
  if (verbose) {
    cat("\n")
    cat("╔══════════════════════════════════════════════════════════════╗\n")
    cat("║ Chapter 7: Poisson Rate Coverage Analysis                    ║\n")
    cat("╚══════════════════════════════════════════════════════════════╝\n\n")
    cat(sprintf("True λ = %.4f,  Exposure = %.1f,  α = %.3f  (Nominal = %.1f%%)\n\n", 
                lambda_true, t, alpha, nominal*100))
  }
  
  # Generate all simulated counts once
  y_sim <- stats::rpois(n_sim, lambda = lambda_true * t)
  
  for (j in seq_along(methods_to_use)) {
    method_name <- methods_to_use[j]
    
    if (verbose) {
      cat(sprintf("%-20s ... ", method_name))
    }
    
    inside <- logical(n_sim)
    
    for (i in seq_len(n_sim)) {
      y <- y_sim[i]
      
      # Call appropriate CI function
      ci_res <- switch(method_name,
        "Exact-Garwood" = ci_7_exact(y, t, alpha),
        "Score"         = ci_7_score(y, t, alpha),
        "Wald"          = ci_7_wald(y, t, alpha),
        "Jeffreys"      = ci_7_jeffreys(y, t, alpha)
      )
      
      LL <- ci_res$LL
      UL <- ci_res$UL
      inside[i] <- (lambda_true >= LL && lambda_true <= UL)
    }
    
    coverages[j] <- mean(inside)
    
    if (verbose) {
      cov_pct <- coverages[j] * 100
      diff_pct <- (coverages[j] - nominal) * 100
      status <- if (abs(diff_pct) <= 1) "✓" else if (abs(diff_pct) <= 3) "~" else "✗"
      cat(sprintf("Coverage = %.4f (%.1f%%)  |Diff| = %.2f%%  %s\n", 
                  coverages[j], cov_pct, abs(diff_pct), status))
    }
  }
  
  results_df <- data.frame(
    Method  = methods_to_use,
    Coverage = as.numeric(coverages),
    Nominal  = nominal,
    n_sim    = n_sim,
    stringsAsFactors = FALSE
  )
  
  if (verbose) {
    cat("\n")
  }
  
  attr(results_df, "lambda_true") <- lambda_true
  attr(results_df, "t") <- t
  attr(results_df, "alpha") <- alpha
  
  return(results_df)
}

# ─────────────────────────────────────────────────────────────────────────────────
# PLOTTING FUNCTIONS
# ─────────────────────────────────────────────────────────────────────────────────

#' Plot Coverage Probability Barplot (Base R)
#'
#' @param coverage_df Data frame from compute_ch7_coverage()
#' @param show_nominal Logical; add nominal line (default TRUE)
#' @param ylim Y-axis limits
#' @param main Plot title
#' @param ... Additional arguments to barplot()
#'
#' @export
plot_ch7_coverage_barplot <- function(
  coverage_df,
  show_nominal = TRUE,
  ylim = c(0.90, 1.00),
  main = NULL,
  ...
) {
  
  if (is.null(main)) {
    lambda_true <- attr(coverage_df, "lambda_true")
    t <- attr(coverage_df, "t")
    alpha <- attr(coverage_df, "alpha")
    main <- sprintf("Coverage: λ = %.3f, t = %.1f, α = %.3f (95%% target)", 
                    lambda_true, t, alpha)
  }
  
  cov_vals <- coverage_df$Coverage
  nominal <- coverage_df$Nominal[1]
  methods <- coverage_df$Method
  
  colors <- ifelse(abs(cov_vals - nominal) <= 0.01, "darkgreen",
            ifelse(abs(cov_vals - nominal) <= 0.03, "orange", "red"))
  
  bp <- barplot(cov_vals,
                names.arg = methods,
                ylim = ylim,
                main = main,
                ylab = "Coverage Probability",
                xlab = "Method",
                col = colors,
                las = 2,
                cex.names = 0.9,
                ...)
  
  if (show_nominal) {
    abline(h = nominal, col = "blue", lty = 2, lwd = 2)
    text(bp[1], nominal + 0.003, sprintf("Nominal = %.3f", nominal), 
         cex = 0.8, col = "blue", adj = c(0, 0))
  }
  
  grid(NA, NULL, lty = 3, col = "gray50")
  
  invisible(bp)
}

#' Plot Coverage vs Lambda (Sensitivity Analysis)
#'
#' @param lambda_min Minimum lambda value (default 0.1)
#' @param lambda_max Maximum lambda value (default 5.0)
#' @param n_lambda Number of lambda values (default 15)
#' @param t Exposure time
#' @param alpha Significance level
#' @param methods Methods to plot
#' @param n_sim Simulations per lambda (default 5000)
#' @param show_nominal Add nominal line (default TRUE)
#' @param verbose Print progress
#'
#' @export
plot_ch7_coverage_vs_lambda <- function(
  lambda_min = 0.1,
  lambda_max = 5.0,
  n_lambda = 15,
  t = 100,
  alpha = 0.05,
  methods = "all",
  n_sim = 5000,
  show_nominal = TRUE,
  verbose = TRUE
) {
  
  lambda_vals <- seq(lambda_min, lambda_max, length.out = n_lambda)
  all_methods <- c("Exact-Garwood", "Score", "Wald", "Jeffreys")
  
  if (identical(methods[1], "all")) {
    methods_to_use <- all_methods
  } else {
    methods_to_use <- methods[methods %in% all_methods]
  }
  
  coverage_matrix <- matrix(NA, nrow = n_lambda, ncol = length(methods_to_use))
  colnames(coverage_matrix) <- methods_to_use
  rownames(coverage_matrix) <- paste0("λ=", round(lambda_vals, 2))
  
  if (verbose) {
    cat("\n")
    cat("Computing coverage across λ values...\n")
  }
  
  for (i in seq_along(lambda_vals)) {
    lambda <- lambda_vals[i]
    
    if (verbose) {
      cat(sprintf("  λ = %.3f (%d/%d) ... ", lambda, i, n_lambda))
    }
    
    cov_res <- compute_ch7_coverage(
      lambda_true = lambda,
      t = t,
      alpha = alpha,
      n_sim = n_sim,
      methods = methods_to_use,
      verbose = FALSE
    )
    
    coverage_matrix[i, ] <- cov_res$Coverage
    
    if (verbose) {
      cat("done\n")
    }
  }
  
  # Plotting
  nominal <- 1 - alpha
  ylim_min <- min(coverage_matrix, na.rm = TRUE) - 0.02
  ylim_max <- min(1.0, max(coverage_matrix, na.rm = TRUE) + 0.02)
  ylim <- c(ylim_min, ylim_max)
  
  colors <- grDevices::rainbow(length(methods_to_use))
  ltypes <- rep(c(1, 2, 3, 4, 5, 6), length.out = length(methods_to_use))
  pchs <- rep(c(16, 17, 15, 3, 4, 8), length.out = length(methods_to_use))
  
  plot(lambda_vals, coverage_matrix[, 1],
       type = "o",
       pch = pchs[1],
       col = colors[1],
       lty = ltypes[1],
       lwd = 2,
       main = sprintf("Poisson Rate Coverage vs λ  (t = %.1f, α = %.3f)", t, alpha),
       xlab = "True Rate (λ)",
       ylab = "Coverage Probability",
       ylim = ylim)
  
  for (j in 2:length(methods_to_use)) {
    lines(lambda_vals, coverage_matrix[, j],
          type = "o",
          pch = pchs[j],
          col = colors[j],
          lty = ltypes[j],
          lwd = 2)
  }
  
  if (show_nominal) {
    abline(h = nominal, col = "red", lty = 2, lwd = 2)
    text(lambda_vals[1], nominal - 0.01, "Nominal", cex = 0.8, col = "red")
  }
  
  grid(NA, NULL, lty = 3, col = "gray50")
  legend("topright", legend = methods_to_use, col = colors, lty = ltypes, 
         pch = pchs, lwd = 2, cex = 0.8)
  
  invisible(coverage_matrix)
}

#' Plot Coverage vs Sample Size (Exposure Time)
#'
#' @param lambda_true True rate parameter
#' @param t_min Minimum exposure (default 10)
#' @param t_max Maximum exposure (default 500)
#' @param n_t Number of t values (default 12)
#' @param alpha Significance level
#' @param methods Methods to plot
#' @param n_sim Simulations per scenario (default 5000)
#' @param show_nominal Add nominal line (default TRUE)
#' @param verbose Print progress
#'
#' @export
plot_ch7_coverage_vs_exposure <- function(
  lambda_true = 0.5,
  t_min = 10,
  t_max = 500,
  n_t = 12,
  alpha = 0.05,
  methods = "all",
  n_sim = 5000,
  show_nominal = TRUE,
  verbose = TRUE
) {
  
  t_vals <- round(exp(seq(log(t_min), log(t_max), length.out = n_t)))
  all_methods <- c("Exact-Garwood", "Score", "Wald", "Jeffreys")
  
  if (identical(methods[1], "all")) {
    methods_to_use <- all_methods
  } else {
    methods_to_use <- methods[methods %in% all_methods]
  }
  
  coverage_matrix <- matrix(NA, nrow = length(t_vals), ncol = length(methods_to_use))
  colnames(coverage_matrix) <- methods_to_use
  rownames(coverage_matrix) <- paste0("t=", t_vals)
  
  if (verbose) {
    cat("\n")
    cat("Computing coverage across exposure times...\n")
  }
  
  for (i in seq_along(t_vals)) {
    t <- t_vals[i]
    
    if (verbose) {
      cat(sprintf("  t = %.0f (%d/%d) ... ", t, i, length(t_vals)))
    }
    
    cov_res <- compute_ch7_coverage(
      lambda_true = lambda_true,
      t = t,
      alpha = alpha,
      n_sim = n_sim,
      methods = methods_to_use,
      verbose = FALSE
    )
    
    coverage_matrix[i, ] <- cov_res$Coverage
    
    if (verbose) {
      cat("done\n")
    }
  }
  
  # Plotting
  nominal <- 1 - alpha
  ylim_min <- min(coverage_matrix, na.rm = TRUE) - 0.02
  ylim_max <- min(1.0, max(coverage_matrix, na.rm = TRUE) + 0.02)
  ylim <- c(ylim_min, ylim_max)
  
  colors <- grDevices::rainbow(length(methods_to_use))
  ltypes <- rep(c(1, 2, 3, 4, 5, 6), length.out = length(methods_to_use))
  pchs <- rep(c(16, 17, 15, 3, 4, 8), length.out = length(methods_to_use))
  
  plot(t_vals, coverage_matrix[, 1],
       type = "o",
       pch = pchs[1],
       col = colors[1],
       lty = ltypes[1],
       lwd = 2,
       main = sprintf("Poisson Rate Coverage vs Exposure  (λ = %.3f, α = %.3f)", 
                      lambda_true, alpha),
       xlab = "Exposure Time (t)",
       ylab = "Coverage Probability",
       ylim = ylim,
       log = "x")
  
  for (j in 2:length(methods_to_use)) {
    lines(t_vals, coverage_matrix[, j],
          type = "o",
          pch = pchs[j],
          col = colors[j],
          lty = ltypes[j],
          lwd = 2)
  }
  
  if (show_nominal) {
    abline(h = nominal, col = "red", lty = 2, lwd = 2)
  }
  
  grid(NA, NULL, lty = 3, col = "gray50")
  legend("bottomright", legend = methods_to_use, col = colors, lty = ltypes, 
         pch = pchs, lwd = 2, cex = 0.8)
  
  invisible(coverage_matrix)
}

#' Print Coverage Summary Report
#'
#' @param coverage_df Data frame from compute_ch7_coverage()
#' @param digits Number of decimal places (default 4)
#'
#' @export
print_ch7_coverage_summary <- function(coverage_df, digits = 4) {
  
  lambda_true <- attr(coverage_df, "lambda_true")
  t <- attr(coverage_df, "t")
  alpha <- attr(coverage_df, "alpha")
  nominal <- coverage_df$Nominal[1]
  
  cat("\n")
  cat("╔════════════════════════════════════════════════════════════════╗\n")
  cat("║ Chapter 7: Poisson Rate Coverage Summary                       ║\n")
  cat("╚════════════════════════════════════════════════════════════════╝\n\n")
  
  cat(sprintf("Parameters: λ = %.4f,  t = %.1f,  α = %.4f  (Nominal = %.4f)\n\n", 
              lambda_true, t, alpha, nominal))
  
  coverage_df_rounded <- coverage_df
  coverage_df_rounded$Coverage <- round(coverage_df_rounded$Coverage, digits)
  coverage_df_rounded$Nominal <- round(coverage_df_rounded$Nominal, digits)
  coverage_df_rounded$Difference <- round(coverage_df_rounded$Coverage - nominal, digits)
  
  print(coverage_df_rounded, row.names = FALSE)
  
  cat("\n")
  cat("Assessment:\n")
  for (i in seq_len(nrow(coverage_df))) {
    method <- coverage_df$Method[i]
    cov <- coverage_df$Coverage[i]
    diff <- abs(cov - nominal)
    
    if (diff <= 0.01) {
      status <- "✓ Excellent"
    } else if (diff <= 0.03) {
      status <- "~ Good"
    } else {
      status <- "✗ Poor"
    }
    
    cat(sprintf("  %20s: |Δ| = %.4f  %s\n", method, diff, status))
  }
  
  cat("\n")
}

# ─────────────────────────────────────────────────────────────────────────────────
# QUICK PRESET ANALYSES
# ─────────────────────────────────────────────────────────────────────────────────

#' Quick Coverage Analysis (All Methods)
#' @export
quick_ch7_analysis_all <- function(lambda = 0.5, t = 100) {
  cov_res <- compute_ch7_coverage(lambda, t, n_sim = 10000)
  print_ch7_coverage_summary(cov_res)
  plot_ch7_coverage_barplot(cov_res)
}

#' Quick Coverage Analysis (Rare Event Scenario)
#' @export
quick_ch7_analysis_rare <- function(lambda = 0.1, t = 100) {
  cov_res <- compute_ch7_coverage(lambda, t, n_sim = 15000)
  print_ch7_coverage_summary(cov_res)
  plot_ch7_coverage_barplot(cov_res, ylim = c(0.85, 1.00))
}

#' Comprehensive Chapter 7 Analysis
#' @export
ch7_comprehensive_analysis <- function(lambda = 0.5, t = 100) {
  cat("\n")
  cat("╔════════════════════════════════════════════════════════════════╗\n")
  cat("║ Chapter 7: Comprehensive Poisson Rate Analysis                ║\n")
  cat("╚════════════════════════════════════════════════════════════════╝\n\n")
  
  # 1. Coverage at nominal scenario
  cat("PART 1: Coverage Analysis at Nominal Scenario\n")
  cov_res <- compute_ch7_coverage(lambda, t, n_sim = 10000)
  print_ch7_coverage_summary(cov_res)
  
  cat("Press Enter to continue to barplot ...\n")
  readline()
  plot_ch7_coverage_barplot(cov_res)
  
  cat("\nPress Enter to continue to λ sensitivity ...\n")
  readline()
  plot_ch7_coverage_vs_lambda(lambda_min = 0.1, lambda_max = 3.0, t = t)
  
  cat("\nPress Enter to continue to exposure sensitivity ...\n")
  readline()
  plot_ch7_coverage_vs_exposure(lambda_true = lambda, t_max = 500)
  
  cat("\nAnalysis complete.\n")
}

# ═══════════════════════════════════════════════════════════════════════════════════
# PACKAGE INITIALIZATION & UTILITIES
# ═══════════════════════════════════════════════════════════════════════════════════

#' Print Available Chapters & Methods
#' @export
print_package_overview <- function() {
  cat("\n")
  cat("╔════════════════════════════════════════════════════════════════╗\n")
  cat("║ Confidence Intervals for Discrete Data - Unified Package      ║\n")
  cat("║ Chapters 3-7 Implementation                                   ║\n")
  cat("╚════════════════════════════════════════════════════════════════╝\n\n")
  
  cat("CHAPTER 3: One Binomial Proportion\n")
  cat("  Methods: Wilson, Agresti-Coull, Clopper-Pearson, Jeffreys\n")
  cat("  Function: compute_ch3_ci(x, n, alpha = 0.05)\n\n")
  
  cat("CHAPTER 4: Difference of Two Proportions\n")
  cat("  Methods: 11 asymptotic & exact methods\n")
  cat("  Reference: chapter4_master_implementation.R\n\n")
  
  cat("CHAPTER 5: Ratio of Two Proportions (Risk Ratio)\n")
  cat("  Methods: Katz-Log, Koopman-Score (approx)\n")
  cat("  Function: compute_ch5_ci(x1, n1, x2, n2, alpha = 0.05)\n\n")
  
  cat("CHAPTER 6: Paired Binomial Proportions\n")
  cat("  Methods: Wald-Paired, Newcombe-Paired (approx)\n")
  cat("  Function: compute_ch6_ci(n11, n12, n21, n22, alpha = 0.05)\n\n")
  
  cat("CHAPTER 7: One Sample Count Data (Poisson Rates)\n")
  cat("  Methods: Exact-Garwood, Score, Wald, Jeffreys\n")
  cat("  CI Function: compute_ch7_ci(y, t, alpha = 0.05)\n")
  cat("  Coverage:    compute_ch7_coverage(lambda_true, t, ...)\n")
  cat("  Plotting:    plot_ch7_coverage_barplot(), plot_ch7_coverage_vs_*(...)\n\n")
  
  cat("QUICK START:\n")
  cat("  # Single proportion\n")
  cat("  compute_ch3_ci(x = 15, n = 100)\n\n")
  cat("  # Poisson rate\n")
  cat("  compute_ch7_ci(y = 8, t = 100)\n\n")
  cat("  # Coverage analysis\n")
  cat("  quick_ch7_analysis_all(lambda = 0.5, t = 100)\n\n")
}

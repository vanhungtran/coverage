#' Print summary of CI results
#'
#' Nicely prints a data.frame returned by `compute_diff_ci()` with attributes
#' about the data used to compute the intervals.
#'
#' @param results Data frame returned by `compute_diff_ci()`
#' @export
print_diff_ci_summary <- function(results) {
  if (is.null(results) || nrow(results) == 0) {
    cat("No results to print\n")
    return(invisible(NULL))
  }

  cat("\nDifference of Two Proportions - Confidence Interval Summary\n")
  cat("==========================================================\n\n")

  if (!is.null(attr(results, "x1"))) {
    cat(sprintf("Data: x1 = %s / n1 = %s (p1 = %.4f)\n", attr(results, "x1"), attr(results, "n1"), attr(results, "p1")))
    cat(sprintf("      x2 = %s / n2 = %s (p2 = %.4f)\n", attr(results, "x2"), attr(results, "n2"), attr(results, "p2")))
    cat(sprintf("Observed difference: %.4f\n", attr(results, "delta")))
    cat(sprintf("Confidence level: %.2f\n\n", attr(results, "confidence_level")))
  }

  cat(sprintf("%-20s %-10s %-10s %-10s %-8s\n", "Method", "Lower", "Estimate", "Upper", "Width"))
  cat(rep("-", 64), "\n", sep = "")
  for (i in seq_len(nrow(results))) {
    cat(sprintf("%-20s %10.4f %10.4f %10.4f %8.4f\n",
                results$Method[i], results$Lower[i], results$Estimate[i], results$Upper[i], results$Width[i]))
  }
  cat(rep("-", 64), "\n", sep = "")
  invisible(results)
}


#' Plot comparison of CI widths and point estimates
#'
#' Simple horizontal interval plot for the results from `compute_diff_ci()`.
#'
#' @param results Data frame returned by `compute_diff_ci()`
#' @export
plot_diff_ci_comparison <- function(results) {
  if (is.null(results) || nrow(results) == 0) stop("No results to plot")

  methods <- results$Method
  lower <- results$Lower
  upper <- results$Upper
  estimate <- results$Estimate

  y_pos <- seq_along(methods)
  op <- par(no.readonly = TRUE)
  on.exit(par(op))

  plot(NULL, xlim = c(min(lower, na.rm = TRUE) - 0.05, max(upper, na.rm = TRUE) + 0.05),
       ylim = c(0.5, length(methods) + 0.5), xaxt = 's', yaxt = 'n', xlab = "Difference (p1 - p2)", ylab = "",
       main = "Comparison of Confidence Intervals for Difference of Proportions")
  axis(2, at = y_pos, labels = methods, las = 2)
  abline(v = 0, col = "gray", lty = 2)

  for (i in seq_along(methods)) {
    lines(c(lower[i], upper[i]), c(y_pos[i], y_pos[i]), lwd = 3)
    points(estimate[i], y_pos[i], pch = 19)
  }

  invisible(NULL)
}

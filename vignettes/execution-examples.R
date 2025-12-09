# ==================================================================================
# EXECUTION EXAMPLES (uncomment to run)
# ==================================================================================

if (TRUE) {  # Set to TRUE to run examples

    # Print guide
    print_coverage_guide()

    # Fast comparison (recommended for exploration)
    plot_coverage_comparison(n1 = 20, n2 = 20, p2_fixed = 0.3,
                            alpha = 0.05, n_p1 = 50, n_sim = 0)

    # All methods comparison
    plot_coverage_all_methods(n1 = 20, n2 = 20, p2_fixed = 0.3,
                             n_p1 = 50, n_sim = 0)

    # Multi-panel for different p2 values
    plot_coverage_multi_panel(n1 = 50, n2 = 50,
                             p2_values = c(0.2, 0.5, 0.8),
                             n_sim = 0)

    # Examples showing legend tuning options
    coverage_df <- compute_coverage_vs_p1(p2_fixed = 0.3, n = 20,
                                         p1_min = 0.05, p1_max = 0.95,
                                         p1_steps = 10, n_sim = 0,
                                         methods = c('methodA','methodB'), verbose = FALSE)

    # Default plotting
    plot_coverage_vs_p1(coverage_df)

    # Increase legend margin
    plot_coverage_vs_p1(coverage_df, extra_legend_margin_in = 0.5)

    # Separate legend panel (base plotting)
    plot_coverage_vs_p1(coverage_df, use_ggplot = FALSE, legend_separate_panel = TRUE, extra_legend_margin_in = 0.6)

        # Example: specify per-method aesthetics via `method_aes`
        #
        # Brief: `method_aes` is a named list where each name matches a method
        # (the column names in `coverage_df`). Each entry is a list providing one
        # or more of: `color` (or `col`), `lty`/`ltype`, and `pch` (point symbol).
        #
        # Tips:
        # - When `use_ggplot = TRUE` the plot will show a single combined legend
        #   (line + point) for each method; if the legend is clipped increase
        #   `extra_legend_margin_in` (e.g. 0.4 or 0.8) or set
        #   `legend_separate_panel = TRUE` (ggplot needs `cowplot` or `gridExtra`).
        # - For base plotting the same `method_aes` mapping is used and the
        #   function will estimate the legend width and enlarge the outer margin.
        #
        method_aes <- list(
            methodA = list(color = '#1f78b4', lty = 'solid', pch = 16),
            methodB = list(color = '#e31a1c', lty = 'dashed', pch = 17)
        )

        # ggplot version (preferred)
        plot_coverage_vs_p1(coverage_df, use_ggplot = TRUE, method_aes = method_aes, extra_legend_margin_in = 0.2)

        # base plotting version (uses same method_aes mapping)
        plot_coverage_vs_p1(coverage_df, use_ggplot = FALSE, method_aes = method_aes, extra_legend_margin_in = 0.4)
}


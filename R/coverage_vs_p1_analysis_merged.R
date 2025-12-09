# ═══════════════════════════════════════════════════════════════════════════════════
# COMPREHENSIVE COVERAGE vs P1 ANALYSIS MODULE
# ═══════════════════════════════════════════════════════════════════════════════════
#
# Complete module for analyzing how coverage changes with p1 (first proportion)
# Includes basic analysis, advanced features, and recommendation engine
#
# ═══════════════════════════════════════════════════════════════════════════════════

# ═══════════════════════════════════════════════════════════════════════════════════
# SECTION 1: CORE COVERAGE vs P1 ANALYSIS
# ═══════════════════════════════════════════════════════════════════════════════════

# Declare variables used in ggplot long dataframe to avoid R CMD check notes
if (getRversion() >= "2.15.1") {
    utils::globalVariables(c("p1", "coverage", "method"))
}

#' Compute Coverage for Range of P1 Values
#'
#' Test how coverage changes as p1 varies (p2 and n fixed)
#'
#' @param p2_fixed Fixed proportion in group 2
#' @param n Sample size (per group)
#' @param p1_min Minimum p1 value (default: 0.05)
#' @param p1_max Maximum p1 value (default: 0.95)
#' @param p1_steps Number of p1 values to test (default: 10)
#' @param alpha Significance level
#' @param n_sim Simulations per p1 value
#' @param methods Methods to analyze
#' @param verbose Print progress
#'
#' @return Data frame with coverage by p1
#' @export
compute_coverage_vs_p1 <- function(
    p2_fixed = 0.5,
    n = 100,
    p1_min = 0.05,
    p1_max = 0.95,
    p1_steps = 10,
    alpha = 0.05,
    n_sim = 5000,
    methods = "recommended",
    verbose = TRUE
) {
    
    if (verbose) {
        cat("\n")
        cat("╔════════════════════════════════════════════════════════════════════════════════╗\n")
        cat("║              Computing Coverage vs P1 (p2 fixed)                              ║\n")
        cat("╚════════════════════════════════════════════════════════════════════════════════╝\n\n")
        
        cat(sprintf("Parameters:\n"))
        cat(sprintf("  p2 (fixed):     %.2f\n", p2_fixed))
        cat(sprintf("  n (per group):  %d\n", n))
        cat(sprintf("  p1 range:       %.2f - %.2f (%d steps)\n", p1_min, p1_max, p1_steps))
        cat(sprintf("  Simulations:    %d per p1 value\n\n", n_sim))
    }
    
    # Parse methods
    if (is.character(methods) && length(methods) == 1 && 
        methods %in% c("all", "recommended", "top3", "asymptotic", "exact",
                       "transformation", "hybrid", "simple", "regulatory", "extremes")) {
        selections <- get_method_selections()
        methods_to_use <- selections[[methods]]
    } else {
        methods_to_use <- methods
    }
    
    # Create p1 sequence
    p1_values <- seq(p1_min, p1_max, length.out = p1_steps)
    
    # Initialize results storage
    n_methods <- length(methods_to_use)
    coverage_matrix <- matrix(NA, nrow = p1_steps, ncol = n_methods)
    rownames(coverage_matrix) <- paste0("p1=", round(p1_values, 3))
    colnames(coverage_matrix) <- methods_to_use
    
    # Compute coverage for each p1 value
    for (i in seq_along(p1_values)) {
        p1 <- p1_values[i]
        
        if (verbose) {
            cat(sprintf("p1 = %.3f (step %d/%d)... ", p1, i, p1_steps))
        }
        
        # Compute coverage for all methods
        cov_results <- compute_coverage_all(
            p1_true = p1,
            p2_true = p2_fixed,
            n1 = n,
            n2 = n,
            alpha = alpha,
            n_sim = n_sim,
            methods = methods_to_use,
            verbose = FALSE
        )
        
        # Store results
        coverage_matrix[i, ] <- cov_results$Coverage
        
        if (verbose) cat("Done\n")
    }
    
    # Create result data frame
    results_df <- data.frame(
        p1 = p1_values,
        coverage_matrix,
        check.names = FALSE
    )
    
    return(results_df)
}

#' Plot Coverage vs P1
#'
#' Visualize how coverage changes with p1
#'
#' @param coverage_df Data frame from compute_coverage_vs_p1()
#' @param p2_fixed Fixed p2 value (for title)
#' @param n Sample size (for title)
#' @param show_nominal Show nominal coverage line
#' @param ylim_margin Numeric margin added to ymin/ymax (default 0.02)
#' @param legend_outside Logical; place legend outside plot on the right (default TRUE)
#' @param legend_inset Numeric vector length 2; inset passed to `legend()` when outside
#'
#' @param extra_legend_margin_in Numeric extra right margin (in inches) added to measured legend width (default 0.2)
#' @param gg_legend_x Numeric x coordinate (normalized) for ggplot legend when placed outside (default 1.02)
#' @param legend_separate_panel Logical; render legend in a separate panel when TRUE (attempts to use `cowplot` or `gridExtra`) 
#' @examples
#' coverage_df <- data.frame(
#'   p1 = seq(0.05, 0.95, length.out = 10),
#'   methodA = runif(10, 0.92, 0.98),
#'   methodB = runif(10, 0.91, 0.99)
#' )
#' plot_coverage_vs_p1(coverage_df)
#'
#' @param method_aes Optional named list mapping method -> aesthetics list (fields: `color`, `lty` or `ltype`, `pch`).
#' @export
plot_coverage_vs_p1 <- function(
    coverage_df,
    p2_fixed = 0.5,
    n = 100,
    show_nominal = TRUE,
    ylim_margin = 0.02,
    legend_outside = TRUE,
    legend_inset = c(-0.02, 0),
    use_ggplot = TRUE,
    gg_legend_outside = TRUE,
    gg_legend_x = 1.02,
    legend_separate_panel = FALSE,
    extra_legend_margin_in = 0.2
    , method_aes = NULL
) {
    
    p1_values <- coverage_df$p1
    methods <- colnames(coverage_df)[-1]  # Exclude p1 column

    # Validate method_aes early: ensure it's a named list matching `methods` if provided
    if (!is.null(method_aes)) {
        if (!is.list(method_aes)) {
            warning("`method_aes` should be a named list; ignoring invalid value.")
            method_aes <- NULL
        } else {
            ma_names <- names(method_aes)
            if (is.null(ma_names) || any(ma_names == "")) {
                warning("`method_aes` should be a named list where names match method names; unnamed entries will be ignored.")
            } else {
                unknowns <- setdiff(ma_names, methods)
                if (length(unknowns) > 0) {
                    warning(sprintf("`method_aes` contains names not present in data methods: %s. These entries will be ignored.", paste(unknowns, collapse = ", ")))
                }
            }
        }
    }
    
    nominal <- 0.95
    
    # Extract coverage data
    coverage_data <- coverage_df[, -1]

    # Compute dynamic y-limits (used by ggplot branch and base plotting)
    coverage_vals <- as.numeric(as.matrix(coverage_data))
    ymin <- min(coverage_vals, na.rm = TRUE)
    ymax <- max(coverage_vals, na.rm = TRUE)
    lower_lim <- max(0, ymin - ylim_margin)
    upper_lim <- min(1, ymax + ylim_margin)
    if ((upper_lim - lower_lim) < 0.05) {
        mid <- (upper_lim + lower_lim) / 2
        lower_lim <- max(0, mid - 0.025)
        upper_lim <- min(1, mid + 0.025)
    }

    # If requested, use ggplot2 for plotting (places legend outside reliably)
    if (isTRUE(use_ggplot)) {
        if (!requireNamespace("ggplot2", quietly = TRUE)) {
            warning("ggplot2 not installed; falling back to base plotting")
        } else {
            # reshape to long format
            long_df <- data.frame(p1 = rep(coverage_df$p1, times = ncol(coverage_data)),
                                  method = rep(colnames(coverage_data), each = nrow(coverage_data)),
                                  coverage = as.numeric(as.matrix(coverage_data)))

            # define consistent line types, point shapes, and colors for methods
            unique_methods <- unique(as.character(long_df$method))
            # default palettes
            default_linetypes <- rep(c("solid", "dashed", "dotted", "dotdash", "longdash", "twodash"), length.out = length(unique_methods))
            default_shapes <- rep(c(16, 17, 15, 3, 4, 8, 1, 2), length.out = length(unique_methods))
            default_colors <- grDevices::rainbow(length(unique_methods))

            # allow user to pass a named list `method_aes` mapping method -> list(color=..., lty=..., pch=..., shape=...)
            # example: list(A = list(color='blue', lty=1, pch=16), B = list(color='red'))
            if (!is.null(method_aes) && is.list(method_aes)) {
                # build vectors from method_aes with fallbacks to defaults
                color_set <- vapply(unique_methods, function(m) {
                    ma <- method_aes[[m]]
                    if (!is.null(ma) && (!is.null(ma$color) || !is.null(ma$col))) {
                        if (!is.null(ma$color)) ma$color else ma$col
                    } else default_colors[which(unique_methods == m)]
                }, FUN.VALUE = "")
                linetype_set <- vapply(unique_methods, function(m) {
                    ma <- method_aes[[m]]
                    if (!is.null(ma) && (!is.null(ma$lty) || !is.null(ma$ltype) || !is.null(ma$ltype))) {
                        if (!is.null(ma$lty)) ma$lty else if (!is.null(ma$ltype)) ma$ltype else default_linetypes[which(unique_methods == m)]
                    } else default_linetypes[which(unique_methods == m)]
                }, FUN.VALUE = "")
                shape_set <- vapply(unique_methods, function(m) {
                    ma <- method_aes[[m]]
                    if (!is.null(ma) && !is.null(ma$pch)) ma$pch else default_shapes[which(unique_methods == m)]
                }, FUN.VALUE = 0)
            } else {
                color_set <- default_colors
                linetype_set <- default_linetypes
                shape_set <- default_shapes
            }

            linetype_map <- stats::setNames(linetype_set, unique_methods)
            shape_map <- stats::setNames(shape_set, unique_methods)
            color_map <- stats::setNames(color_set, unique_methods)

            # map linetype, shape and color to the same "Method" legend and
            # use a single legend by driving the color guide with override.aes
            p <- ggplot2::ggplot(long_df, ggplot2::aes(x = p1, y = coverage, color = method, group = method,
                                                      linetype = method, shape = method)) +
                ggplot2::geom_line() +
                ggplot2::geom_point() +
                ggplot2::labs(title = sprintf("Coverage vs P1 (p2=%.2f, n=%d)", p2_fixed, n),
                              x = "P1 (Proportion in Group 1)", y = "Coverage Probability", color = "Method") +
                ggplot2::scale_y_continuous(limits = c(lower_lim <- max(0, min(as.numeric(as.matrix(coverage_data)), na.rm = TRUE) - ylim_margin),
                                                      upper_lim <- min(1, max(as.numeric(as.matrix(coverage_data)), na.rm = TRUE) + ylim_margin))) +
                ggplot2::theme_minimal() +
                ggplot2::scale_color_manual(values = color_map, name = "Method") +
                ggplot2::scale_linetype_manual(values = linetype_map, name = "Method", guide = "none") +
                ggplot2::scale_shape_manual(values = shape_map, name = "Method", guide = "none") +
                ggplot2::guides(color = ggplot2::guide_legend(override.aes = list(linetype = linetype_set, shape = shape_set)))

            if (isTRUE(gg_legend_outside)) {
                # Measure legend grob width and expand right margin (in inches)
                measured_legend_in <- tryCatch({
                    g <- ggplot2::ggplotGrob(p + ggplot2::theme(legend.position = "right"))
                    idx <- which(g$layout$name == "guide-box")
                    if (length(idx) == 0) NA_real_ else {
                        guide <- g$grobs[[idx]]
                        w <- sum(guide$widths)
                        grid::convertWidth(w, "inches", valueOnly = TRUE)
                    }
                }, error = function(e) NA_real_)

                # fallback if measurement failed: estimate from text width + symbol + title
                if (is.na(measured_legend_in) || !is.finite(measured_legend_in) || measured_legend_in <= 0) {
                    # compute using base strwidth (inches) with the same cex used for legend
                    cex_leg <- 0.8
                    legend_text_w <- tryCatch(max(strwidth(as.character(unique(long_df$method)), units = "inches", cex = cex_leg), na.rm = TRUE), error = function(e) NA_real_)
                    title_w <- tryCatch(strwidth("Method", units = "inches", cex = cex_leg), error = function(e) NA_real_)
                    if (is.na(legend_text_w) || !is.finite(legend_text_w)) legend_text_w <- 0.9
                    if (is.na(title_w) || !is.finite(title_w)) title_w <- 0.5
                    sym_w <- tryCatch({ w <- strwidth("\u25CF", units = "inches", cex = cex_leg); if (is.na(w) || w <= 0) 0.25 else w * 1.2 }, error = function(e) 0.25)
                    pad_w <- 0.08
                    measured_legend_in <- max(legend_text_w, title_w) + sym_w + pad_w
                }

                # add a small padding plus any user-provided extra margin
                req_right_in <- measured_legend_in + extra_legend_margin_in

                if (isTRUE(legend_separate_panel)) {
                    # Try to render legend in a separate panel using cowplot or gridExtra
                    success <- FALSE
                    try({
                        if (requireNamespace("cowplot", quietly = TRUE)) {
                            g_no_leg <- ggplot2::ggplotGrob(p + ggplot2::theme(legend.position = "none"))
                            g_leg <- ggplot2::ggplotGrob(p + ggplot2::theme(legend.position = "right"))
                            idx2 <- which(g_leg$layout$name == "guide-box")
                            if (length(idx2) > 0) {
                                guide <- g_leg$grobs[[idx2]]
                                cowplot::plot_grid(grid::grid.draw(g_no_leg), grid::grid.draw(guide), ncol = 2, rel_widths = c(1, req_right_in))
                                success <- TRUE
                            }
                        }
                    }, silent = TRUE)

                    if (!isTRUE(success) && requireNamespace("gridExtra", quietly = TRUE)) {
                        g_no_leg <- ggplot2::ggplotGrob(p + ggplot2::theme(legend.position = "none"))
                        g_leg <- ggplot2::ggplotGrob(p + ggplot2::theme(legend.position = "right"))
                        idx2 <- which(g_leg$layout$name == "guide-box")
                        if (length(idx2) > 0) {
                            guide <- g_leg$grobs[[idx2]]
                            gridExtra::grid.arrange(g_no_leg, guide, ncol = 2, widths = grid::unit(c(1, req_right_in), c("null", "inches")))
                            success <- TRUE
                        }
                    }

                    if (!isTRUE(success)) {
                        # fallback: place legend slightly outside using gg_legend_x
                        p <- p + ggplot2::theme(plot.margin = grid::unit(c(0.5, req_right_in, 0.5, 0.5), "inches"),
                                               legend.position = c(gg_legend_x, 0.5),
                                               legend.justification = c(0, 0.5))
                    } else {
                        return(invisible(coverage_data))
                    }
                } else {
                    p <- p + ggplot2::theme(plot.margin = grid::unit(c(0.5, req_right_in, 0.5, 0.5), "inches"),
                                           legend.position = c(gg_legend_x, 0.5),
                                           legend.justification = c(0, 0.5))
                }
            } else {
                p <- p + ggplot2::theme(legend.position = "right")
            }

            print(p)
            return(invisible(coverage_data))
        }
    }
    
    # Create line plot with extra right margin so legend can be placed outside
    old_par <- par(no.readonly = TRUE)
    on.exit(par(old_par))
    # keep a moderate inner right margin; outer margin (oma) will be computed
    par(mar = c(5, 4, 4, 4))
    # Compute legend width (inches) and convert to outer margin lines so the
    # legend fits exactly in RStudio plot pane and file devices (png/pdf).
    legend_total_w_in <- 0
    if (length(methods) > 0) {
        # Avoid opening a separate device while knitting HTML (prevents
        # graphics from being redirected). Prefer a text-based fallback
        # during knitr HTML rendering.
        use_measurement <- TRUE
        if (requireNamespace("knitr", quietly = TRUE)) {
            if (isTRUE(knitr::is_html_output())) {
                use_measurement <- FALSE
            }
        }

        measured <- NA
        if (isTRUE(use_measurement)) {
            # first try a precise measurement by drawing the legend to a temporary
            # off-screen PNG device using plot=FALSE to get the legend box
            measured <- tryCatch({
                tmpfile <- tempfile(fileext = ".png")
                png(tmpfile, width = 800, height = 600, res = 96)
                # save and restore par locally
                local_op <- par(no.readonly = TRUE)
                on.exit(par(local_op), add = TRUE)
                par(mar = c(0,0,0,0))
                plot.new()
                plot.window(xlim = c(0,1), ylim = c(0,1))
                lg <- suppressWarnings(legend("topright", legend = methods, cex = 0.8, bty = "n", plot = FALSE))
                if (!is.null(lg$rect)) {
                    rect <- lg$rect
                    # rect: xleft, xright, ybottom, ytop in user coords
                    width_usr <- rect[2] - rect[1]
                    width_in <- grconvertX(width_usr, from = "user", to = "inches")
                } else {
                    width_in <- NA
                }
                # close the temporary device immediately so subsequent plotting
                # in the function goes to the interactive device as expected
                try(dev.off(), silent = TRUE)
                width_in
            }, error = function(e) {
                # ensure any opened device is closed on error
                try(dev.off(), silent = TRUE)
                NA
            })
        }

        if (!is.na(measured) && is.finite(measured) && measured > 0) {
            legend_total_w_in <- measured
            } else {
            # fallback: estimate using text width + symbol width + title width, with same cex
            cex_leg <- 0.8
            legend_text_w <- tryCatch(max(strwidth(methods, units = "inches", cex = cex_leg), na.rm = TRUE), error = function(e) NA_real_)
            title_w <- tryCatch(strwidth("Method", units = "inches", cex = cex_leg), error = function(e) NA_real_)
            if (is.na(legend_text_w) || !is.finite(legend_text_w)) legend_text_w <- 0.9
            if (is.na(title_w) || !is.finite(title_w)) title_w <- 0.5
            sym_w <- tryCatch({
                w <- strwidth("\u25CF", units = "inches", cex = cex_leg)
                if (is.na(w) || w <= 0) 0.25 else w * 1.2
            }, error = function(e) 0.25)
            pad_w <- 0.08
            legend_total_w_in <- max(legend_text_w, title_w) + sym_w + pad_w
        }
    }

    # Add any extra margin the user requested (in inches)
    if (!is.na(extra_legend_margin_in) && is.finite(extra_legend_margin_in) && extra_legend_margin_in > 0) {
        legend_total_w_in <- legend_total_w_in + extra_legend_margin_in
    }

    # convert inches to line-height (inches) to determine oma lines
    gap_in <- 0.12
    line_h_in <- tryCatch(par("csi"), error = function(e) par("cin")[2])
    oma_right_lines <- if (!is.na(line_h_in) && line_h_in > 0) {
        ceiling((legend_total_w_in + gap_in) / line_h_in) + 1
    } else {
        4
    }
    par(oma = c(0, 0, 0, oma_right_lines))

    # If user requested a separate legend panel for base plotting, set up a layout
    if (isTRUE(legend_separate_panel) && !isTRUE(use_ggplot)) {
        # try to set layout widths proportional to legend width
        # use a simple relative widths heuristic
        rel_leg <- max(0.5, legend_total_w_in)
        layout(matrix(c(1,2), ncol = 2), widths = c(1, rel_leg))
        # ensure we reset layout when exiting
        on.exit(layout(1), add = TRUE)
    }

    # Compute dynamic y-limits so that all coverage probabilities are above the lower limit
    coverage_vals <- as.numeric(as.matrix(coverage_data))
    ymin <- min(coverage_vals, na.rm = TRUE)
    ymax <- max(coverage_vals, na.rm = TRUE)
    lower_lim <- max(0, ymin - ylim_margin)
    upper_lim <- min(1, ymax + ylim_margin)
    # ensure a minimal visible span
    if ((upper_lim - lower_lim) < 0.05) {
        mid <- (upper_lim + lower_lim) / 2
        lower_lim <- max(0, mid - 0.025)
        upper_lim <- min(1, mid + 0.025)
    }

        # set consistent line and point types for base plotting (allow method_aes)
        default_lty <- rep(c(1, 2, 3, 4, 5, 6), length.out = length(methods))
        default_pch <- rep(c(16, 17, 15, 3, 4, 8, 1, 2), length.out = length(methods))
        default_cols <- grDevices::rainbow(length(methods))

        if (!is.null(method_aes) && is.list(method_aes)) {
            lty_vals <- vapply(methods, function(m) {
                ma <- method_aes[[m]]
                if (!is.null(ma) && (!is.null(ma$lty) || !is.null(ma$ltype))) {
                    if (!is.null(ma$lty)) ma$lty else ma$ltype
                } else default_lty[which(methods == m)]
            }, FUN.VALUE = 1)
            pch_vals <- vapply(methods, function(m) {
                ma <- method_aes[[m]]
                if (!is.null(ma) && !is.null(ma$pch)) ma$pch else default_pch[which(methods == m)]
            }, FUN.VALUE = 1)
            col_vals <- vapply(methods, function(m) {
                ma <- method_aes[[m]]
                if (!is.null(ma) && (!is.null(ma$color) || !is.null(ma$col))) {
                    if (!is.null(ma$color)) ma$color else ma$col
                } else default_cols[which(methods == m)]
            }, FUN.VALUE = "")
        } else {
            lty_vals <- default_lty
            pch_vals <- default_pch
            col_vals <- default_cols
        }

        matplot(p1_values, coverage_data,
            type = "b",
            main = sprintf("Coverage vs P1 (p2=%.2f, n=%d)", p2_fixed, n),
            xlab = "P1 (Proportion in Group 1)",
            ylab = "Coverage Probability",
            ylim = c(lower_lim, upper_lim),
            lty = lty_vals,
            pch = pch_vals,
            col = col_vals)

    if (show_nominal) {
        abline(h = nominal, col = "red", lty = 2, lwd = 2)
    }

    # Place legend (outside or inside depending on argument)
    if (legend_outside) {
        # Allow drawing into the figure device/outer margins
        par(xpd = NA)
        # If we have a measured or estimated legend width, place legend
        # to the right of the plot using user coordinates so it doesn't
        # overlap the plotting region. Otherwise fall back to inset.
        if (length(legend_inset) < 2) legend_inset <- c(legend_inset[1], 0)
        inset_x <- legend_inset[1]
        if (!is.finite(inset_x) || inset_x < -0.25) inset_x <- -0.02

        if (!is.na(legend_total_w_in) && legend_total_w_in > 0) {
            usr <- par("usr")
            # small horizontal gap (inches) between plot frame and legend
            horiz_gap_in <- gap_in
            # convert gap from inches to user coordinates
            gap_user <- grconvertX(horiz_gap_in, from = "inches", to = "user")
            x_pos <- usr[2] + gap_user
            # place legend aligned to top of plot (slightly inset)
            y_pos <- usr[4] - grconvertY(0.01, from = "inches", to = "user")

                     if (isTRUE(legend_separate_panel) && !isTRUE(use_ggplot)) {
                      # draw legend in the right panel created by layout
                      plot.new()
                      plot.window(xlim = c(0,1), ylim = c(0,1))
                      legend("center", title = "Method", legend = methods,
                          lty = lty_vals, pch = pch_vals,
                          col = col_vals, cex = 0.8, bty = "n", xpd = NA)
                     } else {
                      legend(x = x_pos, y = y_pos, xpd = NA, xjust = 0, yjust = 1,
                          title = "Method",
                          legend = methods,
                          lty = lty_vals,
                          pch = pch_vals,
                          col = col_vals,
                          cex = 0.8, bty = "n")
                     }
        } else {
            # fallback to inset-based placement
            inset_arg <- c(inset_x, legend_inset[2])
                                 legend("topright", inset = inset_arg, xpd = NA,
                                         title = "Method",
                                         legend = methods,
                                     lty = lty_vals,
                                     pch = pch_vals,
                                     col = col_vals,
                                     cex = 0.8, bty = "n")
        }
    } else {
         par(xpd = FALSE)
         legend("bottomright",
             title = "Method",
             legend = methods,
             lty = lty_vals,
             pch = pch_vals,
             col = col_vals,
             cex = 0.8, bty = "n")
    }

    grid()
    
    return(invisible(coverage_data))
}

# ═══════════════════════════════════════════════════════════════════════════════════
# SECTION 2: COMPREHENSIVE ANALYSIS FUNCTIONS
# ═══════════════════════════════════════════════════════════════════════════════════

#' Comprehensive Coverage vs P1 Analysis
#'
#' Full analysis showing coverage pattern across p1 range
#'
#' @param p2_fixed Fixed p2 value
#' @param n Sample size
#' @param p1_min Minimum p1
#' @param p1_max Maximum p1
#' @param p1_steps Number of steps
#' @param methods Methods to analyze
#' @param alpha Significance level
#' @param n_sim Simulations
#'
#' @export
coverage_vs_p1_analysis <- function(
    p2_fixed = 0.5,
    n = 100,
    p1_min = 0.05,
    p1_max = 0.95,
    p1_steps = 10,
    methods = "recommended",
    alpha = 0.05,
    n_sim = 5000,
    extra_legend_margin_in = 0.2,
    legend_separate_panel = FALSE
) {
    
    cat("\n")
    cat("╔════════════════════════════════════════════════════════════════════════════════╗\n")
    cat("║              Coverage vs P1 Comprehensive Analysis                            ║\n")
    cat("╚════════════════════════════════════════════════════════════════════════════════╝\n\n")
    
    # Parse methods
    if (is.character(methods) && length(methods) == 1 && 
        methods %in% c("all", "recommended", "top3", "asymptotic", "exact",
                       "transformation", "hybrid", "simple", "regulatory", "extremes")) {
        selections <- get_method_selections()
        methods_to_use <- selections[[methods]]
    } else {
        methods_to_use <- methods
    }
    
    # Compute coverage vs p1
    coverage_df <- compute_coverage_vs_p1(
        p2_fixed = p2_fixed,
        n = n,
        p1_min = p1_min,
        p1_max = p1_max,
        p1_steps = p1_steps,
        alpha = alpha,
        n_sim = n_sim,
        methods = methods_to_use,
        verbose = TRUE
    )
    
    # Print table
    cat("\n\n")
    cat("COVERAGE VALUES BY P1:\n")
    cat("═════════════════════════════════════════════════════════════════════════════════\n\n")
    print(coverage_df)
    
    # Analyze coverage patterns
    cat("\n\n")
    cat("COVERAGE ANALYSIS:\n")
    cat("═════════════════════════════════════════════════════════════════════════════════\n\n")
    
    nominal <- 1 - alpha
    
    for (j in 2:ncol(coverage_df)) {
        method_name <- colnames(coverage_df)[j]
        coverages <- coverage_df[, j]
        
        mean_cov <- mean(coverages)
        sd_cov <- sd(coverages)
        min_cov <- min(coverages)
        max_cov <- max(coverages)
        
        cat(sprintf("%s:\n", method_name))
        cat(sprintf("  Mean:     %.4f (nominal: %.4f, diff: %+.4f)\n",
                    mean_cov, nominal, mean_cov - nominal))
        cat(sprintf("  Std Dev:  %.4f\n", sd_cov))
        cat(sprintf("  Range:    %.4f - %.4f (diff: %.4f)\n\n",
                    min_cov, max_cov, max_cov - min_cov))
    }
    
    # Create visualization
    cat("\nPress Enter to show plot...\n")
    readline()
    
    plot_coverage_vs_p1(coverage_df, p2_fixed = p2_fixed, n = n,
                        extra_legend_margin_in = extra_legend_margin_in,
                        legend_separate_panel = legend_separate_panel)
    
    invisible(coverage_df)
}

# ═══════════════════════════════════════════════════════════════════════════════════
# SECTION 3: SPECIAL SCENARIO FUNCTIONS
# ═══════════════════════════════════════════════════════════════════════════════════

#' Coverage vs P1: Extreme Proportions Focus
#' @export
coverage_vs_p1_extremes <- function(n = 100, methods = "extremes") {
    coverage_vs_p1_analysis(
        p2_fixed = 0.5,
        n = n,
        p1_min = 0.01,
        p1_max = 0.99,
        p1_steps = 15,
        methods = methods,
        n_sim = 5000
    )
}

#' Coverage vs P1: Balanced Design
#' @export
coverage_vs_p1_balanced <- function(n = 100, methods = "recommended") {
    coverage_vs_p1_analysis(
        p2_fixed = 0.5,
        n = n,
        p1_min = 0.10,
        p1_max = 0.90,
        p1_steps = 10,
        methods = methods,
        n_sim = 5000
    )
}

#' Coverage vs P1: Small Samples
#' @export
coverage_vs_p1_small_n <- function(n = 20, methods = "recommended") {
    coverage_vs_p1_analysis(
        p2_fixed = 0.5,
        n = n,
        p1_min = 0.10,
        p1_max = 0.90,
        p1_steps = 10,
        methods = methods,
        n_sim = 10000
    )
}

#' Coverage vs P1: Large Samples
#' @export
coverage_vs_p1_large_n <- function(n = 500, methods = "recommended") {
    coverage_vs_p1_analysis(
        p2_fixed = 0.5,
        n = n,
        p1_min = 0.10,
        p1_max = 0.90,
        p1_steps = 10,
        methods = methods,
        n_sim = 3000
    )
}

#' Compare Coverage vs P1 for Different P2 Values
#' @export
compare_coverage_vs_p1_by_p2 <- function(
    p2_values = c(0.3, 0.5, 0.7),
    n = 100,
    p1_steps = 8,
    methods = "recommended",
    alpha = 0.05,
    n_sim = 5000,
    extra_legend_margin_in = 0.2
) {
    
    cat("\n")
    cat("╔════════════════════════════════════════════════════════════════════════════════╗\n")
    cat("║          Compare Coverage vs P1 for Different P2 Values                       ║\n")
    cat("╚════════════════════════════════════════════════════════════════════════════════╝\n\n")
    
    # Parse methods
    if (is.character(methods) && length(methods) == 1) {
        selections <- get_method_selections()
        if (methods %in% names(selections)) {
            methods_to_use <- selections[[methods]]
        } else {
            methods_to_use <- methods
        }
    } else {
        methods_to_use <- methods
    }
    
    results_list <- list()
    
    for (p2 in p2_values) {
        cat(sprintf("Computing for p2=%.2f...\n", p2))
        
        results <- compute_coverage_vs_p1(
            p2_fixed = p2,
            n = n,
            p1_min = 0.10,
            p1_max = 0.90,
            p1_steps = p1_steps,
            alpha = alpha,
            n_sim = n_sim,
            methods = methods_to_use,
            verbose = FALSE
        )
        
        results_list[[paste0("p2=", p2)]] <- results
    }
    
    p1_values <- results_list[[1]]$p1
    
    for (method in methods_to_use) {
        cat(sprintf("\nPress Enter to see plot for %s...\n", method))
        readline()
        
        plot(p1_values, results_list[[1]][, method],
             type = "b",
             main = sprintf("Coverage vs P1: %s", method),
             xlab = "P1",
             ylab = "Coverage",
             ylim = c(0.90, 1.00),
             col = 1,
             lwd = 2,
             pch = 1)
        
        for (i in seq_along(p2_values)[-1]) {
            lines(p1_values, results_list[[i]][, method],
                  type = "b",
                  col = i,
                  lwd = 2,
                  pch = i)
        }
        
        abline(h = 0.95, col = "red", lty = 2)
        
           legend("bottomright",
               title = "P2",
               names(results_list),
               col = seq_along(p2_values),
               pch = seq_along(p2_values),
               lwd = 2)
    }
    
    invisible(results_list)
}

# ═══════════════════════════════════════════════════════════════════════════════════
# SECTION 4: ADVANCED - COVERAGE SURFACE (P1 × N)
# ═══════════════════════════════════════════════════════════════════════════════════

#' Coverage Surface: P1 × Sample Size
#' @export
coverage_surface_p1_vs_n <- function(
    p2_fixed = 0.5,
    p1_min = 0.10,
    p1_max = 0.90,
    p1_steps = 8,
    n_values = c(20, 50, 100, 200),
    methods = "recommended",
    alpha = 0.05,
    n_sim = 3000
) {
    
    cat("\n")
    cat("╔════════════════════════════════════════════════════════════════════════════════╗\n")
    cat("║              Coverage Surface Analysis (P1 × Sample Size)                     ║\n")
    cat("╚════════════════════════════════════════════════════════════════════════════════╝\n\n")
    
    # Parse methods
    if (is.character(methods) && length(methods) == 1) {
        selections <- get_method_selections()
        if (methods %in% names(selections)) {
            methods_to_use <- selections[[methods]]
        } else {
            methods_to_use <- methods
        }
    } else {
        methods_to_use <- methods
    }
    
    p1_values <- seq(p1_min, p1_max, length.out = p1_steps)
    surface_list <- list()
    
    for (method in methods_to_use) {
        cat(sprintf("\nMethod: %s\n", method))
        
        surface <- matrix(NA, nrow = p1_steps, ncol = length(n_values))
        rownames(surface) <- paste0("p1=", round(p1_values, 2))
        colnames(surface) <- paste0("n=", n_values)
        
        for (n_idx in seq_along(n_values)) {
            n <- n_values[n_idx]
            cat(sprintf("  Sample size: %d... ", n))
            
            cov_df <- compute_coverage_vs_p1(
                p2_fixed = p2_fixed,
                n = n,
                p1_min = p1_min,
                p1_max = p1_max,
                p1_steps = p1_steps,
                alpha = alpha,
                n_sim = n_sim,
                methods = method,
                verbose = FALSE
            )
            
            surface[, n_idx] <- cov_df[[method]]
            cat("Done\n")
        }
        
        surface_list[[method]] <- surface
    }
    
    # Print surfaces
    cat("\n\n")
    cat("═════════════════════════════════════════════════════════════════════════════════\n")
    cat("COVERAGE SURFACES:\n")
    cat("═════════════════════════════════════════════════════════════════════════════════\n\n")
    
    for (method in methods_to_use) {
        cat(sprintf("\n%s:\n", toupper(method)))
        print(surface_list[[method]])
    }
    
    # Create heatmap plots
    for (method in methods_to_use) {
        cat(sprintf("\nPress Enter to see heatmap for %s...\n", method))
        readline()
        
        heatmap(surface_list[[method]],
                main = sprintf("Coverage Surface: %s\n(p2=%.2f)", method, p2_fixed),
                xlab = "Sample Size",
                ylab = "P1",
                Rowv = NA,
                Colv = NA,
                col = colorRampPalette(c("red", "yellow", "green"))(50),
                breaks = seq(0.90, 1.00, length.out = 51),
                scale = "none")
    }
    
    invisible(surface_list)
}

# ═══════════════════════════════════════════════════════════════════════════════════
# SECTION 5: ADVANCED - STATISTICS & SUMMARIES
# ═══════════════════════════════════════════════════════════════════════════════════

#' Summary Statistics for Coverage vs P1
#' @export
summarize_coverage_vs_p1 <- function(coverage_df, alpha = 0.05) {
    
    nominal <- 1 - alpha
    problem_threshold <- 0.93
    
    summary_list <- list()
    methods <- colnames(coverage_df)[-1]
    
    for (method in methods) {
        coverages <- coverage_df[[method]]
        
        summary_list[[method]] <- list(
            mean = mean(coverages),
            sd = sd(coverages),
            min = min(coverages),
            max = max(coverages),
            range = max(coverages) - min(coverages),
            mean_diff_from_nominal = mean(abs(coverages - nominal)),
            max_diff_from_nominal = max(abs(coverages - nominal)),
            n_problematic = sum(coverages < problem_threshold),
            problematic_regions = coverage_df$p1[coverages < problem_threshold]
        )
    }
    
    return(summary_list)
}

#' Print Coverage Summary
#' @export
print_coverage_vs_p1_summary <- function(summary_stats, alpha = 0.05) {
    
    cat("\n")
    cat("╔════════════════════════════════════════════════════════════════════════════════╗\n")
    cat("║                    Coverage Statistics Summary                                ║\n")
    cat("╚════════════════════════════════════════════════════════════════════════════════╝\n\n")
    
    nominal <- 1 - alpha
    problem_threshold <- 0.93
    
    for (method in names(summary_stats)) {
        stats <- summary_stats[[method]]
        
        cat(sprintf("%s:\n", toupper(method)))
        cat(sprintf("  Mean Coverage:              %.4f (nominal: %.4f)\n",
                   stats$mean, nominal))
        cat(sprintf("  Standard Deviation:         %.4f\n", stats$sd))
        cat(sprintf("  Range (Min - Max):          %.4f - %.4f (diff: %.4f)\n",
                   stats$min, stats$max, stats$range))
        cat(sprintf("  Mean Deviation from Nominal: %.4f\n", stats$mean_diff_from_nominal))
        cat(sprintf("  Max Deviation from Nominal:  %.4f\n", stats$max_diff_from_nominal))
        cat(sprintf("  Problematic Regions:        %d (coverage < %.0f%%)\n",
                   stats$n_problematic, problem_threshold * 100))
        if (stats$n_problematic > 0) {
            cat(sprintf("    p1 values: %s\n",
                       paste(round(stats$problematic_regions, 3), collapse=", ")))
        }
        
        if (stats$mean_diff_from_nominal < 0.005) {
            rating <- "★★★ Excellent"
        } else if (stats$mean_diff_from_nominal < 0.015) {
            rating <- "★★ Good"
        } else if (stats$mean_diff_from_nominal < 0.030) {
            rating <- "★ Fair"
        } else {
            rating <- "Poor"
        }
        
        cat(sprintf("  Performance Rating:         %s\n\n", rating))
    }
}

# ═══════════════════════════════════════════════════════════════════════════════════
# SECTION 6: ADVANCED - BEST P1 REGIONS
# ═══════════════════════════════════════════════════════════════════════════════════

#' Identify Best P1 Regions
#' @export
find_best_p1_regions <- function(coverage_df, alpha = 0.05, tolerance = 0.02) {
    
    cat("\n")
    cat("╔════════════════════════════════════════════════════════════════════════════════╗\n")
    cat("║                    Best P1 Regions Analysis                                   ║\n")
    cat("╚════════════════════════════════════════════════════════════════════════════════╝\n\n")
    
    nominal <- 1 - alpha
    min_acceptable <- nominal - tolerance
    max_acceptable <- nominal + tolerance
    
    methods <- colnames(coverage_df)[-1]
    regions_list <- list()
    
    for (method in methods) {
        coverages <- coverage_df[[method]]
        p1_vals <- coverage_df$p1
        
        good_indices <- which(coverages >= min_acceptable & coverages <= max_acceptable)
        
        if (length(good_indices) > 0) {
            regions <- list()
            current_region <- list(start_idx = good_indices[1])
            
            for (i in 2:length(good_indices)) {
                if (good_indices[i] == good_indices[i-1] + 1) {
                    current_region$end_idx <- good_indices[i]
                } else {
                    if (is.null(current_region$end_idx)) {
                        current_region$end_idx <- current_region$start_idx
                    }
                    regions[[length(regions)+1]] <- current_region
                    current_region <- list(start_idx = good_indices[i])
                }
            }
            if (is.null(current_region$end_idx)) {
                current_region$end_idx <- current_region$start_idx
            }
            regions[[length(regions)+1]] <- current_region
            
            regions_list[[method]] <- regions
            
            cat(sprintf("%s:\n", method))
            for (i in seq_along(regions)) {
                region <- regions[[i]]
                start_p1 <- p1_vals[region$start_idx]
                end_p1 <- p1_vals[region$end_idx]
                mean_cov <- mean(coverages[region$start_idx:region$end_idx])
                
                cat(sprintf("  Region %d: p1 = %.3f - %.3f (mean coverage: %.4f)\n",
                           i, start_p1, end_p1, mean_cov))
            }
        } else {
            cat(sprintf("%s: No p1 regions with acceptable coverage\n", method))
        }
        cat("\n")
    }
    
    invisible(regions_list)
}

# ═══════════════════════════════════════════════════════════════════════════════════
# SECTION 7: ADVANCED - ROBUSTNESS METRICS
# ═══════════════════════════════════════════════════════════════════════════════════

#' Compute Robustness Metrics
#' @export
compute_robustness_metrics <- function(coverage_df, alpha = 0.05) {
    
    nominal <- 1 - alpha
    methods <- colnames(coverage_df)[-1]
    
    metrics <- data.frame(
        Method = methods,
        Consistency = numeric(length(methods)),
        Accuracy = numeric(length(methods)),
        Stability = numeric(length(methods)),
        Coverage_Problems = numeric(length(methods)),
        Overall_Score = numeric(length(methods)),
        stringsAsFactors = FALSE
    )
    
    for (i in seq_along(methods)) {
        method <- methods[i]
        coverages <- coverage_df[[method]]
        
        sd_cov <- sd(coverages)
        mean_diff <- mean(abs(coverages - nominal))
        range_cov <- max(coverages) - min(coverages)
        n_problems <- sum(coverages < 0.93)
        
        consistency_score <- 1 - pmin(sd_cov / 0.05, 1)
        accuracy_score <- 1 - pmin(mean_diff / 0.05, 1)
        stability_score <- 1 - pmin(range_cov / 0.10, 1)
        problems_score <- 1 - pmin(n_problems / 3, 1)
        
        metrics$Consistency[i] <- consistency_score
        metrics$Accuracy[i] <- accuracy_score
        metrics$Stability[i] <- stability_score
        metrics$Coverage_Problems[i] <- problems_score
        metrics$Overall_Score[i] <- mean(c(consistency_score, accuracy_score,
                                          stability_score, problems_score))
    }
    
    metrics <- metrics[order(-metrics$Overall_Score), ]
    rownames(metrics) <- NULL
    
    return(metrics)
}

#' Print Robustness Metrics
#' @export
print_robustness_metrics <- function(metrics) {
    
    cat("\n")
    cat("╔════════════════════════════════════════════════════════════════════════════════╗\n")
    cat("║                    Robustness Metrics (0-1 scale)                             ║\n")
    cat("╚════════════════════════════════════════════════════════════════════════════════╝\n\n")
    
    cat("Metric Definitions:\n")
    cat("  Consistency:        How uniform coverage is across p1 (low SD)\n")
    cat("  Accuracy:           How close mean coverage is to nominal (low diff)\n")
    cat("  Stability:          How small the coverage range is (low max-min)\n")
    cat("  Coverage_Problems:  How many p1 regions have coverage < 93%\n")
    cat("  Overall_Score:      Weighted average of all metrics\n\n")
    
    print(metrics)
    
    cat("\n\nRANKING:\n")
    cat("═════════════════════════════════════════════════════════════════════════════════\n\n")
    
    for (i in seq_len(nrow(metrics))) {
        method <- metrics$Method[i]
        score <- metrics$Overall_Score[i]

        rank_symbol <- if (i == 1) "🥇" else if (i == 2) "🥈" else if (i == 3) "🥉" else " "

        cat(sprintf("%s %d. %-25s Overall Score: %.3f\n",
                   rank_symbol, i, method, score))
    }
    
    cat("\n")
}

# ═══════════════════════════════════════════════════════════════════════════════════
# SECTION 8: ADVANCED - RECOMMENDATION ENGINE
# ═══════════════════════════════════════════════════════════════════════════════════

#' Get Method Recommendation
#' @export
recommend_method_vs_p1 <- function(coverage_df, p2_value = 0.5, 
                                   n_value = 100, alpha = 0.05) {
    
    cat("\n")
    cat("╔════════════════════════════════════════════════════════════════════════════════╗\n")
    cat("║                      Method Recommendation Engine                             ║\n")
    cat("╚════════════════════════════════════════════════════════════════════════════════╝\n\n")
    
    cat(sprintf("Analysis Scenario:\n"))
    cat(sprintf("  p2 (fixed):    %.2f\n", p2_value))
    cat(sprintf("  n (per group): %d\n", n_value))
    cat(sprintf("  α:             %.3f (%.0f%% CI)\n\n", alpha, (1-alpha)*100))
    
    metrics <- compute_robustness_metrics(coverage_df, alpha)
    print_robustness_metrics(metrics)
    
    best_method <- metrics$Method[1]
    best_score <- metrics$Overall_Score[1]
    
    cat("\n")
    cat("═════════════════════════════════════════════════════════════════════════════════\n")
    cat(sprintf("PRIMARY RECOMMENDATION: %s\n", toupper(best_method)))
    cat("═════════════════════════════════════════════════════════════════════════════════\n\n")
    
    cat(sprintf("Reason: Highest overall robustness (score: %.3f)\n\n", best_score))
    
    cat("Top 3 Methods:\n")
    for (i in seq_len(min(3, nrow(metrics)))) {
        cat(sprintf("  %d. %s (%.3f)\n", i, metrics$Method[i], metrics$Overall_Score[i]))
    }
    
    cat("\n")
    cat("Alternative Methods:\n")
    if (nrow(metrics) >= 4) {
        end_idx <- min(6, nrow(metrics))
        for (i in seq(4, end_idx)) {
            cat(sprintf("  • %s (%.3f)\n", metrics$Method[i], metrics$Overall_Score[i]))
        }
    }
    
    cat("\n")
    cat("IMPLEMENTATION:\n")
    cat(sprintf("  results <- compute_diff_ci(x1, n1, x2, n2, methods='%s')\n\n", best_method))
    
    invisible(best_method)
}

# ═══════════════════════════════════════════════════════════════════════════════════
# INITIALIZATION
# ═══════════════════════════════════════════════════════════════════════════════════

cat("\n")
cat("✓ Comprehensive Coverage vs P1 Analysis Module Loaded!\n")
cat("──────────────────────────────────────────────────────────────────────────────\n")
cat("Available Functions:\n\n")
cat("CORE ANALYSIS:\n")
cat("  • compute_coverage_vs_p1()      - Compute coverage for p1 range\n")
cat("  • plot_coverage_vs_p1()         - Visualize coverage vs p1\n")
cat("  • coverage_vs_p1_analysis()     - Comprehensive analysis\n\n")
cat("SPECIAL SCENARIOS:\n")
cat("  • coverage_vs_p1_extremes()     - Extreme proportions (p1: 0.01-0.99)\n")
cat("  • coverage_vs_p1_balanced()     - Balanced scenario (p2=0.5)\n")
cat("  • coverage_vs_p1_small_n()      - Small sample analysis (n=20)\n")
cat("  • coverage_vs_p1_large_n()      - Large sample analysis (n=500)\n")
cat("  • compare_coverage_vs_p1_by_p2()- Compare across p2 values\n\n")
cat("ADVANCED FEATURES:\n")
cat("  • coverage_surface_p1_vs_n()    - 2D surface (p1 × sample size)\n")
cat("  • summarize_coverage_vs_p1()    - Detailed statistics\n")
cat("  • print_coverage_vs_p1_summary()- Pretty print statistics\n")
cat("  • find_best_p1_regions()        - Find coverage sweet spots\n")
cat("  • compute_robustness_metrics()  - Quantify robustness (0-1)\n")
cat("  • print_robustness_metrics()    - Display metrics ranking\n")
cat("  • recommend_method_vs_p1()      - Intelligent recommendations\n\n")
cat("QUICK START:\n")
cat("  # Quick recommendation\n")
cat("  recommend_method_vs_p1(compute_coverage_vs_p1(0.5, 100), 0.5, 100)\n\n")
cat("  # Full analysis\n")
cat("  coverage_vs_p1_balanced(n=100, methods='recommended')\n\n")
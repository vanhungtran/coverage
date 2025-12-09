# ═══════════════════════════════════════════════════════════════════════════════════
# METHOD SELECTION UTILITIES
# ═══════════════════════════════════════════════════════════════════════════════════

#' Get Method Selection Options
#'
#' Returns predefined method groups for analysis
#'
#' @return List of method group options
#' @export
get_method_selections <- function() {

    selections <- list(
        "all" = c("Wald", "Wald-CC", "Agresti-Caffo", "Newcombe",
                  "Miettinen-Nurminen", "Score", "Tail-Area Likelihood",
                  "Exact", "Arcsine", "Logit", "Mee",
                  "Brown-Li Jeffreys", "Hauck-Anderson", "Haldane", "Jeffreys-Perks",
                  "Bayes-Tail", "Bayes-HPD"),

        "recommended" = c("Newcombe", "Miettinen-Nurminen", "Exact", "Logit"),

        "top3" = c("Newcombe", "Miettinen-Nurminen", "Exact"),

        "asymptotic" = c("Wald", "Wald-CC", "Agresti-Caffo", "Newcombe",
                        "Miettinen-Nurminen", "Score", "Tail-Area Likelihood",
                        "Arcsine", "Logit", "Mee", "Hauck-Anderson"),

        "exact" = c("Exact"),

        "transformation" = c("Arcsine", "Logit"),

        "hybrid" = c("Newcombe", "Miettinen-Nurminen"),

        "simple" = c("Agresti-Caffo", "Score", "Haldane"),

        "regulatory" = c("Exact", "Newcombe", "Miettinen-Nurminen", "Bayes-Tail"),

        "extremes" = c("Logit", "Exact", "Miettinen-Nurminen", "Brown-Li Jeffreys"),

        "bayesian" = c("Brown-Li Jeffreys", "Jeffreys-Perks", "Haldane",
                      "Bayes-Tail", "Bayes-HPD"),

        "bayesian_formal" = c("Bayes-Tail", "Bayes-HPD"),

        "zero_correction" = c("Agresti-Caffo", "Haldane", "Brown-Li Jeffreys",
                             "Jeffreys-Perks", "Hauck-Anderson", "Bayes-Tail")
    )

    return(selections)
}

#' Print Available Method Selections
#'
#' @export
print_method_selections <- function() {

    selections <- get_method_selections()

    cat("\n")
    cat("╔════════════════════════════════════════════════════════════════════════════════╗\n")
    cat("║              Available Method Selection Groups                                ║\n")
    cat("╚════════════════════════════════════════════════════════════════════════════════╝\n\n")

    for (i in seq_along(selections)) {
        group_name <- names(selections)[i]
        group_methods <- selections[[i]]

        cat(sprintf("%-20s (%2d methods):  %s\n",
                    paste0("\"", group_name, "\""),
                    length(group_methods),
                    paste(group_methods, collapse=", ")))
    }

    cat("\n")
}

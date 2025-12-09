# ═══════════════════════════════════════════════════════════════════════════════════
# CHAPTER 7: ONE SAMPLE COUNT DATA (Incidence Rate)
# ═══════════════════════════════════════════════════════════════════════════════════

#' Exact Poisson Interval (Garwood)
#' Standard exact method using Chi-squared quantiles
#' @param y Observed count
#' @param t Exposure time (denominator)
#' @export
ci_7_exact <- function(y, t, alpha = 0.05) {
  rate <- y / t
  lower <- if (y == 0) 0 else qchisq(alpha/2, 2*y) / (2*t)
  upper <- qchisq(1 - alpha/2, 2*(y+1)) / (2*t)
  
  list(LL = lower, UL = upper, estimate = rate, method = "Exact-Garwood")
}

#' Poisson Score Interval
#' Asymptotic score interval (inverse of score test)
#' @export
ci_7_score <- function(y, t, alpha = 0.05) {
  # Based on solving (y - lambda)^2 / lambda = z^2
  rate <- y / t
  z <- qnorm(1 - alpha/2)
  
  t2 <- t # Just t
  # Quadratic formula roots for lambda*t
  # (y - mu)^2 / mu = z^2  => y^2 - 2y*mu + mu^2 - z^2*mu = 0
  # mu^2 - (2y + z^2)mu + y^2 = 0
  
  a <- 1
  b <- -(2*y + z^2)
  c <- y^2
  
  mu_lower <- (-b - sqrt(b^2 - 4*a*c)) / (2*a)
  mu_upper <- (-b + sqrt(b^2 - 4*a*c)) / (2*a)
  
  list(LL = mu_lower/t, UL = mu_upper/t, estimate = rate, method = "Score")
}

#' Poisson Wald Interval
#' Simple asymptotic interval
#' @export
ci_7_wald <- function(y, t, alpha = 0.05) {
  rate <- y / t
  z <- qnorm(1 - alpha/2)
  se <- sqrt(rate / t) # var(rate) = lambda/t
  
  list(LL = max(0, rate - z*se), UL = rate + z*se, estimate = rate, method = "Wald")
}

#' Poisson Jeffreys Interval (Bayesian)
#' Non-informative prior
#' @export
ci_7_jeffreys <- function(y, t, alpha = 0.05) {
  # Gamma(0.5, 0) prior -> Posterior Gamma(y + 0.5, t)
  # qgamma parameters: shape, rate
  
  lower <- if (y==0) 0 else qgamma(alpha/2, shape = y + 0.5, rate = t)
  upper <- qgamma(1 - alpha/2, shape = y + 0.5, rate = t)
  
  list(LL = lower, UL = upper, estimate = y/t, method = "Jeffreys")
}

# Wrapper for Chapter 7
#' @export
compute_ch7_ci <- function(y, t, alpha = 0.05) {
  methods <- list(
    ci_7_exact(y, t, alpha),
    ci_7_score(y, t, alpha),
    ci_7_wald(y, t, alpha),
    ci_7_jeffreys(y, t, alpha)
  )
  do.call(rbind, lapply(methods, as.data.frame))
}

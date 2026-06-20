#' Simulate a two-component mixture with a concomitant gate
#'
#' Membership depends on a gating covariate `z` through a logit
#' `Pr(class 2 | z) = plogis(gamma[1] + gamma[2] z)`; the two components are
#' quantile regressions of `y` on `x` with distinct slopes. Errors are
#' median-zero.
#'
#' With `loc_vary > 0` the gate becomes **genuinely location-varying** in the
#' sense of Furno (2025): membership also depends on the latent quantile rank, so
#' class 2 is over-represented in the upper tail and the class composition --
#' hence the fitted gate -- shifts across the quantile level. With `het = TRUE`
#' the second component's spread grows with `x`.
#'
#' @param n Sample size.
#' @param gamma Length-2 gate coefficients (intercept, slope on `z`).
#' @param b1,b2 Length-2 (intercept, slope) for components 1 and 2.
#' @param sigma Length-2 error scales.
#' @param loc_vary Strength of the location-varying gate (0 = membership
#'   independent of the quantile rank; larger = stronger upper-tail tilt toward
#'   class 2).
#' @param het If `TRUE`, component-2 spread grows with `x` (heteroscedastic).
#' @return A data frame with `y`, `x`, `z`, and the true `class`.
#' @references Furno, M. (2025). Finite Mixture at Quantiles and Expectiles.
#'   \emph{JRFM} 18(4), 177.
#' @export
sim_gate2 <- function(n = 400L, gamma = c(0, 1.5), b1 = c(2, -3), b2 = c(-2, 3),
                      sigma = c(1, 1.5), loc_vary = 0, het = FALSE) {
  x <- stats::rnorm(n); z <- stats::rnorm(n)
  uu <- stats::runif(n)                              # latent quantile rank
  p2 <- stats::plogis(gamma[1] + gamma[2] * z + loc_vary * (uu - 0.5))
  class <- ifelse(stats::runif(n) < p2, 2L, 1L)
  s2 <- if (het) sigma[2] * exp(0.3 * x) else sigma[2]
  ## share the rank uu between membership and the error so the class composition
  ## varies across the conditional distribution when loc_vary > 0
  qn <- stats::qnorm(uu)
  err <- ifelse(class == 1L, sigma[1] * qn, s2 * qn)
  mu <- ifelse(class == 1L, b1[1] + b1[2] * x, b2[1] + b2[2] * x)
  data.frame(y = mu + err, x = x, z = z, class = factor(class))
}

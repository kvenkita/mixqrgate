#' Control parameters for [mixqrgate()]
#'
#' @param nstart Number of multi-start initialisations (the mixture likelihood is
#'   multimodal). Default `10`.
#' @param maxit Maximum EM iterations. Default `500`.
#' @param tol Convergence tolerance on the relative parameter change. Default `1e-6`.
#' @param gate_ridge Ridge penalty on the gate coefficients (stabilises the
#'   multinomial-logit M-step under separation / small samples). Default `1e-3`.
#' @param gate_maxit,gate_tol Inner Newton iterations / tolerance for the gate
#'   M-step. Defaults `50` and `1e-8`.
#' @param label_order Component ordering for label switching: `"slope"` (default,
#'   ascending first slope) or `"intercept"`.
#' @param bandwidth Optional KDE bandwidth override (`method = "kde"`).
#' @param kde_grid KDE grid size (`method = "kde"`). Default `512`.
#' @param trace Logical; print EM progress. Default `FALSE`.
#' @param seed Optional integer RNG seed.
#'
#' @return A list of class `"mixqrgate_control"`.
#' @export
mixqrgate_control <- function(nstart = 10L, maxit = 500L, tol = 1e-6,
                              gate_ridge = 1e-3, gate_maxit = 50L,
                              gate_tol = 1e-8, label_order = "slope",
                              bandwidth = NULL, kde_grid = 512L,
                              trace = FALSE, seed = NULL) {
  structure(list(nstart = as.integer(nstart), maxit = as.integer(maxit),
                 tol = tol, gate_ridge = gate_ridge,
                 gate_maxit = as.integer(gate_maxit), gate_tol = gate_tol,
                 label_order = label_order, bandwidth = bandwidth,
                 kde_grid = as.integer(kde_grid), trace = trace, seed = seed),
            class = "mixqrgate_control")
}

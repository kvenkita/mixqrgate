## S3 methods. ----------------------------------------------------------------

#' @export
print.mixqrgate <- function(x, digits = 4, ...) {
  cat("Gated mixture of quantile regressions (mixqrgate)\n")
  cat(sprintf("  components G = %d   method = %s   n = %d\n", x$G, x$method, x$nobs))
  cat(sprintf("  tau grid: %s   gating: %s\n",
              paste(x$tau_grid, collapse = ", "),
              paste(deparse(x$gating), collapse = "")))
  cat(sprintf("  vary_gating = %s\n", x$vary_gating))
  cat("\nClass-average gate probabilities (rows = components, cols = tau):\n")
  gp <- x$gate_prob; colnames(gp) <- paste0("tau=", x$tau_grid)
  print(round(gp, digits))
  cat("\nComponent coefficients at tau =", x$tau_grid[1], ":\n")
  b <- x$beta[, , 1]; colnames(b) <- paste0("comp", seq_len(x$G))
  print(round(b, digits))
  invisible(x)
}

#' Summarize a gated mixture fit
#'
#' Reports, per quantile level, the component coefficients and the **gate
#' coefficients with standard errors, z- and p-values** -- the inference on how
#' membership depends on the gating covariates (and, across the grid, on tau).
#' @param object A `"mixqrgate"` object.
#' @param ... Unused.
#' @return An object of class `"summary.mixqrgate"`.
#' @export
summary.mixqrgate <- function(object, ...) {
  q1 <- length(object$znames); G <- object$G
  gate_tabs <- lapply(seq_along(object$tau_grid), function(g) {
    gam <- as.numeric(object$gamma[, , g])
    V <- object$gate_vcov[[g]]
    se <- sqrt(pmax(diag(V), 0))
    z <- gam / se; p <- 2 * stats::pnorm(-abs(z))
    tab <- cbind(Estimate = gam, `Std.Err` = se, `z value` = z, `Pr(>|z|)` = p)
    rownames(tab) <- as.vector(outer(object$znames, paste0("comp", 2:G),
                                     function(a, b) paste0(b, ":", a)))
    tab
  })
  names(gate_tabs) <- paste0("tau=", object$tau_grid)
  structure(list(call = object$call, G = G, method = object$method,
                 tau_grid = object$tau_grid, gating = object$gating,
                 vary_gating = object$vary_gating, beta = object$beta,
                 gate = gate_tabs, gate_prob = object$gate_prob,
                 loglik = object$loglik, aic = object$aic, bic = object$bic,
                 gate_cond = object$gate_cond, se_method = object$se_method),
            class = "summary.mixqrgate")
}

#' @export
print.summary.mixqrgate <- function(x, digits = 4, ...) {
  cat("Gated mixture of quantile regressions (mixqrgate) -- summary\n")
  cat(sprintf("  G = %d   method = %s   gating: %s\n", x$G, x$method,
              paste(deparse(x$gating), collapse = "")))
  for (g in seq_along(x$tau_grid)) {
    cat(sprintf("\n===== tau = %g =====\n", x$tau_grid[g]))
    cat("Component coefficients:\n")
    b <- x$beta[, , g]; colnames(b) <- paste0("comp", seq_len(x$G))
    print(round(b, digits))
    cat("\nGate coefficients (membership vs gating covariates):\n")
    stats::printCoefmat(x$gate[[g]], digits = digits, has.Pvalue = TRUE)
    if (is.finite(x$loglik[g]))
      cat(sprintf("logLik = %.2f   AIC = %.1f   BIC = %.1f\n",
                  x$loglik[g], x$aic[g], x$bic[g]))
  }
  if (x$vary_gating == "discrete" && length(x$tau_grid) > 1L)
    cat("\nGate varies across tau (location-varying mixing).\n")
  if (identical(x$se_method, "sandwich"))
    cat("\nNote: gate SEs are the sandwich, conditional on the fitted class\n",
        "memberships; they under-cover when components overlap. Refit with\n",
        "variance = \"louis\" (or \"stochEM\") for classification-aware SEs.\n", sep = "")
  else
    cat("\nGate SEs: ", x$se_method,
        " (classification-aware).\n", sep = "")
  invisible(x)
}

#' @export
coef.mixqrgate <- function(object, what = c("component", "gating"), ...) {
  what <- match.arg(what)
  if (what == "component") object$beta else object$gamma
}

#' @export
vcov.mixqrgate <- function(object, tau = NULL, ...) {
  g <- if (is.null(tau)) 1L else which.min(abs(object$tau_grid - tau))
  object$gate_vcov[[g]]
}

#' @export
logLik.mixqrgate <- function(object, ...) {
  structure(object$loglik, df = object$npar, nobs = object$nobs,
            tau = object$tau_grid, class = "logLik.mixqrgate")
}

#' @export
AIC.mixqrgate <- function(object, ..., k = 2)
  ifelse(is.finite(object$loglik), -2 * object$loglik + k * object$npar, NA_real_)

#' @export
BIC.mixqrgate <- function(object, ...) object$bic

#' Confidence intervals for the gate coefficients
#'
#' @param object A `"mixqrgate"` object.
#' @param parm Ignored; intervals are returned for all gate coefficients.
#' @param level Confidence level.
#' @param tau Quantile level at which to report the (location-varying) gate;
#'   defaults to the first grid point.
#' @param ... Unused.
#' @return A matrix of lower/upper limits for the gate coefficients.
#' @export
confint.mixqrgate <- function(object, parm, level = 0.95, tau = NULL, ...) {
  g <- if (is.null(tau)) 1L else which.min(abs(object$tau_grid - tau))
  gam <- as.numeric(object$gamma[, , g])
  se <- sqrt(pmax(diag(object$gate_vcov[[g]]), 0))
  a <- (1 - level) / 2
  ci <- cbind(gam + stats::qnorm(a) * se, gam + stats::qnorm(1 - a) * se)
  rownames(ci) <- as.vector(outer(object$znames, paste0("comp", 2:object$G),
                                  function(z, cc) paste0(cc, ":", z)))
  colnames(ci) <- paste0(format(100 * c(a, 1 - a), trim = TRUE), "%")
  ci
}

#' @export
nobs.mixqrgate <- function(object, ...) object$nobs

#' Predict gate probabilities or class membership
#'
#' @param object A `"mixqrgate"` object.
#' @param newdata Optional data frame (must contain the gating covariates).
#' @param type `"prob"` (gate probabilities) or `"class"` (most likely class).
#' @param tau Quantile level at which to evaluate the (location-varying) gate;
#'   defaults to the first grid point.
#' @param ... Unused.
#' @return A matrix of gate probabilities (`type = "prob"`) or an integer vector
#'   of class labels (`type = "class"`).
#' @export
predict.mixqrgate <- function(object, newdata = NULL, type = c("prob", "class"),
                              tau = NULL, ...) {
  type <- match.arg(type)
  Z <- if (is.null(newdata)) object$z else
    stats::model.matrix(object$gterms, stats::model.frame(object$gterms, newdata))
  g <- if (is.null(tau)) 1L else which.min(abs(object$tau_grid - tau))
  gam <- matrix(object$gamma[, , g], length(object$znames), object$G - 1L)
  prob <- gate_predict(gam, Z)
  colnames(prob) <- paste0("comp", seq_len(object$G))
  if (type == "prob") prob else max.col(prob, ties.method = "first")
}

#' @export
fitted.mixqrgate <- function(object, ...) {
  cls <- object$classification[, 1]
  rowSums(object$x * t(object$beta[, , 1])[cls, , drop = FALSE])
}

#' @export
residuals.mixqrgate <- function(object, ...) object$y - fitted(object)

## Plotting. ------------------------------------------------------------------

#' Plot a gated mixture fit
#'
#' `which = "gating"` draws the class-average gate probability against the
#' quantile level -- the location-varying mixing picture that is Furno's headline
#' finding. `which = "fit"` draws the data coloured by class with the component
#' quantile lines at the first grid point.
#'
#' @param x A `"mixqrgate"` object.
#' @param which `"gating"` (default) or `"fit"`.
#' @param ... Passed to [graphics::plot()].
#' @return Invisibly `x`.
#' @export
plot.mixqrgate <- function(x, which = c("gating", "fit"), ...) {
  which <- match.arg(which)
  cols <- seq_len(x$G) + 1L

  if (which == "gating") {
    gp <- x$gate_prob
    if (ncol(gp) == 1L) {
      graphics::barplot(gp[, 1], col = cols, ylim = c(0, 1),
                        names.arg = paste0("comp", seq_len(x$G)),
                        ylab = "Gate probability",
                        main = sprintf("Mixing probabilities (tau = %g)", x$tau_grid))
    } else {
      graphics::matplot(x$tau_grid, t(gp), type = "b", pch = 19, lty = 1,
                        lwd = 2, col = cols, ylim = c(0, 1),
                        xlab = expression(tau), ylab = "Class-average gate probability",
                        main = "Location-varying mixing: gate vs. quantile")
      graphics::legend("topright", legend = paste0("comp", seq_len(x$G)),
                       col = cols, lwd = 2, pch = 19, bty = "n")
    }
    return(invisible(x))
  }

  ## which == "fit"
  X <- x$x; y <- x$y; cls <- x$classification[, 1]
  xv <- if (ncol(X) >= 2L) X[, 2] else seq_along(y)
  graphics::plot(xv, y, col = cls + 1L, pch = cls,
                 xlab = if (ncol(X) >= 2L) x$xnames[2] else "index", ylab = "y",
                 main = sprintf("mixqrgate fit (tau = %g)", x$tau_grid[1]), ...)
  if (ncol(X) == 2L) {
    for (k in seq_len(x$G))
      graphics::abline(a = x$beta[1, k, 1], b = x$beta[2, k, 1],
                       col = k + 1L, lwd = 2)
  }
  graphics::legend("topright", legend = paste0("comp", seq_len(x$G)),
                   col = cols, pch = seq_len(x$G), bty = "n")
  invisible(x)
}

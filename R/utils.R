## Internal helpers. ----------------------------------------------------------

#' Check loss rho_tau(u) = u (tau - I(u < 0)).
#' @noRd
rho_tau <- function(u, tau) u * (tau - (u < 0))

#' Asymmetric-Laplace density with tau-th quantile fixed at 0.
#' @noRd
ald_density <- function(e, sigma, tau) {
  (tau * (1 - tau) / sigma) * exp(-rho_tau(e, tau) / sigma)
}

#' Residual matrix e_ik = y_i - x_i' beta_k (n x G).
#' @noRd
residual_matrix <- function(X, y, beta) y - X %*% beta

#' Row-normalise a non-negative responsibility matrix.
#' @noRd
normalize_rows <- function(p) {
  rs <- rowSums(p)
  rs[rs <= 0] <- 1
  p / rs
}

#' Floor used to stabilise density ratios.
#' @noRd
.dens_floor <- 1e-300

#' Build component (X) and gating (Z) design matrices from formulas.
#'
#' Both formulas are resolved against the SAME complete-case rows so that `y`,
#' `X`, and `Z` stay aligned under missing data.
#' @noRd
mixqrgate_frames <- function(formula, gating, data) {
  allv <- unique(c(all.vars(formula), all.vars(gating)))
  miss <- setdiff(allv, names(data))
  if (length(miss))
    stop("variable(s) not found in `data`: ", paste(miss, collapse = ", "),
         call. = FALSE)
  d <- data[stats::complete.cases(data[, allv, drop = FALSE]), , drop = FALSE]
  mf <- stats::model.frame(formula, d)
  tt <- attr(mf, "terms")
  y <- as.numeric(stats::model.response(mf))
  X <- stats::model.matrix(tt, mf)
  zmf <- stats::model.frame(gating, d)             # same rows as mf
  ztt <- attr(zmf, "terms")
  Z <- stats::model.matrix(ztt, zmf)
  list(y = y, X = X, Z = Z, terms = tt, gterms = ztt,
       xnames = colnames(X), znames = colnames(Z))
}

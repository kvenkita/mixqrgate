## Main entry point. ----------------------------------------------------------

#' @keywords internal
init_seeds <- function(X, y, G, nstart) {
  n <- nrow(X)
  feat <- if (ncol(X) > 1L) cbind(scale(X[, -1, drop = FALSE]), scale(y)) else
    matrix(scale(y), ncol = 1)
  feat[!is.finite(feat)] <- 0
  one_hot <- function(lab, hot = 0.85) {
    m <- matrix((1 - hot) / (G - 1), n, G); m[cbind(seq_len(n), lab)] <- hot; m
  }
  seeds <- vector("list", nstart)
  km <- tryCatch(stats::kmeans(feat, centers = G, nstart = 5), error = function(e) NULL)
  seeds[[1]] <- if (is.null(km)) normalize_rows(matrix(stats::runif(n * G), n, G))
                else one_hot(km$cluster)
  for (s in seq_len(nstart)[-1])
    seeds[[s]] <- normalize_rows(matrix(stats::runif(n * G), n, G))
  seeds
}

#' Fit a gated mixture of quantile regressions
#'
#' Fits a finite mixture of tau-quantile regressions whose mixing probabilities
#' follow a multinomial-logit gate on concomitant covariates, optionally indexed
#' by the quantile level. The gate turns the location-varying mixing of
#' Furno (2025) into a likelihood/EM object with standard errors.
#'
#' @param formula Component model, `y ~ x1 + x2` (intercept implied).
#' @param data A data frame.
#' @param gating One-sided concomitant gate formula in the gating covariates;
#'   `~1` (default) reproduces a constant gate (and the plain `mixqr` fit).
#' @param G Number of components. Default `2`.
#' @param tau Quantile level(s) in (0, 1). A vector triggers a location-varying
#'   (per-tau) gate.
#' @param vary_gating `"none"` (gate depends on covariates, not tau) or
#'   `"discrete"` (a separate gate per tau-grid point; Furno mode).
#' @param method `"ald"` (parametric asymmetric-Laplace, genuine likelihood) or
#'   `"kde"` (Wu & Yao nonparametric error densities).
#' @param variance Gate standard errors. `"sandwich"` (default) is the
#'   observed-information sandwich *conditional on the fitted class memberships*,
#'   so it under-covers when components overlap. `"louis"` applies Louis's (1982)
#'   identity to the gate block -- an analytic, classification-aware covariance
#'   (complete information minus the missing information from the latent labels),
#'   the recommended choice for inference. `"stochEM"` is a multiple-imputation
#'   alternative (slower; a useful cross-check).
#' @param gate_B Number of imputations for `variance = "stochEM"`. Default `200`.
#' @param control A [mixqrgate_control()] list.
#'
#' @return An object of class `"mixqrgate"`.
#' @references Furno, M. (2025). Finite Mixture at Quantiles and Expectiles.
#'   \emph{JRFM} 18(4), 177.
#'
#' @examples
#' set.seed(1)
#' d <- sim_gate2(n = 300)
#' fit <- mixqrgate(y ~ x, data = d, gating = ~ z, G = 2, tau = 0.5)
#' fit
#'
#' @export
mixqrgate <- function(formula, data, gating = ~1, G = 2L, tau = 0.5,
                      vary_gating = c("none", "discrete"),
                      method = c("ald", "kde"),
                      variance = c("sandwich", "louis", "stochEM"), gate_B = 200L,
                      control = mixqrgate_control()) {
  cl <- match.call()
  vary_gating <- match.arg(vary_gating)
  method <- match.arg(method)
  variance <- match.arg(variance)
  G <- as.integer(G)
  if (any(tau <= 0 | tau >= 1)) stop("`tau` must be in (0, 1).", call. = FALSE)
  if (G < 2L) stop("`G` must be >= 2 (use mixqr::mixqr for a single quantile reg).",
                   call. = FALSE)
  if (length(tau) > 1L) vary_gating <- "discrete"
  if (!is.null(control$seed)) set.seed(control$seed)

  fr <- mixqrgate_frames(formula, gating, data)
  y <- fr$y; X <- fr$X; Z <- fr$Z
  n <- length(y); p1 <- ncol(X); q1 <- ncol(Z)
  tau_grid <- sort(unique(tau)); m <- length(tau_grid)

  fit_multistart <- function(tg) {
    seeds <- init_seeds(X, y, G, control$nstart)
    best <- NULL
    for (s in seeds) {
      f <- tryCatch(gated_em_fit(y, X, Z, G, tg, method, s, control),
                    error = function(e) NULL)
      if (is.null(f)) next
      if (is.null(best) || f$objective > best$objective) best <- f
    }
    if (is.null(best)) stop("All EM starts failed at tau = ", tg, call. = FALSE)
    best
  }

  fits <- lapply(tau_grid, fit_multistart)

  ## ---- stack into arrays ----
  beta <- array(0, c(p1, G, m), dimnames = list(fr$xnames, paste0("comp", 1:G), NULL))
  gamma <- array(0, c(q1, G - 1L, m),
                 dimnames = list(fr$znames, paste0("comp", 2:G), NULL))
  prior <- post <- array(0, c(n, G, m))
  gate_vcov <- vector("list", m); densities <- vector("list", m)
  sigma <- matrix(NA_real_, G, m, dimnames = list(paste0("comp", 1:G), NULL))
  loglik <- numeric(m); gate_cond <- numeric(m); conv <- logical(m); iters <- integer(m)
  for (g in seq_len(m)) {
    f <- fits[[g]]
    beta[, , g] <- f$beta
    if (G > 1L) gamma[, , g] <- f$gamma
    prior[, , g] <- f$prior; post[, , g] <- f$posterior
    gate_vcov[[g]] <- f$gate_vcov
    if (method == "ald") sigma[, g] <- f$sigma else densities[[g]] <- f$dens
    loglik[g] <- f$loglik; gate_cond[g] <- f$gate_cond
    conv[g] <- f$converged; iters[g] <- f$iters
  }
  gate_prob <- apply(prior, c(2, 3), mean)              # G x m, Furno Tables 4/9
  dimnames(gate_prob) <- list(paste0("comp", 1:G), NULL)
  classification <- apply(post, 3, function(P) max.col(P, ties.method = "first"))
  classification <- matrix(classification, n, m)

  ## ---- gate variance: replace the conditional sandwich with a
  ##      classification-aware estimator when requested ----
  if (variance == "stochEM") {
    for (g in seq_len(m))
      gate_vcov[[g]] <- gate_vcov_mi(Z, post[, , g], control$gate_ridge,
                                     B = gate_B, maxit = control$gate_maxit,
                                     tol = control$gate_tol)
  } else if (variance == "louis" && G > 1L) {
    for (g in seq_len(m))
      gate_vcov[[g]] <- gate_vcov_louis(Z, post[, , g], prior[, , g])
  }

  ## ---- diagnostics / guards ----
  if (any(gate_prob < 1 / (5 * G)))
    warning("a mixture component has very small average weight (< ",
            signif(1 / (5 * G), 2), "); it may have collapsed -- check `gate_prob`.",
            call. = FALSE)
  if (any(is.finite(gate_cond) & gate_cond > 1e6))
    warning("the gate design is ill-conditioned (condition number > 1e6); ",
            "gate coefficients/SEs may be unstable -- consider dropping or ",
            "rescaling gating covariates, or raising `gate_ridge`.", call. = FALSE)
  if (!all(conv))
    warning("EM did not converge at tau = ",
            paste(tau_grid[!conv], collapse = ", "), call. = FALSE)

  npar <- G * p1 + (method == "ald") * G + q1 * (G - 1L)
  aic <- ifelse(is.finite(loglik), -2 * loglik + 2 * npar, NA_real_)
  bic <- ifelse(is.finite(loglik), -2 * loglik + log(n) * npar, NA_real_)

  structure(list(
    call = cl, formula = formula, gating = gating, terms = fr$terms,
    gterms = fr$gterms, tau = tau_grid, tau_grid = tau_grid, G = G,
    method = method, vary_gating = vary_gating,
    beta = beta, sigma = if (method == "ald") sigma else NULL,
    densities = if (method == "kde") densities else NULL,
    gamma = gamma, gate_vcov = gate_vcov, gate_cond = gate_cond,
    se_method = variance,
    prior = prior, posterior = post, gate_prob = gate_prob,
    classification = classification,
    loglik = loglik, npar = npar, aic = aic, bic = bic,
    converged = conv, iters = iters, nobs = n,
    xnames = fr$xnames, znames = fr$znames,
    x = X, y = y, z = Z, control = control
  ), class = "mixqrgate")
}

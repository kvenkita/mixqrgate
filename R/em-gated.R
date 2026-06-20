## Gated EM driver (single tau). Reuses mixqr's component & density machinery. -

#' One gated-EM fit from a single initial responsibility matrix.
#'
#' @param y,X,Z Response, component design, gating design.
#' @param G Number of components.
#' @param tau Quantile level.
#' @param method `"ald"` or `"kde"`.
#' @param p_init Initial `n x G` responsibilities.
#' @param control A [mixqrgate_control()] list.
#' @return A list with the fitted state (beta, gate, prior, posterior, loglik...).
#' @keywords internal
gated_em_fit <- function(y, X, Z, G, tau, method, p_init, control) {
  kdectrl <- mixqr::mixqr_control(bandwidth = control$bandwidth,
                                  kde_grid = control$kde_grid)
  p <- p_init
  beta <- NULL; prev <- NULL; converged <- FALSE; it <- 0L

  comp_dens <- function(beta, p) {
    e <- residual_matrix(X, y, beta)
    if (method == "ald") {
      sigma <- vapply(seq_len(G), function(k) {
        den <- sum(p[, k]); num <- sum(p[, k] * rho_tau(e[, k], tau))
        max(if (den > 0) num / den else 1, 1e-8)
      }, numeric(1))
      dm <- vapply(seq_len(G), function(k) ald_density(e[, k], sigma[k], tau),
                   numeric(length(y)))
      list(sigma = sigma, dens = NULL, densmat = dm, e = e)
    } else {
      dens <- mixqr::constrained_kde(e, p, tau, "unequal", kdectrl)
      dm <- vapply(seq_len(G), function(k) pmax(dens[[k]]$eval(e[, k]), .dens_floor),
                   numeric(length(y)))
      list(sigma = NULL, dens = dens, densmat = dm, e = e)
    }
  }

  for (it in seq_len(control$maxit)) {
    ## M-step components (weighted check loss; reuse mixqr::weighted_rq)
    beta <- vapply(seq_len(G), function(k)
      mixqr::weighted_rq(X, y, tau, w = p[, k],
                         beta_prev = if (!is.null(beta)) beta[, k] else NULL),
      numeric(ncol(X)))
    cd <- comp_dens(beta, p)
    ## M-step gate (weighted multinomial logit)
    gfit <- irls_multinom_fit(Z, p, control$gate_ridge, control$gate_maxit,
                              control$gate_tol)
    prior <- gfit$pi
    ## E-step
    pnew <- normalize_rows(pmax(prior * cd$densmat, .dens_floor))
    cur <- c(as.numeric(beta), as.numeric(gfit$gamma))
    if (!is.null(prev)) {
      d <- sum(abs(cur - prev)) / (sum(abs(prev)) + 1e-8)
      if (control$trace) message(sprintf("  iter %3d  rel.delta=%.3e", it, d))
      if (d < control$tol) { converged <- TRUE; p <- pnew; break }
    }
    prev <- cur; p <- pnew
  }

  ## Relabel components, then refit the gate on the relabeled responsibilities
  ## so the reported gate (and its variance) match the final class identities.
  ord <- order_components(beta, control$label_order)
  beta <- beta[, ord, drop = FALSE]
  p <- p[, ord, drop = FALSE]
  cd <- comp_dens(beta, p)
  gfit <- irls_multinom_fit(Z, p, control$gate_ridge, control$gate_maxit,
                            control$gate_tol)
  gamma <- gfit$gamma
  prior <- gfit$pi
  gvcov <- gate_sandwich_vcov(Z, p, gfit)
  gcond <- tryCatch(kappa(-gfit$hessian), error = function(e) NA_real_)

  loglik <- if (method == "ald")
    sum(log(pmax(rowSums(prior * cd$densmat), .dens_floor))) else NA_real_
  objective <- if (is.finite(loglik)) loglik
               else -sum(p * rho_tau(cd$e, tau))     # KDE surrogate

  list(beta = beta, sigma = cd$sigma, dens = cd$dens, gamma = gamma,
       gate_vcov = gvcov, gate_cond = gcond, prior = prior, posterior = p,
       loglik = loglik, objective = objective, iters = it, converged = converged)
}

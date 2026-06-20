## Gate variance. -------------------------------------------------------------
##
## The sandwich covariance (gate-irls.R) is CONDITIONAL on the fitted
## responsibilities -- it treats class membership as known and so understates
## uncertainty when components overlap (verified to under-cover). The
## multiple-imputation estimator below propagates the classification uncertainty
## (Little & Rubin 2002; Wu & Yao 2016 Algorithm 3.1, applied to the gate block).

#' Multiple-imputation gate covariance (propagates classification uncertainty).
#'
#' Draws hard labels from the posterior, refits the gate, and combines the
#' within- and between-imputation variance: `V = V_W + (1 + 1/B) V_B`.
#' @keywords internal
gate_vcov_mi <- function(Z, posterior, ridge, B = 200L, maxit = 50L, tol = 1e-8) {
  n <- nrow(Z); G <- ncol(posterior); q1 <- ncol(Z); K <- G - 1L
  if (K < 1L) return(matrix(0, 0, 0))
  draws <- matrix(0, B, q1 * K); vw <- vector("list", B)
  for (b in seq_len(B)) {
    cls <- apply(posterior, 1L, function(pr) sample.int(G, 1L, prob = pmax(pr, 0)))
    P <- matrix(0, n, G); P[cbind(seq_len(n), cls)] <- 1
    f <- irls_multinom_fit(Z, P, ridge, maxit, tol)
    draws[b, ] <- as.numeric(f$gamma)
    vw[[b]] <- gate_sandwich_vcov(Z, P, f)
  }
  VB <- stats::cov(draws)
  VW <- Reduce(`+`, vw) / B
  V <- VW + (1 + 1 / B) * VB
  (V + t(V)) / 2
}

#' Louis observed-information gate covariance (analytic, classification-aware).
#'
#' Applies Louis's (1982) identity to the gate block: the observed information is
#' the complete-data information minus the missing information induced by the
#' latent class labels,
#' `I_obs = A - sum_i ( E[S_i S_i' | y] - s_i s_i' )`,
#' where `A` is the complete-data gate information (the gate Newton information at
#' the fitted probabilities), `s_i = sum_k p_ik g_ik` is the conditional score and
#' `g_ik` the gate score were observation `i` in class `k`. The cross-information
#' with the component coefficients is O(1/n) and omitted (DESIGN sec. 2.4), so this
#' is the gate-block marginal. Cheaper than the multiple-imputation variance and a
#' useful cross-check. Returns `solve(I_obs)`.
#' @keywords internal
gate_vcov_louis <- function(Z, posterior, prior) {
  n <- nrow(Z); G <- ncol(posterior); q1 <- ncol(Z); K <- G - 1L
  if (K < 1L) return(matrix(0, 0, 0))
  pidx <- 2:G
  ## complete-data gate information A (= negative gate Hessian at fitted probs)
  A <- matrix(0, q1 * K, q1 * K)
  for (a in seq_len(K)) {
    ia <- ((a - 1L) * q1 + 1L):(a * q1)
    for (b in seq_len(K)) {
      ib <- ((b - 1L) * q1 + 1L):(b * q1)
      w <- prior[, pidx[a]] * ((a == b) - prior[, pidx[b]])
      A[ia, ib] <- crossprod(Z, w * Z)
    }
  }
  ## missing information: sum_i ( sum_k p_ik g_ik g_ik' - s_i s_i' )
  Mmiss <- matrix(0, q1 * K, q1 * K)
  ## coefficient of z_i in block a of the gate score for class k: (1{k=a+1} - pi_ia)
  for (i in seq_len(n)) {
    zi <- Z[i, ]; pic <- prior[i, pidx]                # length K
    Gmat <- matrix(0, q1 * K, G)                       # columns = g_ik
    for (a in seq_len(K)) {
      ia <- ((a - 1L) * q1 + 1L):(a * q1)
      coef_k <- ((seq_len(G) == pidx[a]) - pic[a])     # length G
      Gmat[ia, ] <- outer(zi, coef_k)
    }
    pw <- posterior[i, ]
    s_i <- Gmat %*% pw
    Mmiss <- Mmiss + Gmat %*% (pw * t(Gmat)) - tcrossprod(s_i)
  }
  Iobs <- A - Mmiss
  V <- tryCatch(solve(Iobs), error = function(e) MASS_ginv(Iobs))
  (V + t(V)) / 2
}

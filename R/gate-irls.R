## Weighted multinomial-logit gate (the location-varying mixing model). -------
##
## Maximises Q(gamma) = sum_i sum_k p_ik log pi_ik(gamma), pi = softmax(Z gamma),
## class 1 the reference (gamma_1 = 0). With fractional responses p_ik this is
## the gate block of the mixture Q-function (McLachlan & Peel 2000), the same
## target flexmix's FLXPmultinom hits via nnet::multinom (Grun & Leisch 2008).

#' Row-wise softmax over (G-1) linear predictors plus a zero reference column.
#' @keywords internal
softmax_rows <- function(eta) {
  full <- cbind(0, eta)                       # reference class 1 = 0
  full <- full - apply(full, 1L, max)         # overflow guard
  ex <- exp(full)
  ex / rowSums(ex)
}

#' Gate probabilities pi_ik from gate coefficients and gating design.
#' @param gamma A `(q+1) x (G-1)` coefficient matrix (columns = classes 2..G).
#' @param Z A gating design matrix `n x (q+1)`.
#' @return An `n x G` matrix of mixing probabilities.
#' @keywords internal
gate_predict <- function(gamma, Z) softmax_rows(Z %*% gamma)

#' Fit a weighted multinomial logit by ridge-penalised Newton/IRLS.
#'
#' @param Z Gating design `n x (q+1)`.
#' @param P Fractional responses `n x G` (responsibilities; rows sum to 1).
#' @param lambda Ridge penalty.
#' @param maxit,tol Newton iterations / tolerance.
#' @return A list with `gamma` (`(q+1) x (G-1)`), `hessian`, `pi`, `converged`.
#' @keywords internal
irls_multinom_fit <- function(Z, P, lambda = 1e-3, maxit = 50L, tol = 1e-8) {
  n <- nrow(Z); q1 <- ncol(Z); G <- ncol(P)
  if (G < 2L) return(list(gamma = matrix(0, q1, 0), hessian = matrix(0, 0, 0),
                          pi = matrix(1, n, 1), converged = TRUE))
  K <- G - 1L
  gamma <- matrix(0, q1, K)                   # classes 2..G
  pidx <- 2:G
  for (it in seq_len(maxit)) {
    pis <- softmax_rows(Z %*% gamma)          # n x G
    ## gradient (length q1*K)
    g <- numeric(q1 * K)
    for (a in seq_len(K)) {
      r <- P[, pidx[a]] - pis[, pidx[a]]
      g[((a - 1L) * q1 + 1L):(a * q1)] <- crossprod(Z, r) - lambda * gamma[, a]
    }
    ## Hessian (q1*K square), block(a,b) = -Z' W_ab Z, W_ab = pi_a(1{a=b}-pi_b)
    H <- matrix(0, q1 * K, q1 * K)
    for (a in seq_len(K)) {
      ia <- ((a - 1L) * q1 + 1L):(a * q1)
      for (b in seq_len(K)) {
        ib <- ((b - 1L) * q1 + 1L):(b * q1)
        w <- pis[, pidx[a]] * ((a == b) - pis[, pidx[b]])
        block <- -crossprod(Z, w * Z)
        if (a == b) block <- block - lambda * diag(q1)
        H[ia, ib] <- block
      }
    }
    step <- tryCatch(solve(H, g), error = function(e) solve(H - 1e-6 * diag(q1 * K), g))
    gamma_new <- gamma - matrix(step, q1, K)
    if (max(abs(gamma_new - gamma)) < tol) { gamma <- gamma_new; break }
    gamma <- gamma_new
  }
  list(gamma = gamma, hessian = H, pi = softmax_rows(Z %*% gamma),
       converged = it < maxit)
}

#' Sandwich covariance for the gate coefficients (the inference Furno lacks).
#' `V = A^{-1} B A^{-1}`, A = -Hessian of Q, B = sum_i s_i s_i'.
#' @keywords internal
gate_sandwich_vcov <- function(Z, P, fit) {
  n <- nrow(Z); q1 <- ncol(Z); G <- ncol(P); K <- G - 1L
  if (K < 1L) return(matrix(0, 0, 0))
  pis <- fit$pi; pidx <- 2:G
  S <- matrix(0, n, q1 * K)
  for (a in seq_len(K)) {
    r <- P[, pidx[a]] - pis[, pidx[a]]
    S[, ((a - 1L) * q1 + 1L):(a * q1)] <- Z * r
  }
  A <- -fit$hessian
  B <- crossprod(S)
  Ainv <- tryCatch(solve(A), error = function(e) MASS_ginv(A))
  V <- Ainv %*% B %*% Ainv
  (V + t(V)) / 2
}

#' Minimal pseudo-inverse (avoids a MASS dependency).
#' @keywords internal
MASS_ginv <- function(A, tol = 1e-10) {
  s <- svd(A); d <- s$d
  dinv <- ifelse(d > tol * max(d), 1 / d, 0)
  s$v %*% (dinv * t(s$u))
}

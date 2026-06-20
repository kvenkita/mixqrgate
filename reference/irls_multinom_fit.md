# Fit a weighted multinomial logit by ridge-penalised Newton/IRLS.

Fit a weighted multinomial logit by ridge-penalised Newton/IRLS.

## Usage

``` r
irls_multinom_fit(Z, P, lambda = 0.001, maxit = 50L, tol = 1e-08)
```

## Arguments

- Z:

  Gating design `n x (q+1)`.

- P:

  Fractional responses `n x G` (responsibilities; rows sum to 1).

- lambda:

  Ridge penalty.

- maxit, tol:

  Newton iterations / tolerance.

## Value

A list with `gamma` (`(q+1) x (G-1)`), `hessian`, `pi`, `converged`.

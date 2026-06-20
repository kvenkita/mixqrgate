# Multiple-imputation gate covariance (propagates classification uncertainty).

Draws hard labels from the posterior, refits the gate, and combines the
within- and between-imputation variance: `V = V_W + (1 + 1/B) V_B`.

## Usage

``` r
gate_vcov_mi(Z, posterior, ridge, B = 200L, maxit = 50L, tol = 1e-08)
```

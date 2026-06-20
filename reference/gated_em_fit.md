# One gated-EM fit from a single initial responsibility matrix.

One gated-EM fit from a single initial responsibility matrix.

## Usage

``` r
gated_em_fit(y, X, Z, G, tau, method, p_init, control)
```

## Arguments

- y, X, Z:

  Response, component design, gating design.

- G:

  Number of components.

- tau:

  Quantile level.

- method:

  `"ald"` or `"kde"`.

- p_init:

  Initial `n x G` responsibilities.

- control:

  A
  [`mixqrgate_control()`](https://kvenkita.github.io/mixqrgate/reference/mixqrgate_control.md)
  list.

## Value

A list with the fitted state (beta, gate, prior, posterior, loglik...).

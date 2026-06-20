# Plot a gated mixture fit

`which = "gating"` draws the class-average gate probability against the
quantile level – the location-varying mixing picture that is Furno's
headline finding. `which = "fit"` draws the data coloured by class with
the component quantile lines at the first grid point.

## Usage

``` r
# S3 method for class 'mixqrgate'
plot(x, which = c("gating", "fit"), ...)
```

## Arguments

- x:

  A `"mixqrgate"` object.

- which:

  `"gating"` (default) or `"fit"`.

- ...:

  Passed to
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html).

## Value

Invisibly `x`.

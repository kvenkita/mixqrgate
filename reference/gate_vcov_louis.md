# Louis observed-information gate covariance (analytic, classification-aware).

Applies Louis's (1982) identity to the gate block: the observed
information is the complete-data information minus the missing
information induced by the latent class labels,
`I_obs = A - sum_i ( E[S_i S_i' | y] - s_i s_i' )`, where `A` is the
complete-data gate information (the gate Newton information at the
fitted probabilities), `s_i = sum_k p_ik g_ik` is the conditional score
and `g_ik` the gate score were observation `i` in class `k`. The
cross-information with the component coefficients is O(1/n) and omitted
(DESIGN sec. 2.4), so this is the gate-block marginal. Cheaper than the
multiple-imputation variance and a useful cross-check. Returns
`solve(I_obs)`.

## Usage

``` r
gate_vcov_louis(Z, posterior, prior)
```

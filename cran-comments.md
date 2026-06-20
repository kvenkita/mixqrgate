## Submission summary

First CRAN submission of **mixqrgate**, a companion to **mixqr** that adds a
concomitant, quantile-indexed mixing gate (location-varying gating) to finite
mixtures of quantile regressions, with classification-aware (Louis
observed-information and multiple-imputation) standard errors on the gate.

## IMPORTANT ordering

mixqrgate `Imports: mixqr (>= 0.1.1)`. **Submit only after mixqr is accepted on
CRAN.** The development `Remotes:` field has been removed for submission.

## Test environments

* Local: Windows 11, R 4.4.x (with mixqr installed)
* (Recommended: win-builder, R-hub, macOS before submission.)

## R CMD check results

0 ERRORs | 0 WARNINGs | NOTEs as below.

* **New submission.**
* **Possibly invalid URLs** (`github.com/kvenkita/mixqrgate`,
  `kvenkita.github.io/mixqrgate`): public at release. *(Action: create the repo /
  site, or remove the URLs.)*
* While mixqr is not yet on CRAN, an "Imports field ... not available" NOTE may
  appear locally; it resolves once mixqr is published.
* `docs/`, `_pkgdown.yml`, and the reference-manual PDF are excluded via
  `.Rbuildignore`.

## Downstream dependencies

None.

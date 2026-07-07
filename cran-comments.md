## Submission summary

First CRAN submission of **mixqrgate**, a companion to **mixqr** that adds a
concomitant, quantile-indexed mixing gate (location-varying gating) to finite
mixtures of quantile regressions, with classification-aware (Louis
observed-information and multiple-imputation) standard errors on the gate.

## Dependency

mixqrgate `Imports: mixqr (>= 0.1.1)`. **mixqr is now published on CRAN**
(currently 0.2.0), so this import resolves at install time. The development
`Remotes:` field has been removed.

## Test environments

* Local: Windows 11, R 4.4.3 (with mixqr 0.2.0 installed from CRAN)
* (Recommended before submission: win-builder devel/release, R-hub, macbuilder.)

## R CMD check results

0 ERRORs | 0 WARNINGs | 1 NOTE.

* **New submission.**
* "Possibly misspelled words in DESCRIPTION: Furno" — *Furno* is a surname
  (Marilena Furno, author of the location-varying-mixing method the package
  implements), not a misspelling.

R-hub (R-devel on linux, macOS x86_64, macOS arm64, and Windows) returns
`Status: OK` on all four platforms. On win-builder (R-release and R-devel) the
only NOTE is the one above.

The package `URL`/`BugReports` (github.com/kvenkita/mixqrgate and the pkgdown
site kvenkita.github.io/mixqrgate) are live, so the earlier invalid-URL NOTE no
longer appears. `docs/`, `_pkgdown.yml`, the reference-manual PDF, and
`.projecthub.yml` are excluded via `.Rbuildignore`.

## Downstream dependencies

None.

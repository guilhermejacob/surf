# surf 1.0.1

* Tests comparing linearization and replicate influence functions now use
  `expect_equal()` instead of `expect_identical()`, so they no longer fail on
  platforms with alternative BLAS libraries (e.g. ATLAS) because of
  floating-point differences. This addresses the issue that led to the
  package being archived on CRAN on 2023-01-17.
* Added `Authors@R` field to DESCRIPTION.
* Replaced `class(x) != "formula"` with `inherits()` in `svyflow()`.
* Renamed internal helper `format.perc()` to `format_perc()` so it is not
  mistaken for an S3 method of `format()`.
* CITATION now uses `bibentry()` instead of the deprecated `citEntry()`, and
  cites the final master's dissertation (2021) instead of the dissertation
  project.
* `BugReports` now points to the GitHub issues page.
* Continuous integration moved from Travis CI to GitHub Actions.
* Removed unused internal helper functions.
* Removed unused dependencies: 'Matrix' and 'abind' (no longer imported),
  'sampling', 'knitr' and 'rmarkdown' (no longer suggested). 'stats' moved
  from Depends to Imports.

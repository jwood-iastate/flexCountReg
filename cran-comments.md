## Resubmission

This is a resubmission. In response to the automated incoming checks of
the previous submission, I have:

* Removed the link to https://www.gnu.org/software/gsl/doc/html/specfunc.html
  from man/NegativeBinomialLindley.Rd. The site was timing out.
* Added usage sections for the exported aliases `countreg.rp()` and
  `poislind_re()`, which r-devel on Debian reported as exported functions
  without usage information.
* Reduced the check time (the previous submission took 59 minutes on
  r-devel-windows-x86_64):
  * Ten specialized vignettes are now articles on the package website
    only. Of the 16 vignettes that remain, the 13 slowest are
    precomputed, so building them only formats text.
  * The slowest test files and tests are skipped on CRAN with
    `skip_on_cran()`. They still run on GitHub Actions.
  * The slowest examples are faster: the latent-class example in
    `countreg_mix()` and the Conway-Maxwell-Poisson example in `countreg()`
    use a subset of the data, and the examples of `countreg_hier()`,
    `countreg_rp()`, `poisLind.re()` and `predict()` use faster settings.

  With these changes, `R CMD check --as-cran` takes under 8 minutes
  locally on Windows, down from about 73 minutes before.

The possibly misspelled words reported in DESCRIPTION are explained under
"R CMD check results" below.

## Submission

This is an update of flexCountReg from version 0.1.1 to 1.0.0. It is a
major release:

* Most of the package has been rewritten for numerical stability,
  including adaptive numerical Hessians for the standard errors, analytic
  gradients for more families, and more reliable quadrature.
* The package now works with tidymodels: `count_reg()` is a parsnip
  model with every estimator as an engine.
* It adds functionality and many model types: 28 count families,
  user-defined count distributions, smooth and time-varying effects, and
  hierarchical, fixed-effects, finite-mixture and latent-class,
  multivariate and total-plus-allocation count models.

NEWS.md lists the changes in detail.

## Test environments

* Local: Windows 11, R 4.6.2
* Local: MacOS 27.2.1, R 4.6.2

## R CMD check results

0 errors | 0 warnings | 0 notes

The CRAN incoming feasibility check reports possibly misspelled words in
DESCRIPTION. All of them are spelled correctly:

* Surnames of cited authors: Dhaene, Einbeck, Fasiolo, Grün, Hausman,
  Jochmans, Karlis, Kleiber, Leisch, Liang, Mannering, Mundlak,
  Nikoloulopoulos, Pinheiro, Shabab, Smyth, Waterman, Wedel, Wooldridge
  and Zeileis.
* Names of count distributions: Delaporte, Lindley, Polya (as in
  Polya-Aeppli), Aeppli and Sichel.
* Standard technical terms: elasticities, rootograms and underreporting.

## Reverse dependencies

There are currently no reverse dependencies on CRAN.

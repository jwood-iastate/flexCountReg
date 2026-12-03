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

## Reverse dependencies

There are currently no reverse dependencies on CRAN.

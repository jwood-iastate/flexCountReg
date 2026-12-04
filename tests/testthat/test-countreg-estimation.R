# Regression tests for countreg() estimation fixes (data handling, offsets,
# standard errors, underreporting sign and input validation).

test_that("formula offset equals offset argument and matches MASS::glm.nb", {
  d <- washington_roads
  a <- countreg(Total_crashes ~ lnaadt + offset(lnlength), d, method = "BFGS")
  b <- countreg(Total_crashes ~ lnaadt, d, offset = "lnlength",
                method = "BFGS")
  m <- MASS::glm.nb(Total_crashes ~ lnaadt + offset(lnlength), d)
  expect_equal(a$model$estimate[1:2], b$model$estimate[1:2],
               tolerance = 1e-6)
  expect_equal(unname(a$model$estimate[1:2]), unname(coef(m)),
               tolerance = 1e-3)
  expect_equal(a$model$maximum, as.numeric(logLik(m)), tolerance = 1e-5)
  expect_equal(predict(a, newdata = d), as.numeric(fitted(m)), tolerance = 1e-3)
})

test_that("giving both a formula offset and the offset argument is an error", {
  expect_error(
    countreg(Total_crashes ~ lnaadt + offset(lnlength), washington_roads,
             offset = "lnlength"),
    "not both")
})

test_that("several offset columns are summed", {
  d <- washington_roads
  d$half <- d$lnlength / 2
  a <- countreg(Total_crashes ~ lnaadt, d, offset = c("half", "half"),
                method = "BFGS")
  b <- countreg(Total_crashes ~ lnaadt, d, offset = "lnlength",
                method = "BFGS")
  expect_equal(a$model$estimate, b$model$estimate, tolerance = 1e-6)
})

test_that("weights as a column or a vector match MASS::glm.nb", {
  d <- washington_roads
  d$w <- rep(1:3, length.out = nrow(d))
  a <- countreg(Total_crashes ~ lnaadt, d, weights = "w", method = "BFGS")
  b <- countreg(Total_crashes ~ lnaadt, d, weights = d$w, method = "BFGS")
  m <- MASS::glm.nb(Total_crashes ~ lnaadt, d, weights = w)
  expect_equal(a$model$estimate, b$model$estimate, tolerance = 1e-6)
  expect_equal(unname(a$model$estimate[1:2]), unname(coef(m)),
               tolerance = 1e-3)
})

test_that("missing values in an auxiliary formula drop the same rows", {
  d <- washington_roads
  d$ShouldWidth04[1:5] <- NA
  m <- suppressMessages(
    countreg(Total_crashes ~ lnaadt, d, dis_param_formula_1 = ~ShouldWidth04,
             method = "BFGS"))
  expect_equal(m$model$nobs, nrow(d) - 5)
  expect_equal(m$model$n_dropped, 5)
  ref <- countreg(Total_crashes ~ lnaadt, d[-(1:5), ],
                  dis_param_formula_1 = ~ShouldWidth04, method = "BFGS")
  expect_equal(m$model$estimate, ref$model$estimate, tolerance = 1e-6)
})

test_that("bootstrapped SEs are stored by parameter name", {
  skip_on_cran() # slow: keeps R CMD check short on CRAN
  set.seed(42)
  m <- countreg(Total_crashes ~ lnaadt + lnlength, washington_roads,
                method = "BFGS", stderr = "boot", bootstraps = 20)
  expect_identical(names(m$model$se), names(m$model$estimate))
  expect_identical(rownames(m$model$vcov), names(m$model$estimate))
  expect_equal(m$model$vcov_type, "bootstrap")
  expect_equal(m$model$n_boot_ok, 20)
  h <- sqrt(diag(solve(-m$model$hessian)))
  # Each bootstrap SE is close to its own Hessian SE (not another term's)
  expect_true(all(abs(m$model$se / h - 1) < 0.5))
  tab <- tibble::as_tibble(summary(m))
  expect_equal(tab$`Std. Err.`, unname(round(m$model$se, 3)))
})

test_that("stderr options are validated and stored", {
  skip_on_cran() # slow: keeps R CMD check short on CRAN
  d <- washington_roads
  r <- countreg(Total_crashes ~ lnaadt, d, method = "BFGS", stderr = "Robust")
  expect_equal(r$model$stderr, "robust")
  expect_equal(r$model$vcov_type, "robust")
  expect_equal(unname(r$model$se),
               unname(sqrt(diag(sandwich::sandwich(r$model)))),
               tolerance = 1e-8)
  expect_error(countreg(Total_crashes ~ lnaadt, d, stderr = "bootstrapped"))
  expect_message(
    countreg(Total_crashes ~ lnaadt, d[1:200, ], method = "BFGS",
             stderr = "boot", max.iters = 50),
    "200 bootstrap")
})

test_that("probit and logit underreporting share the same sign convention", {
  skip_on_cran() # slow: keeps R CMD check short on CRAN
  set.seed(3)
  n <- 3000
  x <- rnorm(n)
  z <- rbinom(n, 1, 0.5)
  mu <- exp(0.5 + 0.3 * x)
  p_rep <- plogis(-0.5 + 2 * z)
  y <- rbinom(n, rnbinom(n, size = 2, mu = mu), p_rep)
  sim <- data.frame(y, x, z)
  # The binary reporting variable separates reporting from the count mean
  # only through the link's curvature: the likelihood has a nearly flat
  # ridge, and where the optimizer stops on it (and so whether the
  # identification warning fires) depends on the platform's floating point.
  # The warning itself is tested directly below.
  lg <- fcr_quiet_ridge(
    countreg(y ~ x, sim, underreport_formula = ~z, method = "BFGS"))
  pr <- fcr_quiet_ridge(
    countreg(y ~ x, sim, underreport_formula = ~z,
             underreport_family = "probit", method = "BFGS"))
  b_lg <- lg$model$estimate["Underreporting:z"]
  b_pr <- pr$model$estimate["Underreporting:z"]
  expect_gt(b_lg, 0)
  expect_gt(b_pr, 0)
  expect_error(countreg(y ~ x, sim, underreport_formula = ~z,
                        underreport_family = "probti"))
})

test_that("invalid inputs fail early with clear errors", {
  d <- washington_roads
  expect_error(countreg(Total_crashes ~ lnaadt, d, family = "NB3"),
               "Unknown `family`")
  expect_error(countreg(Total_crashes ~ lnaadt, d, family = "Poisson",
                        dis_param_formula_1 = ~speed50),
               "no distribution parameter")
  expect_error(countreg(Total_crashes ~ lnaadt, d, family = "NB2",
                        dis_param_formula_2 = ~speed50),
               "no second distribution parameter")
  expect_error(countreg(Total_crashes ~ lnaadt, d, start.vals = c(0, 1)),
               "has 3 parameter")
  expect_error(countreg(Total_crashes ~ lnaadt, d,
                        start.vals = c(a = 0, b = 1, c = 0)),
               "do not match")
  expect_error(countreg(Total_crashes ~ lnaadt, d, method = "BFSG"),
               "`method` must be one of")
})

test_that("named start values are matched by name", {
  d <- washington_roads
  sv <- c(`ln(alpha)` = 0, lnaadt = 0.5, `(Intercept)` = -4)
  m <- countreg(Total_crashes ~ lnaadt, d, start.vals = sv, method = "BFGS")
  ref <- countreg(Total_crashes ~ lnaadt, d, method = "BFGS")
  expect_equal(m$model$estimate, ref$model$estimate, tolerance = 1e-3)
})

test_that("convergence is reported", {
  m <- countreg(Total_crashes ~ lnaadt, washington_roads, method = "BFGS")
  expect_true(m$model$converged)
  expect_warning(
    countreg(Total_crashes ~ lnaadt, washington_roads, method = "NM",
             max.iters = 3),
    "did not report convergence")
})

test_that("analytic gradients match numeric gradients (Poisson, NB1, NB2)", {
  d <- washington_roads
  w <- rep(1:3, length.out = nrow(d))
  X <- model.matrix(~ lnaadt + lnlength, d)
  W <- model.matrix(~ speed50, d)
  y <- d$Total_crashes
  off <- rep(0.1, nrow(d))
  for (fam in c("POISSON", "NB1", "NB2")) {
    Wa <- if (fam == "POISSON") NULL else W
    p <- c(-8, 1, 0.7, if (fam != "POISSON") c(-0.5, 0.3))
    ll <- function(p) {
      mu <- as.vector(exp(X %*% p[1:3] + off))
      a <- if (!is.null(Wa)) as.vector(exp(Wa %*% p[4:5]))
      w * switch(fam,
                 POISSON = dpois(y, mu, log = TRUE),
                 NB2 = dnbinom(y, size = 1 / a, mu = mu, log = TRUE),
                 NB1 = dnbinom(y, size = mu / a, mu = mu, log = TRUE))
    }
    num <- maxLik::numericGradient(ll, p)
    an <- .fcr_analytic_grad(fam, p, y, X, off, Wa, w)
    expect_equal(an, num, tolerance = 1e-6, ignore_attr = TRUE)
  }
  # All optimizers reach the same maximum
  lls <- vapply(c("BFGS", "BHHH", "NR"), function(meth) {
    countreg(Total_crashes ~ lnaadt + lnlength, d,
             dis_param_formula_1 = ~ speed50, method = meth)$model$maximum
  }, numeric(1))
  expect_lt(diff(range(lls)), 1e-4)
})

test_that("the identification check warns when variances are not available", {
  chk <- getFromNamespace(".fcr_check_report_identification", "flexCountReg")
  nm <- c("(Intercept)", "x", "Underreporting:(Intercept)")
  # A singular Hessian (as on some platforms for a flat ridge) gives NA
  # variances for the flat parameters: still a weak-identification warning
  named <- function(M) { dimnames(M) <- list(nm, nm); M }
  V <- named(diag(3))
  V[c(1, 3), ] <- NA
  V[, c(1, 3)] <- NA
  expect_warning(chk(V), "weakly identified")
  # An indefinite covariance matrix
  V2 <- matrix(c(1, 0, 2, 0, 1, 0, 2, 0, 1), 3, dimnames = list(nm, nm))
  expect_warning(chk(V2), "weakly identified")
  # Positive definite, but the count and reporting intercepts are almost
  # perfectly correlated (a nearly flat ridge)
  V3 <- named(matrix(c(1, 0, -0.999, 0, 1, 0, -0.999, 0, 1), 3))
  expect_warning(chk(V3), "have correlation -0.999")
  # A well-identified model: no warning
  expect_silent(chk(named(diag(3))))
})

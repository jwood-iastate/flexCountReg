# PDF ----

test_that("Generalized Waring PDF", {
  
  expect_equal(dgwar(0, mu=1, k=2, rho=3), 0.6)
})

test_that("Generalized Waring CDF", {
  
  pdf_vals <- pgwar(c(0,1,2,3), mu=1, k=2, rho=3)
  expect_true(length(pdf_vals)==4)
})




# Random samples ----

test_that("Generalized Waring Samples", {
  
  set.seed(666)
  gwsamples <- rgwar(100, mu=1, k=2, rho=3)
  expect_true(length(gwsamples)==100)
})




# library(testthat)
# 
# 
# plot(\(x) dtri(x, mode=8, upper=13, lower=1), 0, 14)
# ptri(c(0, 1, 2, 3, 5, 7, 9, 10), mode = 3, upper=9, lower = 1)

# qtri(c(0.1, 0.3, 0.5, 0.9, 0.95), mode = 3, upper = 9, lower = 1)
# rtri(30, mode = 5, sigma = 3)



# Changes to Generalized Waring ----
test_that("Generalized Waring accepts rho = 2", {
  y <- 0:20
  pmf <- dgwar(y, mu = 1, k = 2, rho = 2)
  cdf <- pgwar(y, mu = 1, k = 2, rho = 2)
  
  # rho = 2 has an infinite variance, but the PMF and mean are valid.
  expect_true(all(is.finite(pmf)))
  expect_equal(pmf[1], 0.6857142857142857, tolerance = 1e-12)
  expect_equal(cdf, cumsum(pmf), tolerance = 1e-10)
  expect_true(sum(pmf) < 1) # the omitted tail is positive
})

test_that("Generalized Waring uses one consistent rho domain", {
  # rho > 1 is sufficient for the mean parameterization.
  expect_true(is.finite(dgwar(0, mu = 1, k = 2, rho = 1.01)))
  expect_true(is.finite(pgwar(0, mu = 1, k = 2, rho = 1.01)))
  
  # rho <= 1 does not define the requested mean parameterization.
  expect_warning(expect_true(is.nan(dgwar(0, mu = 1, k = 2, rho = 1))),
                 "NaN")
  expect_warning(expect_true(is.nan(pgwar(0, mu = 1, k = 2, rho = 1))),
                 "NaN")
  expect_warning(expect_true(is.nan(dgwar(0, mu = 1, k = 2, rho = 0.5))),
                 "NaN")
})

test_that("Generalized Waring gives NaN for invalid k before gamma evaluation", {
  for (bad_k in c(0, -1, Inf, -Inf)) {
    expect_warning(expect_true(is.nan(dgwar(0, mu = 1, k = bad_k, rho = 3))),
                   "NaN")
    expect_warning(expect_true(is.nan(pgwar(0, mu = 1, k = bad_k, rho = 3))),
                   "NaN")
  }
  # Missing parameters give NA, without a warning
  for (bad_k in c(NA_real_, NaN)) {
    expect_true(is.na(dgwar(0, mu = 1, k = bad_k, rho = 3)))
    expect_true(is.na(pgwar(0, mu = 1, k = bad_k, rho = 3)))
  }
})

test_that("Generalized Waring PMF and CDF agree at rho = 2", {
  y <- 0:6
  expect_equal(
    dgwar(y, mu = 1, k = 2, rho = 2),
    diff(c(0, pgwar(y, mu = 1, k = 2, rho = 2))),
    tolerance = 1e-10
  )
})

# Large means and limiting parameter values ----
test_that("Generalized Waring density is accurate at very large means", {
  # Reference values computed with 230-digit arithmetic. Differences of
  # lgamma() values returned 0 (probability 1) at mu = 1e20 and above.
  mu <- c(1e2, 1e6, 1e10, 1e14, 1e20, 1e100)
  ref <- c(-4.49870903621518, -15.406028658584, -26.4584222744717,
           -37.5108307193601, -54.0894433889171, -275.137612316345)
  expect_equal(dgwar(5, mu, k = 1.2, rho = 3, log = TRUE), ref,
               tolerance = 1e-12)
  expect_equal(dgwar(5, mu, k = 1.2, rho = 3), exp(ref), tolerance = 1e-10)

  # The log density falls with mu. For large a = mu (rho - 1) / k,
  # G(a + rho) G(a + y) / [G(a) G(a + k + rho + y)] behaves like a^(-k), so
  # its slope in log(mu) tends to -k for every y and rho.
  mu <- 10^(3:100)
  high <- mu[-1] > 1e12
  for (y in c(0, 1, 5, 40)) {
    for (k in c(0.4, 1.2, 6)) {
      for (rho in c(1.5, 3, 8)) {
        lp <- dgwar(y, mu, k = k, rho = rho, log = TRUE)
        expect_true(all(diff(lp) < 0))
        slope <- diff(lp) / diff(log(mu))
        expect_equal(slope[high], rep(-k, sum(high)), tolerance = 1e-8)
      }
    }
  }
})

test_that("Generalized Waring density is accurate at its NB and Poisson limits", {
  # 230-digit reference values
  expect_equal(dgwar(2, mu = 3, k = 1.5, rho = 1e12, log = TRUE),
               -1.83023998979637, tolerance = 1e-12)
  expect_equal(dgwar(4, mu = 3, k = 1e8, rho = 1e12, log = TRUE),
               -1.78365468845442, tolerance = 1e-12)
  expect_equal(dgwar(0:20, mu = 3, k = 1.5, rho = 1e12),
               dnbinom(0:20, mu = 3, size = 1.5), tolerance = 1e-9)
  expect_equal(dgwar(0:20, mu = 3, k = 1e10, rho = 1e20), dpois(0:20, 3),
               tolerance = 1e-8)
})

test_that("Generalized Waring density is unchanged at ordinary values", {
  direct <- function(y, mu, k, rho) {
    a <- mu * (rho - 1) / k
    lgamma(a + y) + lgamma(k + y) + lgamma(k + rho) + lgamma(a + rho) -
      lgamma(a) - lgamma(k) - lgamma(rho) - lgamma(a + k + rho + y) -
      lgamma(y + 1)
  }
  g <- expand.grid(y = c(0, 1, 2, 5, 20, 100), mu = c(0.05, 1, 4, 30),
                   k = c(0.3, 1.2, 10), rho = c(1.5, 3, 14.5, 20))
  expect_equal(dgwar(g$y, g$mu, g$k, g$rho, log = TRUE),
               direct(g$y, g$mu, g$k, g$rho), tolerance = 1e-10)

  # Sums to 1, with the stated mean
  for (mu in c(0.5, 4, 20)) {
    for (k in c(0.5, 3)) {
      y <- 0:20000
      pmf <- dgwar(y, mu = mu, k = k, rho = 6)
      expect_equal(sum(pmf), 1, tolerance = 1e-8)
      expect_equal(sum(y * pmf), mu, tolerance = 1e-6)
    }
  }
})

test_that("Generalized Waring CDF agrees with the density at large means", {
  for (mu in c(1e2, 1e6, 1e14, 1e20, 1e100)) {
    expect_equal(pgwar(5, mu = mu, k = 1.2, rho = 3) /
                   sum(dgwar(0:5, mu = mu, k = 1.2, rho = 3)),
                 1, tolerance = 1e-10)
  }
  expect_equal(pgwar(5, mu = 1e20, k = 1.2, rho = 3, lower.tail = FALSE), 1)
})

test_that("BFGS GW fits do not drift to enormous means", {
  # With these data the line search reached means where the density used to
  # be wrong: seed 8 'converged' at logLik 0 and seed 9 at logLik 50642.
  for (seed in c(8, 9)) {
    set.seed(seed)
    n <- 114
    d <- data.frame(x1 = rnorm(n), x2 = rnorm(n), x3 = rbinom(n, 1, 0.4),
                    x4 = rnorm(n), x5 = rnorm(n), x6 = rbinom(n, 1, 0.5),
                    x7 = rnorm(n))
    d$y <- rnbinom(n, mu = exp(1 + 0.5 * d$x1 + 0.3 * d$x2 - 0.4 * d$x3),
                   size = 1.2)
    fit <- function(method) {
      # The GW is close to its NB2 limit here, so the Hessian can be
      # near-singular
      suppressWarnings(countreg(y ~ x1 + x2 + x3, data = d, family = "GW",
                                method = method, max.iters = 3000))
    }
    bfgs <- fit("BFGS")
    nm <- fit("NM")
    ll <- as.numeric(logLik(bfgs))
    expect_lt(ll, -100)
    expect_lt(abs(ll - as.numeric(logLik(nm))), 0.05)
    expect_lt(max(predict(bfgs, data = d)), 1e3)
  }
})

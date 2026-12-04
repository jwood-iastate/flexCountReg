# zero_test(), bootstrap_lrtest() and the boundary LR test of regCompTest()
# for a constant zero-inflation component.

zt_data <- function(n = 400, zi = 0.25, seed = 11) {
  set.seed(seed)
  x <- rnorm(n)
  mu <- exp(0.8 + 0.4 * x)
  y <- rnbinom(n, size = 3, mu = mu)
  y[runif(n) < zi] <- 0
  data.frame(x = x, y = y)
}

test_that("the exact test equals a hand computation", {
  d <- data.frame(y = c(0, 1, 0, 2, 0, 3, 1, 0, 4, 1))
  m <- countreg(y ~ 1, data = d, family = "POISSON", method = "BFGS")
  t <- zero_test(m)
  expect_s3_class(t, "htest")
  # Intercept-only Poisson: every p_i is the same, so Z is binomial
  p <- dpois(0, exp(coef(m)[["(Intercept)"]]))
  n <- nrow(d)
  z <- sum(d$y == 0)
  upper <- pbinom(z, n, p, lower.tail = FALSE) + dbinom(z, n, p) / 2
  lower <- pbinom(z - 1, n, p) + dbinom(z, n, p) / 2
  expect_equal(unname(t$statistic), z)
  expect_equal(unname(t$estimate), n * p, tolerance = 1e-6)
  expect_equal(t$p.value, min(1, 2 * min(upper, lower)), tolerance = 1e-6)
  expect_equal(unname(t$null_interval), qbinom(c(0.025, 0.975), n, p))
  expect_named(t$null_interval, c("lower", "upper"))
  expect_equal(zero_test(m, alternative = "greater")$p.value, upper,
               tolerance = 1e-6)
  expect_equal(zero_test(m, alternative = "less")$p.value, lower,
               tolerance = 1e-6)
  expect_match(t$method, "Exact Poisson-binomial test of zero modification")
  expect_identical(t$value, 0L)
})

test_that("any count value can be tested", {
  d <- data.frame(y = c(0, 1, 0, 2, 0, 3, 1, 0, 4, 1))
  m <- countreg(y ~ 1, data = d, family = "POISSON", method = "BFGS")
  t <- zero_test(m, value = 1)
  p <- dpois(1, exp(coef(m)[["(Intercept)"]]))
  z <- sum(d$y == 1)
  upper <- pbinom(z, 10, p, lower.tail = FALSE) + dbinom(z, 10, p) / 2
  lower <- pbinom(z - 1, 10, p) + dbinom(z, 10, p) / 2
  expect_equal(unname(t$statistic), z)
  expect_equal(t$p.value, min(1, 2 * min(upper, lower)), tolerance = 1e-6)
  expect_match(t$method, "count-1 modification")
  expect_error(zero_test(m, value = -1), "non-negative whole number")
  expect_error(zero_test(m, value = 1.5), "non-negative whole number")
})

test_that("frequency weights give the same result as expanded rows", {
  d <- zt_data(60)
  d$w <- rep(1:3, length.out = nrow(d))
  mw <- countreg(y ~ x, data = d, family = "NB2", weights = "w",
                 method = "BFGS")
  de <- d[rep(seq_len(nrow(d)), d$w), ]
  me <- countreg(y ~ x, data = de, family = "NB2", method = "BFGS")
  tw <- zero_test(mw)
  te <- zero_test(me)
  expect_equal(unname(tw$statistic), unname(te$statistic))
  expect_equal(unname(tw$estimate), unname(te$estimate), tolerance = 1e-4)
  expect_equal(tw$p.value, te$p.value, tolerance = 1e-3)
  expect_equal(tw$null_interval, te$null_interval)
  # The bootstrap needs one simulated outcome per observation
  expect_error(zero_test(mw, method = "bootstrap", B = 5),
               "frequency weights")
})

test_that("the normal approximation agrees with the exact test", {
  d <- zt_data(800, zi = 0.05)
  m <- countreg(y ~ x, data = d, family = "NB2", method = "BFGS")
  ex <- zero_test(m)
  ap <- zero_test(m, exact_max_n = 100)
  expect_match(ap$method, "Normal approximation")
  expect_equal(ap$p.value, ex$p.value, tolerance = 0.02)
  expect_equal(unname(ap$null_interval), unname(ex$null_interval),
               tolerance = 2)
  expect_equal(unname(ap$estimate), unname(ex$estimate))
})

test_that("the Poisson-binomial convolution handles weights and edges", {
  f <- .fcr_poisbinom_pmf(c(0.2, 0.7), c(2L, 1L))
  ref <- convolve(dbinom(0:2, 2, 0.2), rev(dbinom(0:1, 1, 0.7)),
                  type = "open")
  expect_equal(f, ref)
  expect_equal(sum(.fcr_poisbinom_pmf(runif(500))), 1)
  expect_equal(.fcr_poisbinom_pmf(c(0, 1)), c(0, 1, 0))
})

test_that("unsupported models and weights are refused", {
  expect_error(zero_test(stats::lm(dist ~ speed, data = cars)),
               "supports models fitted with countreg")
  expect_error(zero_test(structure(list(), class = c("countreg_mix",
                                                     "flexCountReg"))),
               "supports models fitted with countreg")
  d <- zt_data(100)
  d$w <- runif(nrow(d), 0.5, 2)
  ms <- suppressWarnings(countreg(y ~ x, data = d, family = "NB2",
                                  weights = "w", weight_type = "sampling",
                                  method = "BFGS"))
  expect_error(zero_test(ms), "sampling weights")
  expect_error(zero_test(ms, method = "bootstrap", B = 5),
               "sampling weights")
  mf <- suppressWarnings(countreg(y ~ x, data = d, family = "NB2",
                                  weights = "w", method = "BFGS"))
  expect_error(zero_test(mf), "not whole numbers")
})

test_that("regCompTest() reports the boundary test for a constant zero model", {
  d <- zt_data()
  nb2 <- countreg(y ~ x, data = d, family = "NB2", method = "BFGS")
  zinb <- suppressWarnings(countreg(y ~ x, data = d, family = "NB2",
                                    zero_formula = ~ 1, method = "BFGS"))
  lr <- regCompTest(zinb, model2 = nb2)
  expect_identical(lr$LR_type, "boundary")
  expect_identical(lr$LRdof, 1L)
  expect_true(lr$LR > 0)
  expect_equal(lr$LR_pvalue,
               0.5 * pchisq(lr$LR, 1, lower.tail = FALSE))
  # The order of the models does not matter
  expect_equal(regCompTest(nb2, model2 = zinb)$LR_pvalue, lr$LR_pvalue)
  # regCompTable() still compares them
  expect_no_error(regCompTable(list(NB2 = nb2, ZINB = zinb)))
})

test_that("regCompTest() explains why other zero comparisons have no test", {
  d <- zt_data()
  nb2 <- countreg(y ~ x, data = d, family = "NB2", method = "BFGS")
  pois <- countreg(y ~ x, data = d, family = "POISSON", method = "BFGS")
  zinb_x <- suppressWarnings(countreg(y ~ x, data = d, family = "NB2",
                                      zero_formula = ~ x, method = "BFGS"))
  hnb <- suppressWarnings(countreg(y ~ x, data = d, family = "NB2",
                                   zero_formula = ~ 1, zero_type = "hurdle",
                                   method = "BFGS"))
  zinb <- suppressWarnings(countreg(y ~ x, data = d, family = "NB2",
                                    zero_formula = ~ 1, method = "BFGS"))
  check <- function(full, restricted, pattern) {
    lr <- suppressWarnings(regCompTest(full, model2 = restricted))
    expect_true(is.na(lr$LR))
    expect_true(is.na(lr$LR_pvalue))
    expect_match(lr$LR_reason, pattern, fixed = TRUE)
    expect_warning(regCompTest(full, model2 = restricted), pattern,
                   fixed = TRUE)
  }
  check(zinb_x, nb2, "zero-model slopes are not identified")
  check(hnb, nb2, "a hurdle model is not a parameter restriction")
  check(zinb, pois, "two parameters are on the boundary")
})

test_that("the single-model workflow does not test a zero component", {
  d <- zt_data()
  zinb <- suppressWarnings(countreg(y ~ x, data = d, family = "NB2",
                                    zero_formula = ~ 1, method = "BFGS"))
  lr <- suppressMessages(regCompTest(zinb, basemodel = "NB2",
                                     variables = TRUE))
  expect_true(is.na(lr$LR_pvalue))
})

test_that("bootstrap tests run, are reproducible and count failures", {
  skip_on_cran() # slow: keeps R CMD check short on CRAN
  d <- zt_data(300)
  nb2 <- countreg(y ~ x, data = d, family = "NB2", method = "BFGS")
  zinb <- suppressWarnings(countreg(y ~ x, data = d, family = "NB2",
                                    zero_formula = ~ 1, method = "BFGS"))
  b1 <- bootstrap_lrtest(nb2, zinb, B = 9, seed = 5)
  b2 <- bootstrap_lrtest(nb2, zinb, B = 9, seed = 5)
  expect_s3_class(b1, "htest")
  expect_identical(b1$p.value, b2$p.value)
  expect_identical(b1$boot_LR, b2$boot_LR)
  expect_equal(unname(b1$parameter) + b1$n_failed, 9)
  expect_length(b1$boot_LR, 9)
  expect_true(all(b1$boot_LR >= 0, na.rm = TRUE))
  expect_equal(unname(b1$statistic),
               max(0, 2 * (as.numeric(logLik(zinb)) -
                             as.numeric(logLik(nb2)))))
  expect_equal(b1$asymptotic_p, regCompTest(zinb, model2 = nb2)$LR_pvalue)
  expect_identical(b1$method, "Parametric bootstrap likelihood-ratio test")
  # The caller's random-number stream is not changed by `seed`
  set.seed(1); r1 <- runif(1)
  set.seed(1); invisible(bootstrap_lrtest(nb2, zinb, B = 2, seed = 9))
  expect_identical(runif(1), r1)

  z1 <- zero_test(nb2, method = "bootstrap", B = 9, seed = 6)
  z2 <- zero_test(nb2, method = "bootstrap", B = 9, seed = 6)
  expect_s3_class(z1, "htest")
  expect_identical(z1$p.value, z2$p.value)
  expect_equal(z1$B_used + z1$n_failed, 9)
  expect_true(z1$p.value >= 1 / 10 && z1$p.value <= 1)
  expect_match(z1$method, "Parametric bootstrap test of zero modification")
})

test_that("bootstrap_lrtest() checks its models", {
  d <- zt_data(300)
  nb2 <- countreg(y ~ x, data = d, family = "NB2", method = "BFGS")
  zinb <- suppressWarnings(countreg(y ~ x, data = d, family = "NB2",
                                    zero_formula = ~ 1, method = "BFGS"))
  other <- suppressWarnings(countreg(y ~ x, data = d[-(1:10), ],
                                     family = "NB2", zero_formula = ~ 1,
                                     method = "BFGS"))
  expect_error(bootstrap_lrtest(nb2, other, B = 3), "same observations")
  expect_error(bootstrap_lrtest(zinb, nb2, B = 3), "fewer parameters")
  expect_error(bootstrap_lrtest(nb2, stats::lm(y ~ x, data = d), B = 3),
               "supports models fitted with countreg")
  expect_error(bootstrap_lrtest(nb2, zinb, B = 0), "positive whole number")
})

test_that("refits need a response that is a single variable", {
  d <- zt_data(100)
  m <- countreg(I(y + 0) ~ x, data = d, family = "POISSON", method = "BFGS")
  expect_error(zero_test(m, method = "bootstrap", B = 2),
               "not a single variable")
  # The exact test does not refit
  expect_s3_class(zero_test(m), "htest")
})

test_that("the bootstrap tests hold their level (slow)", {
  skip_on_cran()
  skip_if_not(interactive() || nzchar(Sys.getenv("FCR_SLOW_TESTS")))
  reps <- 200
  p <- vapply(seq_len(reps), function(r) {
    set.seed(1000 + r)
    n <- 300
    x <- rnorm(n)
    d <- data.frame(x = x, y = rnbinom(n, size = 3, mu = exp(0.8 + 0.4 * x)))
    nb2 <- countreg(y ~ x, data = d, family = "NB2", method = "BFGS")
    zinb <- suppressWarnings(countreg(y ~ x, data = d, family = "NB2",
                                      zero_formula = ~ 1, method = "BFGS"))
    c(suppressWarnings(bootstrap_lrtest(nb2, zinb, B = 19, seed = r)$p.value),
      zero_test(nb2, method = "bootstrap", B = 19, seed = r)$p.value)
  }, numeric(2))
  # Rejection rate at the 10% level (attainable with B = 19); a binomial
  # 99% range around 0.10 for 200 replicates is about 0.05 to 0.16
  rate <- rowMeans(p <= 0.1)
  expect_true(all(rate < 0.17))
})

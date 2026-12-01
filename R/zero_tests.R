#' Test whether a fitted model reproduces the number of zeros
#'
#' Compares the observed number of zeros (or of any other count `value`) in
#' the training data with the number expected under a fitted
#' [countreg()] model. Under the fitted model, row \eqn{i} equals `value`
#' with probability \eqn{p_i = \hat P(Y_i = value)}, so if the model is
#' correct the count \eqn{Z = \sum_i 1\{y_i = value\}} follows a
#' Poisson-binomial distribution with probabilities \eqn{p_1, \dots, p_n}
#' (Wilson and Einbeck, 2015, 2019). Too many zeros relative to the model
#' indicates zero inflation, too few zero deflation.
#'
#' The test checks whether the *fitted model* gets the zeros right. It does
#' not identify a separate zero-generating process: a misspecified mean or
#' the wrong count family can produce too many or too few zeros as well
#' (see He et al., 2019). Fit the zero-inflated alternative and compare the
#' models ([regCompTest()], [bootstrap_lrtest()]) to judge whether a zero
#' component improves the fit.
#'
#' The package has no Vuong test: a count model and its zero-inflated
#' counterpart are nested at the boundary \eqn{\pi = 0}, not non-nested, so
#' the Vuong test does not apply to them (Wilson, 2015).
#'
#' @details
#' With `method = "exact"`, the null distribution of \eqn{Z} is computed by
#' convolution when the number of observations (counting frequency weights)
#' is at most `exact_max_n`, and approximated otherwise by a normal
#' distribution with mean \eqn{\sum p_i} and variance
#' \eqn{\sum p_i (1 - p_i)}, discretized with a continuity correction. The
#' p-value uses the mid-p convention for a discrete statistic:
#' \eqn{P(Z > z) + P(Z = z)/2} for `"greater"`,
#' \eqn{P(Z < z) + P(Z = z)/2} for `"less"`, and twice the smaller of the
#' two (at most 1) for `"two.sided"`. The exact test plugs in the
#' \eqn{p_i} of a model fitted to the same data and so ignores estimation
#' uncertainty; if the zeros are inflated, the fit absorbs some of them,
#' which costs power.
#'
#' With `method = "bootstrap"`, `B` outcome vectors are simulated from the
#' fitted model ([simulate()]), the model is refitted to each, and the
#' statistic \eqn{Z^{(b)} - \sum_i p_i^{(b)}} (simulated count minus the
#' count expected under the refitted model) is compared with the observed
#' \eqn{z - \sum_i p_i}: by absolute value for `"two.sided"` and by sign
#' otherwise. The p-value is \eqn{(1 + \#\{\text{as or more extreme}\}) /
#' (1 + B_{used})}, where \eqn{B_{used}} counts the refits that converged.
#' This includes estimation uncertainty in the reference distribution, at the
#' cost of `B` refits.
#'
#' Integer frequency weights count each row `w_i` times. The exact test
#' handles them inside the convolution. The bootstrap needs one simulated
#' outcome per observation and is available only without weights (or with
#' all weights equal to 1). Sampling weights and non-integer weights are not
#' supported: the test assumes independent observations drawn from the
#' model. Offsets are handled through the model's predictions.
#'
#' @param object a model fitted with [countreg()], of any family, with or
#'   without a zero model or underreporting.
#' @param value the count to test, a single non-negative whole number
#'   (default 0, the zeros).
#' @param alternative `"two.sided"` (default: inflation or deflation),
#'   `"greater"` (more observed than expected: inflation) or `"less"`
#'   (deflation).
#' @param method `"exact"` (default) or `"bootstrap"`; see Details.
#' @param B number of bootstrap replicates (for `method = "bootstrap"`).
#' @param seed optional seed for the bootstrap simulations; the caller's
#'   random-number stream is left unchanged.
#' @param exact_max_n largest number of observations (counting frequency
#'   weights) for which the exact distribution is computed; above it a
#'   normal approximation is used.
#' @param conf_level coverage of `null_interval`.
#' @returns An object of class `"htest"` with elements
#'   * `statistic`: the observed count, named `observed`;
#'   * `estimate`: the count expected under the fitted model, named
#'     `expected`;
#'   * `p.value`, `alternative`, `method` and `data.name`;
#'   * `null_interval`: the central `conf_level` range of the count under
#'     the fitted model (named `lower`, `upper`), from the quantiles of the
#'     null distribution (exact or normal) or of the simulated counts
#'     (bootstrap);
#'   * `value`: the count tested;
#'   * for the bootstrap, `B_used` (refits that converged) and `n_failed`.
#'     A warning is given when more than 5% of the refits fail.
#' @references
#' He, H., Zhang, H., Ye, P. and Tang, W. (2019). A test of inflated zeros
#' for Poisson regression models. *Statistical Methods in Medical Research*,
#' 28(4), 1157-1169. \doi{10.1177/0962280217749991}
#'
#' Wilson, P. (2015). The misuse of the Vuong test for non-nested models to
#' test for zero-inflation. *Economics Letters*, 127, 51-53.
#' \doi{10.1016/j.econlet.2014.12.029}
#'
#' Wilson, P. and Einbeck, J. (2015). A simple and intuitive test for
#' number-inflation or number-deflation. In H. Friedl and H. Wagner (Eds.),
#' *Proceedings of the 30th International Workshop on Statistical
#' Modelling*, Volume 2, 299-302. Linz, Austria.
#'
#' Wilson, P. and Einbeck, J. (2019). A new and intuitive test for zero
#' modification. *Statistical Modelling*, 19(4), 341-361.
#' \doi{10.1177/1471082X18762277}
#' @seealso [bootstrap_lrtest()] and [regCompTest()] to compare a model with
#'   its zero-inflated counterpart; [rootogram()] to see the fit at every
#'   count; `vignette("testing-for-excess-zeros", package = "flexCountReg")`.
#' @examples
#' data("washington_roads")
#' nb2 <- countreg(Total_crashes ~ lnaadt + lnlength, data = washington_roads,
#'                 family = "NB2", method = "BFGS")
#' zero_test(nb2)
#' zero_test(nb2, value = 1)
#' \donttest{
#' zero_test(nb2, method = "bootstrap", B = 19, seed = 1)
#' }
#' @export
zero_test <- function(object, value = 0,
                      alternative = c("two.sided", "greater", "less"),
                      method = c("exact", "bootstrap"),
                      B = 199, seed = NULL, exact_max_n = 20000,
                      conf_level = 0.95) {
  .fcr_check_zero_test_class(object, "zero_test()")
  alternative <- match.arg(alternative)
  method <- match.arg(method)
  if (!is.numeric(value) || length(value) != 1L || is.na(value) ||
      value < 0 || value != round(value)) {
    stop("`value` must be a single non-negative whole number.", call. = FALSE)
  }
  if (!is.numeric(conf_level) || length(conf_level) != 1L ||
      is.na(conf_level) || conf_level <= 0 || conf_level >= 1) {
    stop("`conf_level` must be a single number between 0 and 1.",
         call. = FALSE)
  }
  if (!is.numeric(exact_max_n) || length(exact_max_n) != 1L ||
      is.na(exact_max_n) || exact_max_n < 0) {
    stop("`exact_max_n` must be a single non-negative number.", call. = FALSE)
  }
  value <- as.integer(value)
  w <- .fcr_zero_test_weights(object, bootstrap = method == "bootstrap")
  d <- .fcr_training_rows(object)
  y <- as.numeric(object$model[["y"]])
  p <- .fcr_value_prob(object, d, value)
  if (length(p) != length(y) || length(w) != length(y)) {
    stop("The predictions do not match the training rows of the model.",
         call. = FALSE)
  }
  z <- sum(w * (y == value))
  expected <- sum(w * p)
  what <- if (value == 0L) "zero" else paste0("count-", value)
  out <- if (method == "exact") {
    .fcr_zero_test_exact(p, w, z, alternative, exact_max_n, conf_level, what)
  } else {
    .fcr_zero_test_boot(object, d, y, z - expected, value, alternative, B,
                        seed, conf_level, what, parent.frame())
  }
  res <- c(list(statistic = c(observed = z),
                estimate = c(expected = expected),
                p.value = out$p.value,
                alternative = alternative,
                method = out$method,
                data.name = .fcr_model_label(object),
                null_interval = out$null_interval,
                value = value),
           out[setdiff(names(out), c("p.value", "method", "null_interval"))])
  class(res) <- "htest"
  res
}

# Only single-equation countreg() fits (with a zero model or underreporting)
# are supported.
.fcr_check_zero_test_class <- function(object, fun) {
  if (!inherits(object, "countreg") || inherits(object, "countreg_mix")) {
    stop(fun, " supports models fitted with countreg() (class \"countreg\"), ",
         "with or without a zero model or underreporting. Finite mixtures, ",
         "random-parameter, random-effects and panel models are not ",
         "supported yet.", call. = FALSE)
  }
  invisible(NULL)
}

# Integer frequency weights of the training rows (all 1 without weights).
.fcr_zero_test_weights <- function(object, bootstrap = FALSE) {
  m <- object$model
  y <- m[["y"]]
  w <- m[["weights"]]
  if (is.null(w) || length(w) != length(y)) w <- rep(1, length(y))
  if (identical(m$weight_type, "sampling")) {
    stop("The model uses sampling weights. The test assumes independent ",
         "observations drawn from the model, so it is not available with ",
         "sampling weights.", call. = FALSE)
  }
  if (any(w < 0) || any(abs(w - round(w)) > 1e-8)) {
    stop("The model's weights are not whole numbers. The test counts each ",
         "row as many times as its frequency weight, so it needs integer ",
         "frequency weights.", call. = FALSE)
  }
  if (bootstrap && any(w != 1)) {
    stop("The bootstrap simulates one outcome per row, so it is not ",
         "available for a model with frequency weights. Use method = ",
         "\"exact\", or fit the model to the expanded rows.", call. = FALSE)
  }
  as.integer(round(w))
}

# P(Y_i = value) for the rows of `d`.
.fcr_value_prob <- function(object, d, value) {
  P <- stats::predict(object, newdata = d, type = "prob", max_count = value)
  as.numeric(as.matrix(P)[, value + 1L])
}

# "y ~ x (NB2)", with the zero model when there is one.
.fcr_model_label <- function(object) {
  m <- object$model
  lab <- paste(deparse(stats::formula(object), width.cutoff = 500L),
               collapse = " ")
  if (!is.null(m$zero_formula)) {
    lab <- paste0(lab, ", zero ", paste(deparse(m$zero_formula,
                                                width.cutoff = 500L),
                                        collapse = " "))
  }
  fam <- tryCatch(.fcr_family_label(m$family), error = function(e) m$family)
  extra <- if (!is.null(m$zero_formula)) {
    if (identical(m$zero_type, "hurdle")) ", hurdle" else ", zero-inflated"
  }
  paste0(lab, " (", fam, extra, ")")
}

# Mid-p p-value from P(Z < z), P(Z = z) and P(Z > z).
.fcr_midp <- function(below, at, above, alternative) {
  upper <- above + at / 2
  lower <- below + at / 2
  p <- switch(alternative,
              greater = upper,
              less = lower,
              two.sided = 2 * min(upper, lower))
  min(1, max(0, p))
}

.fcr_zero_test_exact <- function(p, w, z, alternative, exact_max_n,
                                 conf_level, what) {
  N <- sum(w)
  probs <- c((1 - conf_level) / 2, (1 + conf_level) / 2)
  test_name <- paste("of", what, "modification")
  if (N <= exact_max_n) {
    keep <- w > 0
    f <- .fcr_poisbinom_pmf(pmin(pmax(p[keep], 0), 1), w[keep])
    k <- z + 1
    at <- f[k]
    below <- if (k > 1) sum(f[seq_len(k - 1)]) else 0
    above <- if (k < length(f)) sum(f[(k + 1):length(f)]) else 0
    cdf <- cumsum(f)
    q <- vapply(probs, function(a) which(cdf >= a - 1e-12)[1] - 1, 0)
    method <- paste("Exact Poisson-binomial test", test_name)
  } else {
    m <- sum(w * p)
    s <- sqrt(sum(w * p * (1 - p)))
    # Normal distribution discretized with a continuity correction:
    # P(Z <= k) = pnorm((k + 0.5 - m) / s)
    cdf <- function(k) if (s > 0) stats::pnorm((k + 0.5 - m) / s) else
      as.numeric(k + 0.5 >= m)
    below <- cdf(z - 1)
    at <- cdf(z) - cdf(z - 1)
    above <- 1 - cdf(z)
    q <- vapply(probs, function(a) {
      if (s > 0) ceiling(stats::qnorm(a) * s + m - 0.5) else round(m)
    }, 0)
    q <- pmin(pmax(q, 0), N)
    method <- paste("Normal approximation (continuity-corrected) to the",
                    "Poisson-binomial test", test_name)
  }
  list(p.value = .fcr_midp(below, at, above, alternative),
       method = method,
       null_interval = c(lower = q[1], upper = q[2]))
}

# Poisson-binomial probabilities P(Z = 0..sum(w)).
.fcr_poisbinom_pmf <- function(p, w = rep(1L, length(p))) {
  .fcr_poisbinom_pmf_cpp(as.numeric(p), as.integer(w))
}

.fcr_zero_test_boot <- function(object, d, y, obs, value, alternative, B,
                                seed, conf_level, what, env) {
  B <- .fcr_check_B(B)
  sims <- stats::simulate(object, nsim = B, seed = seed)
  refit <- .fcr_refit_setup(object, env)
  stat <- rep(NA_real_, B)
  counts <- vapply(sims, function(yb) sum(yb == value), 0)
  for (b in seq_len(B)) {
    yb <- sims[[b]]
    fit <- refit(yb, start = stats::coef(object))
    if (is.null(fit)) next
    db <- .fcr_replace_response(d, object, yb)
    pb <- tryCatch(.fcr_value_prob(fit, db, value), error = function(e) NULL)
    if (is.null(pb) || anyNA(pb)) next
    stat[b] <- counts[b] - sum(pb)
  }
  ok <- !is.na(stat)
  B_used <- sum(ok)
  n_failed <- B - B_used
  .fcr_warn_failed(n_failed, B)
  tol <- 1e-8 * max(1, abs(obs))
  extreme <- switch(alternative,
                    two.sided = abs(stat[ok]) >= abs(obs) - tol,
                    greater = stat[ok] >= obs - tol,
                    less = stat[ok] <= obs + tol)
  q <- stats::quantile(counts, c((1 - conf_level) / 2, (1 + conf_level) / 2),
                       type = 1, names = FALSE)
  list(p.value = (1 + sum(extreme)) / (1 + B_used),
       method = paste("Parametric bootstrap test of", what, "modification"),
       null_interval = c(lower = q[1], upper = q[2]),
       B_used = B_used, n_failed = n_failed)
}

.fcr_check_B <- function(B) {
  if (!is.numeric(B) || length(B) != 1L || is.na(B) || B < 1 ||
      B != round(B)) {
    stop("`B` must be a single positive whole number.", call. = FALSE)
  }
  as.integer(B)
}

.fcr_warn_failed <- function(n_failed, B) {
  if (n_failed > 0.05 * B) {
    warning(n_failed, " of ", B, " bootstrap refits failed or did not ",
            "converge; the bootstrap p-value may not be reliable.",
            call. = FALSE)
  }
  invisible(NULL)
}

# ---- Refitting a countreg() model to a new outcome ---------------------------

# The training rows with the response replaced by `y_new`. The left-hand
# side of the formula must be a single variable.
.fcr_replace_response <- function(d, object, y_new) {
  lhs <- stats::formula(object)[[2L]]
  if (!is.name(lhs)) {
    stop("The model's response is `", deparse(lhs), "`, not a single ",
         "variable, so the model cannot be refitted to simulated outcomes. ",
         "Create the response as a column of the data and refit the model.",
         call. = FALSE)
  }
  nm <- as.character(lhs)
  if (length(y_new) != nrow(d)) {
    stop("The new outcome does not match the training rows.", call. = FALSE)
  }
  d[[nm]] <- y_new
  d
}

# Arguments that are taken from the fitted model rather than from its call.
.fcr_refit_fixed_args <- c(
  "formula", "data", "family", "weights", "dis_param_formula_1",
  "dis_param_formula_2", "underreport_formula", "zero_formula", "zero_type",
  "start.vals", "keep_data", "verbose", "stderr", "bootstraps", "cluster")

# Prepare refits of a countreg() model on its training rows. The remaining
# arguments of the original call (offset, method, max.iters, ndraws, engine,
# underreport_family, weight_type, sp) are evaluated once in `env`, the
# caller's environment, as update() does. Returns a function of the new
# outcome and starting values that returns the refitted model, or NULL when
# the refit fails or does not converge.
.fcr_refit_setup <- function(object, env = parent.frame()) {
  m <- object$model
  call <- object$call
  if (is.null(call)) {
    stop("The model has no stored call, so it cannot be refitted.",
         call. = FALSE)
  }
  d <- .fcr_training_rows(object)
  .fcr_replace_response(d, object, as.numeric(m[["y"]]))   # checks the LHS
  args <- as.list(call)[-1L]
  args <- args[intersect(names(args), setdiff(names(formals(countreg)),
                                              .fcr_refit_fixed_args))]
  args <- lapply(names(args), function(nm) {
    tryCatch(eval(args[[nm]], env), error = function(e) {
      stop("The argument `", nm, "` of the model's call could not be ",
           "evaluated (", conditionMessage(e), "), so the model cannot be ",
           "refitted. Run this from the environment in which the model was ",
           "fitted.", call. = FALSE)
    })
  }) |> stats::setNames(names(args))
  w <- m[["weights"]]
  has_w <- !is.null(call$weights)
  fixed <- list(
    formula = object$formula %||% m$formula,
    family = m$family_spec %||% m$family,
    weights = if (has_w) w,
    dis_param_formula_1 = m$dis_param_formula_1,
    dis_param_formula_2 = m$dis_param_formula_2,
    underreport_formula = m$underreport_formula,
    zero_formula = m$zero_formula,
    zero_type = m$zero_type %||% "inflated",
    keep_data = FALSE, verbose = FALSE, stderr = "normal")
  fixed <- fixed[!vapply(fixed, is.null, TRUE)]
  base_args <- c(fixed, args)
  function(y_new, start = NULL) {
    .fcr_refit_response(object, y_new, start = start, d = d,
                        args = base_args)
  }
}

# Refit a countreg() model to a new outcome vector on the same training rows,
# starting from `start` (by default the model's estimates). NULL on error or
# when the optimizer does not report convergence. `d` and `args` come from
# .fcr_refit_setup().
.fcr_refit_response <- function(object, y_new, start = NULL, d = NULL,
                                args = NULL) {
  if (is.null(args)) {
    return(.fcr_refit_setup(object, parent.frame())(y_new, start))
  }
  args$data <- .fcr_replace_response(d, object, as.numeric(y_new))
  args$start.vals <- start %||% stats::coef(object)
  # Only the estimates and log-likelihood of a refit are used
  op <- options(flexCountReg.skip_final_hessian = TRUE)
  on.exit(options(op), add = TRUE)
  fit <- tryCatch(suppressWarnings(suppressMessages(
    do.call(countreg, args, quote = TRUE))), error = function(e) NULL)
  if (is.null(fit) || !isTRUE(fit$model$converged) ||
      !is.finite(fit$model$maximum)) {
    return(NULL)
  }
  fit
}

#' Parametric bootstrap likelihood-ratio test for nested count models
#'
#' Tests a restricted [countreg()] model against a larger one by a
#' likelihood-ratio statistic whose reference distribution is simulated from
#' the fitted restricted model. It covers comparisons for which the
#' chi-square approximation does not hold and [regCompTest()] reports no LR
#' test, such as a zero-inflation model with covariates against the count
#' model without one, or Poisson against zero-inflated NB2 (two parameters
#' on the boundary).
#'
#' @details
#' The observed statistic is \eqn{LR = \max(0, 2(\ell_{full} -
#' \ell_{restricted}))}. `B` outcome vectors are simulated from the
#' restricted model ([simulate()]), both models are refitted to each, and the
#' p-value is \eqn{(1 + \#\{LR_b \ge LR\}) / (1 + B_{used})}, with each
#' \eqn{LR_b} also set to at least 0 and \eqn{B_{used}} the number of
#' replicates in which both refits converged. The larger model is refitted
#' from two starts, its own estimates and the restricted model's estimates
#' extended to the larger model (a zero-inflation intercept of -5, other
#' added mean and zero-model coefficients at 0), and the higher
#' log-likelihood is kept, so that a refit stopping at a local maximum does
#' not produce a negative statistic.
#'
#' The test does not check that the models are nested; it requires the same
#' observations, outcome, offsets and weights, and that `full` has at least
#' as many parameters as `restricted`. A warning is given when the
#' restricted model has the higher log-likelihood. The bootstrap needs one
#' simulated outcome per observation, so models with frequency weights other
#' than 1, or with sampling weights, are not supported. Finite mixtures and
#' panel models are not supported yet.
#'
#' @param restricted the smaller model, a [countreg()] fit.
#' @param full the larger model, a [countreg()] fit on the same rows.
#' @param B number of bootstrap replicates.
#' @param seed optional seed for the simulations; the caller's random-number
#'   stream is left unchanged.
#' @returns An object of class `"htest"` with `statistic` (named `LR`),
#'   `parameter` (named `B`, the replicates used), `p.value`, `method` and
#'   `data.name`, and also `n_failed` (replicates whose refits failed or did
#'   not converge), `boot_LR` (the bootstrap statistics, `NA` for failed
#'   replicates) and `asymptotic_p` (the p-value of [regCompTest()], `NA`
#'   when it reports no LR test). A warning is given when more than 5% of
#'   the replicates fail.
#' @seealso [regCompTest()], [zero_test()],
#'   `vignette("testing-for-excess-zeros", package = "flexCountReg")`.
#' @examples
#' \donttest{
#' set.seed(1)
#' n <- 300
#' x <- rnorm(n)
#' d <- data.frame(x = x, y = rnbinom(n, size = 2, mu = exp(0.5 + 0.4 * x)))
#' nb2 <- countreg(y ~ x, data = d, family = "NB2", method = "BFGS")
#' # A zero-inflation model with a covariate: no closed-form LR test
#' zinb <- countreg(y ~ x, data = d, family = "NB2", zero_formula = ~ x,
#'                  method = "BFGS")
#' # Use several hundred replicates in practice
#' bootstrap_lrtest(nb2, zinb, B = 9, seed = 1)
#' }
#' @export
bootstrap_lrtest <- function(restricted, full, B = 199, seed = NULL) {
  .fcr_check_zero_test_class(restricted, "bootstrap_lrtest()")
  .fcr_check_zero_test_class(full, "bootstrap_lrtest()")
  B <- .fcr_check_B(B)
  pr <- .fcr_fit_pieces(restricted)
  pf <- .fcr_fit_pieces(full)
  .fcr_check_same_sample(pr, pf)
  sr <- restricted$model$lr_sample
  sf <- full$model$lr_sample
  if (!is.null(sr) && !is.null(sf)) {
    why <- .fcr_same_sample(sr, sf)
    if (nzchar(why)) {
      stop("The two models were not fit to the same sample (", why, ").",
           call. = FALSE)
    }
  }
  for (obj in list(restricted, full)) {
    .fcr_zero_test_weights(obj, bootstrap = TRUE)
  }
  k_r <- length(stats::coef(restricted))
  k_f <- length(stats::coef(full))
  if (k_f < k_r) {
    stop("`full` has fewer parameters (", k_f, ") than `restricted` (", k_r,
         "); pass the smaller model as `restricted`.", call. = FALSE)
  }
  ll_r <- as.numeric(stats::logLik(restricted))
  ll_f <- as.numeric(stats::logLik(full))
  if (!is.finite(ll_r) || !is.finite(ll_f)) {
    stop("A log-likelihood is not finite.", call. = FALSE)
  }
  if (ll_r > ll_f) {
    warning("The restricted model has the higher log-likelihood, a sign that ",
            "the models are not nested or that the larger model did not ",
            "reach its maximum.", call. = FALSE)
  }
  LR <- max(0, 2 * (ll_f - ll_r))
  env <- parent.frame()
  refit_r <- .fcr_refit_setup(restricted, env)
  refit_f <- .fcr_refit_setup(full, env)
  start_f1 <- stats::coef(full)
  start_f2 <- .fcr_extend_start(restricted, full)
  sims <- stats::simulate(restricted, nsim = B, seed = seed)
  boot_LR <- rep(NA_real_, B)
  for (b in seq_len(B)) {
    yb <- sims[[b]]
    fr <- refit_r(yb, start = stats::coef(restricted))
    if (is.null(fr)) next
    ff <- list(refit_f(yb, start = start_f1), refit_f(yb, start = start_f2))
    ll <- vapply(ff, function(f) if (is.null(f)) -Inf else f$model$maximum, 0)
    if (!any(is.finite(ll))) next
    boot_LR[b] <- max(0, 2 * (max(ll) - fr$model$maximum))
  }
  ok <- !is.na(boot_LR)
  B_used <- sum(ok)
  n_failed <- B - B_used
  .fcr_warn_failed(n_failed, B)
  tol <- 1e-8 * max(1, LR)
  asym <- tryCatch(suppressWarnings(suppressMessages(
    regCompTest(full, model2 = restricted)$LR_pvalue)),
    error = function(e) NA_real_)
  res <- list(
    statistic = c(LR = LR),
    parameter = c(B = B_used),
    p.value = (1 + sum(boot_LR[ok] >= LR - tol)) / (1 + B_used),
    method = "Parametric bootstrap likelihood-ratio test",
    data.name = paste0("restricted: ", .fcr_model_label(restricted),
                       "\nfull: ", .fcr_model_label(full)),
    n_failed = n_failed,
    boot_LR = boot_LR,
    asymptotic_p = asym %||% NA_real_)
  class(res) <- "htest"
  res
}

# Starting values for the larger model from the restricted model's
# estimates: shared parameters (by name) take the restricted estimates, an
# added zero-inflation intercept starts at -5 (a structural-zero
# probability of about 0.007), added mean and zero-model coefficients at 0,
# and any other added parameter at the larger model's estimate.
.fcr_extend_start <- function(restricted, full) {
  cr <- stats::coef(restricted)
  cf <- stats::coef(full)
  st <- cf
  shared <- intersect(names(cf), names(cr))
  st[shared] <- cr[shared]
  added <- setdiff(names(cf), names(cr))
  mean_names <- (full$model$blueprint %||% list())$x_names
  inflated <- identical(full$model$zero_type, "inflated") &&
    is.null(restricted$model$zero_formula)
  for (nm in added) {
    if (nm %in% mean_names) {
      st[nm] <- 0
    } else if (inflated && startsWith(nm, "Zero:")) {
      st[nm] <- if (nm == "Zero:(Intercept)") -5 else 0
    }
  }
  st
}

## ----include = FALSE----------------------------------------------------------
knitr::opts_chunk$set(collapse = TRUE, comment = "#>", fig.width = 7,
                      fig.height = 4)
has_pscl <- requireNamespace("pscl", quietly = TRUE)
# Bootstrap replicates. Kept small so the vignette builds quickly; set the
# environment variable FCR_VIGNETTE_B (e.g. to 499) for a full-size run.
B <- as.integer(Sys.getenv("FCR_VIGNETTE_B", "29"))
old_rng <- RNGkind()
# "p = 0.0497" or "p < 0.0001" for the text
p_txt <- function(p) {
  if (p < 1e-4) "p < 0.0001" else paste("p =", signif(p, 3))
}


## ----setup--------------------------------------------------------------------
library(flexCountReg)


## ----vuong-degenerate---------------------------------------------------------
set.seed(2024)
n <- 1000
x <- rnorm(n)
mu <- exp(1 + 0.5 * x)
d0 <- data.frame(x = x, y = rnbinom(n, size = 4, mu = mu))

nb2_0 <- countreg(y ~ x, data = d0, family = "NB2", method = "BFGS")
zinb_0 <- suppressWarnings(
  countreg(y ~ x, data = d0, family = "NB2", zero_formula = ~ 1,
           method = "BFGS"))

# Pointwise log-likelihood: log P(Y_i = y_i) from type = "prob"
pointwise_ll <- function(m, y) {
  P <- predict(m, type = "prob", max_count = max(y))
  log(P[cbind(seq_along(y), y + 1)])
}
ll_nb2 <- pointwise_ll(nb2_0, d0$y)
m_i <- pointwise_ll(zinb_0, d0$y) - ll_nb2
vuong <- c(pi_hat = plogis(coef(zinb_0)[["Zero:(Intercept)"]]),
           mean_m = mean(m_i), sd_m = sd(m_i),
           vuong_z = sqrt(n) * mean(m_i) / sd(m_i))
round(vuong, 4)


## ----sim-data-----------------------------------------------------------------
set.seed(2025)
d1 <- data.frame(x = x,
                 y = ifelse(runif(n) < 0.2, 0,
                            rnbinom(n, size = 4, mu = mu)))
c(zeros_nb2_data = mean(d0$y == 0), zeros_zinb_data = mean(d1$y == 0))

nb2_1 <- countreg(y ~ x, data = d1, family = "NB2", method = "BFGS")
zinb_1 <- suppressWarnings(
  countreg(y ~ x, data = d1, family = "NB2", zero_formula = ~ 1,
           method = "BFGS"))


## ----baseline-zeros-----------------------------------------------------------
pois_0 <- countreg(y ~ x, data = d0, family = "POISSON", method = "BFGS")
pois_1 <- countreg(y ~ x, data = d1, family = "POISSON", method = "BFGS")

zero_summary <- function(t) {
  c(observed = unname(t$statistic), expected = unname(t$estimate),
    lower_95 = unname(t$null_interval[1]),
    upper_95 = unname(t$null_interval[2]), p_value = t$p.value)
}
zt <- rbind(
  "NB2 data, Poisson" = zero_summary(zero_test(pois_0)),
  "NB2 data, NB2" = zero_summary(zero_test(nb2_0)),
  "ZINB data, Poisson" = zero_summary(zero_test(pois_1)),
  "ZINB data, NB2" = zero_summary(zero_test(nb2_1)))
round(zt, 4)


## ----zero-test----------------------------------------------------------------
zero_test(nb2_1)
zero_test(nb2_1, alternative = "greater")   # inflation only


## ----zero-test-by-hand--------------------------------------------------------
p0 <- predict(nb2_1, type = "prob", max_count = 0)[, 1]
f <- 1
for (pk in p0) f <- c(f * (1 - pk), 0) + c(0, f * pk)   # P(Z = 0..n)
z <- sum(d1$y == 0)
upper <- sum(f[(z + 1):length(f)]) - 0.5 * f[z + 1]
lower <- sum(f[1:(z + 1)]) - 0.5 * f[z + 1]
c(by_hand = min(1, 2 * min(upper, lower)),
  zero_test = zero_test(nb2_1)$p.value)


## ----value-scan---------------------------------------------------------------
scan <- t(sapply(0:5, function(k)
  zero_summary(zero_test(nb2_1, value = k))))
rownames(scan) <- paste0("y = ", 0:5)
round(scan, 4)


## ----boundary-lrt-------------------------------------------------------------
lr0 <- regCompTest(zinb_0, model2 = nb2_0)
lr1 <- regCompTest(zinb_1, model2 = nb2_1)
lrt <- rbind(
  nb2_data = c(LR = lr0$LR, p_boundary = lr0$LR_pvalue,
               p_naive_chisq1 = pchisq(lr0$LR, 1, lower.tail = FALSE)),
  zinb_data = c(LR = lr1$LR, p_boundary = lr1$LR_pvalue,
                p_naive_chisq1 = pchisq(lr1$LR, 1, lower.tail = FALSE)))
signif(lrt, 4)


## ----bootstrap----------------------------------------------------------------
bt0 <- bootstrap_lrtest(nb2_0, zinb_0, B = B, seed = 1)
bt0
bt1 <- bootstrap_lrtest(nb2_1, zinb_1, B = B, seed = 2)
bt1
zt_boot <- zero_test(nb2_1, method = "bootstrap", B = B, seed = 3)
zt_boot


## ----bootstrap-text, echo = FALSE, results = "asis"---------------------------
p_min <- 1 / (B + 1)
at_min <- function(p) if (isTRUE(all.equal(p, p_min)))
  paste0(" (the smallest attainable with ", B, " replicates)") else ""
same <- (bt0$p.value < 0.05) == (lr0$LR_pvalue < 0.05) &&
  (bt1$p.value < 0.05) == (lr1$LR_pvalue < 0.05)
cat(paste0(
  "The bootstrap LR test ",
  if (same) "leads to the same conclusions as" else "disagrees with",
  " the boundary-corrected test: ", p_txt(bt0$p.value), " on the NB2 data ",
  "(asymptotic ", p_txt(lr0$LR_pvalue), ") and ", p_txt(bt1$p.value),
  at_min(bt1$p.value), " on the zero-inflated data. The asymptotic ",
  "p-value is stored in `asymptotic_p`. The bootstrap count-of-zeros test ",
  "gives ", p_txt(zt_boot$p.value), at_min(zt_boot$p.value), ", against ",
  p_txt(zero_test(nb2_1)$p.value), " for the exact version. Refitting NB2 ",
  "to each dataset simulated from NB2 shows how much the fit itself pulls ",
  "the expected number of zeros toward the observed one, and the bootstrap ",
  "reference distribution takes that into account, so it is less ",
  "conservative than the exact test.\n"))


## ----bootstrap-covariates-----------------------------------------------------
zinb_x <- suppressWarnings(
  countreg(y ~ x, data = d1, family = "NB2", zero_formula = ~ x,
           method = "BFGS"))
lr_x <- suppressWarnings(regCompTest(zinb_x, model2 = nb2_1))
lr_x$LR_pvalue
lr_x$LR_reason
bootstrap_lrtest(nb2_1, zinb_x, B = B, seed = 4)


## ----rootograms, fig.height = 3.5---------------------------------------------
op <- par(mfrow = c(1, 2))
rootogram(nb2_1, max_count = 10, main = "NB2")
rootogram(zinb_1, max_count = 10, main = "Zero-inflated NB2")
par(op)


## ----biochem, eval = has_pscl-------------------------------------------------
e <- new.env()
utils::data("bioChemists", package = "pscl", envir = e)
b <- e$bioChemists
fb <- art ~ fem + mar + kid5 + phd + ment
nb2_b <- countreg(fb, data = b, family = "NB2", method = "BFGS")
zinb_b <- suppressWarnings(
  countreg(fb, data = b, family = "NB2", zero_formula = ~ 1,
           method = "BFGS"))
zt_b <- zero_test(nb2_b)
zt_b
lr_b <- regCompTest(zinb_b, model2 = nb2_b)
c(LR = lr_b$LR, LR_pvalue = lr_b$LR_pvalue,
  pi_hat = plogis(coef(zinb_b)[["Zero:(Intercept)"]]))


## ----biochem-skip, echo = FALSE, results = "asis", eval = !has_pscl-----------
# cat("*The pscl package is not installed, so this section is not run.*")


## ----biochem-text, echo = FALSE, results = "asis", eval = has_pscl------------
pi_b <- plogis(coef(zinb_b)[["Zero:(Intercept)"]])
cat(paste0(
  "NB2 already reproduces the share of zeros in these data (",
  as.integer(zt_b$statistic), " observed, ", round(zt_b$estimate),
  " expected, ", p_txt(zt_b$p.value), "), and a constant zero-inflation ",
  "probability adds ",
  if (lr_b$LR < 0.01) paste0(
    "nothing: its estimated probability is essentially 0 (",
    signif(pi_b, 1), "), so LR = ", signif(lr_b$LR, 1),
    " and the boundary-corrected ", p_txt(lr_b$LR_pvalue), ".") else
    paste0("little (LR = ", round(lr_b$LR, 2), ", boundary-corrected ",
           p_txt(lr_b$LR_pvalue), ")."),
  if (lr_b$LR < 0.01) " This is the degenerate case of the Vuong test in real data: the two fitted models coincide." else "",
  "\n"))


## ----restore-rng, include = FALSE---------------------------------------------
do.call(RNGkind, as.list(old_rng))


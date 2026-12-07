# flexCountReg 1.0.0

We’re happy to announce that flexCountReg 1.0.0 is now on CRAN.
flexCountReg fits regression models for count data with flexible
distributions. It goes well beyond the Poisson and negative binomial,
can model any distribution parameter as a function of covariates, and
offers zero-inflated, hurdle, underreporting, random-parameter, panel
and mixture versions of every family.

You can install it from CRAN with:

``` r

install.packages("flexCountReg")
```

This is the first release since 0.1.1, and it’s a big one, which is why
we’re calling it 1.0.0. Most of the package has been rewritten for
numerical stability. It now works with tidymodels, it adds many new
kinds of models, and the set of count distributions has grown
substantially, including the option to define your own.

This post covers the biggest changes. You can see the full list in the
[release
notes](https://jwood-iastate.github.io/flexCountReg/news/index.html).

``` r

library(flexCountReg)
data("washington_roads")
```

## Breaking changes

A few changes may affect existing code or results:

- [`summary()`](https://rdrr.io/r/base/summary.html) now returns a
  `summary.flexCountReg` object with its own print method, instead of a
  tibble. Use `summary(m)$coefficients` for the coefficient matrix, or
  `tibble::as_tibble(summary(m))` for the tibble
  [`summary()`](https://rdrr.io/r/base/summary.html) used to return.

- Standard errors may differ from 0.1.1. The final Hessian is now
  computed adaptively, with Richardson extrapolation, instead of with a
  fixed tiny step that let rounding error into the standard errors of
  weakly determined parameters. Each fit stores `model$hessian_accuracy`
  and warns if the standard errors are not stable to 1%.

- [`countreg_rp()`](https://jwood-iastate.github.io/flexCountReg/reference/countreg_rp.md)
  gives each unit its own simulation draws by default, so
  random-parameter estimates change slightly. Use `draws = "shared"` for
  the old behavior.

## More distributions, and your own

flexCountReg now has 28 count families. They include the negative
binomial (NB-1, NB-2 and NB-P), generalized Poisson,
Conway-Maxwell-Poisson, Poisson-lognormal, Poisson-inverse-Gaussian,
Sichel, generalized Waring, Delaporte, Hermite, double Poisson,
hyper-Poisson, discrete Weibull, gamma count and Pólya-Aeppli, each with
density, distribution, quantile and random-generation functions.
Switching families means changing one argument:

``` r

f <- Total_crashes ~ lnaadt + lnlength + speed50
fams <- c("POISSON", "NB2", "NBP", "PIG", "DW")
fits <- lapply(fams, function(fam)
  countreg(f, data = washington_roads, family = fam, method = "BFGS"))
data.frame(family = fams, AIC = round(sapply(fits, AIC), 1))
#>    family    AIC
#> 1 POISSON 2209.2
#> 2     NB2 2179.9
#> 3     NBP 2180.6
#> 4     PIG 2181.3
#> 5      DW 2186.4
```

If none of these fit your data, you can define a family yourself from
its log probability mass function with
[`new_count_family()`](https://jwood-iastate.github.io/flexCountReg/reference/new_count_family.md).
Here is a one-inflated negative binomial, with a log link for the
dispersion and a logit link for the extra probability of a one:

``` r

oinb <- new_count_family(
  name = "OINB",
  params = list(alpha = count_param("log", start = -1),
                omega = count_param("logit", start = -3)),
  logpmf = function(y, mu, par) {
    lnb <- dnbinom(y, size = 1 / par$alpha, mu = mu, log = TRUE)
    ifelse(y == 1,
           log((1 - par$omega) * exp(lnb) + par$omega),
           log1p(-par$omega) + lnb)
  },
  mean_is_mu = FALSE,
  mean = function(mu, par) (1 - par$omega) * mu + par$omega
)

m_oinb <- countreg(f, data = washington_roads, family = oinb,
                   method = "BFGS")
coef(m_oinb)
#>  (Intercept)       lnaadt     lnlength      speed50    ln(alpha) logit(omega) 
#>   -8.8891128    1.0964095    0.7703598   -0.5401391   -1.0263614   -5.5741818
```

A user-defined family works everywhere a built-in family does. You can
use it in distribution-parameter formulas, zero-inflated and hurdle
models, random-parameter models and mixtures, and with predictions,
rootograms, [`simulate()`](https://rdrr.io/r/stats/simulate.html) and
robust standard errors.
[`check_count_family()`](https://jwood-iastate.github.io/flexCountReg/reference/check_count_family.md)
checks a definition before you fit it. See
`vignette("user-defined-count-distributions")` for details.

## Modeling more than the mean

In 1.0.0, any distribution parameter can depend on covariates, through
smooth (generalized additive) terms as well as linear ones. Effects can
also change over time.

The `s()` and `te()` terms from mgcv work in the mean, in the
distribution parameters, in the zero model and in random-parameter
heterogeneity. Smoothing parameters are chosen automatically:

``` r

m_smooth <- countreg(Total_crashes ~ s(lnaadt) + speed50 + offset(lnlength),
                     data = washington_roads, family = "NB2",
                     dis_param_formula_1 = ~ s(lnlength, k = 5))
plot_smooths(m_smooth)
```

![](flexCountReg-1-0-0_files/figure-html/smooth-1.png)![](flexCountReg-1-0-0_files/figure-html/smooth-2.png)

To let an effect change from year to year (temporal instability), wrap
it in
[`tv()`](https://jwood-iastate.github.io/flexCountReg/reference/tv.md).
[`temporal_effects()`](https://jwood-iastate.github.io/flexCountReg/reference/temporal_effects.md)
gives the effect in each period, and
[`temporal_tests()`](https://jwood-iastate.github.io/flexCountReg/reference/temporal_tests.md)
tests whether the effect actually changes over time:

``` r

m_tv <- countreg(Total_crashes ~ tv(lnaadt, time = Year) + speed50 +
                   offset(lnlength),
                 data = washington_roads, family = "NB2", method = "BFGS")
temporal_effects(m_tv)
#>   part   term time basis period estimate  std.error conf.low conf.high
#> 1 mean lnaadt Year  step   2016 1.130270 0.05200214 1.028348  1.232193
#> 2 mean lnaadt Year  step   2017 1.123700 0.05201507 1.021752  1.225648
#> 3 mean lnaadt Year  step   2018 1.120515 0.05185510 1.018881  1.222149
temporal_tests(m_tv)
#>   part   term         test    estimate  std.error  statistic df   p.value
#> 1 mean lnaadt    all equal          NA         NA  0.5951265  2 0.7426256
#> 2 mean lnaadt 2017 vs 2016 -0.00657049 0.01297047 -0.5065731  1 0.6124544
#> 3 mean lnaadt 2018 vs 2017 -0.00318521 0.01308643 -0.2433979  1 0.8076972
```

See
[`vignette("distribution-parameter-regression")`](https://jwood-iastate.github.io/flexCountReg/articles/distribution-parameter-regression.md),
[`vignette("smooth-effects")`](https://jwood-iastate.github.io/flexCountReg/articles/smooth-effects.md)
and `vignette("temporal-instability")` for more.

## New kinds of models

Version 0.1.1 had
[`countreg()`](https://jwood-iastate.github.io/flexCountReg/reference/countreg.md),
[`countreg_rp()`](https://jwood-iastate.github.io/flexCountReg/reference/countreg_rp.md)
and random-effects panel models. 1.0.0 adds:

- [`countreg_hier()`](https://jwood-iastate.github.io/flexCountReg/reference/countreg_hier.md):
  hierarchical (mixed-effects) models, with nested or crossed normal
  random effects and lme4-style terms such as
  `(1 + x | site) + (1 | year)`, for every count family.
- [`countreg_fe()`](https://jwood-iastate.github.io/flexCountReg/reference/countreg_fe.md):
  fixed-effects count models. These are Poisson models with any number
  of fixed-effect dimensions, or any family with one.
- [`countreg_mix()`](https://jwood-iastate.github.io/flexCountReg/reference/countreg_mix.md)
  and
  [`countreg_lc()`](https://jwood-iastate.github.io/flexCountReg/reference/countreg_mix.md):
  finite mixtures and latent-class regressions. Class membership can
  depend on covariates, and you can have one class per panel, random
  parameters within classes, and different families in different
  classes.
- [`countreg_mv()`](https://jwood-iastate.github.io/flexCountReg/reference/countreg_mv.md):
  multivariate models of several count outcomes on the same units,
  linked by copulas or by correlated random parameters.
- [`countreg_alloc()`](https://jwood-iastate.github.io/flexCountReg/reference/countreg_alloc.md):
  joint models of a total count and its allocation across ordered or
  unordered categories, such as crashes by severity.

They all share the interface of
[`countreg()`](https://jwood-iastate.github.io/flexCountReg/reference/countreg.md).
For example, here is a negative binomial model of salamander counts with
a random intercept for each site:

``` r

data("stream_salamanders")
h <- countreg_hier(count ~ spp + mined + (1 | site),
                   data = stream_salamanders, family = "NB2")
summary(h)
#> Hierarchical count model: NB2
#> Integration: adaptive Gauss-Hermite quadrature, 9 points
#> Call: countreg_hier(formula = count ~ spp + mined + (1 | site), data = stream_salamanders, family = "NB2")
#> 
#> Random effects:
#>  Groups Name        Variance Std.Dev.
#>  site   (Intercept) 0.2968   0.5447  
#> Number of obs: 644; groups: site, 23
#> 
#> Fixed coefficients and distribution parameters:
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  0.58008    0.22595   2.567 0.010250 *  
#> sppPR       -1.31981    0.28752  -4.590 4.43e-06 ***
#> sppDM        0.36856    0.22349   1.649 0.099120 .  
#> sppEC-A     -0.70982    0.25300  -2.806 0.005022 ** 
#> sppEC-L      0.57134    0.21912   2.607 0.009124 ** 
#> sppDES-L     0.79285    0.21668   3.659 0.000253 ***
#> sppDF        0.31202    0.23294   1.340 0.180401    
#> minedyes    -2.26385    0.28455  -7.956 1.78e-15 ***
#> ln(alpha)    0.05965    0.13501   0.442 0.658617    
#> 
#> Random-effect standard deviations and correlations (Wald SEs):
#>                     Estimate Std. Error
#> sd_(Intercept)|site   0.5447     0.1329
#> 
#> Log-likelihood: -826.1554   AIC: 1672.311   BIC: 1716.988
```

And here is a bivariate model of property-damage-only and injury
crashes. Each outcome has its own family, and a Clayton copula captures
the dependence between them:

``` r

w <- washington_roads
w$pdo <- w$Total_crashes - w$Injury_crashes
w$injury <- w$Injury_crashes
m_mv <- countreg_mv(cbind(pdo, injury) ~ lnaadt + speed50 + offset(lnlength),
                    data = w, family = c(pdo = "NB2", injury = "PIG"),
                    copula = "clayton")
summary(m_mv)
#> Multivariate count model
#> 
#> Rows:        1501 
#> Std. errors: normal 
#> Dependence:   Clayton copula
#> 
#> pdo (NB2):
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept) -9.42640    0.47919 -19.672  < 2e-16 ***
#> lnaadt       1.17436    0.05492  21.381  < 2e-16 ***
#> speed50     -0.51196    0.11434  -4.478 7.55e-06 ***
#> ln(alpha)   -0.85163    0.23000  -3.703 0.000213 ***
#> 
#> injury (PIG):
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  -7.4266     1.1820  -6.283 3.32e-10 ***
#> lnaadt        0.6682     0.1408   4.747 2.07e-06 ***
#> speed50      -1.2045     0.4147  -2.905  0.00367 ** 
#> ln(eta)       0.7627     1.9563   0.390  0.69661    
#> 
#> Copula:
#>                  Estimate Std. Error z value Pr(>|z|)
#> copula:ln(theta)  -1.3405     0.9096  -1.474    0.141
#> 
#> Clayton copula: theta = 0.2617, Kendall's tau = 0.116 (SE 0.093)
#> 
#> Log-likelihood: -1246.3437  AIC: 2510.6874  BIC: 2558.5123
```

Each model type has its own article, under “Model structure” and “Finite
mixtures and latent classes” on the [articles
page](https://jwood-iastate.github.io/flexCountReg/articles/).

## Predictions and inference for every model

Every estimator now gives the full predicted distribution of the count,
not just its expected value. `predict(type = "prob")` returns the
probabilities of whichever counts you ask for. In random-parameter and
panel models, it integrates out the random terms:

``` r

nb2 <- countreg(f, data = washington_roads, family = "NB2",
                method = "BFGS")
nd <- washington_roads[1:3, ]
round(predict(nb2, newdata = nd, type = "prob", counts = 0:3,
              overflow = TRUE), 3)
#>          0     1     2     3    >3
#> [1,] 0.502 0.307 0.127 0.044 0.020
#> [2,] 0.531 0.301 0.116 0.037 0.015
#> [3,] 0.411 0.314 0.162 0.070 0.043
```

Confidence intervals for the expected count, and prediction intervals
for a new observation, are available for every estimator except
[`countreg_fe()`](https://jwood-iastate.github.io/flexCountReg/reference/countreg_fe.md):

``` r

predict(nb2, newdata = nd, interval = "prediction", level = 0.9)
#>         fit lwr upr
#> 1 0.7798765   0   3
#> 2 0.7097941   0   3
#> 3 1.0432200   0   3
```

There are also new tests.
[`zero_test()`](https://jwood-iastate.github.io/flexCountReg/reference/zero_test.md)
checks whether a fitted model predicts the right number of zeros,
without having to fit a zero-inflated model.
[`bootstrap_lrtest()`](https://jwood-iastate.github.io/flexCountReg/reference/bootstrap_lrtest.md)
is a parametric bootstrap likelihood-ratio test for nested models when
the chi-square reference distribution is not valid.
[`regCompTest()`](https://jwood-iastate.github.io/flexCountReg/reference/regCompTest.md)
now corrects for parameters on the boundary of the parameter space.

``` r

zero_test(nb2)
#> 
#>  Exact Poisson-binomial test of zero modification
#> 
#> data:  Total_crashes ~ lnaadt + lnlength + speed50 (NB2)
#> observed = 1101, p-value = 0.6907
#> alternative hypothesis: two.sided
#> sample estimates:
#> expected 
#> 1095.097
```

[`vignette("testing-for-excess-zeros")`](https://jwood-iastate.github.io/flexCountReg/articles/testing-for-excess-zeros.md)
explains why the Vuong test should not be used to compare a model with
its zero-inflated version, and what to use instead.

## tidymodels

[`count_reg()`](https://jwood-iastate.github.io/flexCountReg/reference/count_reg.md)
is a parsnip model specification, and every flexCountReg estimator is
available as an engine. That means you can use flexCountReg models with
recipes, workflows, resampling, workflow sets and tuning:

``` r

library(parsnip)

nb_spec <- count_reg(family = "NB2") |>
  set_engine("flexCountReg", method = "BFGS")

nb_fit <- fit(nb_spec, Total_crashes ~ lnaadt + lnlength + speed50,
              data = washington_roads)
tidy(nb_fit)
#> # A tibble: 5 × 6
#>   term        component    estimate std.error statistic  p.value
#>   <chr>       <chr>           <dbl>     <dbl>     <dbl>    <dbl>
#> 1 (Intercept) mean           -8.77     0.439     -20.0  1.08e-88
#> 2 lnaadt      mean            1.08     0.0518     20.9  3.81e-97
#> 3 lnlength    mean            0.762    0.0694     11.0  4.74e-28
#> 4 speed50     mean           -0.537    0.108      -4.98 6.32e- 7
#> 5 ln(alpha)   distribution   -1.04     0.249      -4.20 2.64e- 5
predict(nb_fit, nd, type = "conf_int")
#> # A tibble: 3 × 2
#>   .pred_lower .pred_upper
#>         <dbl>       <dbl>
#> 1       0.643       0.943
#> 2       0.584       0.859
#> 3       0.847       1.27
```

The new tuning parameters
[`count_components()`](https://jwood-iastate.github.io/flexCountReg/reference/count_family.md),
[`count_zero_type()`](https://jwood-iastate.github.io/flexCountReg/reference/count_family.md),
[`count_correlated()`](https://jwood-iastate.github.io/flexCountReg/reference/count_family.md)
and
[`count_re_dist()`](https://jwood-iastate.github.io/flexCountReg/reference/count_family.md)
let `tune_grid()` choose, for example, the number of mixture components.
[`fit_resamples_counts()`](https://jwood-iastate.github.io/flexCountReg/reference/fit_resamples_counts.md)
computes the out-of-sample log score of the predicted distribution for
any engine. See
[`vignette("tidymodels")`](https://jwood-iastate.github.io/flexCountReg/articles/tidymodels.md).

## An interactive app

If you prefer to work without writing code, or want a quick way to try
out models before you script them,
[`launch_app()`](https://jwood-iastate.github.io/flexCountReg/reference/launch_app.md)
opens an interactive interface in your browser:

``` r

launch_app()
```

The app walks you through an analysis one step at a time:

- **Data**: load an example or a CSV file, and create new variables.
- **Build**: specify a count, random-parameter, panel, mixture or
  latent-class model.
- **Fit**: estimate the model in the background.
- **Diagnose**: inspect rootograms, quantile residuals and CURE plots.
- **Compare**: compare the log-likelihood, AIC and BIC of several fits.
- **Predict**: compute expected counts with confidence, prediction or
  tolerance intervals for scenarios you enter or for a CSV file.
- **Export**: download the analysis.

Every step is recorded, and the Export tab gives you an R script that
reproduces the whole analysis. It works as a teaching tool, and as a
starting point for an analysis you’ll later script.

## Feedback

This release touches nearly every part of the package, so we’d love to
hear how it works for you. If you find a bug, or there’s a model you’d
like flexCountReg to fit, please open an issue on
[GitHub](https://github.com/jwood-iastate/flexCountReg/issues).

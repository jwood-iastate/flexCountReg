#' Count regression models
#' 
#' @name countreg
#' @aliases countreg
#' 
#' @param formula a symbolic description of the model to be fitted.
#' @param data a data frame containing the variables in the model.
#' @param family the name of the distribution/model type to estimate. The 
#'        default "NB2" is the standard negative binomial distribution with a 
#'        log link. See [count_families] for all families, their parameters
#'        and the features available for each.
#' @param offset the name of a variable, or vector of variable names, in the
#'   data frame that should be used as an offset (i.e., included but forced to
#'   have a coefficient of 1). When several names are given, the offsets are
#'   summed. Alternatively, an offset can be given in the formula with
#'   `offset()`. Use only one of the two approaches: supplying both is an
#'   error.
#' @param weights the name of a variable in the data frame, or a numeric vector
#'   with one value per row of `data`, to be used as weights (see
#'   `weight_type`).
#' @param weight_type `"frequency"` (default): each weight is the number of
#'   independent observations a row stands for, so the log-likelihood, LR
#'   tests, AIC and BIC are those of the expanded data. `"sampling"`: survey or
#'   inverse-probability weights, which only set how much each unit counts.
#'   The weighted log-likelihood is then a pseudo-likelihood: standard errors
#'   default to the robust sandwich with meat sum((w s)(w s)') and the
#'   small-sample factor G / (G - 1) for G units, so they do not change when
#'   all weights are
#'   rescaled; the number of units is the number of rows (panels) with a
#'   positive weight; bootstrap standard errors are not available; and LR
#'   tests, AIC and BIC are not valid (they are reported, with a note, by
#'   \code{summary()} and are refused by \code{regCompTest()}).
#' @param verbose an optional parameter. If `TRUE`, the function will print out
#'   the progress of the model fitting. Default is `FALSE`.
#' @param dis_param_formula_1 a symbolic description of the model for the
#'   natural log of the dispersion parameter or first parameter of the count
#'   distribution used. Further details are provided below.
#' @param dis_param_formula_2 a symbolic description of the model for the second
#'   parameter of the count distribution used. Further details are provided
#'   below.
#' @param underreport_formula an optional formula for the probability that a
#'   true count is reported (binomial thinning of the true counts), as a logit
#'   or probit function of its predictors. Available for the families whose
#'   reported counts follow the same family (see [count_families]; for NB1
#'   and PIG1 the dispersion becomes \eqn{p\alpha}, for NBP
#'   \eqn{\alpha p^{2-P}}, for HERMITE \eqn{\rho} becomes \eqn{p\rho} and for
#'   PA \eqn{\phi} becomes \eqn{\sqrt{p}\phi}). It
#'   is identified only by variables that affect reporting but not the true
#'   counts (and, weakly, by the shape of the link function): an
#'   intercept-only formula is an error, and a warning is given when the
#'   reporting and count coefficients are nearly collinear. Cannot be combined
#'   with `zero_formula`. The default is `NULL`.
#' @param underreport_family the name of the distribution/model type to estimate
#'   the underreporting portion of the model when `underreport_formula` is
#'   specified. The default is "logit" for a binary logistic regression model.
#'   The other option is "probit" for a probit model.
#' @param ndraws The number of Halton draws for integrating the distribution
#'   being compounded with the Poisson distribution when there is not a
#'   closed-form solution. Default is 1500. It is recommended to test different
#'   numbers of draws to determine if the model is stable (i.e., doesn't change
#'   or has minimal change as the number of draws changes within a reasonable
#'   range).
#' @param method Optimization method to be used for maximum likelihood
#'   estimation. One of "NM" (Nelder-Mead, the default), "BFGS", "BFGSR", "CG",
#'   "NR", "BHHH", or "SANN". See `maxLik` documentation for details.
#' @param max.iters Maximum number of iterations for the optimization method.
#' @param start.vals Optional vector of starting values for the optimization.
#'   It must have one value per parameter. If the vector is named, the values
#'   are matched to the parameters by name.
#' @param stderr Type of standard errors to use. The default is "normal"
#'   (based on the Hessian). Other options include "boot" for bootstrapped
#'   standard errors, "robust" for robust (sandwich) standard errors, or
#'   "cluster" for cluster-robust standard errors (with \code{cluster}).
#' @param sp optional fixed smoothing parameters, one per penalty of the
#'   smooth terms (in the order of \code{model$smooth_table}); by default
#'   they are selected automatically.
#' @param cluster clustering variable(s) for \code{stderr = "cluster"}: a
#'   one-sided formula of columns of \code{data} (\code{~ corridor}; two
#'   or more, \code{~ corridor + year}, give multiway clustering), their
#'   names, or a vector with one cluster id per row of \code{data}. Given
#'   without \code{stderr}, it sets \code{stderr = "cluster"}. See
#'   \code{\link{vcov.flexCountReg}}, which also gives cluster-robust
#'   covariances after the fit.
#' @param bootstraps Optional integer specifying the number of bootstrap samples
#'   to be used for estimating standard errors when `stderr`= "boot". Defaults
#'   to 200 when `stderr = "boot"` and `bootstraps` is not given. Giving
#'   `bootstraps` without `stderr` selects bootstrap standard errors (as in
#'   [countreg_rp()], [renb()], [repois()] and [poisLind.re()]).
#' @param keep_data logical; if \code{FALSE}, the training data are not stored
#'   in the fitted object (saving memory). \code{predict()} then needs
#'   \code{newdata}, and \code{fitted()}/\code{residuals()} are unavailable.
#' @param zero_formula an optional one-sided formula for a zero model
#'   (\code{~ 1} for a constant), turning the model into a zero-inflated or
#'   hurdle model (see \code{zero_type}) for any \code{family}. The zero model
#'   is a logit model. Its coefficients are named \code{Zero:<variable>}.
#'   Cannot be combined with \code{underreport_formula}.
#' @param zero_type \code{"inflated"} (default) or \code{"hurdle"}. In a
#'   zero-inflated model, a structural zero occurs with probability
#'   \eqn{\pi = logit^{-1}(z\gamma)} and otherwise the count follows the
#'   family: \eqn{P(0) = \pi + (1 - \pi) f(0)} and
#'   \eqn{P(y) = (1 - \pi) f(y)} for \eqn{y > 0}. In a hurdle model,
#'   \eqn{q = logit^{-1}(z\gamma)} is the probability of a positive count and
#'   positive counts follow the zero-truncated family:
#'   \eqn{P(0) = 1 - q} and \eqn{P(y) = q f(y) / (1 - f(0))}.
#' @param engine the numerical method for the mixed Poisson families PLN, PGE, PW
#'   and PLL: \code{"quadrature"} (default; adaptive quadrature on the log
#'   scale, accurate for every count), \code{"halton"} (the average over
#'   Halton draws used by flexCountReg 0.1.2 and earlier, kept to reproduce
#'   earlier fits; it is badly biased for counts far in the tail) or, for PLN
#'   only, \code{"poilog"} (the poilog package).
#' 
#' 
#' @description
#' The purpose of this function is to estimate count regression models using
#' maximum likelihood estimation (MLE) or Maximum Simulated Likelihood
#' Estimation (MSLE). The function can estimate the following models:
#' \itemize{
#'  \item Poisson (Poisson)
#'  \item Generalized Poisson Version 1 (GP1)
#'  \item Generalized Poisson Version 2 (GP2)
#'  \item Negative Binomial 1 (NB1)
#'  \item Negative Binomial 2 (NB2)
#'  \item Negative Binomial P (NBP)
#'  \item Poisson-Lognormal (PLN)
#'  \item Poisson-Generalized-Exponential (PGE)
#'  \item Poisson-Inverse-Gaussian Type 1 (PIG1)
#'  \item Poisson-Inverse-Gaussian Type 2 (PIG2)
#'  \item Poisson-Inverse-Gamma (PIG)
#'  \item Poisson-Lindley (PL)
#'  \item Poisson-Lindley-Gamma (PLG), also known as the Negative 
#'        Binomial-Lindley (NBL)
#'  \item Poisson-Lindley-Lognormal (PLL)
#'  \item Poisson-Weibull (PW)
#'  \item Sichel (SI)
#'  \item Generalized Waring (GW)
#'  \item Conway-Maxwell-Poisson (COM)
#'  \item Discrete Weibull (DW)
#'  \item Double Poisson (DPO)
#'  \item Delaporte (DELAPORTE)
#'  \item Hermite of order 2, 3 or 4 (HERMITE, HERMITE3, HERMITE4)
#'  \item Hyper-Poisson (HYPERPOIS)
#'  \item Gamma renewal count (GAMMACOUNT)
#'  \item Polya-Aeppli, i.e. Poisson-Tweedie with power 1.5 (PA)
#'  \item Negative binomial-generalized exponential (NBGE)
#' }
#' See [count_families] for a table of all families with their `family`
#' codes, distribution parameters, variances, distribution functions and
#' available model features.
#'
#' @details
#' \strong{Smooth terms.} The formulas accept the penalized smooths of the
#' mgcv package (\code{s()}, \code{te()}, \code{ti()}, \code{t2()}), for
#' example \code{y ~ s(lnaadt) + speed50}, or
#' \code{dis_param_formula_1 = ~ s(lnlength)} for a dispersion that varies
#' smoothly. The model is then fitted by penalized maximum likelihood, with
#' the smoothing parameters selected by generalized Fellner-Schall updates
#' (Wood and Fasiolo 2017), which approximately maximize the restricted
#' marginal likelihood; \code{sp} fixes them instead. Standard errors are
#' Bayesian (\eqn{(H + S_\lambda)^{-1}}) by default, and robust or
#' cluster-robust ones are available. \code{summary()} reports each smooth
#' by its effective degrees of freedom with an approximate test, the
#' log-likelihood's degrees of freedom are the total effective degrees of
#' freedom, and \code{\link{smooth_estimates}()} and
#' \code{\link{plot_smooths}()} show the estimated functions. With fixed
#' smoothing parameters the estimates equal those of \code{mgcv::gam()};
#' the selected smoothing parameters are close to mgcv's REML choice. Smooth
#' terms need the mgcv package, and bootstrap standard errors are not yet
#' available with them.
#'
#' The `family` codes are listed in [count_families]. Family names are not
#' case-sensitive.
#'
#'  The `dis_param_formula_1` and `dis_param_formula_2` parameters are used to
#'  estimate the dispersion parameter or other parameters of the count
#'  distribution used. This leads to the distributions parameters being
#'  functions rather than constants in the model. For example, if the user wants
#'  to estimate the overdispersion parameter of the Negative Binomial 2
#'  distribution as a function of the variable `x1` and `x2`, the user would
#'  specify `dis_param_formula_1 = ~ x1 + x2`. In the case of the Negative
#'  Binomial distributions, the model is known as a Generalized Negative
#'  Binomial model when the overdispersion parameter is specified as a function.
#'  
#'  The function linking the distribution parameters to the predictors is:
#'  \deqn{Param = \exp((Intercept) + \sum \beta X)}
#'  except for the shares \eqn{\rho} of the Delaporte and Hermite families
#'  (logit link) and the Sichel \eqn{\gamma} (identity link). The parameter
#'  modeled by each formula in each family is listed in [count_families].
#'
#'  The `ndraws` parameter is used to estimate the distribution when there is 
#'  not a closed-form solution. This uses Halton draws to integrate the 
#'  distribution being compounded with the Poisson distribution. The default is 
#'  1500. The models this is applicable for include:
#'  \itemize{
#'  \item Poisson-Lognormal
#'  \item Poisson-Generalized-Exponential
#'  \item Poisson-Lindley-Gamma (more efficient than using hypergeometric 
#'  functions)
#'  \item Poisson-Lindley-Lognormal
#'  \item Poisson-Weibull
#'  }
#' 
#' @section Model Details: 
#' ## Poisson Model
#' This implements the Poisson regression model using Maximum Likelihood 
#' Estimation (MLE), as opposed to the Iteratively Reweighted Least Squares (IRLS) 
#' method used in the `glm` function.
#' 
#' The PMF and log-likelihood functions are:
#' \deqn{P(Y = y) = \frac{e^{-\mu} \mu^y}{y!}}
#' \deqn{LL_{\text{Poisson}}(\beta) = 
#'        \sum_{i=1}^n \left[ -\mu_i + y_i \ln(\mu_i) - \ln(y_i!) \right]}
#' 
#' The mean is:
#' \deqn{\mu = exp(X\beta)}
#' 
#' The variance is:
#' \deqn{\text{Var}(Y) = \mu}
#' 
#' ## Generalized Poisson Version 1 Model
#' This implements the Generalized Poisson Version 1 model using MLE.
#' 
#' The PMF is:
#' \deqn{
#' f(y|\phi,\mu)=\frac{\mu(\mu+\phi y)^{y-1} exp\left(-\frac{\mu+\phi y}
#' {1+\phi}\right)}{(1+\phi)^y y!}
#' }
#'
#' Where \eqn{\phi} is a dispersion parameter with the restriction that
#' \eqn{\phi>-1}, \eqn{\mu>0} is the mean value, and \eqn{y} is a non-negative
#' integer. The mean is modeled as:
#' \deqn{\mu = exp(X\beta)} 
#'
#' The variance of the GP-1 distribution is:
#' \deqn{\sigma^2=(1+\phi)^2 \mu}
#' 
#' If \eqn{\phi>0}, the distribution is overdispersed. If \eqn{\phi=0}, the 
#' distribution is equidispersed. If \eqn{\phi<0}, the distribution is 
#' underdispersed.
#' 
#' Furthermore, \eqn{\phi>-1} is required for this distribution. When 
#' \eqn{\phi<0}, there is also a maximum value of support for the integer value 
#' \eqn{y}. This is \eqn{y_max=\left\lfloor -\frac{\mu}{\phi} \right\rfloor}.
#' To account for the range of possible values, this is modeled as 
#' \deqn{ln(\phi+1)}.
#' 
#' Underdispersion: when the dispersion parameter is negative, the PMF is
#' truncated at this point and renormalized, so its mean and variance differ
#' from the formulas above and \eqn{\mu} is a location parameter rather than
#' the mean (e.g. GP1 with \eqn{\mu = 0.75} and \eqn{\phi = -0.5} has mean
#' 0.803; if \eqn{-\mu/\phi < 1} all probability is at 0). Predictions,
#' Pearson residuals, simulations and marginal effects use the exact moments
#' of the renormalized PMF.
#' 
#' ## Generalized Poisson Version 2 Model
#' This implements the Generalized Poisson Version 2 model using MLE.
#' 
#' The PMF is:
#' \deqn{
#' f(y|\mu,\alpha)=
#' \frac{\mu(\mu+\alpha\mu y)^{y-1}
#' \exp\left(-\frac{\mu+\alpha\mu y}{1+\alpha\mu}\right)}
#' {(1+\alpha\mu)^y y!}
#' }
#'
#' Where \eqn{\alpha} is a dispersion parameter with the restriction that
#' \eqn{1+\alpha\mu>0}, \eqn{\mu>0} is the mean value, and \eqn{y} is a
#' non-negative integer. The mean is modeled as:
#' \deqn{\mu = exp(X\beta)} 
#'
#' The variance of the GP-2 distribution is:
#' \deqn{\sigma^2=\mu(1+\alpha\mu)^2}
#'
#' If \eqn{\alpha > 0}, the distribution is overdispersed. If
#' \eqn{\alpha = 0}, the distribution is equidispersed and reduces to the
#' ordinary Poisson distribution. If \eqn{\alpha < 0} and
#' \eqn{1 + \alpha\mu > 0}, the distribution is underdispersed and has
#' finite support.
#'
#' Under the underdispersed case, the largest possible value of \eqn{y}
#' is bounded above by \eqn{\left\lceil -1/\alpha \right\rceil - 1},
#' i.e., the largest integer satisfying \eqn{1 + \alpha y > 0}.
#' To account for the range of possible values, this is modeled as 
#' \deqn{ln(\alpha+1)}.
#' 
#' Underdispersion: when the dispersion parameter is negative, the PMF is
#' truncated at this point and renormalized, so its mean and variance differ
#' from the formulas above and \eqn{\mu} is a location parameter rather than
#' the mean (e.g. GP1 with \eqn{\mu = 0.75} and \eqn{\phi = -0.5} has mean
#' 0.803; if \eqn{-\mu/\phi < 1} all probability is at 0). Predictions,
#' Pearson residuals, simulations and marginal effects use the exact moments
#' of the renormalized PMF.
#' 
#' ## Negative Binomial Models
#' 
#' The NB-1, NB-2, and NB-P versions of the negative binomial distribution are 
#' based on Greene (2008).  The details of each of these are provided below.
#' 
#' ### NB-1 Model
#' The PMF and log-likelihood functions are:
#' \deqn{P(Y = y) = 
#'     \frac{\Gamma(y + \frac{\mu}{\alpha})}{y! \, \Gamma(\frac{\mu}{\alpha})}
#'     \left( \frac{\frac{\mu}{\alpha}}{\frac{\mu}{\alpha} + \mu} \right)
#'     ^{\frac{\mu}{\alpha}} \left( \frac{\mu}{\frac{\mu}{\alpha} + \mu} 
#'     \right)^y}
#' \deqn{LL_{\text{NB1}}(\beta, \alpha) = \sum_{i=1}^n \left[ \ln \Gamma\left( 
#' y_i + \frac{\mu_i}{\alpha} \right) - \ln \Gamma\left( \frac{\mu_i}{\alpha} 
#' \right) - \ln y_i! + \frac{\mu_i}{\alpha} \ln \left( 
#' \frac{\frac{\mu_i}{\alpha}}{\frac{\mu_i}{\alpha} + \mu_i} \right) + y_i 
#' \ln \left( \frac{\mu_i}{\frac{\mu_i}{\alpha} + \mu_i} \right) \right]}
#' 
#' The mean is:
#' \deqn{\mu = exp(X\beta)}
#' 
#' The variance is:
#' \deqn{\text{Var}(Y) = \mu + \alpha\mu}
#' 
#' ### NB-2 Model
#' The PMF and log-likelihood functions are:
#' \deqn{P(Y = y) = \frac{\Gamma(y + 1/\alpha)}{y! \, \Gamma(1/\alpha)} 
#' \left( \frac{1}{1 + \alpha\mu} \right)^{1/\alpha} 
#' \left( \frac{\alpha\mu}{1 + \alpha\mu} \right)^y}
#' \deqn{LL_{\text{NB2}} = \sum_{i=1}^n \left[ \ln \Gamma(y_i + 1/\alpha) - 
#' \ln \Gamma(1/\alpha) - \ln y_i! - \frac{1}{\alpha} \ln(1 + \alpha\mu_i)
#' + y_i \ln \left( \frac{\alpha\mu_i}{1 + \alpha\mu_i} \right) \right]}
#' 
#' The mean is:
#' \deqn{\mu = exp(X\beta)}
#' 
#' The variance is:
#' \deqn{\text{Var}(Y) = \mu + \alpha\mu^2}
#' 
#' ### NB-P Model
#' The PMF and log-likelihood functions are:
#' \deqn{P(Y = y) = \frac{\Gamma(y + \frac{\mu^{2-p}}{\alpha})}{y! \, 
#' \Gamma(\frac{\mu^{2-p}}{\alpha})} \left( \frac{\frac{\mu^{2-p}}{\alpha}}
#' {\frac{\mu^{2-p}}{\alpha} + \mu} \right)^{\frac{\mu^{2-p}}{\alpha}} 
#' \left( \frac{\mu}{\frac{\mu^{2-p}}{\alpha} + \mu} \right)^y}
#' \deqn{LL_{\text{NBP}}(\beta, \alpha, p) = \sum_{i=1}^n \left[ \ln 
#' \Gamma\left( y_i + \frac{\mu_i^{2-p}}{\alpha} \right) - \ln \Gamma\left( 
#' \frac{\mu_i^{2-p}}{\alpha} \right) - \ln y_i! + \frac{\mu_i^{2-p}}{\alpha} 
#' \ln \left( \frac{\frac{\mu_i^{2-p}}{\alpha}}{\frac{\mu_i^{2-p}}{\alpha} + 
#' \mu_i} \right) + y_i \ln \left( \frac{\mu_i}{\frac{\mu_i^{2-p}}{\alpha} + 
#' \mu_i} \right) \right]}
#' 
#' The mean is:
#' \deqn{\mu = exp(X\beta)}
#' 
#' The variance is:
#' \deqn{\text{Var}(Y) = \mu + \alpha\mu^p}
#' 
#' ## Poisson-Lognormal (PLN) Model
#' The compound Probability Mass Function(PMF) for the Poisson-Lognormal 
#' distribution is:
#' \deqn{f(y|\lambda,\sigma)=\int_0^\infty \frac{\lambda^y x^y e^{-\lambda x}}
#' {y!}\frac{exp\left(-\frac{ln^2(x)}{2\sigma^2} \right)}{x\sigma\sqrt{2\pi}}dx}
#'
#' Where \eqn{\sigma} is a parameter for the lognormal distribution with the 
#' restriction \eqn{\sigma>0}, and \eqn{y} is a non-negative integer.
#'
#' The expected value of the distribution is:
#' \deqn{E[y]=e^{X\beta+\sigma^2/2} = \mu e^{\sigma^2/2}}
#' 
#' The t-statistics and p-values for the coefficients related to ln(sigma) are,
#' by default, testing if the coefficients are different from a value of 0. This
#' has little practical meaning given that they are coefficients for ln(sigma).
#' They are not testing if the coefficients have statistical significance in
#' terms of improvement over a Poisson model. To test whether the
#' Poisson-Lognormal model fits significantly better than the Poisson model,
#' use a likelihood-ratio test with \code{\link{regCompTest}}.
#' 
#' ## Poisson Generalized-Exponential (PGE) Model
#' The Generalized Exponential distribution can be written as a function with 
#' a shape parameter \eqn{\alpha>0} and scale parameter \eqn{\gamma>0}. The
#' distribution has strictly positive continuous values. The PDF of the
#' distribution is:
#' \deqn{f(x|\alpha,\gamma)=\frac{\alpha}{\gamma}\left(1-e^{-\frac{x}{\gamma}}
#' \right)^{\alpha-1}e^{-\frac{x}{\gamma}}} 
#' 
#' Thus, the compound Probability Mass Function(PMF) for the PGE distribution
#' is:
#' \deqn{f(y|\lambda,\alpha,\beta)=\int_0^\infty \frac{\lambda^y x^y 
#' e^{-\lambda x}}{y!}\frac{\alpha}{\gamma}\left(1-e^{-\frac{x}{\gamma}}
#' \right)^{\alpha-1}e^{-\frac{x}{\gamma}} dx}
#' 
#' The expected value of the distribution is:
#' \deqn{E[y]=\mu=\lambda \left(\frac{\psi(\alpha+1)-\psi(1)}{\gamma}\right)}
#' 
#' Where \eqn{\psi(\cdot)} is the digamma function.
#' 
#' The variance is:
#' \deqn{\sigma^2=\lambda \left(\frac{\psi(\alpha+1)-\psi(1)}{\gamma}\right) + 
#' \left(\frac{-\psi'(\alpha+1)+\psi'(1)}{\gamma^2}\right)\lambda^2}
#' 
#' Where \eqn{\psi'(\cdot)} is the trigamma function.
#' 
#' To ensure that \eqn{\mu=e^{X\beta}}, \eqn{\lambda} is replaced with:
#' \deqn{\lambda=\frac{\gamma e^{X\beta}}{\psi(\alpha+1)-\psi(1)}}
#' 
#' This results in:
#' \deqn{f(y|\mu,\alpha,\beta)=\int_0^\infty \frac{\left(\frac{\gamma 
#' e^{X\beta}}{\psi(\alpha+1)-\psi(1)}\right)^y x^y e^{-\left(\frac{\gamma 
#' e^{X\beta}}{\psi(\alpha+1)-\psi(1)}\right) x}}{y!}\frac{\alpha}{\gamma}
#' \left(1-e^{-\frac{x}{\gamma}}\right)^{\alpha-1}e^{-\frac{x}{\gamma}} dx}
#' 
#' Halton draws are used to integrate over the generalized-exponential
#' distribution.
#' 
#' Substituting \eqn{x = \gamma u} shows that the scale \eqn{\gamma} cancels
#' out of this PMF, so it cannot be estimated: it is fixed at 1 and only the
#' shape \eqn{\alpha} is estimated (`dis_param_formula_2` does not apply).
#' 
#' ## Poisson-Inverse-Gaussian Type 1 (PIG1)  and Type 2 (PIG2) Models
#' The Poisson-Inverse-Gaussian regression model is based on the 
#' Poisson-Inverse-Gaussian Distribution. 
#' 
#' The expected value of the distribution in the regression utilizes a log-link 
#' function. Thus, the mean is:
#' \deqn{\mu=e^{X\beta}}
#'
#' The variance function for the Type 1 distribution (which is the default) is:
#' \deqn{\sigma^2=\mu+\eta\mu}
#' 
#' While the variance for the Type 2 distribution is:
#' \deqn{\sigma^2=\mu+\eta\mu^2}
#' 
#' The parameter \eqn{\eta} is estimated as the natural logarithm transformed 
#' value, \eqn{\ln(\eta)}, to ensure that \eqn{\eta>0}.
#' 
#' ## Poisson-Inverse-Gamma (PIG) Model
#' The PDF of the distribution is:
#' \deqn{f(x|\eta,\mu)=\frac{2\left(\mu\left(\frac{1}{\eta}+1\right)\right)
#' ^{\frac{x+\frac{1}{\eta}+2}{2}}}{x!\Gamma\left(\frac{1}{\eta}+2\right)}
#' K_{x-\frac{1}{\eta}-2}\left(2\sqrt{\mu\left(\frac{1}{\eta}+1\right)}\right)}
#' 
#' Where \eqn{\eta} is a shape parameter with the restriction that \eqn{\eta>0},
#' \eqn{\mu>0} is the mean value,  \eqn{y} is a non-negative integer, and
#' \eqn{K_i(z)} is the modified Bessel function of the second kind. This
#' formulation uses the mean directly.
#'
#' The variance of the distribution is:
#' \deqn{\sigma^2=\mu+\eta\mu^2}
#' 
#' ## Poisson-Lindley (PL) Model
#' The Poisson-Lindley regression is based on a compound Poisson-Lindley 
#' distribution. It handles count outcomes with high levels of zero 
#' observations (or other high densities at low outcome values) that standard 
#' count regression methods, including the negative binomial, may struggle to 
#' adequately capture or model.
#'
#' The compound Probability Mass Function(PMF) for the Poisson-Lindley (PL) 
#' distribution is:
#' \deqn{f(y|\theta,\lambda)=\frac{\theta^2\lambda^y(\theta+\lambda+ 
#' y+1)}{(\theta+1)(\theta+\lambda)^{y+2}}}
#'
#' Where \eqn{\theta} and \eqn{\lambda} are distribution parameters with the 
#' restrictions that \eqn{\theta>0} and \eqn{\lambda>0}, and \eqn{y} is a 
#' non-negative integer.
#'
#' The expected value of the distribution is:
#' \deqn{\mu=\frac{\lambda(\theta+2)}{\theta(\theta+1)}}
#'
#' If a log-link function is used, the mean is:
#' \deqn{\mu=e^{X\beta}=\frac{\lambda(\theta+2)}{\theta(\theta+1)}}
#'
#' Thus, the parameter \eqn{\lambda} in the PL distribution when applied to 
#' regression analysis is:
#' \deqn{\lambda=\frac{\mu\theta(\theta+1)}{\theta+2}}
#' 
#' The PMF above is evaluated at this \eqn{\lambda}.
#'
#' The variance function is defined as:
#' \deqn{\sigma^2=\mu+\left(1-\frac{2}{(\theta+2)^2}\right)\mu^2}
#' 
#' It should be noted that the p-value for the parameter `ln(theta)` in the 
#' model summary is testing if the parameter `theta` is equal to a value of 1. 
#' This has no practical meaning. The PL model does not reduce to the Poisson
#' model for any \eqn{\theta} (its variance is at least
#' \eqn{\mu + \mu^2/2}), so a likelihood-ratio test against Poisson is not
#' valid; compare the models with AIC and BIC.
#' 
#' ## Poisson-Lindley-Gamma (PLG) Model
#' The Poisson-Lindley-Gamma regression is based on a compound Poisson-Lindley-
#' Gamma distribution. Details of the distribution can be seen at
#' \code{\link[flexCountReg]{dplindGamma}}.
#'
#' The mean for the regression model is:
#' \deqn{\mu=e^{X\beta}}
#'
#' The variance function is defined as:
#' \deqn{\sigma^2=\mu+\left(2\alpha+1-\frac{2(1+\alpha)}
#' {(\theta+2)^2}\right)\mu^2}
#'
#' It should be noted that the p-value for the parameters `ln(theta)` and 
#' `ln(alpha)` in the model summary are testing if the parameter `theta` and 
#' `alpha` are equal to a value of 1.
#' 
#' ## Poisson-Lindley-Lognormal (PLL) Model
#' The Poisson-Lindley-Lognormal regression is based on a compound Poisson-
#' Lindley-Lognormal distribution. Details of the distribution can be seen at 
#' \code{\link[flexCountReg]{dplindLnorm}}.
#'
#' The Poisson-Lindley mean parameter is \eqn{\mu=e^{X\beta}}, and the mean
#' of the regression model (used by \code{predict()}) is:
#' \deqn{E[Y]=m=e^{X\beta+\sigma^2/2}}
#'
#' The variance function is:
#' \deqn{Var(Y)=m+\left(\left(2-\frac{2}{(\theta+2)^2}\right)
#' e^{\sigma^2}-1\right)m^2}
#'
#' It should be noted that the p-value for the parameters `ln(theta)` and 
#' `ln(sigma)` in the model summary are testing if the parameter `theta` and 
#' `sigma` are equal to a value of 1.
#'
#' ## Poisson-Weibull (PW) Model
#' The Poisson-Weibull distribution uses the Weibull distribution as a mixing 
#' distribution for a Poisson process. It is useful for modeling overdispersed 
#' count data. The density function (probability mass function) for the 
#' Poisson-Weibull distribution is given by:
#' \deqn{P(y|\lambda,\alpha,\sigma) = \int_0^\infty \frac{e^{-\lambda x} 
#' \lambda^y x^y }{y!} \left(\frac{\alpha}{\sigma}\right)\left(\frac{x}{\sigma}
#' \right)^{\alpha-1}e^{-\left(\frac{x}{\sigma}\right)^\alpha} dx}
#' where \eqn{f(x| \alpha, \sigma)} is the PDF of the Weibull distribution and 
#' \eqn{\lambda} is the mean of the Poisson distribution.
#' 
#' For the Poisson-Weibull Regression model, the expected values is:
#' \deqn{E[Y]=\lambda\sigma\Gamma\left(1+\frac{1}{\alpha}\right)}
#' Where \eqn{\lambda} is the mean of the Poisson distribution, \eqn{\alpha} is 
#' the shape parameter, and \eqn{\sigma} is the scale parameter.
#' 
#' To ensure that the regression model predicts the mean value, the regression 
#' utilizes:
#' \deqn{\mu=\exp{X\gamma}=\lambda\sigma\Gamma\left(1+\frac{1}{\alpha}\right)}
#' Where \eqn{X} is a matrix of independent variables and \eqn{\gamma} is a 
#' vector of coefficients. 
#' 
#' This leads to:
#' \deqn{\lambda=\frac{\mu}{\sigma\Gamma\left(1+\frac{1}{\alpha}\right)}}
#' 
#' The variance for the Poisson-Weibull regression is:
#' \deqn{V[Y]=\mu+\left(\frac{\Gamma\left(1+\frac{2}{\alpha}\right)}
#' {\Gamma\left(1+\frac{1}{\alpha}\right)^2}-1\right)\mu^2}
#' 
#' The scale \eqn{\sigma} cancels out of the PMF after this substitution, so
#' it cannot be estimated: it is fixed at 1 and only the shape \eqn{\alpha} is
#' estimated (`dis_param_formula_2` does not apply).
#' 
#' ## Sichel (SI) Model
#' The compound Probability Mass Function (PMF) for the Sichel distribution uses
#' the formulation from Zou, Lord and Zhang (2012) and Rigby et al. (2008):
#' \deqn{f(y|\mu, \sigma, \gamma)=\frac{\left(\frac{\mu}{c}\right)^y 
#' K_{y+\gamma}(\alpha)}{K_\gamma(1/\sigma)y!(\alpha\sigma)^{y+\gamma}}}
#' 
#' Where \eqn{\sigma} and \eqn{\gamma} are distribution parameters with 
#' \eqn{\sigma>0}, 
#' \deqn{c=\frac{K_{\gamma+1}(1/\sigma)}{K_\gamma(1/\sigma)}}, 
#' \deqn{\alpha^2=\sigma^{-2}+2\mu(c\sigma)^{-1}}, 
#' a mean value of \eqn{\mu}, \eqn{y} is a non-negative integer, and 
#' \deqn{K_j(x)} is a modified Bessel function of the third kind with order 
#' \deqn{j} and argument \deqn{x}.
#'
#' The variance of the distribution is:
#' \deqn{\sigma^2=\mu+\left(\frac{2\sigma(\gamma+1)}{c}+\frac{1}{c^2}-1\right)
#' \mu^2}
#' 
#' ## Generalized Waring (GW) Model
#' The following are the PMF, mean, and variance used for the Generalized
#' Waring model. The regression formulation replaces parameter \eqn{\alpha}
#' with the mean \eqn{\mu}, while retaining parameters \eqn{k} and \eqn{\rho}.
#'
#' In the original parameterization, the PMF is:
#' \deqn{
#' P(Y=y)=
#' \frac{
#' \Gamma(\alpha+y)\Gamma(k+y)\Gamma(\rho+k)\Gamma(\alpha+\rho)
#' }{
#' y!\Gamma(\alpha)\Gamma(k)\Gamma(\rho)
#' \Gamma(\alpha+k+\rho+y)
#' },
#' }
#' where \eqn{y=0,1,2,\ldots} and \eqn{\alpha,k,\rho>0}.
#'
#' The mean and variance are:
#' \deqn{
#' E(Y)=\frac{\alpha k}{\rho-1}, \qquad \rho>1,
#' }
#' \deqn{
#' \operatorname{Var}(Y)=
#' \frac{\alpha k(\alpha+\rho-1)(k+\rho-1)}
#' {(\rho-1)^2(\rho-2)}, \qquad \rho>2.
#' }
#'
#' In accident applications, the variance can be decomposed into components
#' attributed to randomness, proneness, and liability. These are variance
#' components, rather than individual interpretations of \eqn{\alpha},
#' \eqn{k}, and \eqn{\rho}.
#'
#' To parameterize the model in terms of its mean, set:
#' \deqn{
#' \mu=e^{X\beta}, \qquad
#' \alpha=\frac{\mu(\rho-1)}{k}.
#' }
#'
#' Substituting into the PMF gives:
#' \deqn{
#' P(Y=y \mid X)=
#' \frac{
#' \Gamma\left(\frac{\mu(\rho-1)}{k}+y\right)
#' \Gamma(k+y)\Gamma(\rho+k)
#' \Gamma\left(\frac{\mu(\rho-1)}{k}+\rho\right)
#' }{
#' y!\Gamma\left(\frac{\mu(\rho-1)}{k}\right)
#' \Gamma(k)\Gamma(\rho)
#' \Gamma\left(\frac{\mu(\rho-1)}{k}+k+\rho+y\right)
#' }.
#' }
#'
#' This results in a regression model with:
#' \deqn{
#' E(Y \mid X)=\mu=e^{X\beta},
#' }
#' \deqn{
#' \operatorname{Var}(Y \mid X)=
#' \frac{\mu(k+\mu)(k+\rho-1)}{k(\rho-2)}
#' =
#' \frac{k+\rho-1}{\rho-2}\mu+
#' \frac{k+\rho-1}{k(\rho-2)}\mu^2,
#' \qquad \rho>2.
#' }
#'
#' The original distribution is valid for all \eqn{\alpha,k,\rho>0},
#' including \eqn{\rho=1} and \eqn{\rho=2}. Its mean is infinite when
#' \eqn{0<\rho\leq1}. When \eqn{1<\rho\leq2}, the mean is finite but
#' the variance is infinite. A finite variance requires \eqn{\rho>2}.
#' The mean-based regression parameterization requires \eqn{\mu>0},
#' \eqn{k>0}, and \eqn{\rho>1}.
#' 
#' ## Conway-Maxwell-Poisson (COM) Model
#' The following is the the PMF for the COM model.
#' \deqn{f(x|\lambda, \nu)=\frac{\lambda^x}{(x!)^\nu Z(\lambda,\nu)}}
#' 
#' Where \eqn{\lambda} and \eqn{\nu} are distribution parameters with 
#' \eqn{\lambda>0} and \eqn{\nu>0}, and \eqn{Z(\lambda,\nu)} is the normalizing 
#' constant.
#' 
#' The normalizing constant is given by:
#' \deqn{Z(\lambda,\nu)=\sum_{n=0}^{\infty}\frac{\lambda^n}{(n!)^\nu}}
#' 
#' The mean and variance are:
#' \deqn{\mu=e^{X\beta}=\lambda \frac{\delta}{\delta \lambda} \log(Z(\lambda,
#' \nu))}
#' \deqn{\sigma^2=\lambda \frac{\delta}{\delta \lambda} \mu}
#' 
#' Note that the COM distribution parameter \eqn{\lambda} is solved for using 
#' \eqn{\mu} and \eqn{\nu}, so the regression model provides direct predictions 
#' for the mean.
#' 
#' ## Families added in version 1.0.0
#' All of these families are parameterized by their mean,
#' \eqn{E[Y] = \mu = \exp(X\beta)}, so the coefficients are effects on the
#' expected count for every family, and an offset multiplies the mean.
#' Their distribution functions are documented separately (see the links).
#' \itemize{
#' \item \strong{DW} (\code{\link{ddweib}}): discrete Weibull with shape
#'   \eqn{\beta}; \eqn{\theta} is found from \eqn{\mu} and \eqn{\beta}.
#'   It can be under- or overdispersed; \eqn{\beta = 1} is geometric.
#' \item \strong{DPO} (\code{\link{ddpo}}): double Poisson, exactly
#'   normalized, with precision \eqn{\phi}; its location \eqn{\lambda} is
#'   found from \eqn{\mu} and \eqn{\phi}. \eqn{\phi = 1} is Poisson,
#'   \eqn{\phi > 1} underdispersed, \eqn{\phi < 1} overdispersed.
#' \item \strong{DELAPORTE} (\code{\link{ddelaporte}}):
#'   \eqn{Var(Y) = \mu + (\rho\mu)^2 / k}. \eqn{\rho} and \eqn{k} are
#'   weakly identified when \eqn{\rho} is near 0, where Poisson is a limit.
#' \item \strong{HERMITE}, \strong{HERMITE3}, \strong{HERMITE4}
#'   (\code{\link{dghermite}}): events occurring singly or in batches of
#'   \eqn{m = 2, 3, 4}; \eqn{Var(Y) = \mu(1 + (m - 1)\rho)}, so the
#'   variance-to-mean ratio is between 1 and \eqn{m}.
#' \item \strong{HYPERPOIS} (\code{\link{dhpois}}): hyper-Poisson with
#'   dispersion \eqn{\gamma}; its rate \eqn{\lambda} is found from \eqn{\mu}
#'   and \eqn{\gamma}. \eqn{\gamma = 1} is Poisson, \eqn{\gamma > 1}
#'   overdispersed, \eqn{\gamma < 1} underdispersed.
#' \item \strong{GAMMACOUNT} (\code{\link{dgcount}}): the number of events
#'   in a unit window of a renewal process with gamma inter-arrival times of
#'   shape \eqn{a}; the rate is found from \eqn{\mu} and \eqn{a}.
#'   \eqn{a = 1} is Poisson, \eqn{a > 1} underdispersed, \eqn{a < 1}
#'   overdispersed. An offset scales the mean (a regression convention); it
#'   does not lengthen the window of one renewal process, whose expected
#'   count is not proportional to the window length.
#' \item \strong{PA} (\code{\link{dpaeppli}}): the Poisson-Tweedie
#'   distribution with power 1.5, \eqn{Var(Y) = \mu + \phi\mu^{1.5}}.
#' \item \strong{NBGE} (\code{\link{dnbge}}): NB2 with a mean-one
#'   generalized exponential random effect,
#'   \eqn{Var(Y) = \mu + ((1 + \alpha)M_2 - 1)\mu^2}. Its two dispersion
#'   parameters have confounded effects on the variance; expect weak
#'   identification (large or missing standard errors) in small samples.
#' }
#' For DW, DPO, HYPERPOIS and GAMMACOUNT the natural parameter of every
#' observation is found by solving the mean equation numerically (Newton
#' iterations in compiled code), so these fits are slower than closed-form
#' families, especially in \code{\link{countreg_rp}}. Their shape
#' parameter is restricted to \eqn{[10^{-6}, 10^6]} and the mean to at most
#' \eqn{10^9}; outside this numerical domain the likelihood is treated as 0.
#'
#' Likelihood-ratio tests against the Poisson model are reported for DPO,
#' HYPERPOIS and GAMMACOUNT (Poisson is an interior special case). Binomial
#' thinning (\code{underreport_formula}) is available for DELAPORTE and NBGE
#' (same distribution parameters), HERMITE (\eqn{\rho} becomes
#' \eqn{p\rho}) and PA (\eqn{\phi} becomes \eqn{\sqrt{p}\phi}); the other
#' new families are not closed under thinning.
#'
#' ## Underreporting
#' Models for underreporting combine a binary probability model (logit or 
#' probit) with a count model. This is accomplished using a model for the 
#' probability of crashes being reported multiplied by the estimated mean for 
#' the count model, based on the observed data. This is discussed in Wood et. 
#' al. (2016), Pararai et. al., (2006), and Pararai et. al., (2010). The 
#' underreporting model is based on:
#' \deqn{\mu_{observed}=\mu_{true}\cdot P(\text{event is reported})}
#' 
#' This allows the inference of both the true event count and the probability of
#' the event being reported as a function of independent variables.
#'  
#' @returns
#' An object of class `flexCountReg` which is a list with the following components:
#' \itemize{
#'  \item model: the fitted model object.
#'  \item data: the data frame used to fit the model.
#'  \item call: the matched call.
#'  \item formula: the formula used to fit the model.
#' }
#' 
#' @importFrom randtoolbox halton
#' @importFrom stats model.frame model.matrix model.response
#' @importFrom tibble deframe
#' @importFrom maxLik maxLik
#' @importFrom sandwich sandwich
#' @include pinvgaus.R pinvgamma.R ppoislogn.R plindLnorm.R plindGamma.R 
#' @include psichel.R Generalized-Waring.R ppoisGE.R psichel.R plind.R helpers.R
#' 
#' @examples
#' \donttest{
#' # Load the Washington data
#' data("washington_roads")
#' washington_roads$AADT10kplus <- ifelse(washington_roads$AADT > 10000, 1, 0)
#' # Estimate an NB2 model with a dispersion parameter as a function of the 
#' # variable `speed50` (i.e., generalized NB2), verbose output, and use the 
#' # BFGS optimization method
#' nb2 <- countreg(Total_crashes ~ lnaadt + lnlength + speed50 + AADT10kplus,
#'                data = washington_roads, family = "NB2",
#'                dis_param_formula_1 = ~ speed50, verbose = TRUE, 
#'                method='BFGS')
#' summary(nb2)
#' 
#' 
#' # Estimate a Poisson-Lognormal model (integration with the poilog package)
#' if (requireNamespace("poilog", quietly = TRUE)) {
#'   pln <- countreg(Total_crashes ~ lnaadt + lnlength + speed50 + AADT10kplus,
#'                   data = washington_roads, family = "PLN", engine="poilog",
#'                   method = "BHHH")
#'   summary(pln)
#' }
#' 
#' # Estimate a Negative Binomial with underreporting (probit)
#' plogn_underreport <- countreg(Total_crashes ~ lnaadt + lnlength + speed50 + 
#'                AADT10kplus,
#'               data = washington_roads, family = "NB2",
#'               underreport_formula = ~ speed50 + AADT10kplus, 
#'               underreport_family = "probit")
#' summary(plogn_underreport)
#' 
#' # Estimate a Conway-Maxwell-Poisson model, on every third road segment to
#' # keep the example quick
#' wr_sub <- washington_roads[seq(1, nrow(washington_roads), by = 3), ]
#' com_model <- countreg(Total_crashes ~ lnaadt + lnlength + speed50 +
#'                       AADT10kplus,
#'                       data = wr_sub, family = "COM", method="BHHH")
#' summary(com_model)
#' 
#' # Estimate a Generalized-Poisson Version 1 model
#' gp1_model <- countreg(Total_crashes ~ lnaadt + lnlength + speed50 + 
#'                       AADT10kplus,
#'                       data = washington_roads, family = "GP1", method="BHHH")
#' summary(gp1_model)
#' 
#' # Estimate a Generalized-Poisson Version 2 model
#' gp2_model <- countreg(Total_crashes ~ lnaadt + lnlength + speed50 + 
#'                       AADT10kplus,
#'                       data = washington_roads, family = "GP2", method="BHHH")
#' summary(gp2_model)
#' }
#' 
#' @references
#' Greene, W. (2008). Functional forms for the negative binomial model for count
#' data. Economics Letters, 99(3), 585-590.
#' 
#' Pararai, M., Famoye, F., & Lee, C. (2006). Generalized Poisson regression 
#' model for underreported counts. Advances and applications in Statistics, 
#' 6(3), 305-322.
#' 
#' Pararai, M., Famoye, F., & Lee, C. (2010). Generalized Poisson-Poisson 
#' mixture model for misreported counts with an application to smoking data. 
#' Journal of Data Science, 8(4), 607-617.
#' 
#' Rigby, R. A., Stasinopoulos, D. M., & Akantziliotou, C. (2008). A framework 
#' for modelling overdispersed count data, including the Poisson-shifted 
#' generalized inverse Gaussian distribution. Computational Statistics & Data 
#' Analysis, 53(2), 381-393.
#' 
#' Wood, J.S., Eric T. Donnell, & Christopher J. Fariss. "A method to account 
#' for and estimate underreporting in crash frequency research." Accident 
#' Analysis & Prevention 95 (2016): 57-66.
#' 
#' Zou, Y., Lord, D., & Zhang, Y. (2012). Analyzing highly dispersed crash data 
#' using the Sichel generalized additive models for location, scale and shape. 
#' Accident Analysis & Prevention, 45.
#' 
#' 
#' @importFrom Rcpp sourceCpp
#' 
#' @useDynLib flexCountReg
#' @export
countreg <- function(formula, data, family = "NB2", offset = NULL, 
                     weights = NULL, verbose = FALSE, 
                     dis_param_formula_1 = NULL, 
                     dis_param_formula_2 = NULL, underreport_formula = NULL,
                     underreport_family = "logit",
                     ndraws = 1500, method = "NM", 
                     max.iters = 1000, start.vals = NULL, 
                     stderr = "normal", bootstraps = NULL,
                     engine = "quadrature", keep_data = TRUE,
                     zero_formula = NULL,
                     zero_type = c("inflated", "hurdle"),
                     weight_type = c("frequency", "sampling"),
                     cluster = NULL, sp = NULL) {
  
  print.level <- if (verbose) 2 else 0
  stderr_missing <- missing(stderr)
  
  # ---- Validate options ------------------------------------------------------
  # A built-in family name, or a user family (registered under its key)
  family_spec <- if (inherits(family, "fcr_count_family")) family
  family <- .fcr_resolve_family(family)
  params <- get_params(family)
  
  engine <- match.arg(engine, c("quadrature", "halton", "poilog"))
  if (engine == "poilog" && family == "PLN") {
    rlang::check_installed("poilog", reason = "for `engine = \"poilog\"`.")
  }
  method <- .fcr_check_method(method)
  .fcr_check_controls(max.iters, ndraws)
  underreport_family <- match.arg(tolower(underreport_family),
                                  c("logit", "probit"))
  stderr <- .fcr_resolve_stderr(stderr, stderr_missing, bootstraps,
                                c("normal", "robust", "boot", "cluster"),
                                cluster)
  wt <- .fcr_resolve_weight_type(weight_type, weights, stderr,
                                 stderr_missing && is.null(bootstraps))
  weight_type <- wt$weight_type
  stderr <- wt$stderr
  zero_type <- match.arg(zero_type)
  if (!is.null(underreport_formula)) .fcr_check_thinning(family)
  if (!is.null(zero_formula) && !is.null(underreport_formula)) {
    stop("`zero_formula` and `underreport_formula` cannot be combined: both ",
         "act on the zeros, so they are not separately identified.",
         call. = FALSE)
  }
  if (stderr == "boot") {
    if (is.null(bootstraps)) {
      bootstraps <- 200L
      message("`bootstraps` not given; using 200 bootstrap samples.")
    }
    if (!is.numeric(bootstraps) || length(bootstraps) != 1L ||
        bootstraps < 2) {
      stop("`bootstraps` must be a single number of at least 2.",
           call. = FALSE)
    }
    bootstraps <- as.integer(bootstraps)
  }
  
  .fcr_check_dis_formulas(family, params, dis_param_formula_1,
                          dis_param_formula_2)
  
  # ---- Data: one complete-case model frame for everything --------------------
  prep <- prepare_model_data(formula, data,
                             aux_formulas = list(
                               dis1 = dis_param_formula_1,
                               dis2 = dis_param_formula_2,
                               underreport = underreport_formula,
                               zero = zero_formula),
                             offset = offset, weights = weights)
  # Keep the formulas with `.` expanded, for prediction, methods and refits
  formula <- prep$formula
  dis_param_formula_1 <- prep$aux_formulas$dis1
  dis_param_formula_2 <- prep$aux_formulas$dis2
  underreport_formula <- prep$aux_formulas$underreport
  zero_formula <- prep$aux_formulas$zero
  if (prep$n_dropped > 0) {
    message(prep$n_dropped, " row(s) with missing values were removed.")
  }
  
  # Cluster ids of the rows used (checked before fitting)
  cluster_frame <- if (stderr == "cluster")
    .fcr_cluster_frame(cluster, data, prep$rows_used)
  X <- prep$X
  y <- prep$y
  X_offset <- prep$offset
  weights.df <- prep$weights
  if (stderr == "boot" && !is.null(weights)) {
    .fcr_check_boot_freq(weights.df, length(weights.df))
  }
  mod_alpha_frame <- prep$aux$dis1
  mod_sigma_frame <- prep$aux$dis2
  X_underreport <- prep$aux$underreport
  if (!is.null(X_underreport) &&
      all(colnames(X_underreport) == "(Intercept)") &&
      "(Intercept)" %in% colnames(prep$X)) {
    stop("An intercept-only `underreport_formula` is not identified: a ",
         "constant reporting probability p and the count-model intercept ",
         "b0 enter the likelihood only through exp(b0) * p. Add variables ",
         "that affect reporting but not the true counts, or analyze the ",
         "reported counts without an underreporting model.", call. = FALSE)
  }
  X_zero <- prep$aux$zero
  
  # ---- Parameter bookkeeping -------------------------------------------------
  N_predictors <- ncol(X)
  x_names <- colnames(X)
  
  if (is.null(params[[1]])) {
    N_alpha <- 0
  } else if (is.null(mod_alpha_frame)) {
    N_alpha <- 1
    x_names <- c(x_names, params[[1]])
  } else {
    N_alpha <- ncol(mod_alpha_frame)
    x_names <- c(x_names, paste0(params[[1]], ":", colnames(mod_alpha_frame)))
  }
  
  if (is.null(params[[2]])) {
    N_sigma <- 0
  } else if (is.null(mod_sigma_frame)) {
    N_sigma <- 1
    x_names <- c(x_names, params[[2]])
  } else {
    N_sigma <- ncol(mod_sigma_frame)
    x_names <- c(x_names, paste0(params[[2]], ":", colnames(mod_sigma_frame)))
  }
  
  if (!is.null(X_underreport)) {
    N_underreport <- ncol(X_underreport)
    x_names <- c(x_names, paste0("Underreporting:", colnames(X_underreport)))
  } else {
    N_underreport <- 0
  }
  if (!is.null(X_zero)) {
    N_zero <- ncol(X_zero)
    x_names <- c(x_names, paste0("Zero:", colnames(X_zero)))
  } else {
    N_zero <- 0
  }
  N_par <- length(x_names)
  idx_under <- N_predictors + N_alpha + N_sigma + seq_len(N_underreport)
  idx_zero <- N_predictors + N_alpha + N_sigma + N_underreport +
    seq_len(N_zero)
  
  # Generate Halton draws to use as quantile values
  haltons <- randtoolbox::halton(ndraws)
  normed_haltons <- qnorm(haltons)
  
  # ---- Starting values -------------------------------------------------------
  if (is.null(start.vals)) {
    # Poisson GLM with the same rows, offset and weights for the betas
    p_model <- stats::glm.fit(X, y, weights = weights.df, offset = X_offset,
                              family = stats::poisson(link = "log"))
    start <- p_model$coefficients
    start[is.na(start)] <- 0
    extra <- N_alpha + N_sigma + N_underreport
    start <- c(start, rep_len(.fcr_get_family(family)$start, extra))
    # Dispersion intercept from the moments of the Poisson fit: a start far
    # from the estimate (e.g. alpha = 1 for data close to Poisson) can send a
    # quasi-Newton optimizer onto the flat region alpha -> 0, where it stops
    # with a falsely "converged" Poisson fit
    a0 <- .fcr_moment_disp_start(family, y, p_model$fitted.values,
                                 weights.df)
    if (!is.null(a0) && N_alpha > 0) {
      pos <- if (is.null(mod_alpha_frame)) 1L else
        match("(Intercept)", colnames(mod_alpha_frame))
      if (!is.na(pos)) start[N_predictors + pos] <- a0
    }
    if (N_zero > 0) {
      # Zero model: intercept at a structural-zero share of about 0.2
      # (inflated) or at the observed share of positive counts (hurdle)
      z0 <- rep(0, N_zero)
      int <- which(colnames(X_zero) == "(Intercept)")
      if (length(int)) {
        z0[int] <- if (zero_type == "hurdle") {
          stats::qlogis(min(max(mean(y > 0), 0.01), 0.99))
        } else {
          -1.5
        }
      }
      start <- c(start, z0)
    }
    names(start) <- x_names
  } else {
    start <- .fcr_check_start(start.vals, x_names)
  }
  
  # ---- Log-likelihood ------------------------------------------------------
  local_probFunc <- get_probFunc(family)
  
  logLikFunc <- function(p) {
    coefs <- as.vector(p)
    fixed_coefs <- coefs[seq_len(N_predictors)]
    
    alpha <- NULL
    sigma <- NULL
    
    if (N_alpha > 0) {
      idx <- N_predictors + seq_len(N_alpha)
      alpha <- if (!is.null(mod_alpha_frame)) {
        exp(as.vector(mod_alpha_frame %*% coefs[idx]))
      } else {
        exp(coefs[idx])
      }
    }
    
    if (N_sigma > 0) {
      idx <- N_predictors + N_alpha + seq_len(N_sigma)
      sigma <- if (!is.null(mod_sigma_frame)) {
        exp(as.vector(mod_sigma_frame %*% coefs[idx]))
      } else {
        exp(coefs[idx])
      }
    }
    
    if (N_underreport > 0) {
      underreport_prob <- .report_prob(
        as.vector(X_underreport %*% coefs[idx_under]), underreport_family)
    } else {
      underreport_prob <- 1
    }
    
    predicted <- exp(as.vector(X %*% fixed_coefs) + X_offset) *
      underreport_prob
    if (N_underreport > 0) {
      # Distribution of the reported counts (binomial thinning)
      thin <- .fcr_thin_params(family, alpha, sigma, underreport_prob)
      alpha <- thin$alpha
      sigma <- thin$sigma
    }
    
    # Parameter values outside a distribution's support make the C++ code
    # stop(); return NA instead so the optimizer can step back.
    # Log-probabilities, computed on the log scale (finite in the tails)
    ll <- tryCatch(
      as.vector(local_probFunc(y = y, predicted = predicted, alpha = alpha,
                               sigma = sigma, haltons = haltons,
                               normed_haltons = normed_haltons,
                               engine = engine, log = TRUE)),
      error = function(e) rep(NA_real_, length(y)))
    
    if (N_zero > 0) {
      lf0 <- tryCatch(
        as.vector(local_probFunc(y = rep(0, length(y)), predicted = predicted,
                                 alpha = alpha, sigma = sigma,
                                 haltons = haltons,
                                 normed_haltons = normed_haltons,
                                 engine = engine, log = TRUE)),
        error = function(e) rep(NA_real_, length(y)))
      ll <- .fcr_zero_adjust_log(y, ll, lf0,
                                 as.vector(X_zero %*% coefs[idx_zero]),
                                 zero_type)
    }
    
    # Rows with zero weight contribute exactly 0 (also when -Inf)
    ll[weights.df == 0] <- 0
    ll * weights.df
  }
  
  # Analytic gradient for the closed-form Poisson, NB1 and NB2 families
  # (without underreporting or a zero model); numeric otherwise.
  gradFunc <- NULL
  if (family %in% c("POISSON", "NB1", "NB2") && N_underreport == 0 &&
      N_zero == 0) {
    W_alpha <- if (N_alpha == 0) NULL else if (is.null(mod_alpha_frame))
      matrix(1, length(y), 1) else mod_alpha_frame
    gradFunc <- function(p) {
      .fcr_analytic_grad(family, as.vector(p), y, X, X_offset, W_alpha,
                         weights.df)
    }
  }
  
  # ---- Estimation ------------------------------------------------------------
  smooths <- prep$smooth
  has_smooth <- .fcr_prep_has_smooth(prep)
  if (has_smooth) {
    # Penalized smooth terms: penalized likelihood with smoothing
    # parameters selected by Fellner-Schall updates (or fixed by `sp`)
    if (stderr == "boot") {
      stop("Bootstrap standard errors are not yet available with smooth ",
           "terms; use stderr = \"normal\" (Bayesian), \"robust\" or ",
           "\"cluster\".", call. = FALSE)
    }
    # The penalized fit uses BFGS (Nelder-Mead and SANN are too slow for
    # many basis coefficients)
    if (method %in% c("NM", "SANN")) method <- "BFGS"
    off_dis1 <- N_predictors
    off_dis2 <- N_predictors + N_alpha
    off_under <- N_predictors + N_alpha + N_sigma
    off_zero <- off_under + N_underreport
    pen <- .fcr_pen_terms(
      c(list(main = smooths$main), smooths$aux),
      list(main = 0, dis1 = off_dis1, dis2 = off_dis2,
           underreport = off_under, zero = off_zero),
      list(main = "mean", dis1 = params[[1]], dis2 = params[[2]],
           underreport = "Underreporting", zero = "Zero"))
    gam <- .fcr_gam_fit(logLikFunc, gradFunc, start, pen,
                        method = method,
                        iterlim = max.iters, lambda = sp)
    fit <- gam$fit
    fit$estimate <- gam$theta
    fit$maximum <- sum(logLikFunc(gam$theta))
    fit$hessian <- gam$hessian
    fit$gradientObs <- if (!is.null(gradFunc)) gradFunc(gam$theta) else
      maxLik::numericGradient(logLikFunc, gam$theta)
    colnames(fit$gradientObs) <- x_names
    fit$hessian_accuracy <- gam$accuracy
    so <- .fcr_smooth_outputs(
      gam, c(list(main = smooths$main), smooths$aux),
      list(main = X, dis1 = mod_alpha_frame, dis2 = mod_sigma_frame,
           underreport = X_underreport, zero = X_zero))
    fit$smooth_table <- so$table
    fit$smooth_info <- so$info
    fit$smooth_lambda <- gam$lambda
    fit$smooth_converged <- gam$converged
    fit$smooth_iterations <- gam$iterations
    fit$smooth_coefs <- unique(unlist(lapply(gam$terms, `[[`, "idx")))
    fit$edf <- gam$edf
    fit$df_total <- sum(gam$edf)
    if (!isTRUE(gam$converged) && is.null(sp)) {
      warning("The smoothing parameters did not converge in ",
              gam$iterations - 1, " Fellner-Schall iterations.",
              call. = FALSE)
    }
  } else {
    fit <- maxLik::maxLik(logLikFunc, grad = gradFunc,
                          start = start,
                          method = method, 
                          finalHessian = method == "BHHH",
                          control = list(iterlim = max.iters, 
                                         printLevel = print.level))
    # An accurate final Hessian (maxLik's steps of 1e-6 are too small)
    fit <- .fcr_set_final_hessian(fit, logLikFunc, gradFunc, method)
  }
  names(fit$estimate) <- x_names
  
  fit$converged <- .fcr_converged(fit, method)
  if (!isTRUE(fit$converged)) {
    warning("The optimizer did not report convergence (", trimws(fit$message),
            "). Consider a different `method` or more `max.iters`.",
            call. = FALSE)
  }
  
  # ---- Standard errors: one covariance matrix per fit ------------------------
  if (stderr == "boot") {
    boot_data <- data[prep$rows_used, , drop = FALSE]
    # With frequency weights, the bootstrap draws new frequencies for the
    # rows (see .fcr_bootstrap); the refit uses them in place of the weights
    boot_freq <- if (!is.null(weights)) weights.df
    draws <- .fcr_bootstrap(
      n = nrow(boot_data), B = bootstraps, coef_names = x_names,
      freq = boot_freq,
      refit = function(idx, w = NULL) {
        w_i <- w
        m <- countreg(formula = formula, data = boot_data[idx, , drop = FALSE],
                      family = family, offset = offset, weights = w_i,
                      verbose = FALSE,
                      dis_param_formula_1 = dis_param_formula_1,
                      dis_param_formula_2 = dis_param_formula_2,
                      underreport_formula = underreport_formula,
                      underreport_family = underreport_family,
                      zero_formula = zero_formula, zero_type = zero_type,
                      ndraws = ndraws, method = method,
                      max.iters = max.iters, start.vals = fit$estimate,
                      stderr = "normal", engine = engine,
                      keep_data = FALSE)
        .fcr_refit_result(m$model$estimate, m$model$converged)
      })
    V <- .fcr_boot_cov(draws)
    fit$boot_failures <- attr(draws, "failures")
    fit$n_boot_ok <- sum(stats::complete.cases(draws))
    vcov_type <- "bootstrap"
  } else if (stderr == "robust") {
    V <- .fcr_robust_vcov(fit, weights.df, weight_type)
    vcov_type <- "robust"
  } else if (stderr == "cluster") {
    # Rows are the independent units; their scores are summed by cluster
    U <- fit$gradientObs
    colnames(U) <- x_names
    V <- .fcr_cluster_vcov(U, .fcr_hessian_vcov(fit), seq_len(nrow(U)),
                           cluster_frame, weights.df)
    fit$n_clusters <- attr(V, "n_clusters")
    fit$cluster <- names(cluster_frame)
    vcov_type <- "cluster"
  } else {
    V <- .fcr_hessian_vcov(fit)
    vcov_type <- if (has_smooth) "bayesian" else "hessian"
  }
  dimnames(V) <- list(x_names, x_names)
  attr(V, "n_clusters") <- NULL
  
  if (N_underreport > 0) .fcr_check_report_identification(V)
  
  fit$vcov <- V
  fit$vcov_type <- vcov_type
  fit$stderr <- stderr
  fit$se <- .fcr_se(V)
  names(fit$se) <- x_names
  fit$bootstrapped_se <- if (stderr == "boot") fit$se else NULL
  
  # ---- Store results -------------------------------------------------------
  fit$coefficients <- fit$estimate
  fit$logLik <- fit$maximum
  fit$model <- family
  fit$family <- family
  # A user-defined family travels with the fit (see user_families.R)
  fit$family_spec <- family_spec
  fit$method <- method
  fit$formula <- formula
  fit$dis_param_formula_1 <- dis_param_formula_1
  fit$dis_param_formula_2 <- dis_param_formula_2
  fit$ndraws <- ndraws
  fit$engine <- engine
  fit$bootstraps <- bootstraps
  fit$offset <- prep$blueprint$offset_label
  fit$modelType <- "countreg"
  fit$underreport_formula <- underreport_formula
  fit$zero_formula <- zero_formula
  fit$zero_type <- if (!is.null(zero_formula)) zero_type
  fit$underreport_family <- underreport_family
  # Sign convention for probit underreporting: 1 = P(reported) = pnorm(z'g)
  # (flexCountReg >= 0.1.2). Fits without this field used 1 - pnorm(z'g).
  fit$underreport_sign <- 1L
  fit$params <- params
  fit$blueprint <- prep$blueprint
  fit$y <- y
  fit$weights <- weights.df
  fit$nobs <- length(y)
  fit$weight_type <- weight_type
  # Independent units for BIC: the rows, counted with their frequency
  # weights (sampling weights do not change the number of units)
  fit$n_bic <- if (weight_type == "sampling") sum(weights.df > 0) else
    sum(weights.df)
  # Sample evidence for likelihood-ratio comparisons
  fit$lr_sample <- .fcr_lr_sample(prep, data)
  fit$rows_used <- prep$rows_used
  fit$n_dropped <- prep$n_dropped
  
  obj <- .createFlexCountReg(model = fit, data = data, call = match.call(),
                             keep_data = keep_data,
                             formula = formula)
  return(obj)
}

# Warn when underreporting coefficients are nearly collinear with the count
# model's coefficients (a flat likelihood ridge): the split between the true
# count mean and the reporting probability is then not identified by the
# data, even when the optimizer converges and the standard errors are finite.
.fcr_check_report_identification <- function(V, threshold = 0.99) {
  if (!all(is.finite(V))) {
    # Non-finite variances: the Hessian was singular (a direction in which
    # the likelihood is flat) or not negative definite. Whether a nearly
    # flat ridge is singular in floating point depends on the platform, so
    # this case warns as the indefinite one below does.
    warning("The underreporting model is weakly identified: some standard ",
            "errors are not available because the likelihood is flat or ",
            "not at a maximum in some direction. The data do not separate ",
            "the true count mean from the reporting probability; interpret ",
            "the true-count estimates with caution, and consider reporting ",
            "variables that do not affect the true counts or external ",
            "validation data.", call. = FALSE)
    return(invisible(NULL))
  }
  ev <- eigen(V, symmetric = TRUE, only.values = TRUE)$values
  if (min(ev) <= 0) {
    warning("The underreporting model is weakly identified: the covariance ",
            "matrix of the estimates is not positive definite (a flat ",
            "likelihood ridge). The data do not separate the true count ",
            "mean from the reporting probability; interpret the true-count ",
            "estimates with caution, and consider reporting variables that ",
            "do not affect the true counts or external validation data.",
            call. = FALSE)
    return(invisible(NULL))
  }
  R <- stats::cov2cor(V)
  und <- grepl("^Underreporting:", rownames(R))
  r <- abs(R[und, !und, drop = FALSE])
  if (any(r > threshold, na.rm = TRUE)) {
    k <- which(r == max(r, na.rm = TRUE), arr.ind = TRUE)[1, ]
    warning("The underreporting model is weakly identified: the estimates of ",
            rownames(r)[k[1]], " and ", colnames(r)[k[2]],
            " have correlation ", format(round(R[und, !und, drop = FALSE][
              k[1], k[2]], 3)), ". The data barely separate the true count ",
            "mean from the reporting probability; interpret the true-count ",
            "estimates with caution, and consider reporting variables that ",
            "do not affect the true counts or external validation data.",
            call. = FALSE)
  }
  invisible(NULL)
}


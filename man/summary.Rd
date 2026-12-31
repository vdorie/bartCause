\name{summary.bartcFit}
\alias{summary.bartcFit}
\title{Summary for \code{bartcFit} Objects}
\description{
  Summarizes \code{bartc} fits by calculating target quantities and uncertainty estimates.
}
\usage{
\method{summary}{bartcFit}(object,
                           target = c("pate", "sate", "cate"),
                           ci.style = c("norm", "quant", "hpd"), ci.level = 0.95,
                           pate.style = c("ppd", "var.exp"),
                           \dots)
}
\arguments{
  \item{object}{
    Object of class \code{bartcFit}.
  }
  \item{target}{
    Treatment effect to calculate. One of \code{"pate"} - population average treatment effect,
    \code{"sate"} - sample average treatment effect, and \code{"cate"} - conditional average
    treatment effect.
  }
  \item{ci.style}{
    Means of calculating confidence intervals (posterior credible regions). Options include
    \code{"norm"} - use a normal approximation, \code{"quant"} - the empirical quantites of the
    posterior samples, and \code{"hpd"} - region of highest posterior density.
  }
  \item{ci.level}{
    Level of confidence for intervals.
  }
  \item{pate.style}{
    For target \code{"pate"}, how the \code{sd} and the \code{"norm"} interval are found.
    \code{"ppd"} - for response methods \code{"bart"} and \code{"bcf"}, from the posterior predictive
    distribution; for \code{"p.weight"} and \code{"tmle"}, from the posterior draws of the estimate and
    their standard errors. \code{"var.exp"} - for every method, a variance expansion formula, which adds
    how the effect varies between people, over their number, to the variance of the posterior draws. The
    other intervals are the same for both.
  }
  \item{\dots}{ 
    Not used at moment, but present to match \code{summary} generic signature.
  }
}
\details{
  \code{summary} produces a numeric and qualitative summary of a \code{\link{bartc}} fit.
  
  \strong{Target Types}
  
  The SATE and PATE involve calculating predicted response values under different treatment conditions.
  When using \code{\link[=bartc-generics]{extract}} or \code{fitted}, these values are simulated directly
  from the posterior predictive distribution. However, since these quantities all have the same expected
  value, in order to provide consistent results \code{summary} only uses those simulations to derive
  credible intervals. Thus the estimates for CATE, SATE, and PATE all should be reported as the same
  but with increasing degrees of uncertainty.

  With the default \code{pate.style}, what the \code{sd} of the PATE holds depends on the response
  method. For \code{"bart"} and
  \code{"bcf"} it is the spread of the posterior draws and the noise of new outcomes, but not how the
  effect varies between the people of the population. For \code{"p.weight"} it is the spread of the
  posterior draws and how much the average effect varies from one sample of people to the next, but not
  the noise of new outcomes. The draws of its PATE, which \code{extract} returns and which the
  \code{"quant"} and \code{"hpd"} intervals use, weight the people at random, so that each draw is of
  a new sample of them. For \code{"tmle"} it is the spread of the draws and the standard error that
  \code{"tmle"} gives each of them; its \code{"quant"} and \code{"hpd"} intervals use the draws alone,
  without their standard errors.

  A group with no treated observations for the ATT, or no control ones for the ATC, has \code{NA} for its
  \code{sd} and interval; so does a group with one such observation, when the \code{sd} includes how the
  effect varies between people. A \code{"p.weight"} fit whose scores are given, or are posterior draws, averages over
  every observation of a group by its scores and has both.

  For a \code{family = "student"} fit, the noise variance is \eqn{\sigma^2 \nu / (\nu - 2)} in a draw of
  \eqn{\nu} degrees of freedom. At \eqn{\nu \le 2}{nu <= 2} it is infinite, and so are the SATE and PATE
  sd, with a warning; \code{ci.style = "quant"} still gives an interval from the draws.

  For a response with no residual standard deviation, the SATE and PATE uncertainty adds the variance
  of the outcome in each posterior draw: \eqn{\mu (1 - \mu)} for a binary response of mean \eqn{\mu},
  \eqn{\mu + \mu^2 / r} for a count fit with \code{family = "nbinom"} of shape \eqn{r}, and
  \eqn{p m^2 (e^{\sigma^2} - p)} for \code{family = "hurdle.lognormal"}, where \eqn{p} is the chance
  of a positive outcome and \eqn{m = e^{f + \sigma^2 / 2}} the mean of a positive one, \eqn{f} and
  \eqn{\sigma} being the mean and the standard deviation of its log.
  
  \strong{Weights}

  With population weights (\code{weights} in \code{\link{bartc}}), every average is weighted: each
  observation counts by its share of the weights over the observations averaged, so results do not
  depend on the weights' scale. For \code{"bart"} and \code{"bcf"}, the SATE and PATE uncertainty includes
  the response noise of that weighted average, \eqn{\sigma^2 \sum_i a_i^2 / w_i}, with \eqn{a_i} an observation's share and
  \eqn{w_i} its weight in the response fit (1 for an unweighted fit, a count under
  \code{weights.type = "frequency"}); an observation with a missing response adds its term once more
  to the SATE. Observations are treated as independent. The printed summary gives the Kish effective
  sample size of the population weights \eqn{v_i}, \eqn{(\sum_i v_i)^2 / \sum_i v_i^2} over the
  observations averaged. In a grouped summary the table of estimates has an \code{n.eff} column beside
  \code{n}, each group's own figure over its observations averaged and the total row's the whole
  figure; a group of no weight is \code{NA}.

  \strong{Grouped Data}
  
  If a model is fit with a supplied grouping variable and \code{group.effects = TRUE}, the estimates
  will also be reported within groups. When possible, the last line corresponds to the population. Within
  group estimates for resposne methods such as \code{"tmle"} cannot easily be extrapolated to the
  population at large - the means will combine based on the sample sizes, or on the shares of the
  population weights, but the uncertainty estimates
  will lack correlations. A group's \code{n} counts the observations its estimate averages over, those
  of the estimand that a common support rule kept.
}
\value{
  An object of class \code{bartcFit.summary} equivalent to a list with named items:
  
  \item{\code{call}}{how \code{bartc} was called}
  \item{\code{method.rsp}}{character string specifying the method used to fit the response surface}
  \item{\code{method.trt}}{character string specifying the method used to fit the treatment assignment
                           mechanism}
  \item{\code{ci.info}}{a named list with items \code{target}, \code{ci.style}, \code{ci.level}, and
                        \code{pate.style} as passed to \code{summary}}
  \item{\code{n.obs}}{number of observations the models and the average use}
  \item{\code{na.action}}{the rows that an \code{na.action} given to \code{bartc} left out, whose number is
                          printed below that of the observations; absent where none was left out}
  \item{\code{n.samples}}{number of samples within any one chain}
  \item{\code{n.chains}}{total number of chains}
  \item{\code{commonSup.rule}}{common support rule used when fitting object to produce estimates}
  \item{\code{estimates}}{a \code{data.frame} with columns \code{"estimate"} - the target,
                          \code{"sd"} - standard deviation of posterior of estimate (for
                          \code{"p.weight"} and \code{"tmle"} response methods, the square root of its
                          variance plus the mean squared standard error of the draws, in the units
                          of the response),
                          \code{"ci.lower"} - lower bound of credible region,
                          \code{"ci.upper"} - upper bound of credible region,
                          and, in a grouped summary, \code{"n"} - the number of observations averaged and,
                          with population weights, \code{"n.eff"} - their Kish effective sample size}
  \item{\code{n.cut}}{under a common support rule, a \code{data.frame} of the treated and control
                          observations it cut, for each group of a grouped summary; with population
                          weights, a grouped summary adds the column \code{weight.cut}, each group's
                          share of the population weight of the observations its estimand averages
                          over that the rule removed, \code{NA} for a group of no weight}
  \item{\code{weight.cut}}{with population weights and a common support rule, the share of the
                            population weight of the observations the estimand averages over that the
                            rule removed}
  \item{\code{n.eff}}{with population weights, the Kish effective sample size of the weights over the
                       observations averaged; absent otherwise}
}
\author{
Vincent Dorie: \email{vdorie@gmail.com}.
}

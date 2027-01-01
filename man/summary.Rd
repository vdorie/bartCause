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
                           pate.style = c("var.exp", "ppd"),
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
    For target \code{"pate"}, what the \code{sd} and the interval hold beside the spread of the posterior
    draws. \code{"var.exp"} - that the people in the data are a sample: with others, the average would
    differ. \code{"ppd"} - the noise of new outcomes for the same people, as in versions before 1.1-0.
    Response methods \code{"p.weight"} and \code{"tmle"} have only the first, and give the same for both.
    See \sQuote{Population Effects}.
  }
  \item{\dots}{ 
    Not used at moment, but present to match \code{summary} generic signature.
  }
}
\details{
  \code{summary} produces a numeric and qualitative summary of a \code{\link{bartc}} fit.
  
  \strong{Target Types}
  
  The CATE is the average effect for people with the confounders of those in the data, the SATE the
  average for the people in the data themselves, whose outcomes at the other treatment are drawn, and the
  PATE the average over everyone in the population that they were sampled from. Their estimates should be
  about the same. Their \code{sd} is not, and none of them always has the largest. The SATE often has the
  smallest, as one outcome of each person was seen.

  \strong{Population Effects}

  For \code{"bart"} and \code{"bcf"}, the \code{sd} of the PATE holds what is not known of each person's
  effect, which is the spread of the posterior draws, and that other people could have been sampled:
  \deqn{\mathrm{sd}^2 = \mathrm{var}(\mbox{draws of the average effect}) +
         \mathrm{mean}(\mbox{variance of the effect between people}) / n}{%
        sd^2 = var(draws of the average effect) + mean(variance of the effect between people) / n}
  for the \eqn{n} people averaged, the variance between them being found in each draw. This takes the
  population to be large beside the sample. It also takes the sample to be a probability sample of the
  population, or the population \code{weights} to make it one. The interval says nothing about a
  population that the people in the data do not stand for. Where they are nearly the whole population, or
  the only people of interest, use \code{target = "sate"}.

  The draws of the PATE, which \code{\link[=bartc-generics]{extract}} returns and which the
  \code{"quant"} and \code{"hpd"} intervals use, weight the people at random, so that each draw is of a new
  sample of them. In a grouped summary, those of the total are of a new sample of everyone.

  For \code{"p.weight"} the \code{sd} is of the same form, with the average that it takes, by the propensity
  scores, in place of the plain one. For \code{"tmle"} the
  \code{sd} is the spread of the draws and the standard error that \code{"tmle"} gives each of them, which
  also allows for the sample; its \code{"quant"} and \code{"hpd"} intervals use the draws alone, without
  their standard errors.

  \code{pate.style = "ppd"} adds the noise of new outcomes for the same people, from the posterior
  predictive distribution, in place of the variance between them.

  A group with no treated observations for the ATT, or no control ones for the ATC, has \code{NA} for its
  \code{sd} and interval; so does a group with one such observation for the PATE, as one
  person does not say how the effect varies, except with \code{pate.style = "ppd"}. A \code{"p.weight"} fit
  whose scores are given, or are posterior draws, averages over
  every observation of a group by its scores and has both.

  For a \code{family = "student"} fit, the noise variance is \eqn{\sigma^2 \nu / (\nu - 2)} in a draw of
  \eqn{\nu} degrees of freedom. At \eqn{\nu \le 2}{nu <= 2} it is infinite, and so is the \code{sd} of
  the SATE, and of the PATE by \code{"ppd"}, with a warning; \code{ci.style = "quant"} still gives an interval from the draws.

  For a response with no residual standard deviation, the SATE, and the PATE by \code{"ppd"}, add the variance
  of the outcome in each posterior draw: \eqn{\mu (1 - \mu)} for a binary response of mean \eqn{\mu},
  \eqn{\mu + \mu^2 / r} for a count fit with \code{family = "nbinom"} of shape \eqn{r}, and
  \eqn{p m^2 (e^{\sigma^2} - p)} for \code{family = "hurdle.lognormal"}, where \eqn{p} is the chance
  of a positive outcome and \eqn{m = e^{f + \sigma^2 / 2}} the mean of a positive one, \eqn{f} and
  \eqn{\sigma} being the mean and the standard deviation of its log. A binary or count observation that
  stands for \eqn{c} people adds this variance divided by \eqn{c}, rounded and at least 1.
  
  \strong{Weights}

  With population weights (\code{weights} in \code{\link{bartc}}), every average is weighted: each
  observation counts by its share of the weights over the observations averaged, so results do not
  depend on the weights' scale. The \code{sd} of the PATE is larger the more uneven the weights are, as fewer
  people then make up most of the average. An observation whose weight in the
  response fit is a count is that many people. The uncertainty of the SATE, and of the PATE by
  \code{"ppd"}, includes the response noise of the weighted average, \eqn{\sigma^2 \sum_i a_i^2 / w_i}, with \eqn{a_i} an observation's share and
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

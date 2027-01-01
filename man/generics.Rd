\name{bartc-generics}
\alias{bartc-generics}
\alias{extract}
\alias{fitted.bartcFit}
\alias{extract.bartcFit}
\alias{refit}
\alias{refit.bartcFit}
\alias{predict.bartcFit}
\title{Generic Methods for \code{bartcFit} Objects}
\description{
  Visual exploratory data analysis and model fitting diagnostics for causal inference models fit
  using the \code{\link{bartc}} function.
}
\usage{
\method{fitted}{bartcFit}(object,
       type = c("pate", "sate", "cate", "mu.obs", "mu.cf", "mu.0",
                "mu.1", "y.cf", "y.0", "y.1", "icate", "ite",
                "p.score", "p.weights"),
       sample = c("inferential", "all"),
       \dots)

extract(object, \dots)

\method{extract}{bartcFit}(object,
        type = c("pate", "sate", "cate", "mu.obs", "mu.cf", "mu.0",
                 "mu.1", "y.cf", "y.0", "y.1", "icate", "ite",
                 "p.score", "p.weights", "sigma"),
        sample = c("inferential", "all"),
        combineChains = TRUE,
        pate.style = c("var.exp", "ppd"),
        \dots)

\method{predict}{bartcFit}(object, newdata,
        group.by,
        type = c("mu", "y", "mu.0", "mu.1", "y.0", "y.1", "icate", "ite",
                 "p.score"),
        combineChains = TRUE,
        offset = NULL,
        na.action = dbarts::na.keepPredictors,
        \dots)

refit(object, newresp, \dots)

\method{refit}{bartcFit}(object,
      newresp = NULL,
      commonSup.rule = c("none", "sd", "chisq"),
      commonSup.cut  = c(NA_real_, 1, 0.05),
      n.threads = object$n.threads,
      \dots)

}
\arguments{
  \item{object}{
    Object of class \code{bartcFit}.
  }
  \item{type}{
    Which quantity to return. See details for a description of possible values.
  }
  \item{sample}{
    Return information for either the \code{"inferential"} (e.g. treated observations when the estimand is
    \code{att}) or \code{"all"} observations.
  }
  \item{combineChains}{
    Results retain the chain structure unless \code{combineChains} is \code{TRUE}. The chain
    dimension comes first and is kept when there is only one chain, as it is by \pkg{dbarts} and
    \pkg{stan4bart}: a scalar quantity (e.g. \code{"pate"}, \code{"sigma"}) is then a
    chains by samples matrix, and a per-observation quantity (e.g. \code{"icate"}, \code{"mu.obs"})
    a chains by samples by observations array. Fields stored in the fit object are not affected.
  }
  \item{pate.style}{
    For \code{type = "pate"}, whether each draw is of a new sample of people, \code{"var.exp"}, or of new
    outcomes for the same people, \code{"ppd"}; see \code{\link[=summary.bartcFit]{summary}}. Other types
    do not use it.
  }
  \item{newresp}{
    Not presently used, but provided for compatibility with other definitions of the \code{refit} generic.
  }
  \item{newdata}{
    Data, a data frame or a list of columns, corresponding to the confounders in a \code{\link{bartc}} fit, and for \code{type = "mu"} or
    \code{"y"} the treatment; a treatment written as an expression of the columns, such as \code{z > 0}, is
    evaluated in \code{newdata}. A confounder that the fit found outside its \code{data} has to be a column of
    \code{newdata}, under the name it has in the call. One that it only looks values up in, as \code{pop} in
    \code{pop[state]}, can be left out, as can one number, as \code{k} in \code{I(x2 * k)}: each keeps its
    value from the fit where \code{newdata} has no column of its name. A function of your own in
    \code{confounders} or \code{parametric} is run on \code{newdata} and what it returns is used, as in \code{\link{lm}}. The rule is that of
    \code{\link[dbarts]{bart}}, under \code{newdata}. A fit made without \code{data} names its columns from
    its arguments' column names, or numbers them (\code{V1}, \code{V2}, \ldots, and for confounders beside a
    \code{parametric} equation \code{V1_bart}, \ldots); \code{newdata} uses those names, which the fit's
    \code{data.rsp} shows.
  }
  \item{group.by}{
    The groups of the rows of \code{newdata}, for a fit with \code{group.by}; see \code{\link{bartc}}. When not
    given, the expression for \code{group.by} in the fit's call is evaluated in \code{newdata}, which must have
    the variables it is written with. One that reads the treatment is the group that a new row is in, by the
    treatment that \code{newdata} has for it. One that depends on the other rows, as \code{cut(x, 4)} does, or
    that was given as values, cannot be worked out: pass the groups. Groups given here for a fit without groups
    are not used, with a warning.
    Unless \code{na.action} leaves its row out, a missing group of a fit by \pkg{stan4bart} is a new group, its
    effects drawn from the fitted distribution of
    the groups in each posterior draw, the same draw at both treatments. Where \code{group.by} looks groups up,
    as in \code{region[state]}, leave a column \code{region} out of \code{newdata}, or give the groups here:
    such a column is read in place of the fit's \code{region}, and a group not found in it is missing.
    A \code{group.by} in \code{args.trt} or \code{args.rsp} is read in \code{newdata} for its own model.
  }
  \item{offset}{
    The response model's offset for the rows of \code{newdata}, one number or one for each row, used at both
    treatments. An \code{offset.rsp} written in the columns of the fit's \code{data} is evaluated in
    \code{newdata}, and one given here adds to it. An \code{offset.rsp} that cannot be evaluated for some row of
    \code{newdata} is left out for all of them, and the \code{offset} given here is used in its place. One that
    was a variable outside \code{data} is read from \code{newdata} where it has a column of that name, and one
    given here is used in its place. Any other that was computed beforehand has no values for new rows, nor has
    one whose value in a row depends on the other rows, as \code{x - mean(x)}, so
    \code{offset} is then needed. That is so also for one with a part written with the treatment,
    as in \code{10 * z + held}: use \code{type = "mu.0"} and \code{"mu.1"}, each with its own whole offset. It is
    not used for the propensity score: where \code{offset.trt} has no values for new rows, \code{predict} stops. For a
    \code{family = "hurdle.lognormal"} fit it is the positive part's, or \code{list(zero = , positive = )} gives
    one for each part.
  }
  \item{na.action}{
    What \code{predict} does with a row of \code{newdata} that is missing a confounder, its group or,
    for \code{type = "mu"} and \code{"y"}, its treatment. By
    default a missing confounder goes the way the trees learned, and \code{predict} stops for one that had none
    when they were fit; it also stops for a missing treatment where the type needs it. A missing group is taken
    as a new group where the groups are random effects, except with \code{"glm"} propensity scores, where
    \code{predict} stops; a group that is a fixed effect is treated as a confounder. \code{na.omit} leaves the row out of the result, and \code{na.exclude} keeps its place with missing
    values. \code{na.pass} gives missing values for a row that has no prediction for want of a confounder. It
    can also be given by name, as \code{"na.omit"}.

    A function of your own, as one that fills in missing values, is called once, as at the fit, with every
    variable that the models used for \code{type} read of the new rows: the treatment, where \code{newdata} has
    it, the groups, and the confounders as \code{\link[stats]{lm}} names them, a term \code{log(x)} being one
    column and a term with the treatment, as \code{I(x * z)}, the variables it is written with. An offset is
    \code{(offset.rsp)} or \code{(offset.trt)}. Every model uses the values it returns, and a row that it leaves
    out is left out of the result. If it fills in a treatment that the type needs, a warning says for how many
    rows. It should keep the row names where it leaves out or moves rows, as the results are in the order of
    \code{newdata}.
  }
  \item{commonSup.rule, commonSup.cut}{As in \code{\link{bartc}}.}
  \item{n.threads}{
    How many threads \code{refit} uses for a fit with \code{method.rsp = "tmle"}. By default it is the
    number that \code{bartc} was given. If \code{bartc} was given none, it is the number of cores, and no
    more than two under \command{R CMD check}. The estimates do not depend on it. Other fits do not use
    it.
  }
  \item{\dots}{
    Additional parameters passed up the generic method chain.
  }
}
\details{
  \code{fitted} returns the values that would serve as predictions for an object returned by the
  \code{\link{bartc}} function, while \code{extract} instead returns the full matrix or array of posterior
  samples. The possible options are:
  
  \itemize{
    \item \code{"pate", "sate", "cate"} - various target quantities, weighted by the population weights
                                       when \code{\link{bartc}} was given them; see
                                       \code{\link[=summary.bartcFit]{summary}}. \code{extract} gives draws
                                       of \code{"pate"} with the people weighted at random, the same
                                       ones at every call, except for response method \code{"tmle"};
                                       those without are \code{"cate"} or, for \code{"p.weight"}, in
                                       the \code{est} item of the fit. \code{fitted} is the average
                                       without these weights, the estimate of \code{summary}
    \item \code{"mu"} - predict only: expected value; requires user-supplied treatment variable in
                        \code{newdata}
    \item \code{"y"} - predict only: sample of the response; requires user-supplied treatment variable in
                        \code{newdata}
    \item \code{"mu.obs"} - (samples from the posterior of) the expected value under the observed
                            treatment condition, i.e.
                           \eqn{\hat{mu}_i(1) * z_i + \hat{mu}_i(0) * (1 - z_i)}
    \item \code{"mu.cf"} - the expected value under the counterfactual treatment condition, i.e.
                           \eqn{\hat{mu}_i(1) * (1 - z_i) + \hat{mu}_i(0) * z_i)}
    \item \code{"mu.0"} - the expected value under the control condition
    \item \code{"mu.1"} - the expected value under the treated condition
    \item \code{"y.cf"} - samples of the response under the the counterfactual treatment condition, i.e.
                          \eqn{\hat{y}_i(1 - z_i))}; values are obtained by adding noise to \code{mu.cf}
                          using the posterior predictive distribution, at the noise each observation has
                          in the response fit (\eqn{\sigma / \sqrt{w_i}} for precision weights
                          \code{weights.rsp}; missing for an observation of weight 0). A binary or
                          count response is drawn for one person whatever its weight, though
                          \code{"sate"} and a \code{"pate"} by \code{pate.style = "ppd"}
                          average over as many people as the weight says, and a
                          \code{family = "hurdle.lognormal"} response is drawn by \pkg{dbarts},
                          zero or a lognormal value, missing for an observation of weight 0; so is
                          a \code{family = "student"} response, with t noise
    \item \code{"y.0"} - observed responses under the control together with predicted under the treated, i.e.
                         \eqn{\hat{y}_i(1) * z_i + y(0) * (1 - z_i)}
    \item \code{"y.1"} - observed responses under the treatment together with predicted under the control, i.e.
                         \eqn{y_i(1) * z_i + \hat{y}(0) * (1 - z_i)}
    \item \code{"ite"} - (sample) individual treatment effect estimates, i.e.
                         \eqn{(y_i(z_i) - y_i(1 - z_i)) * (2z_i - 1)}; uses observed responses and posterior
                         predicted counterfactuals; for \code{"y.0"}, \code{"y.1"} and \code{"ite"}, a
                         missing response is drawn from the posterior predictive distribution
    \item \code{"icate"} - individual conditional average treatment effect estimates, i.e.
                         \eqn{\hat{mu}_i(1) - \hat{mu}_i(0)}
    \item \code{"p.score"} - probability that each observation is assigned to the treatment group
    \item \code{"p.weights"} - weights assigned to each individual difference if the response method
                               is \code{"p.weight"}, times the population weights when given;
                               they are normalized to sum to one over
                               all observations in each draw, and with \code{sample = "all"}, no
                               group effects and no observations dropped by a common support rule,
                               the sum over observations of a weight and its individual effect is
                               the estimate, up to the bounding of extreme mean responses the
                               estimator applies, which can matter in small samples. The default
                               \code{sample = "inferential"} returns only the treated (\code{"att"})
                               or control (\code{"atc"}) observations, so their sum is below one
    \item \code{"sigma"} - residual standard deviation from continuous response models
  }
  
  A fit made with \code{na.action = na.exclude} left out the rows with a missing value. \code{fitted} then
  has a place for each of them, holding \code{NA}, in every type with one value for each observation, so the
  result lines up with the rows of the data that \code{subset} keeps. Under \code{"att"} or \code{"atc"}, the
  default \code{sample} gives the treated or the control rows, those left out included where their treatment is
  known. \code{extract} gives the draws of the rows fit alone, as \code{extract} of a
  \code{\link[dbarts]{bart}} fit does.

  \code{refit} exists to allow the same regressions to be used to calculate estimates under different
  common support rules. With the rule of the fit it gives the fit's own estimates. To refit those models
  on a subset, see the examples in \code{\link{bartc}}.
  
  \code{predict} allows the fitted model to be used to make predictions on an out-of-sample set.
  It is for fits with \code{method.rsp} \code{"bart"} or \code{"bcf"}; of the others it gives the propensity
  score alone. Requires model to be fit with \code{keepTrees} equal to \code{TRUE}, whose cost in memory
  \code{\link{bcf}} and \code{\link[dbarts]{bart}} describe. A fit made with propensity scores that were given
  has no model for those of new rows, so \code{predict} stops. The exception is \code{"icate"} of a
  \code{"bcf"} fit to a continuous response, unless a confounder is worked out from the treatment. As \sQuote{\code{y}} values are
  all considered out of sample, the posterior predictive distribution is always used when relevant.
}
\value{
  For \code{fitted}, \code{extract}, and \code{predict}, a matrix, array, or vector depending on the
  dimensions of the result and whether chains are combined. With \code{combineChains = FALSE} the chain
  dimension comes first and has length one when \code{n.chains} is one; with \code{combineChains = TRUE}
  it is absent.
  
  \itemize{
    \item \code{"pate"}, \code{"sate"}, \code{"cate"}, or \code{"sigma"} - with \code{fitted}, a scalar; with
          \code{extract}, \code{n.chains x n.samples} (a vector of length \code{n.chains * n.samples}
          when chains are combined)
    \item \code{"p.score"} - depending on the fitting method, samples may or not be present; when samples
          are absent, a vector is returned for both functions; when present, the same as \code{"y"}.
    \item all other types - with \code{fitted}, a vector of length equal to the number of
          observations (\code{n.obs}), and the rows left out where the fit was made with
          \code{na.action = na.exclude}; with \code{extract} or \code{predict}, an array of
          dimensions \code{n.chains x n.samples x n.obs}, or a matrix of
          \code{(n.chains * n.samples) x n.obs} when chains are combined.
  }
  
  For \code{refit}, an object of class \code{bartcFit}.
}
\author{
Vincent Dorie: \email{vdorie@gmail.com}.
}
\seealso{
\code{\link{bartc}}
}
\examples{
## fit a simple linear model
n <- 100L
beta.z <- c(.75, -0.5,  0.25)
beta.y <- c(.5,   1.0, -1.5)
sigma <- 2

set.seed(725)
x <- matrix(rnorm(3 * n), n, 3)
tau <- rgamma(1L, 0.25 * 16 * rgamma(1L, 1 * 32, 32), 16)

p.score <- pnorm(x \%*\% beta.z)
z <- rbinom(n, 1, p.score)

mu.0 <- x \%*\% beta.y
mu.1 <- x \%*\% beta.y + tau

y <- mu.0 * (1 - z) + mu.1 * z + rnorm(n, 0, sigma)

# low parameters only for example
fit <- bartc(y, z, x, n.samples = 100L, n.burn = 15L, n.chains = 2L)

# compare fit to linear model
lm.fit <- lm(y ~ z + x)

plot(fitted(fit, type = "mu.obs"), fitted(lm.fit))

# rank order sample individual treatment effect estimates and plot
ites   <- extract(fit, type = "ite")
ite.m  <- apply(ites, 2, mean)
ite.sd <- apply(ites, 2, sd)
ite.lb <- ite.m - 2 * ite.sd
ite.ub <- ite.m + 2 * ite.sd

ite.o <- order(ite.m)

plot(NULL, type = "n",
     xlim = c(1, length(ite.m)), ylim = range(ite.lb, ite.ub),
     xlab = "effect order", ylab = "individual treatment effect")
lines(rbind(seq_along(ite.m), seq_along(ite.m), NA),
      rbind(ite.lb[ite.o], ite.ub[ite.o], NA), lwd = 0.5)
points(seq_along(ite.m), ite.m[ite.o], pch = 20)

}
\keyword{causal}
\keyword{bart}
\keyword{tmle}


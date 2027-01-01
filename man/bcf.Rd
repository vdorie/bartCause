\name{bcf}
\alias{bcf}
\alias{bartBCF}
\alias{print.bartBCF}
\alias{fitted.bartBCF}
\alias{extract.bartBCF}
\alias{predict.bartBCF}
\alias{residuals.bartBCF}
\title{Bayesian Causal Forests}
\description{
  Fits a Bayesian causal forest: a prognostic surface \eqn{\mu(x)}{mu(x)} and a
  treatment surface \eqn{\tau(x)}{tau(x)}, each its own ensemble of trees,
  combined as \eqn{a\mu(x_i) + b_{z_i}\tau(x_i)}{a mu(x_i) + b_z_i tau(x_i)}
  with amplitudes drawn alongside them. Both counterfactual surfaces, both
  forests' per-draw fitted values, the amplitudes and each forest's per-draw
  variable counts are reported, and no test matrix is involved.
}
\usage{
bcf(formula, data, subset, weights, offset,
    treatment,
    moderators = NULL,
    p.score = NULL,
    n.trees = 200L, base = 0.95, power = 2.0,
    n.trees.treatment = 50L,
    treatment.base = 0.25, treatment.power = 3,
    sd.control = NULL, sd.moderate = NULL,
    update.a = TRUE, update.b = TRUE,
    mu.interactions = NULL, tau.interactions = NULL,
    tau.blocks = NULL,
    n.samples = 500L, n.burn = 500L, n.chains = 4L,
    n.threads = defaultThreads(n.chains), combineChains = TRUE,
    verbose = TRUE, seed = NULL, \dots, keepTrees = FALSE,
    keepSampler = keepTrees)

\method{print}{bartBCF}(x, digits = max(3L, getOption("digits") - 3L), \dots)

\method{fitted}{bartBCF}(object,
       type = c("mu.obs", "mu.cf", "mu.1", "mu.0", "icate", "mu", "tau",
                "glue", "sigma", "varcount"),
       \dots)

\method{extract}{bartBCF}(object,
        type = c("mu.obs", "mu.cf", "mu.1", "mu.0", "icate", "mu", "tau",
                 "glue", "sigma", "varcount"),
        forest = NULL,
        combineChains = object[["combineChains"]],
        \dots)

\method{predict}{bartBCF}(object, newdata,
        type = c("mu.obs", "mu.cf", "mu.1", "mu.0", "icate", "mu", "tau"),
        treatment = NULL,
        p.score = NULL,
        offset = NULL,
        combineChains = object[["combineChains"]],
        na.action = dbarts::na.keepPredictors,
        n.threads = object$fit$control@n.threads,
        \dots)

\method{residuals}{bartBCF}(object, \dots)
}
\arguments{
  \item{formula}{
    A formula for the response and the confounders, as in
    \code{\link[dbarts]{dbartsData}}, or a matrix of confounders. The treatment
    is added to the design by \code{bcf} itself. A confounder that is the
    treatment, under any name, or the response is left out with a warning, as in
    \code{\link{bartc}}. \code{.} reads every column of \code{data} but the response and
    the treatment, or the columns they are computed from. A term that is worked
    out from the treatment, as \code{I(z * x)} is, adds to the effect. Such a
    fit takes up to half as long again, and up to half as much memory again
    while it runs, and is a quarter larger. A term whose value in a row depends
    on the treatment of other rows, as \code{I((z - mean(z)) * x)}, is refused:
    compute \code{mean(z)} before the call and write the number. One that goes
    by the other rows' confounders, as \code{x - mean(x)} does, is fit, but
    \code{predict} stops for it: to predict, add it to \code{data} as a
    column. Of one that has the treatment in it, add the part without the
    treatment, as \code{x - mean(x)} of \code{I(z * (x - mean(x)))}. Everything else
    is used as given under both treatments, as are numbers computed beforehand
    and a copy of the treatment in a term. A term that has the name of
    the treatment in it but is the same at both, as \code{I(d$z * x)} is, stops
    the call: write \code{I(z * x)}.
  }
  \item{data}{
    A data frame or list in which to look up the formula's variables, or, when
    \code{formula} is a matrix, the response vector. As in \code{\link{lm}},
    a variable of the formula, or of \code{subset}, \code{weights},
    \code{offset}, \code{treatment} or \code{p.score}, that is not in
    \code{data} is looked up in the environment of the formula.
  }
  \item{subset}{
    An optional vector of rows to fit. Logical masks, positive and negative
    integer indices, and character row names are all accepted; the treatment
    basis is built from the full-length treatment and restricted to the same
    rows.
  }
  \item{weights}{
    An optional vector of observation weights.
  }
  \item{offset}{
    A known part of the linear predictor, which is added to it and not
    estimated: one number or a vector with one value for each row, or a matrix
    of one row or one column that holds them, evaluated in \code{data}, like \code{weights}. If it is written with the treatment, as in
    \code{treatment = z, offset = 2 * z}, it is evaluated again at the other
    treatment, and adds to the effect. Write the treatment as the call has it:
    with \code{treatment = arm == 2}, as \code{2 * (arm == 2)}. One in other
    words, such as \code{2 * (arm != 1)}, can keep the value each row has. Numbers
    computed beforehand, or taken from elsewhere as in \code{2 * d$z}, are used
    as given under both treatments, so the effect leaves them out.

    For \code{predict}, the offset of the new rows, one number or one for each
    row, used at both treatments. An offset of the fit that is written in the
    columns of its \code{data} is worked out in \code{newdata}, and one given here
    adds to it. One that was computed beforehand has no values for new rows, and
    \code{predict} then stops until it is given them.
  }
  \item{treatment}{
    A binary treatment variable coded 0 and 1, or a reference to one in
    \code{data}. Both arms must be present after subsetting.

    For \code{predict}, the treatment of the new rows as 0 and 1, one for each row
    or one for all of them. When not given it is the column of \code{newdata}
    with the treatment's name, or it is worked out there where the fit's was
    written as an expression, as \code{dose > 5}. Types \code{"mu.obs"} and
    \code{"mu.cf"} need it, and \code{"mu"} and \code{"tau"} only where a term of
    the formula is worked out from the treatment.
  }
  \item{moderators}{
    An optional character vector of design columns the treatment forest may
    split on. Defaults to every column except the treatment and the propensity
    score. Naming either of those is an error rather than a silent drop.
  }
  \item{p.score}{
    An optional propensity score, added to the design as a
    \emph{prognostic-forest-only} column.

    For \code{predict}, the scores of the new rows, from the same model as those
    of the fit. When not given they are the column of \code{newdata} with the
    score's name, which is \code{name.p.score} of the fit. Type \code{"tau"}
    needs them only where a term of the formula is worked out from the treatment
    or from the score. So does \code{"icate"} of a continuous response; of a 0/1
    response it needs them as \code{"mu.1"} does.
  }
  \item{n.trees, base, power}{
    Number of trees and the tree structure prior for the prognostic forest.
  }
  \item{n.trees.treatment, treatment.base, treatment.power}{
    The same, for the treatment forest, whose default prior is shallower.
  }
  \item{sd.control}{
    Size of the prognostic forest, in the response's units; \code{NULL} is
    \code{bcf}'s own convention, stated whether the amplitude is drawn or held:
    twice the standard deviation of the response, less its \code{offset} where
    one is given, over the observations with a positive weight under a
    continuous response, and one unit of the link under probit (1) and
    logistic (\eqn{\pi/\sqrt{3}}{pi / sqrt(3)}). The
    size is the scale of the forest's trees; a drawn amplitude multiplies them
    under a Cauchy prior whose median size is 1 (\code{amplitude = student(1)}
    on the forest), so the forest is that size at an amplitude of 1.
  }
  \item{sd.moderate}{
    Size of the treatment forest, in the response's units; \code{NULL} takes
    \pkg{dbarts}'s default. It too is the scale of the forest's trees; drawn
    amplitudes \eqn{b_0, b_1}{b0, b1} are multipliers whose difference has
    prior median size 1.
  }
  \item{update.a, update.b}{
    Whether the prognostic and treatment amplitudes are drawn; when
    \code{FALSE} the coefficient is held, at 1 for the prognostic forest and at
    0 and 1 for control and treated, and \code{sd.control} or
    \code{sd.moderate} is then that forest's prior standard deviation,
    exactly.
  }
  \item{mu.interactions, tau.interactions}{
    Optional \code{\link[dbarts]{interactions}} constraints, one per forest.
    \code{interactions} is not exported by \code{dbarts}: written as a call
    here, such as \code{interactions(max.order = 1)}, it resolves to the
    \code{dbarts} constructor whether or not \code{dbarts} is attached. A
    constraint assembled beforehand, or passed on through a wrapper's
    \code{\dots}, has to be built with \code{dbarts::dbartsForests$interactions(\dots)}
    instead; see \code{\link[dbarts]{dbartsForests}}.
  }
  \item{tau.blocks}{
    An optional \code{\link[dbarts]{blocks}} partition for the treatment forest.
    There is no prognostic-forest equivalent; see Details. Like
    \code{tau.interactions}, \code{blocks} resolves by bare name when written
    as a call here, and is otherwise spelled \code{dbarts::dbartsForests$blocks(\dots)}.
  }
  \item{n.samples, n.burn, n.chains, n.threads}{
    Posterior samples kept per chain, burn-in iterations discarded, number of
    chains, and number of threads. By default there is one thread for each
    chain, up to the number of cores, and no more than two under
    \command{R CMD check}.
  }
  \item{combineChains}{
    The default the accessors use: when \code{TRUE} they fold the chain margin
    into the sample margin. The fit always stores per-chain arrays.
  }
  \item{keepTrees}{
    Matched by its full name only, as it follows \code{\dots}. Whether to keep the
    trees of every draw, which \code{predict} needs. They take about 40 MB of
    memory for each 1,000 draws of the default 250 trees, however many rows are
    fit.
  }
  \item{keepSampler}{
    Matched by its full name only, as it follows \code{\dots}. Whether to keep the \code{\link[dbarts]{dbartsSampler-class}} object on the
    result, which allows the current-state per-forest variable counts to be
    read. It is always kept with \code{keepTrees = TRUE}.
  }
  \item{verbose}{
    Whether the sampler prints its progress.
  }
  \item{seed}{
    An optional integer seed for the sampler's own random number generators,
    making a fit reproducible independently of the number of threads;
    \code{NULL}, the default, sets none. \code{NA} is read as \code{NULL}
    with a warning and is refused from 1.2-0 on.
  }
  \item{x}{
    An object of class \code{bartBCF}.
  }
  \item{object}{
    An object of class \code{bartBCF}.
  }
  \item{digits}{
    Number of significant digits to print.
  }
  \item{type}{
    Which quantity to return; see Details.
  }
  \item{forest}{
    For \code{type = "varcount"}, which forest's counts to return -
    \code{"mu"}, \code{"tau"}, or an index. The default returns both, as a
    named list.
  }
  \item{newdata}{
    The new rows: a data frame, a list of columns, or a matrix, with the
    confounders under the names they have in the fit. A column that the formula
    found outside \code{data} has to be in it as well.
  }
  \item{na.action}{
    For \code{predict}, what is done with a new row that is missing a
    confounder or, where the type needs it, its treatment, as for
    \code{\link[dbarts:bartBT]{predict}} of a \code{bart} fit. The default
    sends a missing confounder the way the trees learned, and stops for one that
    had none when they were fit; it also stops for a missing treatment. A
    function of your own can fill in a value or leave rows out, and is called as
    for \code{predict} of a fit by \code{\link{bartc}}
    (\link{bartc-generics}).
  }
  \item{\dots}{
    Additional arguments passed to \code{\link[dbarts]{dbarts}} or
    \code{\link[dbarts]{dbartsControl}}, such as \code{family} or
    \code{n.thin}, or \code{factors}, how \code{\link[dbarts]{dbarts}} reads a
    factor. \code{na.action} says what is done with missing values (see
    \sQuote{Missing values} below). \code{n.cuts} is one number for every
    predictor, one for each of your own predictors in order, or values by
    name; the treatment and \code{p.score} are not counted and get the default
    of 100. Unlike
    \code{mu.interactions}/\code{tau.interactions}/
    \code{tau.blocks} above, anything passed through \code{\dots} is
    evaluated before \code{dbarts} sees it, so a forest constraint reaching
    \code{dbarts} this way must be spelled
    \code{dbarts::dbartsForests$interactions(\dots)} (or \code{$blocks}), not
    written as a bare call.
  }
}
\details{
  A Bayesian causal forest fits two ensembles at once. The prognostic forest
  \eqn{\mu}{mu} is an ordinary sum of trees; the treatment forest \eqn{\tau}{tau}
  reaches the model through a basis, the treatment as a two-level factor with one
  indicator per arm, so each draw
  carries a pair of amplitudes \eqn{(b_0, b_1)}{(b0, b1)} - one per arm - and
  the fitted value is
  \eqn{a\mu(x_i) + b_{z_i}\tau(x_i)}{a mu(x_i) + b_z_i tau(x_i)}. Swapping
  \eqn{b_{z_i}}{b_z_i} for \eqn{b_{1 - z_i}}{b_(1-z_i)} gives the
  counterfactual surface directly, with no test matrix and no second pass
  through the trees. A term of the formula that is
  worked out from the treatment, as \code{I(z * x)} is, has another value at the
  other treatment, and so have \eqn{\mu(x_i)}{mu(x_i)} and
  \eqn{\tau(x_i)}{tau(x_i)}: both are then read from the saved trees there.

  \strong{The moderator exclusion.} The treatment enters the model through the
  treatment forest's basis, so both forests are masked out of the treatment
  column: a prognostic forest free to split on it would absorb the very effect
  the treatment forest exists to estimate. The propensity score, when supplied,
  is a \emph{prognostic-forest} column only and is masked out of the treatment
  forest. \code{moderators} overrides the treatment forest's split set, but
  naming the treatment or the propensity score is refused rather than silently
  dropped.

  \strong{Variable counts are structurally zero under those masks.} The
  treatment forest's counts are zero on the treatment column and on the
  propensity score column, and the prognostic forest's are zero on the treatment
  column, in every draw. A zero there is the mask, not a finding about the data.

  \strong{Binary responses.} A 0/1 response fits a probit model (or a logistic
  one under \code{family = "logistic"}). The two forests are combined on the
  latent scale and the link is applied last, to both surfaces, so
  \code{"mu.obs"}, \code{"mu.cf"}, \code{"mu.0"}, \code{"mu.1"} and
  \code{"icate"} are probabilities or differences of them, while \code{"mu"},
  \code{"tau"} and \code{"glue"} remain on the latent scale. The effect on the
  latent scale of a probit fit is \code{qnorm(mu.1) - qnorm(mu.0)}, of the draws
  of \code{"mu.1"} and \code{"mu.0"}; a logistic fit has \code{qlogis} there.
  A binary fit has no \code{sigma} or \code{first.sigma} element at all.

  \strong{Missing values.} \code{na.action} says what is done with them. As in
  \code{\link{lm}} and \code{\link[dbarts]{bart}}, it is a function that is
  given a data frame and returns the one to use. It is applied once, after
  \code{subset} and before anything is fit, with the response, the treatment,
  the confounders, \code{p.score}, the weights and the offset. It can be:
  \describe{
    \item{not given, or \code{NULL}}{A row missing a confounder is kept, the
      trees routing its missing value. A missing response or treatment stops.}
    \item{\code{na.pass}}{The same as not giving it.}
    \item{\code{na.omit}}{Rows with a missing value are left out, so an average
      of the effects is over the complete rows.}
    \item{\code{na.exclude}}{The same fit as \code{na.omit}, but
      \code{fitted} and \code{residuals} have a value for each row that
      \code{subset} keeps, with \code{NA} for the rows left out.
      \code{extract} gives the draws of the rows fit.}
    \item{\code{na.fail}}{Stops if a value is missing, except in
      \code{p.score}.}
    \item{\code{\link[dbarts:na.keepPredictors]{dbarts::na.keepPredictors}}}{Leaves
      out the rows with a missing response and keeps those that are missing
      only a predictor. \code{fitted} and \code{residuals} have \code{NA} for
      the rows left out. A missing treatment, weight or offset still stops.}
    \item{another function that leaves rows out, or sorts or repeats
      them}{The rows it returns are fit, in the order it returns them.}
    \item{a function that fills in values}{The values it returns are used, as
      if they had been observed. Where it fills in the treatment, a warning
      says for how many rows.}
  }
  A function can also be given by its name. It is called once, and what it
  returns is fit, as in \code{\link{lm}}. It must return a data frame with the
  columns it is given. It should keep the row names, not put them back on rows it
  has sorted or left out, leave rows out with \code{na.omit}, and not repeat
  rows. The columns \code{(weights)},
  \code{(offset)} and \code{(p.score)} have the values of those arguments. An
  offset written with the treatment, such as \code{z * w}, is needed at both
  treatments. So a function of
  your own is given the variables the offset uses, and not the offset, which is
  computed at both treatments from what the function returns. The call stops
  where that is missing. The same is so for a confounder such as
  \code{I(x * z)}. R's option \code{na.action} is not read.

  A function of your own is given every value of a sparse matrix, and what it
  returns is fit. That takes the memory of ordinary columns: 8 MB for each column of
  1,000,000 rows, and 400 MB for 100,000 rows and 500 columns. \code{na.omit},
  \code{na.exclude} and \code{dbarts::na.keepPredictors} do not make that copy.

  \code{fitted} returns posterior means and \code{extract} the draws. The types
  are:

  \itemize{
    \item \code{"mu.obs"} - the expected value under the observed treatment
          condition
    \item \code{"mu.cf"} - the expected value under the counterfactual condition
    \item \code{"mu.0"}, \code{"mu.1"} - the expected values under control and
          under treatment
    \item \code{"icate"} - the individual conditional average treatment effect:
          the difference in expected values, E(Y | x, treated) less
          E(Y | x, not treated), for every outcome. That is \code{"mu.1"} minus
          \code{"mu.0"} in each draw, so for a 0/1 response it is a difference
          of probabilities. A term or an offset that is worked out from the
          treatment counts in it.
    \item \code{"mu"}, \code{"tau"} - each forest's own fitted values, on the
          \emph{internal} scale the amplitudes multiply, with each row at the
          treatment it got. (Unrelated to the
          \code{tau} channel of \code{\link[dbarts]{dbarts}}, which is a
          different quantity.)
    \item \code{"glue"} - the amplitudes \eqn{(a, b_0, b_1)}{(a, b0, b1)} each
          draw combines the forests through, named \code{"a"}, \code{"b.0"} and
          \code{"b.1"}: multipliers on the forests, with prior median size 1
          for \eqn{a}{a} and for \eqn{b_1 - b_0}{b1 - b0} where drawn
    \item \code{"sigma"} - the residual standard deviation; an error on a binary
          fit. \code{n.chains x n.samples} when chains are kept apart, a vector when combined
    \item \code{"varcount"} - per-forest, per-draw predictor split counts, a
          named list unless \code{forest} names one
  }

  With \code{combineChains = FALSE}, \code{extract} keeps the chain dimension first
  and of length one for a one-chain fit, as \pkg{dbarts} does: per-observation
  quantities are \code{n.chains x n.samples x n.obs}, \code{"glue"} is
  \code{n.chains x n.samples x 3}, each \code{"varcount"} element is
  \code{n.chains x n.samples x n.predictors}, and \code{"sigma"} is
  \code{n.chains x n.samples}. With \code{combineChains = TRUE} no result has a
  chain dimension. The fields stored in the fit are not affected.

  \strong{New rows.} \code{predict} gives the draws for new rows, from a fit made
  with \code{keepTrees = TRUE}. Its types are those of \code{extract} that have a
  value for each row, laid out in the same way: \code{"icate"} is what the
  treatment would do for each new person, and needs no treatment in
  \code{newdata}. \code{"mu.obs"} is at the treatment each new row has and
  \code{"mu.cf"} at the other one. A type that needs a new row's treatment stops
  for a row that lacks it, unless \code{na.action} is \code{na.omit}, which leaves
  the row out, or \code{na.exclude}, which keeps its place with missing values.
  \code{"icate"} is \code{"mu.1"} minus
  \code{"mu.0"}, as from \code{extract}. \code{"glue"},
  \code{"sigma"} and \code{"varcount"} do not depend on the rows, so
  \code{predict} does not have them. The forests of a draw are combined with that
  draw's amplitudes, so average over the draws last.

  \strong{What a Bayesian causal forest cannot do here.}
  A missing response is refused; \code{na.action = na.omit} leaves its row
  out.
  Crossvalidation is refused: the crossvalidation engine has no multi-forest form. A varying intercept
  (\code{group.by} with \code{use.ranef = TRUE} through \code{\link{bartc}}) and
  semiparametric \code{parametric} equations are both fit by \code{stan4bart},
  which has no multi-forest form, so they are refused.
  Finally, a prognostic-forest \code{blocks} partition is refused: a block
  partition covers the full design and would have to include the treatment
  column the prognostic forest is masked out of. Use \code{tau.blocks}.
  \code{k} is not an argument of \code{bcf}, which sets its forests' prior
  size with \code{sd.control} and \code{sd.moderate}; a \code{k} written in
  the call, by \code{bartc} with \code{method.rsp = "bcf"} as well, is refused.
}
\value{
  \code{bcf} returns an object of class \code{bartBCF}, a list whose posterior
  quantities are stored per chain as \code{n.chains x n.samples x n.obs} arrays,
  losing the leading margin when \code{n.chains} is one. Items are:

  \item{\code{forests}}{named list of length two, \code{mu} and \code{tau},
                        each forest's per-draw fitted values on the internal
                        scale}
  \item{\code{glue}}{the per-draw amplitudes, \code{n.chains x n.samples x 3},
                     with \code{"a"}, \code{"b.0"} and \code{"b.1"} named on the
                     last margin; a drawn amplitude is a multiplier with prior
                     median size 1, \eqn{b_1 - b_0}{b1 - b0}'s for the pair}
  \item{\code{mu.hat.obs}, \code{mu.hat.cf}}{the surfaces under the observed and
                     counterfactual treatment conditions}
  \item{\code{varcount}}{named list of length two, keyed as \code{forests} is,
                     each \code{n.chains x n.samples x n.predictors} with the
                     predictor names on the last margin}
  \item{\code{sigma}, \code{first.sigma}}{the residual standard deviation for
                     the kept and the burn-in draws, each an
                     \code{n.chains x n.samples} matrix at every chain count
                     (so \code{extract(type = "sigma", combineChains = FALSE)} of a
                     one-chain fit is a \code{1 x n.samples} matrix). \code{first.sigma} has zero columns when
                     \code{n.burn} is 0, and both are absent on a binary fit}
  \item{\code{y}, \code{trt}}{the training response and treatment}
  \item{\code{name.trt}, \code{name.p.score}}{the resolved design column names;
                     \code{name.p.score} is \code{NULL} when no score was given}
  \item{\code{family}}{the resolved response family}
  \item{\code{response.scale}, \code{response.shift}}{the linear map from the
                     internal scale to the response scale}
  \item{\code{data}}{the \code{\link[dbarts]{dbartsData}} object fit}
  \item{\code{n.trees}}{tree counts, one per forest, named as \code{forests} is}
  \item{\code{n.chains}, \code{n.samples}, \code{n.burn}}{chains run, posterior
                     draws kept per chain, and burn-in iterations discarded}
  \item{\code{n.obs}}{observations fit, after any \code{subset} and
                     \code{na.action}}
  \item{\code{na.action}}{the rows that an \code{na.action} left out: their
                     positions among the rows that \code{subset} keeps, named by
                     row. For a function of your own, the record it left, or one
                     made from the row names. Absent where none was left out or
                     nothing says which}
  \item{\code{combineChains}}{the value passed to \code{bcf}, which the
                     accessors take as their default}
  \item{\code{call}}{the matched call, or the response fitter's when the fit
                     came from \code{bartc}}
  \item{\code{fit}}{the sampler, only under \code{keepTrees} or
                     \code{keepSampler = TRUE}}
  \item{\code{newRows}}{what \code{predict} reads on new rows for the treatment,
                     the offset and the terms worked out from the treatment. Only
                     where there is a \code{fit}}
}
\author{
Vincent Dorie: \email{vdorie@gmail.com}.
}
\seealso{
\code{\link{bartc}}, \code{\link[dbarts]{dbarts}}
}
\examples{
## fit a simple linear model
n <- 100L
beta.z <- c(.75, -0.5,  0.25)
beta.y <- c(.5,   1.0, -1.5)

set.seed(725)
x <- matrix(rnorm(3 * n), n, 3)
tau <- rgamma(1L, 0.25 * 16 * rgamma(1L, 1 * 32, 32), 16)

p.score <- as.vector(pnorm(x \%*\% beta.z))
z <- rbinom(n, 1, p.score)

y <- as.vector(x \%*\% beta.y) + tau * z + rnorm(n, 0, 2)

df <- data.frame(y = y, z = z, x1 = x[,1], x2 = x[,2], x3 = x[,3])

# low parameters only for example
fit <- bcf(y ~ x1 + x2 + x3, data = df, treatment = z, p.score = p.score,
           n.samples = 100L, n.burn = 15L, n.chains = 2L, verbose = FALSE,
           keepTrees = TRUE)
fit

# the individual conditional average treatment effects
mean(fitted(fit, "icate"))

# the treatment forest never splits on the propensity score or the treatment
fitted(fit, "varcount")$tau

# what the treatment would do for new people
x.new <- matrix(rnorm(15), 5, 3)
df.new <- data.frame(x1 = x.new[,1], x2 = x.new[,2], x3 = x.new[,3])
effects <- predict(fit, df.new, type = "icate")
colMeans(effects)
}
\keyword{causal}
\keyword{bart}

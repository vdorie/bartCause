\name{bartc}
\alias{bartc}
\title{Causal Inference using Bayesian Additive Regression Trees}
\description{
  Fits a collection of treatment and response models using the Bayesian Additive
  Regression Trees (BART) algorithm, producing estimates of treatment effects.
}
\usage{
bartc(response, treatment, confounders, parametric, data, subset, weights, weights.rsp,
      method.rsp = c("bart", "bcf", "tmle", "p.weight"),
      method.trt = c("bart", "glm", "none"),
      estimand   = c("ate", "att", "atc"),
      group.by = NULL,
      commonSup.rule = c("none", "sd", "chisq"),
      commonSup.cut  = c(NA_real_, 1, 0.05),
      args.rsp = list(), args.trt = list(),
      p.scoreAsCovariate = TRUE, use.ranef = TRUE, group.effects = FALSE,
      crossvalidate = FALSE,
      verbose = TRUE,
      seed = NULL,
      \dots, offset.rsp, offset.trt, treatment.split.prob = NULL, keepCall = TRUE)
}
\arguments{
  \item{response}{
    A vector of the outcome variable, or a reference to such in the \code{data}
    argument. Can be continuous, binary, or a count fit with
    \code{family = "nbinom"}. A response of two categories, such as a factor
    of two levels, is binary: the effect is on the chance of the second
    category. A character response of two values is refused, the message
    writing the \code{factor} call that says which value is the success, since
    the sort order, which depends on the locale, would otherwise decide.
    Under \code{family = "ordinal"} such a response is fit by the
    probit model, which is the same model at two categories, so the fit
    reports family \code{"probit"}. A response of three or more categories,
    ordered or not, has no single treatment effect and is refused, as is
    \code{family = "multinomial"}; give a binary response instead, such as
    \code{y >= "mid"} for an ordered factor \code{y}. A factor or character
    response with one category among the rows fit has no effect to estimate and
    is refused; a numeric or logical one with one value is fit, with a warning
    from \pkg{dbarts}. A response given as a vector is read as a column of
    \code{data} is, a factor or character one included. A matrix response, such
    as successes and failures, is refused. A response of zeros and positive
    values can be fit with \code{family = "hurdle.lognormal"}: a probit model
    of whether it is positive, and a lognormal model of its positive values.
    With \code{family = "student"}, the noise is Student t. The outcomes of a
    hurdle or Student t fit are drawn by \pkg{dbarts}. A family other than a
    continuous (gaussian) or binary one is fit by \pkg{dbarts} alone: it is
    refused, before any fit, with \code{method.rsp = "bcf"} or
    \code{crossvalidate} of the response model. A \code{parametric} part, or a
    \code{group.by} with \code{use.ranef = TRUE}, is fit by
    \pkg{stan4bart}, which is given the family as written: \code{"gaussian"},
    or a binomial with the probit or logit link (\code{"probit"},
    \code{"logistic"}, \code{binomial("probit")}, \code{binomial()}). With no
    family it fits a 0/1 response by probit and any other response by
    gaussian. A family it cannot fit, such as \code{"nbinom"} or
    \code{"student"}, stops with its own message. A response of two
    categories under \code{family = "ordinal"} is fit there as
    \code{binomial("probit")}. The propensity score model there takes the
    family in \code{args.trt} the same way, probit or logistic.
  }
  \item{treatment}{
    A vector of the binary treatment variable, or a reference to \code{data}.
    It is 0 and 1, or logical, or a factor of two levels, the second level
    being the treated group, as \code{\link[stats]{glm}} reads a factor
    response. A level that no row modeled holds, after \code{subset}, is
    dropped without a message, as \code{glm} drops it, and the second level
    in use is the treated one, so \code{subset = arm != "low"} fits two arms
    of a three-arm trial. A character vector is refused, since which of its
    values is treated is not stated, and sorting would choose by locale; the error
    writes the \code{factor} call both ways from its values, each saying which
    value it makes the treated one, e.g.
    \code{factor(arm, levels = c("placebo", "drug"))} if \code{"drug"} is the
    treated one and \code{factor(arm, levels = c("drug", "placebo"))} if
    \code{"placebo"} is. A treatment that is not binary, or is missing for a row \code{subset}
    keeps, is refused on every \code{method.trt}, including given propensity
    scores.
  }
  \item{confounders}{
    A matrix or data frame of covariates to be used in estimating the treatment
    and response model. Can also be the right-hand-side of a formula (e.g.
    \code{x1 + x2 + ...}), or a formula with no left side (\code{~ x1 + x2}),
    written or held in a variable. With or without \code{data},
    \code{x1 + x2} is two confounders; write \code{I(x1 + x2)} for their sum.
    Without \code{data}, anything that is not a sum is used as it is given: a
    matrix, a data frame, one vector, or arithmetic such as \code{x1 * x2}. The
    parts of a sum are read as those of a formula, so \code{-x1 + x2} leaves
    \code{x1} out, and arithmetic there is written in \code{I()}, as in
    \code{I(0.5 * x1) + x2}. An interaction, as \code{x1:x2}, is refused, since
    trees find these by themselves, and so are groups, as \code{(1 | g)}, which
    go in \code{parametric} or \code{group.by}.

    A confounder that is the treatment or the response is left out, with a
    warning that names it. This goes by its values and not its name, so a matrix
    or a data frame can hold either. The treatment is known under any coding, as
    0 and 1 or by its labels. Another column that has one value in each
    treatment group, as months of follow-up can, is left out too.

    The \code{data} argument
    will be searched if supplied, and then where \code{bartc} was called, or,
    for the variables of a formula, where the formula was made. As in \code{\link{lm}}, \code{.} reads every column of
    \code{data} but the response and the treatment, or the columns they are
    computed from, so a column of
    \code{data} named in \code{weights}, \code{subset}, \code{offset.rsp},
    \code{offset.trt} or \code{group.by} is read as a confounder; write the
    confounders out to leave one out. An \code{offset()} term is refused, since
    it does not say which of the two models it is for: use \code{offset.rsp} or
    \code{offset.trt}. A term whose value in a row depends on the treatment of
    other rows, as in \code{I((z - mean(z)) * x)}, is refused here and in
    \code{parametric}: compute \code{mean(z)} before the call and write the
    number. Terms such as \code{I(x - mean(x))}, \code{rank(x)} and
    \code{cut(x, 4)}, whose value in a row depends on the other rows, and
    \code{jitter(x)}, which draws random numbers, are fit, here and in
    \code{parametric}, but \code{predict} stops for them, since new rows
    would get other values. A fit that keeps its trees warns of that. To
    predict, add such a term to \code{data} as a column instead. Of one that has
    the treatment in it, add the part without the treatment: a column is the same
    at both treatments, so for \code{I(z * (x - mean(x)))} make \code{x - mean(x)}
    a column \code{xc} and write \code{I(z * xc)}. \code{predict} stops as well
    for a term that looks a variable up by \code{get()}.
    \code{cut(x, c(0, 5, 10))}, \code{scale(x)} and \code{poly(x, 2)} are used
    as they are, as the last two keep the center and the scale that the fit had.
    A term that reads the treatment, as \code{I(z * x)} does, is worked
    out at both treatments, and reads a factor by its levels, as in
    \code{I((arm == "drug") * x)}. A term can call a function of your own, as in
    \code{\link{lm}}, and the fit keeps that function for \code{predict}. The
    propensity score model, which predicts
    the treatment, leaves a term that reads it out, all of
    \code{cbind(x, z * w)} too: write \code{x + I(z * x)} for the
    scores to adjust for \code{x}. It leaves out the columns that the treatment
    is computed from as well, where all of them are confounders, as \code{dose}
    with \code{treatment = dose > 5}. The treatment in a term is what
    \code{treatment} says, written the same way, or a variable in it that has
    one value for the treated and one for the untreated; everything else in a
    term keeps the value each row has, a copy of the treatment under another name
    as well, so the effect leaves out what \code{I(copy * x)} does. Make the
    treatment a column of \code{data} and write terms with its name, in any
    wording. A term that has the name in it but is the same at both treatments,
    as \code{I(d$z * x)} is, stops the call: write \code{I(z * x)}.
    With \code{treatment = arm == "drug"} and three arms,
    \code{ifelse(arm != "drug", 0, x)} is each row's own: for a term that changes
    with the treatment write \code{ifelse(arm == "drug", x, 0)}.
  }
  \item{parametric}{
    The right-hand-side of a formula (e.g. \code{x1 + x2 + (1 | g) ...}) giving the
    equation of a parametric form to be used for estimating the mean structure.
    A formula with no left side is read as its right side, and an
    \code{offset()} term is refused, as in \code{confounders}. A term reads the
    treatment by its name, as described there. See the details section below.
  }
  \item{data}{
    An optional data frame or named list containing the \code{response},
    \code{treatment}, and \code{confounders}. It is passed by name, as in
    \code{data = d}: the fourth argument of \code{bartc} is \code{parametric}.
    A list is read as \code{as.data.frame(data)}, but that a matrix in it stays
    one variable.
  }
  \item{subset}{
    An optional vector using to subset the data. Can refer to \code{data} if
    provided. A term such as \code{scale(x)} is computed on all rows of
    \code{data} first, as in \code{\link{lm}}. The same goes for rows that
    \code{na.action} leaves out.
  }
  \item{weights}{
    An optional vector of population weights, or a matrix of one row or one
    column that holds them - sampling, nonresponse or
    target-population weights - giving each row's share of the population the
    effects are averaged over. Can refer to \code{data} if provided, and is cut
    to \code{subset}; values must be finite and non-negative, with at least one
    positive, and the estimand must have weight: \code{bartc} refuses, before it
    fits anything, an effect on the treated whose treated rows all have weight 0,
    and likewise for the controls, and a common support rule that leaves none
    refuses at the end of the fit. A group of a grouped fit with no weight gets
    \code{NA}. \code{method.rsp = "tmle"} also needs weight on both treatments,
    and a response for a row of each that has weight, in each group that it
    gives an estimate for. The weights are in every
    average of the individual effects: the ATE, ATT and ATC, as \code{"pate"}, \code{"sate"} and \code{"cate"} in
    \code{fitted}, \code{extract} and \code{summary}, within groups and in
    their total, and in the \code{"p.weight"} and \code{"tmle"} estimators.
    Their scale does not matter. The response model is fit without them (see
    \code{weights.rsp} and \sQuote{Weights} below), so it reads the response of a
    row of weight 0 too, unless that is \code{NA} or \code{weights.rsp} is 0
    there. A \code{"glm"} treatment
    model is fit with them, rescaled to mean 1; a BART treatment model is fit
    without them, a probit having no weighted form. They are not
    propensity-score weights: \code{bartc} adjusts for confounding itself, and
    weights from a propensity model would change the population the estimate
    describes.
  }
  \item{weights.rsp}{
    An optional vector of the response model's own weights, its whole weight
    vector, read by \pkg{dbarts} as \code{weights.type} says:
    \code{"precision"}, the default for a continuous response, a row of weight
    \eqn{w} having noise variance \eqn{\sigma^2 / w}, as a row that is the
    mean of \eqn{w} units has; or \code{"frequency"}, a row standing for
    \eqn{w} identical observations. Missing or \code{NULL}, the response model
    is unweighted. An average does not weight by them, but counts say how many
    people each row stands for, which the standard deviations and
    \code{"tmle"} use. The weights of a \code{family = "logistic"} or
    \code{"nbinom"} response are always such counts, so survey weights go in
    \code{weights} alone. \code{weights.type} is given through
    \code{\dots} or \code{args.rsp} and is refused without
    \code{weights.rsp}; \code{"frequency"} is refused for models fit by
    \code{\link[stan4bart]{stan4bart}}, which reads weights as precisions only.
    A 0/1 response (numeric, logical, or a factor of two levels) takes
    weights of 0 or 1 only; counts of identical rows are written out as
    repeated rows, or fit with \code{family = "logistic"} and
    \code{weights.type = "frequency"}. A row of weight 0 is out of
    the response fit, which gives a continuous response no noise scale for it
    and a \code{family = "hurdle.lognormal"} one no predicted outcomes,
    so it must have a population weight of 0; \code{bartc} refuses it before
    fitting when no \code{family} is given and the response is not 0/1, or
    when \code{family} plainly says gaussian (the string, a family object, or
    a call of \code{gaussian}), and after the fits for any other family. Its
    response is as a missing one to \code{"p.weight"} and \code{"tmle"} (see
    \sQuote{Weights} below). Weights that read the treatment, as
    \code{ifelse(z == 1, 2, 1)} does, are those of
    the treatment that a row got: its outcome at the other treatment is drawn
    with the same weight. Can refer to \code{data} if provided.
  }
  \item{method.rsp}{
    A character string specifying which method to use when fitting the response
    surface and estimating the treatment effect. Options are: \code{"bart"} -
    fit the response surface with BART and take the average of the individual
    treatment effect estimates, \code{"bcf"} - fit the response surface with a
    Bayesian causal forest, a separate prognostic and treatment ensemble, and
    average as for \code{"bart"}, \code{"p.weight"} - fit the response surface
    with BART but compute the treatment effect estimate by using a propensity
    score weighted sum of individual effects, and \code{"tmle"} - as above, but
    further adjust the individual estimates using the Targeted Minimum Loss
    based Estimation (TMLE) adjustment.
  }
  \item{method.trt}{
    A character string specifying which method to use when fitting the treatment
    assignment mechanism, or a vector/matrix of propensity scores. Character
    string options are: \code{"bart"} - fit BART directly to the treatment
    variable, \code{"glm"} - fit a generalized linear model with a binomial
    response and all confounders added linearly, and \code{"none"} - do no
    propensity score estimation. Cannot be \code{"none"} if the response model
    requires propensity scores. When supplied as a matrix, it should be of
    dimensions equal to the number of observations times the number of samples
    used in any response model. Scores have one value (or one row) for each row
    of the data, which \code{subset} cuts to the rows it keeps, or one for each
    row \code{subset} keeps, as a fit on that subset stores in \code{p.score};
    any other length is refused. Where \code{subset} keeps as many rows as the
    data has, scores are read as one for each row of the data. Scores must be
    from 0 to 1, and a score outside that range is refused. The \code{"p.weight"}
    and \code{"tmle"} response methods bound the scores to \code{p.scoreBounds},
    0.025 to 0.975 by default, before using them. A missing score is modeled
    as a missing confounder by \code{method.rsp = "bart"}; \code{"p.weight"} and
    \code{"tmle"} use every row's score, and refuse a missing one, naming how
    many rows lack it. Leave those rows out with \code{subset}, or use
    \code{method.rsp = "bart"}.
  }
  \item{estimand}{
    A character string specifying which causal effect to target. Options are
    \code{"ate"} - average treatment effect, \code{"att"} - average treatment
    effect on the treated, and \code{"atc"} - average treatment effect on the
    controls.
  }
  \item{group.by}{
    An optional factor that, when present, causes the treatment effect estimate
    to be calculated within each group. It is a column of \code{data} given by
    its bare name, as in \code{group.by = country}, or an expression of the
    columns and of variables in the calling frame, such as
    \code{as.factor(country)} or \code{dat[[name]]}, that has one value for each
    row; a string naming a column is refused. For groups that depend on
    the other rows, as those of \code{cut(x, 4)} do, \code{predict} asks for
    the groups of the new rows. Numbers, as the ids of clinics
    are, name groups too. With \code{use.ranef = FALSE} the groups are a
    predictor under the name that they are written with, by which
    \code{split.probs} and the like can name it, or, for numbers that are among
    the confounders too, as \code{factor(clinic)}. A name is looked up in
    \code{data} first and then where the call was written, so a column hides a
    variable of the same name.

    Groups that are the treatment itself are refused: for the effect among the
    treated or the untreated, use \code{estimand}.
    A \code{group.by} that reads the treatment, as \code{paste(z, g)} does, is
    the group that each row is in, and stays so at the other treatment. It is left
    out of the propensity score model. Each such group has the rows of one arm;
    for the effect in each \code{g}, use \code{group.by = g}. A term
    \code{(1 | z:g)} in \code{parametric} is worked out at both treatments, as
    any term is: a row has the intercept of another group at the other
    treatment.

    Where whole clusters were treated, as in a trial that assigns clinics, the
    treatment was given to clusters and not to people. Model the probability of
    treatment with one row for each cluster, by the averages of its members'
    covariates, and hand each person their cluster's score through
    \code{method.trt}, as in the examples. Do not let \code{bartc} model the score
    here: its model has the clusters in it, so it learns who was treated, and the
    effect can come out much too small. Averages can miss what sets clusters
    apart, such as their size. Add that as a column of the data with one row for
    each cluster.

    Clusters that are numbered from 1 in each arm need names of their own over the
    whole trial: write \code{group.by = paste(z, clinic)}, or make a column of
    these names, which can serve the score model too.
  }
  \item{commonSup.rule}{
    Rule for exclusion of observations lacking in common support. Options are
    \code{"none"} - no suppression, \code{"sd"} - exclude units whose predicted
    counterfactual standard deviation is extreme compared to the maximum
    standard deviation under those units' observed treatment condition, where
    extreme refers to the distribution of all standard deviations of observed
    treatment conditions, \code{"chisq"} - exclude observations according to
    ratio of the variance of posterior predicted counterfactual to the posterior
    variance of the observed condition, having a Chi Squared distribution with
    one degree of freedom under the null hypothesis of have equal distributions.
  }
  \item{commonSup.cut}{
    Cutoffs for \code{commonSup.rule}. Ignored for \code{"none"}, when
    \code{commonSup.rule} is \code{"sd"}, refers to how many standard deviations
    of the distribution of posterior variance for counterfactuals an observation
    can be above the maximum of posterior variances for that treatment
    condition. When \code{commonSup.rule} is \code{"chisq"}, is the \eqn{p}
    value used for rejection of the hypothesis of equal variances.
  }
  \item{p.scoreAsCovariate}{
    A logical such that when \code{TRUE}, the propensity score is added to the
    response model as a covariate. When used, this is equivalent to the 
    'ps-BART' method described by described by Hahn, Murray, and Carvalho.
  }
  \item{use.ranef}{
    Logical specifying if \code{group.by} variable - when present - should be
    included as a "random" or "fixed" effect. If true, the grouping factor
    enters the model as a varying intercept, which for BART models requires the
    \code{\link[stan4bart]{stan4bart}} package and for treatment assignment
    mechanisms of type \code{"glm"} requires the
    \code{\link[lme4:lme4-package]{lme4}} package. If false, it enters as
    another predictor and no additional package is needed.
  }
  \item{group.effects}{
    Logical specifying if effects should be calculated within groups if the
    \code{group.by} variable is provided. Response methods of \code{"tmle"} and
    \code{"p.weight"} are such that if group effects are calculated, then the
    population effect is not provided. With \code{"tmle"} every group needs a
    response under both treatments.
  }
  \item{offset.rsp, offset.trt}{
    A known part of the model's linear predictor, which is added to it and not
    estimated: \code{offset.rsp} for the response model and \code{offset.trt} for
    the treatment model. Each is one number or a vector with one value for each
    row, or a matrix of one row or one column that holds them, and is evaluated in \code{data}, like \code{weights}. If
    \code{offset.rsp} is written with the treatment, as in
    \code{treatment = z, offset.rsp = 2 * z}, it is evaluated again at the other
    treatment, and adds to the effect. Write the treatment as the call has it:
    with \code{treatment = arm == 2}, as \code{2 * (arm == 2)}. One in other
    words, such as \code{2 * (arm != 1)}, can keep the value each row has. Numbers
    computed beforehand, or taken from elsewhere as in \code{2 * d$z}, are used
    as given under both treatments, so the effect leaves them out.
    One whose value in a row depends on the treatment of other rows, as in
    \code{2 * (z - mean(z))}, is refused: compute \code{mean(z)}, or a fitted
    model, before the call.
    Write both names in full. For
    \code{family = "hurdle.lognormal"}, \code{offset.rsp} is for the positive
    values; \code{args.rsp = list(offset = list(zero = , positive = ))} gives
    each part its own. For new rows, see the \code{offset} argument of
    \code{predict} in \code{\link{bartc-generics}}.
  }
  \item{treatment.split.prob}{
    How often the trees of the response model split on the treatment: a number
    between 0 and 1, the prior probability that a split is on it. \code{NULL},
    the default, gives every column of the model the same probability, or the
    one that \code{split.probs} gives it. See \sQuote{Splits on the treatment}
    below. Write the name in full.
  }
  \item{keepCall}{
    A logical such that when \code{FALSE}, the call to \code{bartc} is not kept.
    It follows \code{\dots} and so is matched by its full name only: \code{k},
    written for the tree prior, is never read as \code{keepCall}.
    This can reduce the  amount of information printed by
    \code{\link[=summary.bartcFit]{summary}} when passing in data as literals.
  }
  \item{crossvalidate}{
    One of \code{TRUE}, \code{FALSE}, \code{"trt"}, or \code{"rsp"}. Enables
    code to attempt to estimate the optimal leaf sensitivity parameter. This
    uses a rudimentary Bayesian optimization routine and can be extremely slow.
    Refused for semiparametric models - a \code{parametric} equation, or
    \code{group.by} with \code{use.ranef} equal to \code{TRUE} - and for
    \code{method.rsp = "bcf"}.
  }
  \item{verbose}{
    A logical that when \code{TRUE} prints information as the model is fit.
  }
  \item{seed}{
    Optional integer specifying the desired pRNG \link[=set.seed]{seed}; \code{NULL}, the
    default, sets none. \code{NA}, which set none in earlier versions, is read as \code{NULL}
    with a warning and is refused from 1.2-0 on. It should not be needed
    when running single-threaded - \code{\link{set.seed}} will suffice, and can be used to
    obtain reproducible results when multi-threaded. See the Reproducibility section of
    \code{\link[dbarts]{bartBT}}.
  }
  \item{args.rsp, args.trt, \dots}{
    Further arguments to the treatment and response model fitting algorithms.
    Arguments passed to the main function as \dots will be used in both models,
    except \code{family}, which sets the response model only. The propensity
    model is a probit BART, or a binomial \code{glm}, unless \code{args.trt}
    gives \code{family}.
    The treatment is binary, so its model's family must be: a \code{glm}
    propensity model takes \code{binomial} or \code{quasibinomial}, or
    \code{"logistic"} or \code{"probit"} (or the \pkg{dbarts} families of those
    names), which mean \code{binomial()} and \code{binomial("probit")}; a BART
    propensity model takes \code{"probit"}, \code{"logistic"} or
    \code{binomial}. On every route \code{"ordinal"} for this binary treatment
    fits the probit model, as it does for a response of two categories. Any
    other family is refused with an error, before the response model is fit.
    \code{args.rsp} and \code{args.trt} can be used to set parameters in a
    single fit, and will override other values. Each is a named list, written
    out in the call or held in a variable or an expression that evaluates to
    one. See \code{\link{glm}} and
    \code{\link[dbarts]{bart}} for reference. \code{monotone},
    \code{split.probs} and \code{n.cuts} in the call can have values for the
    treatment and the propensity score, which the propensity score model, having
    neither column, leaves out. Any other setting that names them, as
    \code{blocks} does, or that only the response model can take, as
    \code{storage = "single"}, goes in \code{args.rsp}. A \code{subset} in
    either list must leave both models the same rows. \code{data},
    \code{response} and \code{treatment} are the same for both, and cannot be
    given in a list.
    Semiparametric models are fit by
    \code{\link[stan4bart]{stan4bart}}, which names its sampling arguments
    differently; the \code{\link[dbarts]{bart}} spellings are translated for
    them, as described under \sQuote{Special Arguments}. \code{factors}, how
    \code{\link[dbarts]{bart}} reads a factor, is taken by its fits of either
    model and by \code{method.rsp = "bcf"}. The response model does not use
    \code{test}, with a warning. \code{na.action} says what is done with
    missing values, for the whole analysis; \sQuote{Missing Data} below lists
    what it can be. In \code{args.rsp} or \code{args.trt} one that leaves rows
    out or fills in values is not used, with a warning. A forest constraint
    for \code{method.rsp = "bcf"} - \code{mu.interactions}, \code{tau.interactions},
    or \code{tau.blocks} - reaching \code{dbarts} through \code{\dots},
    \code{args.rsp} or \code{args.trt} is evaluated before \code{dbarts} sees
    it, so it must be built beforehand with
    \code{dbarts::dbartsForests$interactions(\dots)} (or \code{$blocks}), not
    written as a bare call; see \code{\link{bcf}}.
  }
}
\details{
  \code{bartc} represents a collection of methods that primarily use the
  Bayesian Additive Regression Trees (BART) algorithm to estimate causal
  treatment effects with binary treatment variables and continuous, binary or
  count outcomes. This requires models to be fit to the response surface (distribution
  of the response as a function of treatment and confounders,
  \eqn{p(Y(1), Y(0) | X)} and optionally for treatment assignment mechanism
  (probability of receiving treatment, i.e. propensity score,
  \eqn{Pr(Z = 1 | X)}). The response surface model is used to impute
  counterfactuals, which may then be adjusted together with the propensity score
  to produce estimates of effects.
  
  Similar to \code{\link{lm}}, models can be specified symbolically. When the
  \code{data} term is present, it will be added to the search path for the
  \code{response}, \code{treatment}, and \code{confounders} variables. The
  confounders must be specified devoid of any "left hand side", as they appear
  in both of the models.
  
  \strong{Response Surface}
  
  The response surface methods included are:
  
  \itemize{
    \item \code{"bart"} - use BART to fit the response surface and produce
          individual estimates \eqn{\hat{Y}(1)_i}{Y(1)^hat_i} and
          \eqn{\hat{Y}(0)_i}{Y(0)^hat_i}. Treatment effect estimates are
          obtained by averaging the difference of these across the population of
          interest.
    \item \code{"bcf"} - use a Bayesian causal forest to fit the response
          surface: a prognostic ensemble and a treatment ensemble with their own
          priors, combined through per-draw amplitudes, so that the
          counterfactual is obtained by swapping the amplitude rather than by
          predicting on a flipped treatment. A confounder that reads the
          treatment, as \code{I(z * x)}, is worked out at both treatments as
          for \code{"bart"}, and adds to the effect. The treatment is masked out of both
          forests and the propensity score, when used as a covariate, out of the
          treatment forest. Treatment effect estimates are averaged as in
          \code{"bart"}, and \code{\link[=bartc-generics]{predict}} gives the
          same types at new rows. Missing responses, crossvalidation,
          \code{parametric}, and
          \code{group.by} with \code{use.ranef} equal to \code{TRUE}
          are all refused for this method; see \code{\link{bcf}}
          for the standalone interface and the reasons.
    \item \code{"p.weight"} - individual effects are estimated as in
          \code{"bart"}, but treatment effect estimates are obtained by using a
          propensity score weighted average. For the average treatment effect on
          the treated, the weights are proportional to the propensity score
          \eqn{p(z_i | x_i)}, normalized to sum to one within each posterior
          draw. For ATC, they are proportional to \eqn{1 - p(z_i | x_i)}. When
          \code{weights} are supplied, each is multiplied by its observation's
          population weight before normalizing. For ATE, the estimate of
          \code{"p.weight"} is equal to that of \code{"bart"}. What the
          \code{sd} of each method holds is in
          \code{\link[=summary.bartcFit]{summary}}.
    \item \code{"tmle"} - individual effects are estimated as in \code{"bart"}
          and a weighted average is taken as in \code{"p.weight"}, however the
          response surface estimates and propensity scores are corrected by
          using the Targeted Minimum Loss based Estimation method. This uses
          the \pkg{tmle} package; without \code{weights}, a built-in
          implementation stands in, with a warning, when the package is not
          installed. With \code{weights}, \pkg{tmle} version 2.0.0 or later
          is required, and the population weights are passed to it as
          \code{obsWeights}; weights that are all equal are not passed, so
          they give the unweighted fit to rounding.

          For \code{"att"} and \code{"atc"}, where many propensity scores of
          one treatment group are outside the range of the other group's,
          \pkg{tmle} fits the scores again. In every fit, \code{bartc} has it
          use only a glm and a gam for this, so that the same people give the
          same answer whether they are written as counts or as separate rows.
          This also skips the BART learner in \pkg{tmle}'s default, which
          cannot take weights and is slow. So an \code{"att"} or \code{"atc"}
          can differ from what you get by calling \code{tmle::tmle} yourself
          with its defaults. \code{"ate"} does not have this step.

          \pkg{tmle} 2.1.1 leaves the weights out of one step of \code{"att"}
          and \code{"atc"}, so that these can be far off, above all where the
          weights differ between the treated and the controls. For
          \code{"att"} and \code{"atc"}, \code{bartc} warns of this where the
          people \pkg{tmle} is given (with \code{group.by}, those of a group) do
          not all have the same weight; \code{method.rsp = "bart"} does not have
          the problem.

          The estimate is for everyone, those with a missing response, or with a
          \code{weights.rsp} of 0, too. \pkg{tmle} needs the probability that
          each row's response is recorded, under each treatment. \code{bartc}
          fits one more model for it, of the kind that \code{method.trt} names:
          a \code{"glm"}, with the population weights, or \code{"bart"}, whose
          draws are used one for each draw of the response model. For scores
          that were given it is BART. The model has the terms of the response
          model, the treatment among them, and the settings of the treatment
          model, or of the response model where scores were given. Like the predictions of
          \code{"bart"}, this takes it that whether a response is missing
          depends only on the confounders and the treatment. The probabilities
          are passed to \pkg{tmle} as \code{pDelta1}. The built-in
          implementation cannot use them, so that \code{bartc} stops where a
          response is missing and \pkg{tmle} is not installed.

          For \code{"att"} and \code{"atc"} with responses missing, \pkg{tmle}
          does not make up for a poor response model as it does for
          \code{"ate"}, so the estimate depends more on how well BART fits.

          A seeded fit gives the same numbers for any \code{n.threads}.
  }
  
  \strong{Treatment Assignment}
  
  The treatment assignment models are:
  
  \itemize{
    \item \code{"bart"} - fit a binary BART directly to the treatment using all
          the confounders.
    \item \code{"none"} - no modeling is done. Only applies when using response
          method \code{"bart"} and \code{p.scoreAsCovariate} is \code{FALSE}.
    \item \code{"glm"} - fit a binomial generalized linear model with logistic
          link and confounders included as linear terms.
    \item Finally, a vector or matrix of propensity scores can be supplied.
          Propensity score matrices should have a number of rows equal to the
          number of observations in the data and a number of columns equal to
          the number of posterior samples.
  }
  
  \strong{Parametrics}
  
  \code{bartc} uses the \code{stan4bart} package, when available, to fit semi-
  parametric surfaces. Equations can be given as to \code{\link{lm}}. Grouping
  structures are also permitted, and use the syntax of \code{\link[lme4]{lmer}}.
  A \code{|} inside a function, as in \code{as.numeric(u | v)}, whether in the
  \code{parametric} equation or among the confounders, is a logical \dQuote{or}
  and no grouping structure. The exceptions are \pkg{lme4}'s \code{us},
  \code{diag}, \code{cs} and \code{ar1} around a \code{|}, which write
  grouping structures. \pkg{stan4bart}, and so the response model, has
  \code{us()} and \code{diag()} but not \code{cs()} or \code{ar1()}.
  The equation enters the response model as written and the propensity score
  model without the terms that read the treatment.

  \code{group.by} with \code{use.ranef} equal to \code{TRUE} is fit the same
  way: the grouping factor becomes a \code{(1 | group.by)} term added to
  whatever \code{parametric} equation is supplied, so the two can be given
  together. Where \code{group.by} is a column of \code{data},
  \code{parametric} cannot also have \code{(1 | that column)}: \code{bartc}
  stops. Crossvalidation and missing values in the covariates of the
  \code{parametric} equation are not available for these models, while a row
  missing its group is kept (see \sQuote{Missing Data}), and the sampling
  arguments are translated onto \code{stan4bart}'s - see \sQuote{Special
  Arguments}.
  
  \strong{Generics}
  
  For a fitted model, the easiest way to analyze the resulting fit is to use the
  \link[=bartc-generics]{generics} \code{fitted}, \code{extract}, and
  \code{predict} to analyze specific quantities and
  \code{\link[=summary.bartcFit]{summary}} to aggregate those values into
  targets (e.g. ATE, ATT, or ATC).

  
  \strong{Common Support Rules}
  
  Common support, or that the probability of receiving all treatment conditions
  is non-zero within every area of the covariate space
  (\eqn{P(Z = 1 | X = x) > 0} for all \eqn{x} in the inferential sample), can be
  enforced by excluding observations with high posterior uncertainty.
  \code{bartc} supports two common support rules through \code{commonSup.rule}
  argument:
  
  \itemize{
    \item \code{"sd"} - observations are cut from the inferential sample if:
          \eqn{s_i^{f(1-z)} > m_z + a \times sd(s_j^{f(z)}}{s_i^f(1-z) > m_z + a * sd(s_j^f(z))},
          where \eqn{s_i^{f(1-z)}}{s_i^f(1-z)} is the posteriors standard
          deviation of the predicted counterfactual for observation \eqn{i},
          \eqn{s_j^f(z)} is the posterior standard deviation of the prediction
          for the observed treatment condition of observation \eqn{j},
          \eqn{sd(s_j^{f(z)}}{sd(s_j^f(z))} is the empirical standard deviation
          of those quantities, and
          \eqn{m_z = max_j \{s_j^{f(z)}\}}{m_z = max_j s_j^f(z)} for all \eqn{j}
          in the same treatment group, i.e. \eqn{Z_j = z}. \eqn{a} is a constant
          to be passed in using \code{commonSup.cut} and its default is 1.
    \item \code{"chisq"} - observations are cut from the inferential sample if:
          \eqn{(s_i^{f(1-z)} / s_i^{f(z)})^2 > q_\alpha}{s_i^f(1-z) / s_i^f(z))^2 > q_\alpha},
          where \eqn{s_i} are as above and \eqn{q_\alpha}, is the upper
          \eqn{\alpha} percentile of a \eqn{\chi^2} distribution with one degree
          of freedom, corresponding to a null hypothesis of equal variance. The
          default for \eqn{\alpha} is 0.05, and it is specified using the
          \code{commonSup.cut} parameter.
  }
  
  \strong{Special Arguments}
  
  Some default arguments are unconventional or are passed in a unique fashion.
  
  \itemize{
    \item If \code{n.chains} is missing, unlike in \code{\link[dbarts]{bart}} a default
          of 10 is used.
    \item Semiparametric models - a \code{parametric} equation, or
          \code{group.by} with \code{use.ranef} equal to \code{TRUE} - are fit
          by \code{\link[stan4bart]{stan4bart}}, whose sampling arguments carry
          different names. The \code{\link[dbarts]{bart}} spellings are
          translated onto them: \code{n.samples} and \code{n.burn} become
          \code{iter} - which counts the warmup draws that \code{n.samples}
          excludes - and \code{warmup}, \code{n.chains} becomes \code{chains},
          \code{n.thin} becomes \code{skip}, for both parts of the model, with
          \code{n.samples} divided by it, and \code{n.trees}, \code{k},
          \code{power}, \code{base}, \code{split.probs}, \code{n.cuts},
          \code{leaf.prior}, \code{monotone}, \code{interactions},
          \code{blocks}, \code{useQuantiles}, \code{storage} and
          \code{keepTrees} are collected into \code{bart_args}.
          Arguments given in \code{stan4bart}'s own names override the
          translation. So does a setting that is in \code{bart_args}: the same
          setting outside it is not used for that model, and a warning says so
          if neither model uses one given outside.
          The settings of the trees that are not arguments of
          \code{\link[dbarts]{bart}}, such as \code{proposal.probs}, have to be
          in \code{bart_args}: in the call they are not used, with a warning.
          Those without a \code{bart} spelling, such as
          \code{adapt_delta} and \code{max_energy_error}, are passed on as they
          are; \sQuote{Tuning the sampler} in the help of \code{stan4bart} says
          when to change them.
    \item \code{n.threads} becomes \code{stan4bart}'s \code{cores}, with no more
          than one for each chain. The draws do not depend on it. Without a
          \code{seed}, \code{\link{set.seed}} reproduces the fit.
    \item \code{n.cuts} is one number for every predictor, or one for each of
          your own predictors, in order. The treatment and the propensity score,
          which \code{bartc} adds to them, are not counted and get the default
          of 100. With \code{use.ranef = FALSE} the group is a predictor and
          comes last. The model of the propensity score leaves out confounders
          that read the treatment. Where there are any, give its own counts in
          \code{args.trt}. Values can also be given by name, as in
          \code{n.cuts = c(x1 = 10, .default = 50)}, which sets those of the
          treatment and the score too. In the call, a value for either of them
          by name is of the response model alone. An \code{n.cuts} inside
          \code{bart_args} is read by \code{stan4bart}: one number, one for
          each column of its trees, with the treatment and the score among them,
          or values by name.
    \item \code{power}, \code{base} and \code{split.probs} are passed through
          to \pkg{dbarts}, as are the same names given to the cross-validation.
          A \code{split.probs} in the call is for both models. Its values for
          the treatment and the propensity score, as in
          \code{split.probs = c(z = 2, .default = 1)}, are left out of the
          propensity score model, which does not have those columns.
          \code{sigdf}, \code{sigquant} and \code{rngSeed}, the spellings of
          1.0-10, are still taken and are written for \pkg{dbarts} as the
          \code{family} and \code{seed} that replace them.
          Giving one with its replacement, in the call or in the same one of
          \code{args.rsp} and \code{args.trt}, is an error. Where
          \code{args.rsp} or \code{args.trt} gives one and the call the
          other, the list's entry governs, and \code{seed} governs
          \code{rngSeed}; the argument that does not govern is named in a
          warning, as is any other that does not reach a sampler: one the
          call writes that \code{args.rsp} takes the place of where no
          propensity fit reads it, an \code{args.trt} entry that a
          \code{"glm"} propensity model has no argument for, and one given
          where \code{method.trt} is \code{"none"} or propensity scores. A
          \code{family} in the call is read by the response fit alone. A
          call gives one warning.
    \item For \code{method.rsp = "tmle"}, \code{posteriorOfTMLE}, in the call or
          in \code{args.rsp}, determines if the TMLE correction should be
          applied to each posterior sample (\code{TRUE}), or just the posterior
          mean (\code{FALSE}). \code{FALSE} is much faster, but its standard
          error leaves out what is not known of the response model: in
          simulations where BART fit well, its 95 percent intervals held the
          average effect 84 percent of the time.
  }
  
  \strong{Splits on the treatment}

  A BART response model finds an effect only where its trees split on the
  treatment, and an effect that differs between people only where a tree splits
  on the treatment and on a confounder. By default the treatment is one column
  among many: with 8 confounders and the propensity score, the probability that
  a split is on it is 1/10. \code{treatment.split.prob} sets that probability.
  The other columns, the propensity score with them, share the rest in the
  proportions they had: equal, or those of \code{split.probs}, so that
  \code{treatment.split.prob = 0.25, split.probs = c(x1 = 2, .default = 1)}
  has a quarter of the splits on the treatment and twice as many on \code{x1} as
  on each other column.

  Consider raising it when you expect the effect to differ between people, want
  the effects of individuals, or have many confounders. It has a cost: where
  there is no effect, or the same one for everybody, intervals are longer and
  errors somewhat larger.

  The probability is that of the prior. The trees of a fit can have a smaller
  share: a 0/1 treatment is split on at most once along a branch, and the data
  also decide. In simulated data with 400 rows and 8 confounders, 0.25 gave 0.24
  on average and 0.5 gave 0.41. With \code{variance = TRUE}, which \pkg{dbarts}
  reads, the probability is that of the trees of the mean alone.

  \itemize{
    \item \code{split.probs} can be given too if its values have names and none
          is for the treatment.
    \item In a model fit by \code{stan4bart}, the probability is that of its
          trees, and any linear term for the treatment stays as it is. A
          \code{split.probs} in \code{bart_args} is used in place of the
          call's.
    \item With \code{method.rsp = "bcf"} it is an error. The effect there has
          trees of its own, set by \code{n.trees.treatment},
          \code{treatment.base}, \code{treatment.power} and
          \code{sd.moderate}; see \code{\link{bcf}}.
  }

  There are other ways to have trees split more on what matters.
  \code{split.probs = dart()} learns the probability of every column from the
  data, so it cannot be used with \code{treatment.split.prob}, and
  \code{method.rsp = "bcf"} models the effect by itself.

  \strong{Weights}
  
  \code{weights} are population weights, and the response model is fit
  without them: the individual effects are the model's predictions given the
  confounders, and the weights say how much of the population each row stands
  for. This is sound when the variables the weights were built from are among
  the confounders (Gelman, 2007), so put them there: the strata, and the
  variables a nonresponse or target-population model used. Where only the
  weights are at hand, \code{log(v)} can be added to the confounders when the
  weights were built from information collected before treatment, never when
  they were built from outcomes or from later waves, as attrition weights are:
  the model would then predict the outcome from the weights. Clusters of a
  sampling design go in \code{group.by}, with \code{use.ranef = TRUE}. A
  response model fit with the weights as precisions remains a call away for a
  continuous response, \code{weights = v, weights.rsp = v}. Solon, Haider and
  Wooldridge (2013) discuss when weighting a regression for causal effects is
  called for. For \code{family = "logistic"} or \code{"nbinom"} that call does
  not do it, as \code{weights.rsp} are always counts of people there: give
  \code{weights = v} alone. Ones that are not whole numbers are an error for
  \code{"nbinom"} and for \code{method.rsp = "tmle"}, and otherwise a warning,
  unless \code{weights.type = "frequency"} says that they are counts.
  
  Intervals treat the rows as sampled independently; they do not reflect a
  design's strata or clusters. That of a population effect allows for the rows
  being a sample, as \code{\link[=summary.bartcFit]{summary}} describes. Each counterfactual is drawn with its noise as
  the response model has it, \eqn{\sigma / \sqrt{w_i}} for precision
  \code{weights.rsp} and \eqn{\sigma} otherwise, and the noise of an average
  is \eqn{\sigma^2 \sum_i a_i^2 / w_i}{sigma^2 sum_i a_i^2 / w_i}, with
  \eqn{a_i} a row's share of the population weights and \eqn{w_i} its
  response-model weight (1 when unweighted; a count under
  \code{"frequency"}). Inside a sample average, or a population
  one by \code{pate.style = "ppd"}, a row of count
  \eqn{w} of a \code{family = "student"} fit is drawn as the average of
  \eqn{w} people's noise, in each posterior draw of \eqn{\sigma} and
  \eqn{\nu} degrees of freedom: at a whole count, the average of \eqn{w}
  independent t draws. A count that is not a whole number, such as 2.5 or
  0.25, is drawn the same way with a fraction of a person, whose distribution
  is computed from the t's characteristic function to within \eqn{10^{-7}}
  in probability, so that rows whose counts add to \eqn{w} are
  drawn as one row of count \eqn{w}. A row of count \eqn{w} of a
  \code{"logistic"} or \code{"nbinom"} fit is drawn there as the average of
  \eqn{w} people's outcomes, with \eqn{w} rounded, and at least one. For
  \code{"student"}, the cost grows with the counts: one
  random draw for each person in each posterior draw, and for each fraction
  of a person and degrees of freedom drawn, about 0.01 seconds to compute its
  distribution (up to 0.4 seconds at very few degrees of freedom). Each
  distribution is kept for as long as the fit is, so that a later call on
  the fit does not compute it again. It is not saved with the fit, so a fit
  that is saved and loaded computes it again at its first call. A
  distribution takes about 10 KB (up to 70 KB at very few degrees of
  freedom). A fit of 2,000 rows with every count its own fraction holds one
  for each fraction and each degrees of freedom its draws take: about 6,000
  distributions, about 60 MB, for three values of the degrees of freedom, and
  about 180 MB for the nine that drawn degrees of freedom can take. Below
  about 0.02 degrees of freedom, t draws can be too large for R's numbers, as
  \code{rt}'s are: some of these draws are then infinite (for one person,
  about 3 percent at 0.01 degrees of freedom and 16 percent at 0.005, and
  more at larger counts), and a few are not a number (\code{NaN}), where two
  infinite draws of opposite sign are added.
  No interval depends on the population weights' scale.
  \code{summary} prints their effective sample size, with \eqn{v_i} a row's
  population weight,
  \eqn{(\sum_i v_i)^2 / \sum_i v_i^2}{(sum_i v_i)^2 / sum_i v_i^2}, over the
  rows averaged; a grouped summary gives each group its own, and its own
  share of the weight a common support rule cut.
  
  Rows that are counts of identical units are best written out,
  \code{d[rep(seq_len(nrow(d)), d$count), ]}, which is exact; or give
  \code{weights = count, weights.rsp = count} with
  \code{weights.type = "frequency"}. Each row is then that many people who all
  have its response. A row that has the mean response of several people is not
  such a count: how they differ is not in it, and \code{sd}s would be too
  small. Give their number as a \code{"precision"}; the row is then one
  observation. Survey weights are not counts: rows of
  count \code{c} with survey weight \code{v} take
  \code{weights = c * v, weights.rsp = c, weights.type = "frequency"}, or are
  written out with \code{weights = v}.

  With \code{method.rsp = "tmle"}, counts have to be whole numbers, as
  \pkg{tmle} is given a row for each person in each posterior draw. The models
  are fit to the rows as they are, but the time \pkg{tmle} takes grows with the
  number of people: for the ATE, about 0.02 seconds a draw at 10,000 people and
  0.25 at 100,000, and about three times that for the ATT and ATC. Where many
  propensity scores of one treatment group are outside the range of the other
  group's, \pkg{tmle} fits the scores again by cross-validation for the ATT and
  ATC, and a draw takes about 0.6 seconds at 10,000 people and 4.5 at 100,000.
  \code{posteriorOfTMLE = FALSE} runs \pkg{tmle} once in place of once a draw.
  Each thread needs memory for the people of one draw: about 0.7 GB at 300,000
  people.
  
  To average over another sample - a target population with its own weights
  \code{tw} - fit with \code{keepTrees = TRUE}, then
  \code{icate <- predict(fit, newdata = target, type = "icate")} and
  \code{tate <- icate \%*\% (tw / sum(tw))} give a draw of the target's
  conditional average effect for each posterior draw, whose mean and quantiles
  are its estimate and interval.
  
  A row with a missing response stays in the average with its weight, its
  outcomes predicted by the model. With \code{method.rsp = "tmle"}, a model of
  who has a response then corrects the average, as described for that method
  above. Where the weights already
  adjust for the missing outcomes, give those rows a weight of 0 or leave them out with
  \code{subset}; to use rows only in the treatment model, give them an
  \code{NA} response and a population weight of 0. A common support rule that
  cuts rows changes the population the estimate describes; \code{summary} reports the share
  of the weight cut.

  \strong{Missing Data}

  \code{na.action} says what is done with missing values. As in
  \code{\link{lm}} and \code{\link[dbarts]{bart}}, it is a function that is
  given a data frame and returns the one to use. It is applied once, after
  \code{subset} and before anything is fit, so both models and the average use
  the rows and the values it returns. It can be:
  \describe{
    \item{not given, or \code{NULL}}{Rows with a missing value are kept, as
      described below, and the average includes them.}
    \item{\code{na.pass}}{The same as not giving it.}
    \item{\code{na.omit}}{Rows with a missing value are left out. The average
      is then over the complete rows, which can be different from the average
      over all of them.}
    \item{\code{na.exclude}}{The same fit as \code{na.omit}, but
      \code{fitted} has a value for each row that \code{subset} keeps, with
      \code{NA} for the rows left out.}
    \item{\code{na.fail}}{Stops if a value is missing, except in scores given
      as \code{method.trt}.}
    \item{\code{\link[dbarts:na.keepPredictors]{dbarts::na.keepPredictors}}}{Leaves
      out the rows with a missing response and keeps those that are missing
      only a predictor. \code{fitted} has \code{NA} for the rows left out. A
      missing treatment, weight or offset still stops.}
    \item{another function that leaves rows out, or sorts or repeats
      them}{The rows it returns are fit, in the order it returns them. A row
      returned twice counts twice in the average.}
    \item{a function that fills in values}{The values it returns are used, as
      if they had been observed. This is so for the response, the confounders,
      the weights, the offsets and the groups. It is also so for the treatment,
      with a warning that says for how many rows it was filled in.}
  }
  A function can also be given by its name, as in \code{na.action = "na.omit"}.
  The function is called once, and what it returns is fit, as in
  \code{\link{lm}}. It must return a data frame with the columns it is given.

  Something the function is not given, such as scores that are not used in the
  fit, is matched to the rows returned by their row names.
  So the function should keep the row names, not put them back on rows it has
  sorted or left out, leave rows out with \code{na.omit}, and not repeat rows. Row names
  set anew as text are read as the names of the data's rows. If the rows were
  numbered again with whole numbers, they
  are taken to be the ones that the function's record leaves, as \code{na.omit}
  makes one, or all of them if none is gone, in order. That needs every value that
  was not missing to be unchanged; otherwise the call stops.

  The data frame has a column for each variable the analysis uses: the
  response, the treatment, the confounders, the variables of the
  \code{parametric} equation, \code{weights}, \code{weights.rsp}, the offsets,
  \code{group.by}, and scores given as \code{method.trt} where they are used. So
  \code{na.omit} also leaves out a row that is missing only its response, which
  is otherwise predicted. Another column of \code{data} is not included, but
  \code{.} uses every column. As in \code{lm}, a term such as \code{log(x)} is
  one variable, and it is the values of \code{log(x)} that can be filled in.
  The weights and the offsets are columns named \code{(weights)},
  \code{(weights.rsp)}, \code{(offset.rsp)} and \code{(offset.trt)}. A matrix
  or data frame of confounders gives one column for each of its own. A
  function of your own is given every value of a sparse column, and what it returns
  is fit. That takes the memory of an ordinary column: 8 MB for one of
  1,000,000 rows. \code{na.omit},
  \code{na.exclude} and \code{dbarts::na.keepPredictors} do not make that copy.

  An \code{offset.rsp} that uses the treatment, such as \code{z * w}, is needed at
  both treatments, and a column has its value at one. So a function of your own
  is given the variables the offset uses, here \code{z} and \code{w}, and not the
  offset. The offset is computed at both treatments from what the function
  returns, and the call stops where that is missing. The same is so for a
  confounder that uses the treatment, such as \code{I(x * z)}.

  \code{summary} prints the number of rows used and the number left out, and
  \code{\link[stats]{na.action}} of the fit gives which they are. R's option
  \code{na.action} is not read.

  The rest of this section is about the default. A row missing a confounder
  is kept: the BART models route its missing value down a learned side of each split rule, in the \pkg{dbarts} fits and in the
  \code{bart()} part of the \pkg{stan4bart} fits alike, and its effects are
  estimated as any other row's. A propensity score model fit by
  \code{method.trt = "glm"} needs complete values, and a missing one is refused
  with the name of its variable; leave those rows out with \code{subset} or
  \code{na.action}, or fit the score with \code{method.trt = "bart"}. A row with a missing
  treatment stops too; leave it out in the same way.
  
  If some response values are \code{NA}, the BART models, \pkg{stan4bart}'s
  included, will be trained just for where data are available and those values
  will be used to make predictions for the missing observations at both
  treatments. Missing observations are not used
  when calculating statistics for assessing common support, although they may
  still be excluded on those grounds. The averages are over
  them too, except that \code{method.rsp = "bcf"} refuses missing responses;
  \code{method.rsp = "tmle"} fits one more model for this, of who
  has a response, and needs the \pkg{tmle} package.

  Semiparametric fits - a \code{parametric} equation, or \code{group.by} with
  \code{use.ranef} equal to \code{TRUE} - are made by \pkg{stan4bart}. A row
  missing its group, the \code{group.by} of a varying intercept or a grouping
  factor of the \code{parametric} equation, is kept, under one assumption:
  each row with no recorded group is treated as its own new group, not one of
  the fitted groups, and sharing none with another such row. A row with a
  response is fit at that group, so its response informs its group's effect,
  the trees and the spread of the groups; a propensity score model fit by
  \code{method.trt = "bart"} fits the row the same way, its response being the
  treatment. A row missing both its group and its response has nothing to
  inform its group: in each posterior draw its group's effects are drawn from
  the fitted distribution of the groups. Either way the row's group effect is
  the same at both treatments, so with a varying intercept alone it cancels
  from the row's treatment effect on a continuous response, and on a binary
  one it does not. The draws at a new
  group are made once, when the fit is made, and kept in it, so every read of
  the fit agrees. The models in \code{fit.rsp} and \code{fit.trt} read the
  groups from a copy of the grouping variable, \code{<variable>.group}
  (\code{groupColumns}), in which such a row's group is named
  \code{new.<variable>.<row>}, by the row's name in \code{data}, so that it
  reads as no group of the data; the variable itself is left as it is, so a
  grouping variable that is also a confounder is fit, the BART part reading
  its missing value as that of any confounder. \code{summary},
  \code{extract} and the fit's \code{group.by} show the groups of the data
  alone, and with \code{group.effects = TRUE} such a row is in no group's
  estimate, and is in the total. \code{predict} reads a missing group in \code{newdata} as a new group,
  drawing it anew at each call, unless its \code{na.action} leaves the row out.

  What still needs complete values, refused before any fit with the name of
  the variable: a covariate of the \code{parametric} equation, which
  \pkg{stan4bart} cannot predict without (move it to the confounders, or leave
  its rows out with \code{subset}); \code{group.by} entered as a fixed effect
  (\code{use.ranef = FALSE}) beside a \code{parametric} equation, which makes
  it such a covariate; any variable of a propensity score model fit by
  \code{method.trt = "glm"}, the group included; and the treatment. Without a
  \code{parametric} equation, \code{use.ranef = FALSE} enters the grouping
  factor as a fixed effect in a \pkg{dbarts} fit, which keeps a row missing it
  as it keeps a row missing a confounder. The semiparametric fits predict a
  missing response only when the treatment is a column of \code{data}.
}
\value{
  \code{bartc} returns an object of class \code{bartcFit}. Information about the
  object can be derived by using methods \code{\link[=bartc-generics]{summary}},
  \code{\link{plot_sigma}}, \code{\link{plot_est}}, \code{\link{plot_indiv}},
  and \code{\link{plot_support}}. Numerical quantities are recovered with the
  \code{\link[=bartc-generics]{fitted}} and
  \code{\link[=bartc-generics]{extract}} generics. Predictions for new
  observations are obtained with \code{\link[=bartc-generics]{predict}}.
  
  Objects of class \code{bartcFit} are lists containing items:
  
  \item{\code{method.rsp}}{character string specifying the method used to fit
                           the response surface}
  \item{\code{method.trt}}{character string specifying the method used to fit
                           the treatment assignment mechanism}
  \item{\code{estimand}}{character string specifying the targeted causal
                         effect}
  \item{\code{fit.rsp}}{object containing the fitted response model}
  \item{\code{data.rsp}}{\code{\link[dbarts]{dbartsData}} object used when fitting the
                         response model}
  \item{\code{fit.trt}}{object containing the fitted treatment model}
  \item{\code{group.by}}{optional factor vector containing the groups in which
                         treatment effects are estimated}
  \item{\code{est}}{matrix or array of posterior samples of the treatment effect
                    estimate, or a list of these by group. For \code{"p.weight"}
                    and \code{"tmle"}, the last dimension has \code{"est"}, the
                    estimate, and \code{"se"}, its standard error: for
                    \code{"p.weight"}, how much the average effect varies from
                    one sample of people to the next; for \code{"tmle"}, the one
                    that method gives}
  \item{\code{p.score}}{the vector of propensity scores used as a covariate in
                        the response model, when applicable}
  \item{\code{samples.p.score}}{matrix or array of posterior samples of the
                                propensity score, when applicable; computed
                                when read, see below}
  \item{\code{mu.hat.obs}}{samples from the posterior of the expected value for
                           individual responses under the observed treatment
                           regime; computed when read, see below}
  \item{\code{mu.hat.cf}}{samples from the posterior of the expected value for
                          individual responses under the counterfactual
                          treatment; computed when read, see below}
  \item{\code{name.trt}}{character string giving the name of the treatment
                         variable in the data of \code{fit.rsp}; a treatment
                         written as an expression of the columns is fit as a
                         column of its own, named by \code{make.names}
                         (\code{z...0} for \code{z > 0}), on every route}
  \item{\code{levels.trt}}{for a treatment that is a factor with two levels in
                           use, those levels: it is fit as 0 for the first and
                           1 for the second, and \code{predict} codes the treatment of
                           \code{newdata} by them. Absent for any other treatment}
  \item{\code{newGroup.rsp}}{for a response model fit by \pkg{stan4bart} with
                           a row predicted at a new group, one missing both its
                           group and its response or in a group whose rows all
                           miss the response (see \sQuote{Missing Data}): a
                           list of \code{rows}, the rows of the fit's test
                           data at a new group, and \code{draws}, the draws
                           kept for those rows. Absent otherwise}
  \item{\code{groupColumns}}{for a model fit by \pkg{stan4bart} with a row
                           missing its group: a character vector giving, for
                           each column its groups read, the variable it copies;
                           \code{predict} makes the copies from
                           \code{newdata}. Absent otherwise}
  \item{\code{na.action}}{the rows that an \code{na.action} left out: their
                           positions among the rows that \code{subset} keeps,
                           named by row, as \code{\link{lm}} stores them. For
                           a function of your own, the record it left, or one
                           made from the row names. Absent where none was left
                           out or nothing says which}
  \item{\code{trt.excluded}}{for \code{na.action = na.exclude}, the treatment of
                           the rows left out, 0, 1 or \code{NA}. Absent
                           otherwise}
  \item{\code{name.p.score}}{character string giving the name of the propensity
                             score variable in the data of \code{fit.rsp}, or
                             \code{NULL} when the response model has no
                             propensity score column}
  \item{\code{trt}}{vector of treatment assignments}
  \item{\code{call}}{how \code{bartc} was called}
  \item{\code{n.chains}}{number of independent posterior sampler chains in 
                         response model}
  \item{\code{commonSup.rule}}{common support rule used for suppressing
                               observations}
  \item{\code{commonSup.cut}}{common support parameter used to set cutoff when
                              suppressing observations}
  \item{\code{sd.obs}}{vector of standard deviations of individual posterior
                       predictors for observed treatment conditions}
  \item{\code{sd.cf}}{vector of standard deviations of individual posterior
                      predictors for counterfactuals}
  \item{\code{commonSup.sub}}{logical vector expressing which observations are
                              used when estimating treatment effects}
  \item{\code{use.ranef}}{logical for whether ranef models were used; only added
                          when true}
  \item{\code{group.effects}}{logical for whether group-level estimates are
                              made; only added when true}
  \item{\code{seed}}{a random seed for use when drawing from the posterior
                     predictive distribution}
  \item{\code{seed.est}}{for \code{method.rsp = "tmle"}, the random seed that
                         the estimates started from, which \code{refit} uses}
  \item{\code{p.recorded}}{for \code{method.rsp = "tmle"} with missing responses,
                           the probability that a row's response is recorded: a
                           list of \code{ctl}, under control, and \code{trt},
                           under treatment. Each is a vector with a value for
                           each row, or draws laid out as those of
                           \code{samples.p.score}, which take up twice the
                           memory of these. \code{NA} for a row of population
                           weight 0. Absent otherwise}
  \item{\code{weights}}{the population weights over the rows modeled, those with
                        a missing response included, or \code{NULL}}
  \item{\code{weights.rsp}}{the response model's weights over the same rows, or
                            \code{NULL}}
  \item{\code{combineChains}}{named logical, \code{rsp} and \code{trt}, for
                              whether the chains of each model's draws were
                              combined into one margin, which is how the
                              computed items below are laid out}

  A fit keeps its posterior draws once, in \code{fit.rsp} and \code{fit.trt}.
  \code{mu.hat.obs}, \code{mu.hat.cf} and \code{samples.p.score} are not
  stored in the fit: reading one of them, with \code{fit$mu.hat.obs} or
  \code{fit[["mu.hat.obs"]]}, computes it from the draws of \code{fit.rsp} (or,
  for \code{samples.p.score}, \code{fit.trt}) as \code{bartc} always has, at a
  cost of a fraction of a second for a fit of ordinary size, and gives the same
  array. They do not appear in \code{names(fit)}, \code{str(fit)} or
  \code{with(fit, ...)}, and \code{fit[c("mu.hat.obs", "trt")]} does not
  return them; every other name and form of indexing reads as it does on a
  list. The one exception is a matrix of propensity draws given as
  \code{method.trt}, which no fit holds: \code{samples.p.score} is then stored.
  A \code{bartcFit} saved by an earlier version holds all three, and reads them
  as stored. With \code{method.rsp = "bcf"}, \code{mu.hat.obs} and
  \code{mu.hat.cf} are those of \code{fit.rsp}. A fit saves at about half the
  size it had when it also held the three.
}
\references{
Chipman, H., George, E. and McCulloch R. (2010)
  BART: Bayesian additive regression trees.
  \emph{The Annals of Applied Statistics} \bold{4(1)}, 266--298.
  The Institute of Mathematical Statistics.
  \doi{10.1214/09-AOAS285}.

Hill, J. L. (2011)
  Bayesian Nonparametric Modeling for Causal Inference.
  \emph{Journal of Computational and Graphical Statistics} \bold{20(1)}, 217--240.
  Taylor & Francis.
  \doi{10.1198/jcgs.2010.08162}.

Hill, J. L. and Su Y. S. (2013)
  Assessing Lack of Common Support in Causal Inference Using Bayesian Nonparametrics: Implications for Evaluating the Effect of Breastfeeding on Children's Cognitive Outcomes
  \emph{The Annals of Applied Statistics} \bold{7(3)}, 1386--1420.
  The Institute of Mathematical Statistics.
  \doi{10.1214/13-AOAS630}.

Carnegie, N. B. (2019)
  Comment: Contributions of Model Features to BART Causal Inference Performance Using ACIC 2016 Competition Data
  \emph{Statistical Science} \bold{34(1)}, 90--93.
  The Institute of Mathematical Statistics.
  \doi{10.1214/18-STS682}

Gelman, A. (2007)
  Struggles with Survey Weighting and Regression Modeling.
  \emph{Statistical Science} \bold{22(2)}, 153--164.
  The Institute of Mathematical Statistics.
  \doi{10.1214/088342306000000691}.

Solon, G., Haider, S. J. and Wooldridge, J. (2013)
  What Are We Weighting For?
  \emph{NBER Working Paper} 18859.
  National Bureau of Economic Research.

Hahn, P. R., Murray, J. S., and Carvalho, C. M. (2020)
  Bayesian Regression Tree Models for Causal Inference: Regularization, Confounding, and Heterogeneous Effects (with Discussion).
  \emph{Bayesian Analysis} \bold{15(3)}, 965--1056.
  International Society for Bayesian Analysis.
  \doi{10.1214/19-BA1195}.
}
\author{
Vincent Dorie: \email{vdorie@gmail.com}.
}
\seealso{
\code{\link[dbarts]{bart}}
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
summary(fit)

## example to show refitting under the common support rule
fit2 <- refit(fit, commonSup.rule = "sd")
fit3 <- bartc(y, z, x, subset = fit2$commonSup.sub,
              n.samples = 100L, n.burn = 15L, n.chains = 2L)

## example where whole clinics were treated, by who visits them
n.clinics <- 24L
x.clinic <- rnorm(n.clinics)
z.clinic <- rbinom(n.clinics, 1L, pnorm(0.7 * x.clinic))

d <- data.frame(clinic = rep(seq_len(n.clinics), each = 20L))
d$x <- rnorm(nrow(d), x.clinic[d$clinic])
d$z <- z.clinic[d$clinic]
# the treatment effect is 1
d$y <- d$x + d$z + rnorm(n.clinics, 0, 0.3)[d$clinic] + rnorm(nrow(d))

# one row for each clinic
clinics <- aggregate(cbind(x, z) ~ clinic, d, mean)
ps <- fitted(glm(z ~ x, family = binomial, data = clinics))
# each person gets the score of their own clinic
score <- ps[match(d$clinic, clinics$clinic)]

# varying intercepts for the clinics are fit by stan4bart
if (requireNamespace("stan4bart", quietly = TRUE)) {
  fit4 <- bartc(y, z, x, data = d, group.by = clinic,
                method.trt = score,
                n.samples = 200L, n.burn = 200L, n.chains = 2L, n.threads = 1L)
  print(summary(fit4))
}
}
\keyword{causal}
\keyword{bart}
\keyword{tmle}

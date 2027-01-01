## Stops where there is no stan4bart that fits the models bartc has it for. One that
## is older than bartc needs can fail to load beside the dbarts installed.
requireStan4bart <- function() {
  if (
    requireNamespace("stan4bart", quietly = TRUE) &&
      exists(
        "bart_args_settings",
        asNamespace("stan4bart"),
        inherits = FALSE
      )
  ) {
    return(invisible(NULL))
  }
  installed <- suppressWarnings(
    utils::packageDescription("stan4bart", fields = "Version")
  )
  stop(
    "'parametric', and 'group.by' with use.ranef = TRUE, need the package 'stan4bart', version ",
    "0.0-14 or later; ",
    if (is.na(installed)) "it is not" else paste("version", installed, "is"),
    " installed",
    if (!is.na(installed) && package_version(installed) >= "0.0-14") {
      " but cannot be used; install it again"
    },
    call. = FALSE
  )
}

## stan4bart reads weights as precisions, so a response model it fits, one with
## a parametric part or a varying intercept, cannot take them as counts. Only a
## varying intercept can be given up for a fixed effect.
refuseFrequencyWeightsForStan4Bart <- function(hasParametric) {
  stop(
    "stan4bart reads weights as precisions only, so a response model with a varying intercept or a ",
    "parametric part cannot take frequency weights; expand the rows",
    if (hasParametric) {
      ", or drop the parametric part"
    } else {
      ", or fit the grouping factor as a fixed effect with use.ranef = FALSE"
    },
    call. = FALSE
  )
}

refuseCrossvalidation <- function() {
  stop(
    "crossvalidation not yet supported for varying intercept or semiparametric BART models"
  )
}

## The outcome model of bartc by 'method', its method.rsp, of 'rows', with the
## settings of 'call', which are expressions of 'env', and the 'weights' of the fit
fitOutcome <- function(method, rows, call, env, p.score, weights) {
  taken <- all.vars(call)
  model <- modelOf(rows, "rsp", env, p.score, weights, taken)
  fitModel <- if (method == "bcf") {
    fitOutcomeBCF
  } else if (isSemiparametric(model)) {
    model <- stan4bartModel(model)
    fitOutcomeStan4bart
  } else {
    fitOutcomeBART
  }
  result <- fitModel(model, call, env)

  sdOfRows <- function(mu) apply(mu, length(dim(mu)), sd)
  result$sd.obs <- sdOfRows(result$mu.hat.obs)
  result$sd.cf <- sdOfRows(result$mu.hat.cf)
  result$commonSup.sub <- getCommonSupportSubset(
    result$sd.obs,
    result$sd.cf,
    eval(call[["commonSup.rule"]], env),
    eval(call[["commonSup.cut"]], env),
    result$trt,
    model$missingRows
  )
  result$missingRows <- model$missingRows
  result$name.trt <- model$treatment
  result$name.p.score <- model$p.score
  result$model <- model
  result
}

## The rows that the fit of an outcome predicts: every row modeled, at the treatment
## it did not get, then those with a missing response, at the one they got
testRows <- function(model) {
  modeled <- model$data[model$rows, , drop = FALSE]
  flipped <- if (is.null(model$other)) {
    z <- modeled[[model$treatment]]
    modeled[[model$treatment]] <- if (is.logical(z)) !z else 1 - z
    modeled
  } else {
    model$other[model$rows, , drop = FALSE]
  }
  modeled <- model$data[model$rows, , drop = FALSE]
  rows <- rbind(flipped, modeled[model$missingRows, , drop = FALSE])
  ## the outcomes that are drawn there have the noise of the rows' weights
  weights <- model$arguments$weights
  if (!is.null(weights)) {
    full <- model$env[[as.character(weights)]]
    kept <- c(model$rows, model$rows[model$missingRows])
    rows[[as.character(weights)]] <- full[kept]
  }
  rownames(rows) <- make.unique(c(
    rownames(flipped),
    rownames(modeled)[model$missingRows]
  ))
  rows
}

## The offset of the testRows of a 'model', NULL without one
testOffset <- function(model) {
  if (!is.null(model$offset)) {
    offsetOfTestRows(
      model$offset$is,
      model$offset$other,
      model$rows,
      model$missingRows
    )
  }
}

fitOutcomeStan4bart <- function(model, call, env) {
  if (isTRUE(getDotsArgument(call, "crossvalidate", env, FALSE))) {
    refuseCrossvalidation()
  }
  call <- call[names(call) != "weights.type"]

  rows <- list()
  if (!any(model$missingRows) && is.null(model$other)) {
    rows$treatment <- as.name(model$treatment)
  } else {
    ## stan4bart does not have the 'other' values, and its own counterfactual
    ## leaves out a row with a missing response
    model$env$.bartc.test <- testRows(model)
    rows$test <- quote(.bartc.test)
  }
  if (!is.null(model$offset)) {
    model$env$.bartc.offset.test <- testOffset(model)
    rows$offset_test <- quote(.bartc.offset.test)
  }
  fit <- fitStan4bart(
    model,
    call,
    env,
    rows,
    treatmentSplitProbOf(eval(call[["treatment.split.prob"]], env))
  )

  combineChains <- getDotsArgument(call, "combineChains", env, FALSE)
  newGroup <- if (any(model$missingRows)) newGroupDraws(fit, combineChains)
  c(
    list(
      fit = fit,
      data = fit$frame,
      trt = fit$frame[[model$treatment]],
      newGroup = newGroup
    ),
    stan4bartResponseDraws(fit, combineChains, model$missingRows, newGroup)
  )
}

## A confounder observed in every row with a response but missing in some row
## without one has no route for its missing values in the trees, so that row's
## counterfactual cannot be predicted
refuseConfounderWithoutRoute <- function(model) {
  isMissing <- model$missingRows
  modeled <- model$data[model$rows, , drop = FALSE]
  predictors <- intersect(
    all.vars(modelFormula(model)[[3L]]),
    names(modeled)
  )
  noRoute <- predictors[vapply(
    predictors,
    function(name) {
      anyNA(modeled[[name]][isMissing]) && !anyNA(modeled[[name]][!isMissing])
    },
    NA
  )]
  if (length(noRoute) > 0L) {
    stop(
      "the confounder",
      if (length(noRoute) > 1L) "s",
      " ",
      paste0("'", noRoute, "'", collapse = ", "),
      if (length(noRoute) > 1L) " are" else " is",
      " missing in rows whose responses are missing and observed in every row with a response, ",
      "so the trees learn no route for missing values and those rows' counterfactuals cannot be ",
      "predicted; drop those rows or impute the confounder",
      call. = FALSE
    )
  }
}

fitOutcomeBART <- function(model, call, env) {
  missingRows <- model$missingRows
  if (any(missingRows)) {
    ## dbarts reads the rows with a missing response from the test rows alone
    refuseConfounderWithoutRoute(model)
    model <- withArgument(model, "subset", model$rows[!missingRows])
  }
  fitEnv <- model$env
  fitEnv$.bartc.test <- testRows(model)
  offset.test <- testOffset(model)
  dataCall <- modelCall(model, quote(dbarts::dbartsData))
  dataCall$factors <- getDotsArgument(call, "factors", env, NULL)
  dataCall$test <- quote(.bartc.test)
  bartCall <- quote(dbarts::bart(responseData))
  if (is.list(offset.test)) {
    ## dbarts reads an offset for each part of a hurdle fit from a formula and
    ## its data, and holds the positive part's alone in a data object
    fitEnv$.bartc.offset.test <- offset.test
    bartCall <- dataCall
    bartCall[[1L]] <- quote(dbarts::bart)
    bartCall$offset.test <- quote(.bartc.offset.test)
  }
  if (!is.null(offset.test)) {
    dataCall$offset <- NULL
    dataCall$offset <- asParts(model$offset$is)[["positive"]]
    dataCall$offset.test <- asParts(offset.test)[["positive"]]
  }
  dataCall$keep.data <- FALSE
  responseData <- eval(dataCall, fitEnv)
  fitEnv$responseData <- responseData

  given <- withBartSettings(
    bartCall,
    call,
    binary = zeroOneValues(responseData@y, responseData@weights),
    leftOut = c("test", "factors")
  )
  notUsed <- given$notUsed
  notUsed[intersect("test", names(call))] <- testUnused
  warnArgumentsNotUsed(notUsed)
  bartCall <- given$call
  x <- responseData@x
  if (!is.null(bartCall[["n.cuts"]])) {
    bartCall[["n.cuts"]] <- cutsWithAddedColumns(
      eval(bartCall[["n.cuts"]], fitEnv),
      colnames(x),
      c(model$treatment, model$p.score),
      !is.null(model$group)
    )
  }
  prob <- treatmentSplitProbOf(eval(call[["treatment.split.prob"]], env))
  if (!is.null(prob)) {
    bartCall[["split.probs"]] <- splitProbsWithTreatment(
      prob,
      readSplitProbs(bartCall[["split.probs"]], ncol(x), fitEnv),
      x,
      model$treatment
    )
  }
  if (getDotsArgument(call, "crossvalidate", env, FALSE)) {
    bartCall <- optimizeBARTCall(bartCall, fitEnv)
  }
  fit <- eval(bartCall, fitEnv)
  if (is.null(fit[["y"]])) {
    fit[["y"]] <- responseData@y
  }

  trt <- x[, model$treatment]
  if (any(missingRows)) {
    n <- length(missingRows)
    trt <- numeric(n)
    trt[!missingRows] <- x[, model$treatment]
    trt[missingRows] <- responseData@x.test[
      n + seq_len(sum(missingRows)),
      model$treatment
    ]
  }
  combineChains <- getDotsArgument(call, "combineChains", env, FALSE)
  c(
    list(fit = fit, data = responseData, trt = trt),
    bartResponseDraws(fit, combineChains, missingRows)
  )
}

## The Bayesian causal forest arm of bartc. A multi-forest sampler takes no test
## rows, so fitBCF works the counterfactual out instead (see R/bcf.R)
fitOutcomeBCF <- function(model, call, env) {
  if (length(model$linear) > 0L) {
    stop(
      "response method 'bcf' does not support 'parametric'; semiparametric surfaces are fit by stan4bart, which has no multi-forest form"
    )
  }
  if (isSemiparametric(model)) {
    stop(
      "response method 'bcf' does not support 'group.by' with use.ranef = TRUE; a varying intercept is fit by stan4bart, which has no multi-forest form, so pass use.ranef = FALSE to enter the grouping factor as a fixed effect"
    )
  }
  if (any(model$missingRows)) {
    stop(
      "response method 'bcf' cannot fit with missing response values; leave those rows out with na.action = dbarts::na.keepPredictors, or with subset, or use method.rsp = 'bart'"
    )
  }
  own <- c(modelArguments, outcomeArguments, names(notOfLists))
  settings <- as.list(call)[-1L]
  settings <- lapply(settings[names(settings) %not_in% own], eval, env)
  if (is.null(settings[["n.chains"]])) {
    settings[["n.chains"]] <- 10L
  }
  settings$verbose <- FALSE
  ## quote = TRUE: a call given to do.call is spliced into the one it makes
  fit <- do.call(
    fitBCF,
    c(list(model, priorEnv = model$env, call = call), settings),
    quote = TRUE
  )
  c(list(fit = fit), fit[c("data", "mu.hat.obs", "mu.hat.cf", "trt")])
}

boundValues <- function(x, bounds) {
  if (is.null(bounds)) {
    return(x)
  }
  x[x > max(bounds)] <- max(bounds)
  x[x < min(bounds)] <- min(bounds)
  x
}

## The effect by "p.weight" in each draw, 'est', the mean of the individual effects
## weighted by the scores, and the standard error that it has for its rows being a
## sample of the population, 'se'. What is not known of the expected outcomes is in
## the spread of the draws and no part of 'se'.
##
## 'mu.hat.0', 'mu.hat.1' and 'p.score' have a row for each row of the data and a
## column for each draw; the scores can be one for each row. For att and atc the
## sample is of rows counted by their scores, or, where a model estimated one score
## for each row, 'scoresEstimated', of the rows of the group: such scores are fit to
## the group at hand, and an average by them varies as the group's own does.
##
## With 'resampled', the estimate of each draw is that of a sample of the population
## drawn anew: the rows have random weights, exponential ones times 'weights'.
## 'people' has how many people each row stands for (see peopleOfRows).
getPWeightEstimates <- function(
  y,
  z,
  weights,
  estimand,
  mu.hat.0,
  mu.hat.1,
  p.score,
  yBounds,
  p.scoreBounds,
  scoresEstimated = FALSE,
  resampled = FALSE,
  people = 1
) {
  if (!is.null(weights)) {
    weights <- rep_len(weights, length(y))
    weights <- weights / sum(weights)
  }

  m <- min(y, na.rm = TRUE)
  M <- max(y, na.rm = TRUE)

  ## map mu.hat to (0, 1)
  mu.hat.0 <- boundValues(
    (boundValues(mu.hat.0, c(m, M)) - m) / (M - m),
    yBounds
  )
  mu.hat.1 <- boundValues(
    (boundValues(mu.hat.1, c(m, M)) - m) / (M - m),
    yBounds
  )

  icate <- mu.hat.1 - mu.hat.0

  p.score <- boundValues(p.score, p.scoreBounds)

  getPWeightEstimate <- getPWeightFunction(estimand, weights, icate, p.score)
  psi <- getPWeightEstimate(z, weights, icate, p.score)

  sampled <- switch(
    estimand,
    att = if (scoresEstimated) z else p.score,
    atc = if (scoresEstimated) 1 - z else 1 - p.score,
    ate = rep_len(1, length(z))
  )
  sampled <- matrix(sampled, nrow(icate), ncol(icate))
  if (!is.null(weights)) {
    sampled <- sampled * weights
  }

  se <- sqrt(averageVariance(icate, sampled, people))
  if (resampled) {
    psi <- psi +
      averageOfNewSample(icate, sampled, people) -
      colSums(sampled * icate) / colSums(sampled)
  }

  ## the estimate and its standard error both go back from the unit interval to the response's scale
  cbind(est = psi, se = se) * (M - m)
}

## The scores that an estimate is adjusted by: their draws, which end in the rows,
## as a matrix that was given does not, or one for each row
scoresToAdjustBy <- function(p.score, samples, method.trt) {
  if (is.null(samples)) {
    p.score
  } else if (method.trt == "given") {
    t(samples)
  } else {
    samples
  }
}

## Whether the scores that an estimate is adjusted by, 'p.score', are a model's one
## estimate for each row, and neither draws nor scores that were given
scoresAreEstimated <- function(p.score, method.trt) {
  is.null(dim(p.score)) && method.trt != "given"
}

## Propensity scores laid out as the draws of the outcome, 'mu', are: one score for
## each row stays that, and draws of them are split by chain, or their chains
## bound together, where those of the outcome are
scoresAsDraws <- function(p.score, mu) {
  if (is.null(dim(p.score))) {
    return(p.score)
  }
  if (length(p.score) != length(mu)) {
    draws <- c(length(p.score), length(mu)) / dim(mu)[length(dim(mu))]
    stop(
      gettextf(
        "the propensity scores have %d draws and the response model has %d; the estimate needs one of each for every draw",
        draws[1L],
        draws[2L]
      ),
      call. = FALSE
    )
  }
  size <- dim(mu)
  if (length(dim(p.score)) == length(size)) {
    p.score
  } else if (length(size) > 2L) {
    aperm(array(p.score, size[c(2L, 1L, 3L)]), c(2L, 1L, 3L))
  } else {
    matrix(aperm(p.score, c(2L, 1L, 3L)), size[1L], size[2L])
  }
}

## The effect by the response methods "p.weight" and "tmle", in each draw of the
## expected outcomes 'mu.0' and 'mu.1' and of the propensity scores, over the
## 'rows' of the common support, or, where 'group.by' has the groups, those of
## each group. 'pars' are what the method was asked for, its fitPars. A row of
## population weight 0 is in no estimate, and the response of one that 'weights.rsp',
## the response fit's own weights, left out of that fit is read as missing.
## 'scoresEstimated' and 'resampled' are those of getPWeightEstimates, 'p.recorded',
## laid out as the scores, and 'n.threads' those of getTMLEEstimates. 'people' has how
## many people each row stands for.
estimatesByScore <- function(
  method,
  pars,
  y,
  trt,
  mu.0,
  mu.1,
  p.score,
  rows,
  weights,
  weights.rsp,
  estimand,
  group.by,
  scoresEstimated,
  resampled,
  p.recorded,
  n.threads,
  people
) {
  if (method == "tmle" && isFALSE(pars$posteriorOfTMLE)) {
    averaged <- function(x) {
      if (is.null(dim(x))) x else apply(x, length(dim(x)), mean)
    }
    p.score <- averaged(p.score)
    p.recorded <- lapply(p.recorded, averaged)
    mu.0 <- averaged(mu.0)
    mu.1 <- averaged(mu.1)
  }
  pars$posteriorOfTMLE <- NULL
  p.score <- scoresAsDraws(p.score, mu.1)
  p.recorded <- lapply(p.recorded, scoresAsDraws, mu.1)
  if (!is.null(weights)) {
    rows <- rows & weights > 0
  }
  y[weights.rsp <= 0] <- NA
  if (method == "tmle" && anyNA(y[rows]) && length(p.recorded) == 0L) {
    stop(
      "refit of a \"tmle\" fit made by an earlier version is not supported with missing responses; ",
      "call bartc again with the new common support rule instead",
      call. = FALSE
    )
  }
  ## the estimators have the rows first and then the draws, a chain after the
  ## other, as they are where the chains are combined: tmle::tmle draws on R's
  ## random numbers, so that their order is part of the answer
  ## whether tmle is handed weights that differ, in any of the sets of rows
  unequalInTMLE <- FALSE
  estimateOn <- function(at) {
    if (method == "tmle") {
      personWeights <- weightsOfPersons(weights[at], people[at])
      unequalInTMLE <<- unequalInTMLE || !is.null(personWeights)
    }
    given <- list(
      y[at],
      trt[at],
      weights[at],
      estimand,
      drawsByRow(mu.0, at),
      drawsByRow(mu.1, at),
      drawsByRow(p.score, at),
      people = people[at]
    )
    result <- if (method == "tmle") {
      p.recorded <- lapply(p.recorded, drawsByRow, at)
      do.call(
        getTMLEEstimates,
        c(given, pars, namedList(p.recorded, n.threads, personWeights))
      )
    } else {
      do.call(
        getPWeightEstimates,
        c(given, pars, namedList(scoresEstimated, resampled))
      )
    }
    if (length(dim(mu.0)) > 2L) {
      result <- array(
        result,
        c(dim(mu.0)[2:1], 2L),
        dimnames = list(NULL, NULL, c("est", "se"))
      )
      result <- aperm(result, c(2L, 1L, 3L))
    }
    result
  }

  ## Take this warning out once a tmle that weights the refit for att and atc is out.
  warnOfWeights <- function() {
    if (unequalInTMLE && estimand != "ate") {
      warning(
        "method.rsp = \"tmle\" can give a wrong \"",
        estimand,
        "\" under weights, most of all where they differ between the treated and the ",
        "controls: the package tmle (2.1.1) leaves them out of one step. ",
        "method.rsp = \"bart\" does not have this problem",
        call. = FALSE
      )
    }
  }
  if (is.null(group.by)) {
    stopIfNoWeight(weights[rows], trt[rows], estimand)
    result <- estimateOn(rows)
    warnOfWeights()
    return(result)
  }
  if (method == "tmle") {
    refuseGroupsOfOneArm(
      group.by[rows],
      trt[rows],
      weights[rows],
      estimand,
      !is.na(y[rows])
    )
  }
  est <- lapply(levels(group.by), function(level) {
    at <- group.by %in% level & rows
    if (!groupHasNoWeight(weights[at], trt[at], estimand)) estimateOn(at)
  })
  warnOfWeights()
  est <- fillEmptyGroups(est)
  names(est) <- levels(group.by)
  est
}

## What the call of the outcome, 'call', read in 'env', asks of the response method
## 'method': 'fitPars' is for the estimate, 'group.effects' says whether it is by
## group, and 'n.threads' is the count given for tmle, NULL where none was, which
## the fit keeps for refit(). 'seed.est' is where R's random numbers stood before
## tmle::tmle, which can draw from them: refit() gives the same estimates by it.
readScoreSettings <- function(method, call, env, group.effects, verbose) {
  setting <- function(name, default) getDotsArgument(call, name, env, default)
  pars <- list(
    yBounds = setting("yBounds", c(.005, .995)),
    p.scoreBounds = setting("p.scoreBounds", c(0.025, 0.975))
  )
  seed.est <- n.threads <- NULL
  if (method == "tmle") {
    pars$depsilon <- setting("depsilon", 0.001)
    pars$maxIter <- round(setting("maxIter", max(1000, 2 / pars$depsilon)), 0)
    pars$posteriorOfTMLE <- setting("posteriorOfTMLE", TRUE)
    n.threads <- checkedThreads(setting("n.threads", NULL))
    seed.est <- seedInUse()
    if (setting("verbose", verbose)) {
      cat("calculating TMLE adjustment\n")
    }
  }
  list(
    fitPars = pars,
    seed.est = seed.est,
    n.threads = n.threads,
    group.effects = setting("group.effects", group.effects)
  )
}

## The estimate of tmle::tmle, 'tmle', and its standard error, by its arguments of one
## draw, 'own', and those of all, 'shared'. Those of a draw have a value for each row,
## and 'persons' has the row of each person. tmle can fit the treatment mechanism again by
## cross-validation: where the draw has a 'seed' that goes by it and not by the draws
## before. This runs in the workers too, so it reads nothing else.
runTMLE <- function(own, tmle, shared, estimand, persons) {
  if (!is.null(own$seed)) {
    set.seed(own$seed, "Mersenne-Twister", "Inversion", "Rejection")
    own$seed <- NULL
  }
  own <- lapply(own, function(x) {
    if (is.null(dim(x))) x[persons] else x[persons, , drop = FALSE]
  })
  fit <- do.call(tmle, c(shared, own))
  result <- unlist(fit$estimates[[toupper(estimand)]][c("psi", "var.psi")])
  c(est = result[[1L]], se = sqrt(result[[2L]]))
}

## The weight that tmle is handed for each person of a row, NULL where all are
## equal. Equal weights are no weights, however large: tmle normalizes them to sum
## to the number of rows, which for a constant other than one is off by rounding,
## as is the quotient of weights that are the numbers of people times another.
weightsOfPersons <- function(weights, people) {
  weights <- (if (is.null(weights)) 1 else weights) / people
  if (diff(range(weights)) <= sqrt(.Machine$double.eps) * max(weights)) {
    return(NULL)
  }
  weights
}

## The estimates by "tmle", as getPWeightEstimates has them. A response that is missing
## has its row averaged over all the same, by tmle's own Delta and pDelta1: 'p.recorded'
## has the probability that it is recorded under control, 'ctl', and treatment, 'trt'.
## tmle is given a row for each of the 'people', a whole number, that a row stands for,
## who share its weight. With the numbers as weights it would take the row as one person
## in the standard error, and for att and atc also where it fits the scores again, which
## it does without weights. 'personWeights' is each person's weight (weightsOfPersons),
## which estimatesByScore has at hand already.
getTMLEEstimates <- function(
  y,
  z,
  weights,
  estimand,
  mu.hat.0,
  mu.hat.1,
  p.score,
  yBounds,
  p.scoreBounds,
  depsilon,
  maxIter,
  p.recorded = NULL,
  n.threads = 1L,
  people = rep_len(1, length(y)),
  personWeights = weightsOfPersons(weights, people)
) {
  persons <- rep(seq_along(y), round(people))

  isRecorded <- !is.na(y)
  tmle <- getTMLEFunction(!is.null(personWeights), !all(isRecorded))
  if (!is.null(tmle)) {
    shared <- list(
      Y = y[persons],
      A = z[persons],
      W = matrix(0, length(persons), 1L)
    )
    ## tmle before 2.0.0 has no obsWeights argument: name it only when there are weights.
    if (!is.null(personWeights)) {
      shared$obsWeights <- personWeights[persons]
    }
    ## The library for tmle's own refit of the treatment mechanism (the only
    ## SuperLearner fit that runs when Q and g1W are supplied) is named in every fit,
    ## so that the same people give one answer however they are written. tmle's default
    ## also has a dbarts learner, which dbarts refuses to fit under weights that are not
    ## 0 or 1, and which takes seconds a draw where a row is many people.
    shared$g.SL.library <- c("SL.glm", "SL.gam")
    ## Unless told otherwise tmle also estimates the ATT and ATC, which refits the
    ## treatment mechanism with SuperLearner and, once a draw's scores are skewed,
    ## is most of the time a draw takes - and a draw is taken for every posterior
    ## sample. Only an estimand of "att" or "atc" reads them; the ATE does not
    ## depend on them. A tmle without the argument is left alone.
    if (
      estimand == "ate" &&
        any(c("evalATT", "...") %in% names(formals(tmle)))
    ) {
      shared$evalATT <- FALSE
    }
    if (!all(isRecorded)) {
      shared$Delta <- as.numeric(isRecorded)[persons]
    }

    p.score <- boundValues(p.score, p.scoreBounds)
    ofDraw <- function(i, seed = NULL) {
      at <- function(x) if (is.null(dim(x))) x else x[, i]
      own <- list(
        Q = cbind(Q0W = at(mu.hat.0), Q1W = at(mu.hat.1)),
        g1W = at(p.score)
      )
      if (!all(isRecorded)) {
        ## tmle takes the log odds, which a draw of BART at 0 or 1 has none of
        own$pDelta1 <- boundValues(
          cbind(at(p.recorded$ctl), at(p.recorded$trt)),
          c(0, 1) + c(1, -1) * .Machine$double.eps
        )
      }
      own$seed <- seed
      own
    }
    if (is.null(dim(mu.hat.0))) {
      return(runTMLE(ofDraw(1L), tmle, shared, estimand, persons))
    }

    n.draws <- ncol(mu.hat.0)
    seeds <- sample.int(.Machine$integer.max, n.draws)
    n.threads <- min(n.threads, n.draws)
    result <- if (n.threads > 1L) {
      cluster <- makeCluster(n.threads)
      on.exit(stopCluster(cluster))
      tryCatch(
        parLapply(
          cluster,
          Map(ofDraw, seq_len(n.draws), seeds),
          runTMLE,
          tmle,
          shared,
          estimand,
          persons
        ),
        error = function(e) {
          stop("multithreaded tmle failed with error: ", conditionMessage(e))
        }
      )
    } else {
      withSeedKept(lapply(seq_len(n.draws), function(i) {
        runTMLE(ofDraw(i, seeds[i]), tmle, shared, estimand, persons)
      }))
    }
    return(t(vapply(result, identity, c(est = 0, se = 0))))
  }

  r <- range(y)
  r <- r + 0.1 * c(-abs(r[1L]), abs(r[2L]))
  y.st <- boundValues(y, r)
  mu.hat.0.st <- boundValues(mu.hat.0, r)
  mu.hat.1.st <- boundValues(mu.hat.1, r)
  r.st <- range(y.st)

  y.st <- (y.st - min(r.st)) / diff(r.st)
  mu.hat.0.st <- qlogis(boundValues(
    (mu.hat.0.st - min(r.st)) / diff(r.st),
    yBounds
  ))
  mu.hat.1.st <- qlogis(boundValues(
    (mu.hat.1.st - min(r.st)) / diff(r.st),
    yBounds
  ))

  ## one column for a set of means, as posteriorOfTMLE = FALSE passes
  mu.hat.0.samp <- as.matrix(mu.hat.0.st)
  mu.hat.1.samp <- as.matrix(mu.hat.1.st)

  p.score.samp <- boundValues(p.score, p.scoreBounds)

  getPWeightEstimate <- getTMLEPWeightFunction(estimand, numeric(), numeric())

  functions <- getTMLEFunctions(estimand)
  mu.hat.0.deriv <- functions$mu.hat.0.deriv
  mu.hat.1.deriv <- functions$mu.hat.1.deriv
  p.score.deriv <- functions$p.score.deriv
  getIC <- functions$getIC
  calcLoss <- functions$calcLoss

  result <- t(sapply(seq_len(ncol(mu.hat.0.samp)), function(i) {
    mu.hat.0 <- mu.hat.0.samp[, i]
    mu.hat.1 <- mu.hat.1.samp[, i]
    mu.hat <- mu.hat.1 * z + mu.hat.0 * (1 - z)

    p.score <- if (!is.null(dim(p.score.samp))) {
      p.score.samp[, i]
    } else {
      p.score.samp
    }
    p.score.st <- boundValues(p.score, p.scoreBounds)

    # nolint next: object_usage_linter. read by name in the glm formula
    H1W <- z / p.score.st
    # nolint next: object_usage_linter. read by name in the glm formula
    H0W <- (1 - z) / (1 - p.score.st)

    suppressWarnings(
      epsilon <- coef(glm(
        y.st ~ -1 + offset(mu.hat) + H0W + H1W,
        family = binomial
      ))
    )
    epsilon[is.na(epsilon)] <- 0

    mu.hat.0 <- plogis(mu.hat.0 + epsilon["H0W"] / (1 - p.score.st))
    mu.hat.1 <- plogis(mu.hat.1 + epsilon["H1W"] / p.score.st)

    icate <- mu.hat.1 - mu.hat.0
    mu.hat <- mu.hat.1 * z + mu.hat.0 * (1 - z)

    psi <- getPWeightEstimate(z, weights, icate, p.score)
    psi.prev <- psi

    a.weight <- z *
      mu.hat.1.deriv(z, weights, p.score) +
      (1 - z) * mu.hat.0.deriv(z, weights, p.score)
    ic.prev <- ic <- getIC(y.st, mu.hat, icate, psi, a.weight)

    if (mean(ic) > 0) {
      depsilon <- -depsilon
    }

    loss.prev <- Inf
    loss <- calcLoss(y.st, z, mu.hat, p.score, weights)
    if (is.nan(loss) || is.na(loss) || is.infinite(loss)) {
      return(c(psi, sd(ic) / sqrt(length(y.st))))
    }

    iter <- 0L
    while (loss.prev > loss && iter < maxIter) {
      p.score.prev <- p.score
      p.score <- boundValues(
        plogis(
          qlogis(p.score.prev) -
            depsilon * p.score.deriv(z, weights, p.score.prev, icate, psi.prev)
        ),
        p.scoreBounds
      )

      mu.hat.0.prev <- mu.hat.0
      mu.hat.1.prev <- mu.hat.1
      mu.hat.0 <- boundValues(
        plogis(
          qlogis(mu.hat.0.prev) -
            depsilon * mu.hat.0.deriv(z, weights, p.score.prev)
        ),
        yBounds
      )
      mu.hat.1 <- boundValues(
        plogis(
          qlogis(mu.hat.1.prev) -
            depsilon * mu.hat.1.deriv(z, weights, p.score.prev)
        ),
        yBounds
      )
      icate <- mu.hat.1 - mu.hat.0
      mu.hat <- mu.hat.1 * z + mu.hat.0 * (1 - z)

      psi.prev <- psi
      psi <- getPWeightEstimate(z, weights, icate, p.score)

      loss.prev <- loss
      loss <- calcLoss(y.st, z, mu.hat, p.score, weights)

      ic.prev <- ic
      ic <- getIC(y.st, mu.hat, icate, psi, a.weight)

      if (is.nan(loss) || is.infinite(loss) || is.na(loss)) {
        loss <- Inf
      }

      iter <- iter + 1L
    }

    if (is.infinite(loss) || loss.prev < loss) {
      c(psi.prev, sd(ic.prev) / sqrt(length(y.st)))
    } else {
      c(psi, sd(ic) / sqrt(length(y.st)))
    }
  }))

  result <- result * (max(r.st) - min(r.st))
  colnames(result) <- c("est", "se")

  if (is.null(dim(mu.hat.0))) result[1L, ] else result
}

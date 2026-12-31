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
    binary = dataAreZeroOne(responseData),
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
  resampled = FALSE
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

  se <- sqrt(averageVariance(icate, sampled))
  if (resampled) {
    average <- function(rowWeights) {
      colSums(rowWeights * icate) / colSums(rowWeights)
    }
    psi <- psi + average(sampled * rexp(length(sampled))) - average(sampled)
    psi[is.na(se)] <- NA_real_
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
## weight 0 takes no part: one of population weight 0 is in no estimate, and the
## response of one that 'weights.rsp', the response fit's own weights, left out of
## that fit is read as missing. 'scoresEstimated' and 'resampled' are those of
## getPWeightEstimates.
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
  group.by = NULL,
  scoresEstimated = FALSE,
  resampled = FALSE
) {
  ## this frame goes to the workers of tmle, and an argument not yet evaluated
  ## would take the caller's, with the whole fit, along
  force(scoresEstimated)
  force(resampled)
  if (method == "tmle" && isFALSE(pars$posteriorOfTMLE)) {
    averaged <- function(x) {
      if (is.null(dim(x))) x else apply(x, length(dim(x)), mean)
    }
    p.score <- averaged(p.score)
    mu.0 <- averaged(mu.0)
    mu.1 <- averaged(mu.1)
  }
  pars$posteriorOfTMLE <- NULL
  p.score <- scoresAsDraws(p.score, mu.1)
  if (!is.null(weights)) {
    rows <- rows & weights > 0
  }
  y[weights.rsp <= 0] <- NA
  if (method == "tmle") {
    rows <- rows & !is.na(y)
  }
  ## the estimators have the rows first and then the draws, a chain after the
  ## other, as they are where the chains are combined: tmle::tmle draws on R's
  ## random numbers, so that their order is part of the answer
  byRow <- function(x, at) {
    x <- onRows(x, at)
    if (length(dim(x)) > 2L) {
      matrix(aperm(x, c(3L, 2L, 1L)), dim(x)[3L])
    } else if (!is.null(dim(x))) {
      t(x)
    } else {
      x
    }
  }
  estimateOn <- function(at) {
    given <- list(
      y[at],
      trt[at],
      weights[at],
      estimand,
      byRow(mu.0, at),
      byRow(mu.1, at),
      byRow(p.score, at)
    )
    result <- if (method == "tmle") {
      do.call(getTMLEEstimates, c(given, pars))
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

  if (is.null(group.by)) {
    stopIfNoWeight(weights[rows], trt[rows], estimand)
    return(estimateOn(rows))
  }
  if (method == "tmle") {
    refuseGroupsOfOneArm(group.by[rows], trt[rows], weights[rows], estimand)
  }
  est <- lapply(levels(group.by), function(level) {
    at <- group.by %in% level & rows
    if (!groupHasNoWeight(weights[at], trt[at], estimand)) estimateOn(at)
  })
  est <- fillEmptyGroups(est)
  names(est) <- levels(group.by)
  est
}

## The effect by the response method 'method' from the fit 'of' an outcome, with
## the settings of 'call', read in 'env', and what they were, as 'fitPars', by the
## groups 'group.by' where the call asks for these. 'seed.est' is where R's random
## numbers stood before tmle::tmle, which can draw from them: with it and the count
## of threads, one of the settings, refit() gives the same estimates.
adjustedEstimates <- function(
  method,
  of,
  call,
  env,
  p.score,
  method.trt,
  weights,
  weights.rsp,
  estimand,
  group.by,
  group.effects,
  verbose
) {
  setting <- function(name, default) getDotsArgument(call, name, env, default)
  pars <- list(
    yBounds = setting("yBounds", c(.005, .995)),
    p.scoreBounds = setting("p.scoreBounds", c(0.025, 0.975))
  )
  seed.est <- NULL
  if (method == "tmle") {
    pars$depsilon <- setting("depsilon", 0.001)
    pars$maxIter <- round(setting("maxIter", max(1000, 2 / pars$depsilon)), 0)
    pars$posteriorOfTMLE <- setting("posteriorOfTMLE", TRUE)
    pars$n.threads <- if (pars$posteriorOfTMLE) {
      setting("n.threads", dbarts::guessNumCores())
    } else {
      1L
    }
    if (!exists(".Random.seed", .GlobalEnv)) {
      runif(1L)
    }
    seed.est <- .GlobalEnv$.Random.seed
    if (setting("verbose", verbose)) {
      cat("calculating TMLE adjustment\n")
    }
  }
  if (!setting("group.effects", group.effects)) {
    group.by <- NULL
  }
  est <- estimatesByScore(
    method,
    pars,
    ## the estimates, the treatment and the scores run over every row
    responseOnRows(of$fit, of$data, of$missingRows),
    of$trt,
    mu.0 = bcfObsCfToTrtCtl(of$mu.hat.cf, of$mu.hat.obs, of$trt),
    mu.1 = bcfObsCfToTrtCtl(of$mu.hat.obs, of$mu.hat.cf, of$trt),
    p.score,
    rows = of$commonSup.sub,
    weights,
    weights.rsp,
    estimand,
    group.by,
    scoresAreEstimated(p.score, method.trt)
  )
  list(est = est, fitPars = pars, seed.est = seed.est)
}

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
  n.threads = 1L
) {
  ## equal weights are no weights, however large: tmle normalizes them to sum to
  ## the number of rows, which for a constant other than one is off by rounding
  if (!is.null(weights) && all(weights == weights[1L])) {
    weights <- NULL
  }

  tmle <- getTMLEFunction(!is.null(weights))
  ## tmle before 2.0.0 has no obsWeights argument: name it only when there are weights.
  ## With weights, also name the library for tmle's own refit of the treatment mechanism
  ## (the only SuperLearner fit that runs when Q and g1W are supplied): its default
  ## includes a dbarts learner, which dbarts refuses to fit under weights that are not 0 or 1.
  if (!is.null(tmle) && !is.null(weights)) {
    tmlePackage <- tmle
    tmle <- function(...) {
      tmlePackage(
        ...,
        obsWeights = weights,
        g.SL.library = c("SL.glm", "SL.gam")
      )
    }
  }

  ## Unless told otherwise tmle also estimates the ATT and ATC, which refits the
  ## treatment mechanism with SuperLearner and, once a draw's scores are skewed,
  ## is most of the time a draw takes - and a draw is taken for every posterior
  ## sample. Only an estimand of "att" or "atc" reads them; the ATE does not
  ## depend on them. A tmle without the argument is left alone.
  if (
    !is.null(tmle) &&
      estimand == "ate" &&
      any(c("evalATT", "...") %in% names(formals(tmle)))
  ) {
    tmleWithATT <- tmle
    tmle <- function(...) tmleWithATT(..., evalATT = FALSE)
  }

  if (!is.null(tmle)) {
    if (is.null(dim(mu.hat.0))) {
      result <- tmle(
        Y = y,
        A = z,
        W = matrix(0, length(y), 1L),
        Q = cbind(Q0W = mu.hat.0, Q1W = mu.hat.1),
        g1W = p.score
      )
      result <- unlist(result$estimates[[switch(
        estimand,
        ate = "ATE",
        att = "ATT",
        atc = "ATC"
      )]][c("psi", "var.psi")])
      names(result) <- c("est", "se")
      result["se"] <- sqrt(result["se"])
      result
    } else {
      p.score <- boundValues(p.score, p.scoreBounds)
      W <- matrix(0, length(y), 1L)
      Q <- aperm(
        array(
          c(mu.hat.0, mu.hat.1),
          c(length(y), ncol(mu.hat.0), 2L),
          dimnames = list(NULL, NULL, c("Q0W", "Q1W"))
        ),
        c(1L, 3L, 2L)
      )

      if (n.threads == 1L) {
        result <- t(sapply(seq_len(dim(Q)[3L]), function(i) {
          res <- tmle(
            Y = y,
            A = z,
            W = W,
            Q = Q[,, i],
            g1W = if (!is.null(dim(p.score))) p.score[, i] else p.score
          )
          unlist(res$estimates[[switch(
            estimand,
            ate = "ATE",
            att = "ATT",
            atc = "ATC"
          )]][c("psi", "var.psi")])
        }))
      } else {
        cluster <- makeCluster(n.threads)
        on.exit(stopCluster(cluster))
        ## drawn here, not inside clusterSetRNGStream, which evaluates its seed after saving the stream it restores
        workerSeed <- sample.int(.Machine$integer.max, 1L)
        clusterSetRNGStream(cluster, workerSeed)

        clusterExport(
          cluster,
          c("y", "z", "W", "weights", "estimand"),
          sys.frame(sys.nframe())
        )

        numSamples <- dim(Q)[3L]
        numSamplesPerThread <- numSamples %/%
          n.threads +
          if (numSamples %% n.threads != 0L) 1L else 0L
        numFullThreads <- n.threads +
          numSamples -
          numSamplesPerThread * n.threads

        data.list <- lapply(seq_len(n.threads), function(i) {
          start <- 1L +
            if (i <= numFullThreads) {
              (i - 1L) * numSamplesPerThread
            } else {
              numFullThreads *
                numSamplesPerThread +
                (i - numFullThreads - 1L) * (numSamplesPerThread - 1L)
            }
          ind <- seq.int(
            start,
            length.out = numSamplesPerThread -
              if (i <= numFullThreads) 0L else 1L
          )
          list(
            Q = Q[,, ind, drop = FALSE],
            p.score = if (!is.null(dim(p.score))) {
              p.score[, ind, drop = FALSE]
            } else {
              p.score
            }
          )
        })

        tryResult <- tryCatch(
          results.list <- clusterApply(cluster, data.list, function(x) {
            Q <- x$Q
            p.score <- x$p.score
            sapply(seq_len(dim(Q)[3L]), function(i) {
              res <- tmle(
                Y = y,
                A = z,
                W = W,
                Q = Q[,, i],
                g1W = if (!is.null(dim(p.score))) p.score[, i] else p.score
              )
              unlist(res$estimates[[switch(
                estimand,
                ate = "ATE",
                att = "ATT",
                atc = "ATC"
              )]][c("psi", "var.psi")])
            })
          }),
          error = function(x) x
        )

        if (inherits(tryResult, "error")) {
          stop("multithreaded tmle failed with error: ", tryResult$message)
        }

        result <- t(matrix(unlist(results.list), 2L, numSamples))
      }
      result[, 2L] <- sqrt(result[, 2L])
      colnames(result) <- c("est", "se")
    }
    return(result)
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

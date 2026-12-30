## Bayesian causal forest.
##
## bcf() and the internal fitOutcomeBCF (R/responseFit.R) are two front
## doors over one engine-facing core, fitBCF, which is the only place in the
## package that touches a dbarts multi-forest sampler. It builds the treatment
## basis, installs the two column masks, drives the sampler with four calls and
## packages the per-draw channels as an object of class 'bartBCF'.
##
## The prognostic forest mu splits on the confounders and the propensity score;
## the treatment forest tau splits on the moderators only and reaches the model
## through a basis of the treatment as a two-level factor, one indicator column
## per arm, whose amplitudes (b.0, b.1) are what make the counterfactual free.
## No test surface is involved -- a multi-forest sampler refuses one at
## creation -- so the counterfactual is recovered by swapping the amplitude the
## treatment forest is multiplied by. Where a column is worked out from the
## treatment both forests differ as well, and the saved trees are read again.

## The forest-indexed containers are keyed by these names, in the engine's own
## order: the prognostic forest first, the treatment forest second.
bcfForestNames <- c("mu", "tau")

## Normalize a subset to positive integer positions. All four kinds reach the
## bart path, but the treatment arrives as a bare vector carrying no row names;
## a character subset has to be resolved against the frame it addresses before
## it can index that vector.
normalizeBCFSubset <- function(subset, n, rowNames) {
  if (is.null(subset)) {
    return(seq_len(n))
  }

  ## a missing value in a logical subset drops its row, as a model frame does
  if (is.logical(subset)) {
    return(unname(which(subset)))
  }

  if (is.character(subset)) {
    if (is.null(rowNames)) {
      stop("character 'subset' requires data with row names to match against")
    }
    matched <- match(subset, rowNames)
    if (anyNA(matched)) {
      stop(
        "'subset' names rows not present in the data: ",
        paste0(subset[is.na(matched)], collapse = ", ")
      )
    }
    return(matched)
  }

  ## a missing value in a numeric subset drops its row too, as lm's does; mixed
  ## with negative positions it is left to R's own refusal
  subset <- as.integer(subset)
  if (any(subset < 0L, na.rm = TRUE)) {
    seq_len(n)[subset]
  } else {
    subset[!is.na(subset)]
  }
}

## dbarts' run channels are predictor/observation-major with the chain last; the
## rest of bartCause is chain-major with the observation last, and drops the
## chain margin at one chain. This is dbarts:::convertSamplesFromDbartsToBart's
## uncombined branch, which is not exported.
convertBCFSamples <- function(x) {
  if (length(dim(x)) > 2L) aperm(x, c(3L, 2L, 1L)) else t(x)
}

## One forest's slab of the run's forestFits channel, n.obs x n.forests x
## n.samples x n.chains, or n.obs x n.forests x n.samples at one chain.
sliceBCFForest <- function(x, index) {
  if (length(dim(x)) > 3L) x[, index, , ] else x[, index, ]
}

## One row of the run's glue channel, sum(q) x n.samples x n.chains, or
## sum(q) x n.samples at one chain. Row 1 is the prognostic forest's a, rows 2
## and 3 the treatment forest's (b.0, b.1).
sliceBCFGlue <- function(x, index) {
  if (length(dim(x)) > 2L) x[index, , ] else x[index, ]
}

## sigma arrives as n.samples x n.chains, or as a plain vector at one chain.
## It is stored as an [n.chains, n.samples] matrix at every chain count: both
## bartCause readers of a flat sigma try to un-flatten it themselves, and a
## matrix means neither reshape fires.
asBCFSigmaMatrix <- function(x, n.chains) {
  if (is.null(dim(x))) matrix(x, nrow = n.chains) else t(x)
}

## mu under a fixed treatment condition: the observed surface where the
## condition matches the observed treatment and the counterfactual where it does
## not. The array form of the same helper extract.bartcFit builds locally.
bcfObsCfToTrtCtl <- function(obs, cf, trt) {
  if (length(dim(obs)) > 2L) {
    aperm(
      aperm(obs, c(3L, 1L, 2L)) * trt + aperm(cf, c(3L, 1L, 2L)) * (1 - trt),
      c(2L, 3L, 1L)
    )
  } else {
    t(t(obs) * trt + t(cf) * (1 - trt))
  }
}

## (b.1 - b.0), one value per (chain, sample). The packaged glue is chain-major
## with the amplitude last, so as.vector() of this is exactly the leading-margin
## layout of the [n.chains, n.samples, n.obs] surfaces it multiplies.
bcfGlueDifference <- function(glue) {
  if (length(dim(glue)) > 2L) {
    glue[,, "b.1"] - glue[,, "b.0"]
  } else {
    glue[, "b.1"] - glue[, "b.0"]
  }
}

## bcf sets its forests' prior size with sd.control and sd.moderate and has no
## k; one written reaches nothing, so it is refused by name, from the call
## as matched, which reads no value
refuseKForBCF <- function(argNames) {
  if ("k" %in% argNames) {
    stop(
      "'k' is not an argument of bcf: bcf sets its forests' prior size with sd.control and sd.moderate",
      call. = FALSE
    )
  }
}

## A flag as dbarts reads one: NULL is not stated, 'ifNull', and what as.logical()
## makes TRUE or FALSE is taken
readFlag <- function(value, name, ifNull) {
  if (is.null(value)) {
    return(ifNull)
  }
  flag <- suppressWarnings(as.logical(value))
  if (length(flag) != 1L || is.na(flag)) {
    stop("'", name, "' must be TRUE or FALSE")
  }
  flag
}

## The fit of 'model', whose settings are read in 'priorEnv'
fitBCF <- function(
  model,
  priorEnv,
  moderators = NULL,
  n.trees = 200L,
  base = 0.95,
  power = 2.0,
  n.trees.treatment = 50L,
  treatment.base = 0.25,
  treatment.power = 3,
  sd.control = NULL,
  sd.moderate = NULL,
  update.a = TRUE,
  update.b = TRUE,
  mu.interactions = NULL,
  tau.interactions = NULL,
  tau.blocks = NULL,
  n.samples = 500L,
  n.burn = 500L,
  n.chains = 4L,
  n.threads = min(dbarts::guessNumCores(), n.chains),
  combineChains = TRUE,
  verbose = TRUE,
  seed = NULL,
  call = NULL,
  ...,
  keepTrees = FALSE,
  keepSampler = FALSE
) {
  n.samples <- coerceOrError(n.samples, "integer")[1L]
  n.burn <- coerceOrError(n.burn, "integer")[1L]
  n.chains <- coerceOrError(n.chains, "integer")[1L]
  n.threads <- coerceOrError(n.threads, "integer")[1L]
  keepTrees <- readFlag(keepTrees, "keepTrees", FALSE)

  subset <- model$rows
  treatmentName <- model$treatment
  p.scoreName <- model$p.score
  ## the whole of the treatment, which the basis is built from before a subset
  z <- as.numeric(model$data[[treatmentName]])

  ## the basis is built from the FULL-LENGTH treatment and handed to the
  ## treatment forest at that length: dbarts cuts it by the data object's rows,
  ## and one arriving already at the kept-row count is refused. It is a factor
  ## of levels 0 and 1, in that order, which dbarts reads as the two indicator
  ## columns (1 - z, z): the order the run's glue channel stacks (a, b.0, b.1)
  ## in
  basis <- factor(z, levels = c(0, 1))

  ## refuse a missing response ahead of dbarts, whose own refusal names the
  ## symptom rather than the reason
  if (any(model$missingRows)) {
    stop(
      "a Bayesian causal forest cannot be fit with missing response values; recovering them ",
      "rides a counterfactual test surface, which a multi-forest sampler refuses at creation, ",
      "so drop the incomplete rows"
    )
  }
  extraArgs <- list(...)
  dataCall <- modelCall(model, quote(dbarts::dbartsData))
  dataCall$keep.data <- FALSE
  dataCall$factors <- extraArgs[["factors"]]
  responseData <- eval(dataCall, model$env)
  n.obs <- nrow(responseData@x)

  ## the moderator exclusion. The treatment reaches the model through the
  ## treatment forest's basis, so a prognostic forest free to split on it could
  ## absorb the effect; the propensity score belongs to the prognostic forest
  ## alone. The score's name is the one the caller resolved, never re-derived
  ## from the design.
  designNames <- colnames(responseData@x)
  if (treatmentName %not_in% designNames) {
    stop(
      "the treatment column '",
      treatmentName,
      "' is not among the design columns (",
      paste0(designNames, collapse = ", "),
      "); a treatment the prognostic forest cannot be masked out of would absorb the effect"
    )
  }
  if (!is.null(p.scoreName) && p.scoreName %not_in% designNames) {
    stop(
      "the propensity score column '",
      p.scoreName,
      "' is not among the design columns (",
      paste0(designNames, collapse = ", "),
      "); it has to be maskable by name to be kept out of the treatment forest"
    )
  }
  muVars <- setdiff(designNames, treatmentName)
  tauVars <- setdiff(designNames, c(treatmentName, p.scoreName))
  if (!is.null(moderators)) {
    if (!is.character(moderators)) {
      stop("'moderators' must be a character vector of predictor names")
    }
    unknownModerators <- setdiff(moderators, designNames)
    if (length(unknownModerators) > 0L) {
      stop(
        "'moderators' names columns not in the design: ",
        paste0(unknownModerators, collapse = ", ")
      )
    }
    excludedModerators <- intersect(moderators, c(treatmentName, p.scoreName))
    if (length(excludedModerators) > 0L) {
      stop(
        "'moderators' cannot include ",
        paste0("'", excludedModerators, "'", collapse = " or "),
        ": the treatment enters the treatment forest through its basis and the propensity ",
        "score is a prognostic-forest column, so neither is available to split on"
      )
    }
    tauVars <- moderators
  }

  ## the sampler: four calls, mirroring bart's standard path. Every per-draw
  ## channel arrives batched from the second run, so there is no per-sweep loop
  if (!is.null(seed)) {
    seed <- coerceOrError(seed, "integer")[1L]
  }
  ## the cut count and rule are the data's: they ride the sampler call below,
  ## not the control, where they are deprecated
  controlFormals <- setdiff(
    names(formals(dbarts::dbartsControl)),
    c("n.cuts", "useQuantiles")
  )
  ## the other treatment's rows are read off the saved trees where the forests
  ## differ there
  readsTreatment <- !is.null(model$other)
  controlArgs <- list(
    keepTrees = keepTrees || readsTreatment,
    n.chains = n.chains,
    n.threads = n.threads,
    n.burn = n.burn,
    n.samples = n.samples,
    verbose = as.logical(verbose)[1L],
    updateState = FALSE,
    seed = seed
  )
  extraControl <- extraArgs[
    names(extraArgs) %in%
      controlFormals &
      names(extraArgs) %not_in% names(controlArgs)
  ]
  control <- do.call(dbarts::dbartsControl, c(controlArgs, extraControl))

  samplerEnv <- new.env(parent = priorEnv)
  samplerEnv[["responseData"]] <- responseData
  samplerEnv[["control"]] <- control
  samplerEnv[["bcf.basis"]] <- basis

  ## interactions/blocks are dbarts's forest vocabulary, unexported: bcf()
  ## passed the unevaluated expression on (matchedCall$mu.interactions etc.,
  ## below), and do.call(..., quote = TRUE) forwarded it here as a language
  ## VALUE rather than code to run - forcing 'mu.interactions'/
  ## 'tau.interactions'/'tau.blocks' normally just unwraps that value, it does
  ## not evaluate the interactions()/blocks() call inside it. Splice that
  ## value, still unevaluated, into a 'forest(...)' call built the same way
  ## treePrior is above; the whole forests expression is then handed to
  ## dbarts unevaluated, and dbarts resolves 'forest'/'interactions'/'blocks'
  ## by bare name wherever they fall in it, in samplerEnv's chain (priorEnv) to the
  ## caller of bcf() - including a '..N' left by a forwarding wrapper, which
  ## is dbarts's own recovery to make, not a bare eval here.
  update.a <- readFlag(update.a, "update.a", TRUE)
  update.b <- readFlag(update.b, "update.b", TRUE)
  ## the unit of the link when the family the sampler takes is a binary one
  ## (probit 1, logistic pi / sqrt(3), the latent's standard deviation), and NA
  ## otherwise; read from the family handed over where there is one and
  ## otherwise from the rule that names it below: a 0/1 response is probit
  isZeroOne <- dataAreZeroOne(responseData)
  if (isZeroOne && is.null(extraArgs[["family"]])) {
    refuseOtherThanZeroOne(responseData@y)
  }
  linkUnit <- local({
    probit <- 1
    logistic <- pi / sqrt(3)
    family <- extraArgs[["family"]]
    if (is.function(family)) {
      family <- family()
    }
    if (
      is.null(family) || (is.character(family) && identical(family[1L], "auto"))
    ) {
      return(if (isZeroOne) probit else NA_real_)
    }
    if (inherits(family, "family")) {
      if (!family$family %in% c("binomial", "quasibinomial")) {
        return(NA_real_)
      }
      return(
        if (identical(as.character(family$link)[1L], "probit")) {
          probit
        } else {
          logistic
        }
      )
    }
    if (inherits(family, "dbartsFamily")) {
      family <- family@token
    }
    if (!is.character(family) || length(family) == 0L) {
      return(NA_real_)
    }
    match <- pmatch(
      family[1L],
      c("probit", "logistic", "binomial", "quasibinomial")
    )
    if (is.na(match)) {
      NA_real_
    } else if (match == 1L) {
      probit
    } else {
      logistic
    }
  })
  binaryResponse <- !is.na(linkUnit)
  ## bcf states the prior of its prognostic forest, since dbarts's default for
  ## a forest with no basis, held at the fitting function's leaf prior, is not
  ## it: drawn (update.a), sd on the trees and amplitude student(1), a
  ## multiplier with median size 1; held, the same size. That size is bcf's: one
  ## unit of the link under a binary family, and under gaussian 2 sd(y), y less
  ## its offset, as dbarts takes its own scale, over the rows handed to dbarts
  ## with a positive weight
  if (is.null(sd.control)) {
    if (binaryResponse) {
      sd.control <- linkUnit
    } else {
      rowsIn <- if (length(responseData@weights) > 0L) {
        responseData@weights > 0
      } else {
        TRUE
      }
      y <- responseData@y
      hasOffset <- length(responseData@offset) > 0L
      if (hasOffset) {
        y <- y - responseData@offset
      }
      sd.control <- 2 * stats::sd(y[rowsIn])
      if (hasOffset && !(is.finite(sd.control) && sd.control > 0)) {
        stop(
          "the response less its offset has no finite, positive standard deviation to set 'sd.control' from; ",
          "check the offset, or give 'sd.control'",
          call. = FALSE
        )
      }
    }
  }
  muForestCall <- call(
    "forest",
    vars = muVars,
    n.trees = coerceOrError(n.trees, "integer")[1L],
    sd = sd.control,
    amplitude = if (update.a) quote(student(1)) else quote(fixed()),
    interactions = mu.interactions
  )
  tauForestCall <- call(
    "forest",
    vars = tauVars,
    n.trees = coerceOrError(n.trees.treatment, "integer")[1L],
    base = treatment.base,
    power = treatment.power,
    sd = sd.moderate,
    amplitude = if (update.b) NULL else quote(fixed()),
    interactions = tau.interactions,
    blocks = tau.blocks,
    basis = quote(bcf.basis)
  )

  samplerCall <- quote(dbarts::dbarts(
    responseData,
    control = control,
    forests = forests
  ))
  samplerCall[["forests"]] <- call("list", muForestCall, tauForestCall)
  samplerCall$power <- power
  samplerCall$base <- base
  ## what the data were made with, and what they leave out
  ofData <- c("factors", "test")
  samplerFormals <- setdiff(names(formals(dbarts::dbarts)), ofData)
  if (!is.null(extraArgs[["n.cuts"]])) {
    extraArgs[["n.cuts"]] <- cutsWithAddedColumns(
      extraArgs[["n.cuts"]],
      colnames(responseData@x),
      c(treatmentName, p.scoreName)
    )
  }
  for (argName in names(extraArgs)[
    names(extraArgs) %in%
      samplerFormals &
      names(extraArgs) %not_in% names(samplerCall)
  ]) {
    samplerEnv[[paste0("bcf.arg.", argName)]] <- extraArgs[[argName]]
    samplerCall[[argName]] <- as.symbol(paste0("bcf.arg.", argName))
  }

  extraNames <- names(extraArgs)[names(extraArgs) != ""]
  droppedArgs <- setdiff(extraNames, c(controlFormals, samplerFormals, ofData))
  notUsed <- structure(
    rep.int(
      "not an argument of dbarts::dbarts or dbartsControl",
      length(droppedArgs)
    ),
    names = droppedArgs
  )
  notUsed[intersect("test", extraNames)] <- testUnused
  warnArgumentsNotUsed(notUsed)

  ## the family is named rather than left to dbarts's "auto", which announces
  ## its choice; the rule is auto's own: a 0/1 response is probit
  if ("family" %not_in% names(samplerCall)) {
    samplerCall$family <- if (isZeroOne) "probit" else "gaussian"
  }

  sampler <- eval(samplerCall, envir = samplerEnv)

  ## the response transform, read before the sampler can go out of scope; the
  ## reader reports NA where the chains disagree on it
  calibration <- sampler$getLeafPrior(1L)
  response.scale <- calibration$response.scale
  response.shift <- calibration$response.shift
  if (is.na(response.scale) || is.na(response.shift)) {
    stop(
      "chains disagree on the response transform; the counterfactual identity needs one linear map"
    )
  }

  family <- sampler$model@family
  responseIsBinary <- family %in% c("probit", "logistic")

  sampler$sampleTreesFromPrior(updateState = FALSE)
  ## run(0L, 0L) returns NULL rather than an empty set of channels, so a
  ## zero-burn fit skips the burn run outright
  burn <- if (n.burn > 0L) {
    sampler$run(0L, n.burn, updateState = FALSE)
  } else {
    NULL
  }
  samples <- sampler$run(0L, n.samples, updateState = FALSE)

  trt <- as.vector(responseData@x[, treatmentName])

  ## the counterfactual is a swap of the amplitude the treatment forest is
  ## multiplied by; the response shift cancels out of the difference, and so
  ## does the offset but for what it adds under treatment, 'offset.effect', so
  ## only the scale survives:
  ##   mu.hat.cf = train + response.scale * (b_{1-z} - b_z) * tau
  ## and b_{1-z} - b_z is (1 - 2z) * (b.1 - b.0)
  tau.internal <- sliceBCFForest(samples$forestFits, 2L)
  b.0 <- sliceBCFGlue(samples$glue, 2L)
  b.1 <- sliceBCFGlue(samples$glue, 3L)
  mu.hat.obs <- samples$train
  if (!readsTreatment) {
    mu.hat.cf <- mu.hat.obs +
      response.scale * outer(1 - 2 * trt, b.1 - b.0) * tau.internal
  } else {
    ## the columns that are worked out from the treatment have other values
    ## there, and with them both forests
    mu.internal <- sliceBCFForest(samples$forestFits, 1L)
    others <- sampler$predictForests(model$other[subset, , drop = FALSE])
    a <- rep(sliceBCFGlue(samples$glue, 1L), each = n.obs)
    b.is <- outer(1 - trt, b.0) + outer(trt, b.1)
    b.other <- outer(1 - trt, b.1) + outer(trt, b.0)
    mu.hat.cf <- mu.hat.obs +
      response.scale *
        (a *
          (sliceBCFForest(others, 1L) - mu.internal) +
          b.other * sliceBCFForest(others, 2L) -
          b.is * tau.internal)
  }
  offset.effect <- offsetEffect(model$offset$is, model$offset$other, z)[subset]
  if (!is.null(offset.effect)) {
    mu.hat.cf <- mu.hat.cf + (1 - 2 * trt) * offset.effect
  }
  icate <- if (readsTreatment) (1 - 2 * trt) * (mu.hat.cf - mu.hat.obs)

  ## for a binary response the combination is on the latent scale, so the link
  ## is applied LAST and to both surfaces
  if (responseIsBinary) {
    link <- if (family == "logistic") plogis else pnorm
    mu.hat.obs <- link(mu.hat.obs)
    mu.hat.cf <- link(mu.hat.cf)
  }

  forestFits <- lapply(seq_along(bcfForestNames), function(index) {
    convertBCFSamples(sliceBCFForest(samples$forestFits, index))
  })
  names(forestFits) <- bcfForestNames

  varcount <- lapply(seq_along(bcfForestNames), function(index) {
    counts <- convertBCFSamples(sliceBCFForest(samples$varcount, index))
    dimnames(counts) <- c(
      rep(list(NULL), length(dim(counts)) - 1L),
      list(designNames)
    )
    counts
  })
  names(varcount) <- bcfForestNames

  glue <- convertBCFSamples(samples$glue)
  dimnames(glue) <- c(
    rep(list(NULL), length(dim(glue)) - 1L),
    list(c("a", "b.0", "b.1"))
  )

  result <- namedList(
    forests = forestFits,
    glue,
    mu.hat.obs = convertBCFSamples(mu.hat.obs),
    mu.hat.cf = convertBCFSamples(mu.hat.cf),
    varcount,
    y = responseData@y,
    trt,
    name.trt = treatmentName,
    name.p.score = p.scoreName,
    family,
    response.scale,
    response.shift,
    n.trees = c(
      mu = coerceOrError(n.trees, "integer")[1L],
      tau = coerceOrError(n.trees.treatment, "integer")[1L]
    ),
    n.chains = n.chains,
    n.samples = n.samples,
    n.burn = n.burn,
    n.obs = n.obs,
    combineChains = as.logical(combineChains)[1L],
    data = responseData,
    call = call
  )

  ## a binary fit has no residual standard deviation: run() reports 1s, and
  ## bartCause keys "is this model binary?" on the element's absence
  if (!responseIsBinary) {
    result$sigma <- asBCFSigmaMatrix(samples$sigma, n.chains)
    result$first.sigma <-
      if (is.null(burn)) {
        matrix(numeric(0L), n.chains, 0L)
      } else {
        asBCFSigmaMatrix(burn$sigma, n.chains)
      }
  }

  ## as dbarts's bart records it: present only where gaussian weights count
  ## identical rows, the predictive draws reading it
  if (
    identical(sampler$model@weights.type, "frequency") &&
      identical(family, "gaussian")
  ) {
    result$weights.type <- "frequency"
  }

  if (!is.null(offset.effect)) {
    result$offset.effect <- offset.effect
  }
  if (readsTreatment) {
    result$icate <- convertBCFSamples(icate)
  }

  ## the state is stored so that a fit saved with its trees predicts when it is
  ## read back
  if (keepSampler || keepTrees) {
    if (control@keepTrees) {
      sampler$storeState()
    }
    result$fit <- sampler
  }

  class(result) <- "bartBCF"
  result
}

bcf <- function(
  formula,
  data,
  subset,
  weights,
  offset,
  treatment,
  moderators = NULL,
  p.score = NULL,
  n.trees = 200L,
  base = 0.95,
  power = 2.0,
  n.trees.treatment = 50L,
  treatment.base = 0.25,
  treatment.power = 3,
  sd.control = NULL,
  sd.moderate = NULL,
  update.a = TRUE,
  update.b = TRUE,
  mu.interactions = NULL,
  tau.interactions = NULL,
  tau.blocks = NULL,
  n.samples = 500L,
  n.burn = 500L,
  n.chains = 4L,
  n.threads = min(dbarts::guessNumCores(), n.chains),
  combineChains = TRUE,
  verbose = TRUE,
  seed = NULL,
  ...,
  keepTrees = FALSE,
  keepSampler = keepTrees
) {
  matchedCall <- match.call()
  sysCall <- sys.call()
  env <- parent.frame()

  refuseKForBCF(names(matchedCall))
  if (!is.null(matchedCall[["treatment.split.prob"]])) {
    refuseSplitProbForBCF()
  }
  seed <- resolveSeedNA(seed, "bcf")
  ## where the cores cannot be counted the default is NA, which dbarts takes
  ## as one thread when it is the default and refuses when it is stated
  if (missing(n.threads) && is.na(n.threads)) {
    n.threads <- 1L
  }
  if (missing(formula)) {
    stop("'formula' must be specified")
  }
  if (missing(treatment)) {
    stop("'treatment' variable must be specified")
  }
  if (
    !is.null(matchedCall[["mu.blocks"]]) || !is.null(matchedCall[["blocks"]])
  ) {
    stop(
      "a prognostic-forest block partition is not supported: 'blocks' is resolved against the ",
      "full design and must cover every column, including the treatment column the prognostic ",
      "forest is masked out of. Use 'tau.blocks' to block the treatment forest; blocking the ",
      "prognostic forest against its own column mask is not yet available"
    )
  }
  for (argName in c("forests", "test", "offset.test", "x.test")) {
    if (!is.null(matchedCall[[argName]])) {
      stop("'", argName, "' is set by bcf() itself and cannot be supplied")
    }
  }
  ## the dots would otherwise take it in silence
  if (!is.null(matchedCall[["b.prior.variance"]])) {
    stop(
      "'b.prior.variance' is no longer an argument: the treatment coefficients' prior ",
      "variance is fixed; state the effect's size with 'sd.moderate'"
    )
  }

  dataValue <- if (!missing(data)) data
  usesFormula <- is.language(formula) && formula[[1L]] == "~"
  if (usesFormula && !is.null(dataValue) && !is.list(dataValue)) {
    stop(
      "for the formula interface 'data' must be a data frame or list: bcf() adds the ",
      "treatment (and propensity score) to it as columns"
    )
  }
  if (!usesFormula && is.null(dataValue)) {
    stop(
      "'data' must be the response vector when 'formula' is a matrix of predictors"
    )
  }

  written <- writtenArguments(matchedCall, env)
  call <- asWritten(matchedCall[[1L]], written)
  ofModel <- c("treatment", "subset", "weights", "p.score", "offset")
  arguments <- written[names(written) %in% ofModel]
  names(arguments)[names(arguments) == "offset"] <- "offset.rsp"
  if (!is.null(arguments$offset.rsp)) {
    arguments$offset.rsp$label <- "offset"
  }
  ## a treatment that is no variable is the column 'z'
  arguments$treatment$column <- "z"
  if (usesFormula) {
    formulaEnv <- environment(formula)
    if (is.null(formulaEnv)) {
      formulaEnv <- env
    }
    if (length(formula) == 3L) {
      arguments$response <- list(expr = formula[[2L]], env = formulaEnv)
      formula[[2L]] <- NULL
    }
    ## what was written beside the formula is read where the formula was made, as
    ## lm reads it
    arguments <- lapply(arguments, function(of) {
      if (identical(of$env, written$formula$env)) {
        of$env <- formulaEnv
      }
      of
    })
    arguments$confounders <- list(expr = formula, env = formulaEnv)
  } else {
    ofData <- written$data
    ofData$label <- "data"
    arguments$response <- ofData
    arguments$confounders <- list(expr = as.matrix(formula), env = env)
    dataValue <- NULL
  }
  dots <- list(...)
  dots$na.action <- NULL

  action <- eval(written$na.action$expr, written$na.action$env)
  rows <- withSeedGiven(
    seed,
    readRows(arguments, dataValue, "rsp", env, asNaAction(action, env))
  )
  ## the scores are a column that the treatment forest is kept from by its name
  name.p.score <- NULL
  if (!is.null(rows$values$p.score)) {
    expr <- written$p.score$expr
    taken <- c(names(rows$table), rows$taken)
    name.p.score <- if (is.symbol(expr)) {
      as.character(expr)
    } else {
      freeName("ps", taken)
    }
    rows$table[[name.p.score]] <- as.vector(oneColumn(rows$values$p.score))
  }
  model <- modelOf(rows, "rsp", env, weights = rows$values$weights)
  model$p.score <- name.p.score
  model$trees <- c(
    rows$equations$confounders$expr,
    lapply(c(rows$treatment, name.p.score), as.name)
  )

  if (isTRUE(as.logical(keepTrees))) {
    warnOfHeldTerms(rows, "rsp")
  }

  settings <- lapply(
    written[c("mu.interactions", "tau.interactions", "tau.blocks")],
    settingFrom,
    env
  )
  fitArgs <- list(
    model,
    priorEnv = env,
    moderators = moderators,
    n.trees = n.trees,
    base = base,
    power = power,
    n.trees.treatment = n.trees.treatment,
    treatment.base = treatment.base,
    treatment.power = treatment.power,
    sd.control = sd.control,
    sd.moderate = sd.moderate,
    update.a = update.a,
    update.b = update.b,
    mu.interactions = settings[[1L]],
    tau.interactions = settings[[2L]],
    tau.blocks = settings[[3L]],
    n.samples = n.samples,
    n.burn = n.burn,
    n.chains = n.chains,
    n.threads = n.threads,
    combineChains = combineChains,
    keepTrees = keepTrees,
    keepSampler = keepSampler,
    verbose = verbose,
    seed = seed,
    call = call
  )
  ## quote = TRUE: the interactions and the call are language objects, and
  ## do.call would otherwise splice them into the constructed call as code
  result <- withBartcCall(
    do.call(fitBCF, c(fitArgs, dots), quote = TRUE),
    sysCall
  )
  if (!is.null(rows$omitted)) {
    result[["na.action"]] <- rows$omitted
  }
  ## what predict reads of new rows
  if (!is.null(result[["fit"]])) {
    result[["newRows"]] <- recordOf(rows, list(rsp = model))
  }
  result
}

print.bartBCF <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  if (!is.null(x$call)) {
    cat("Call:\n", paste0(deparse(x$call), collapse = "\n  "), "\n\n", sep = "")
  }

  cat("Bayesian causal forest, family '", x$family, "'\n", sep = "")
  cat(
    "  forests: ",
    length(x$forests),
    " (",
    paste0(names(x$n.trees), ": ", x$n.trees, " trees", collapse = ", "),
    ")\n",
    sep = ""
  )
  cat(
    "  treatment: ",
    x$name.trt,
    if (!is.null(x$name.p.score)) {
      paste0(", propensity score: ", x$name.p.score)
    } else {
      ""
    },
    "\n",
    sep = ""
  )
  cat(
    "  ",
    x$n.chains,
    " chain",
    if (x$n.chains > 1L) "s" else "",
    " x ",
    x$n.samples,
    " samples, ",
    x$n.obs,
    " observations\n",
    sep = ""
  )
  printRowsLeftOut(x[["na.action"]])
  cat("  sampler ", if (!is.null(x$fit)) "kept" else "not kept", "\n", sep = "")

  invisible(x)
}

extract.bartBCF <-
  function(
    object,
    type = c(
      "mu.obs",
      "mu.cf",
      "mu.1",
      "mu.0",
      "icate",
      "mu",
      "tau",
      "glue",
      "sigma",
      "varcount"
    ),
    forest = NULL,
    combineChains = object[["combineChains"]],
    ...
  ) {
    issueWarningForUnknownArguments()

    if (
      !is.character(type) ||
        type[1L] %not_in% eval(formals(extract.bartBCF)$type)
    ) {
      stop(
        "type must be in '",
        paste0(eval(formals(extract.bartBCF)$type), collapse = "', '"),
        "'"
      )
    }
    type <- type[1L]

    if (!is.null(forest) && type != "varcount") {
      stop(
        "'forest' selects an element of a forest-indexed container and applies only to ",
        "type = 'varcount'; the per-forest fits are addressed as type = 'mu' and type = 'tau'"
      )
    }

    if (type == "sigma" && is.null(object[["sigma"]])) {
      stop(
        "binary response model does not have a residual standard deviation parameter (sigma)"
      )
    }

    result <- extractBartBCF(object, type, forest, combineChains)
    if (combineChains || object$n.chains != 1L || type == "sigma") {
      return(result)
    }

    ## a one-chain result keeps its chain margin, as dbarts does
    if (is.list(result)) {
      lapply(result, addSingleChainDim, 2L)
    } else {
      addSingleChainDim(result, 2L)
    }
  }

## Works in the stored layout, where a one-chain result has no chain margin
## (sigma always has one); extract.bartBCF() adds the margin on the way out.
extractBartBCF <-
  function(object, type, forest = NULL, combineChains = FALSE) {
    n.chains <- object$n.chains

    if (type == "varcount") {
      result <- object$varcount
      if (!is.null(forest)) {
        if (
          length(forest) != 1L ||
            (is.character(forest) && forest %not_in% names(result)) ||
            (!is.character(forest) && (forest < 1L || forest > length(result)))
        ) {
          stop(
            "'forest' must be one of '",
            paste0(names(result), collapse = "', '"),
            "' or an index into them"
          )
        }
        return(
          if (combineChains) {
            combineChains(result[[forest]], n.chains)
          } else {
            result[[forest]]
          }
        )
      }
      return(
        if (combineChains) {
          lapply(result, function(x) combineChains(x, n.chains))
        } else {
          result
        }
      )
    }

    ## icate is the treatment forest's contribution on the response scale,
    ## response.scale * (b.1 - b.0) * tau, plus that of an offset that reads the
    ## treatment; on a gaussian fit it equals mu.1 - mu.0 exactly, and on a
    ## binary one it is the LATENT-scale contrast, while mu.1 and mu.0 have had
    ## the link applied. A fit with a term that reads the treatment has it stored,
    ## since there it is a difference of both forests
    if (type == "icate" && !is.null(object[["icate"]])) {
      result <- object[["icate"]]
      return(if (combineChains) combineChains(result, n.chains) else result)
    }
    result <- with(
      object,
      switch(
        type,
        mu.obs = mu.hat.obs,
        mu.cf = mu.hat.cf,
        mu.1 = bcfObsCfToTrtCtl(mu.hat.obs, mu.hat.cf, trt),
        mu.0 = bcfObsCfToTrtCtl(mu.hat.obs, mu.hat.cf, 1 - trt),
        icate = response.scale *
          forests$tau *
          as.vector(bcfGlueDifference(glue)),
        mu = forests$mu,
        tau = forests$tau,
        glue = glue,
        sigma = sigma
      )
    )

    if (type == "icate" && !is.null(object[["offset.effect"]])) {
      result <- sweep(
        result,
        length(dim(result)),
        object[["offset.effect"]],
        "+"
      )
    }

    if (type == "sigma") {
      return(if (combineChains) as.vector(t(result)) else result)
    }
    if (combineChains) combineChains(result, n.chains) else result
  }

fitted.bartBCF <-
  function(
    object,
    type = c(
      "mu.obs",
      "mu.cf",
      "mu.1",
      "mu.0",
      "icate",
      "mu",
      "tau",
      "glue",
      "sigma",
      "varcount"
    ),
    ...
  ) {
    issueWarningForUnknownArguments()

    if (
      !is.character(type) ||
        type[1L] %not_in% eval(formals(fitted.bartBCF)$type)
    ) {
      stop(
        "type must be in '",
        paste0(eval(formals(fitted.bartBCF)$type), collapse = "', '"),
        "'"
      )
    }
    type <- type[1L]

    result <- extractBartBCF(object, type, combineChains = FALSE)

    if (type == "sigma") {
      return(mean(result))
    }
    if (is.list(result)) {
      return(lapply(result, function(x) apply(x, length(dim(x)), mean)))
    }
    result <- apply(result, length(dim(result)), mean)
    if (type == "glue") {
      result
    } else {
      padRowsLeftOut(result, object[["na.action"]])
    }
  }

residuals.bartBCF <- function(object, ...) {
  issueWarningForUnknownArguments()

  padRowsLeftOut(as.vector(object$y), object[["na.action"]]) -
    fitted(object, type = "mu.obs")
}

## Whether a fit has the trees of its draws, and not only its sampler
bcfKeepsTrees <- function(object) {
  !is.null(object[["fit"]]) && object$fit$control@keepTrees
}

## The predictions of a fit's saved trees at 'newdata', which has the columns of
## its design, the treatment to predict at among them. They are those of dbarts'
## predict, which is what handles missing values, names and chains, for the same
## sampler as a fit of bart: each draw's forests, "forest", or their sum with that
## draw's amplitudes, "bart", through the link for "ev".
replayBCF <- function(object, newdata, type = "ev", ...) {
  asBart <- structure(
    list(fit = object$fit, glue = object$glue, family = object$family),
    class = "bart",
    forest.labels = bcfForestNames
  )
  if (type == "forest") {
    return(predict(asBart, newdata, type = type, ...))
  }
  z <- newdata[[object$name.trt]]
  if (!all(z %in% c(0, 1))) {
    stop("the treatment in 'newdata' must be 0 or 1", call. = FALSE)
  }
  bases <- list(NULL, factor(as.numeric(z), levels = c(0, 1)))
  predict(asBart, newdata, type = type, bases = bases, ...)
}

predict.bartBCF <-
  function(
    object,
    newdata,
    type = c("mu.obs", "mu.cf", "mu.1", "mu.0", "icate", "mu", "tau"),
    treatment = NULL,
    p.score = NULL,
    offset = NULL,
    combineChains = object[["combineChains"]],
    na.action = dbarts::na.keepPredictors,
    n.threads = object$fit$control@n.threads,
    ...
  ) {
    issueWarningForUnknownArguments()

    if (
      !is.character(type) ||
        type[1L] %not_in% eval(formals(predict.bartBCF)$type)
    ) {
      stop(
        "type must be in '",
        paste0(eval(formals(predict.bartBCF)$type), collapse = "', '"),
        "'"
      )
    }
    type <- type[1L]
    if (!bcfKeepsTrees(object)) {
      stop(
        "predict requires the model to be fit with keepTrees = TRUE; ",
        "pass keepTrees = TRUE to bcf"
      )
    }

    ## the forest inside a fit of bartc has no record of its terms
    record <- object[["newRows"]]
    x <- rowsAsFrame(newdata)
    n <- nrow(x)
    isForest <- type %in% c("mu", "tau")
    ## a forest's fits depend on the treatment where one of its columns does
    readsTreatment <- type %in%
      c("mu.obs", "mu.cf") ||
      isForest && isTRUE(record$reads)

    warnArgumentsNotUsed(c(
      treatment = if (!is.null(treatment) && !readsTreatment) {
        paste0("type = \"", type, "\" does not read it")
      },
      p.score = if (!is.null(p.score) && is.null(object$name.p.score)) {
        "the model was fit without one"
      },
      offset = if (!is.null(offset) && isForest) {
        paste0("type = \"", type, "\" does not read it")
      }
    ))
    if (!is.null(offset)) {
      offset <- checkedOffset(offset, "'offset'", n, ofNew = " of 'newdata'")
    }

    ## one value for each new row, or one for all of them
    perRow <- function(value, argument) {
      value <- as.vector(oneColumn(value))
      if (length(value) %not_in% c(1L, n)) {
        stop(
          "'",
          argument,
          "' must have one value for each row of 'newdata' (",
          n,
          "), but its length is ",
          length(value),
          call. = FALSE
        )
      }
      rep_len(value, n)
    }

    ## the scores are the prognostic forest's, which cancels out of an effect: with
    ## no other term made of them or of the treatment, neither an effect nor tau
    ## depends on them.
    readsScore <- !is.null(object$name.p.score) &&
      (type %not_in%
        c("icate", "tau") ||
        isTRUE(record$reads) ||
        !isFALSE(record$isScoreInTerm))
    if (readsScore) {
      if (is.null(p.score)) {
        p.score <- x[[object$name.p.score]]
      }
      if (is.null(p.score)) {
        stop(
          "the fit has a propensity score, and predict needs those of the new rows: ",
          "give 'p.score', or add a column '",
          object$name.p.score,
          "' to 'newdata'",
          call. = FALSE
        )
      }
      x[[object$name.p.score]] <- perRow(p.score, "p.score")
    }

    z <- if (readsTreatment) {
      if (is.null(treatment)) {
        treatment <- x[[object$name.trt]]
      }
      if (is.null(treatment)) {
        treatment <- valueOnNewRows(record$treatment, x)
      }
      if (is.null(treatment) || !all(treatment %in% c(0, 1))) {
        ## the columns that it was written with
        columns <- record$treatment$columns
        lacking <- setdiff(columns, names(x))
        if (length(lacking) > 0L) {
          columns <- lacking
        }
        stop(
          "type = \"",
          type,
          "\" needs the treatment of every new row, as 0 or 1: give 'treatment', ",
          "or add ",
          if (length(columns) == 0L) {
            paste0("a column '", object$name.trt, "' to 'newdata'")
          } else {
            paste0(
              "'",
              paste(columns, collapse = "', '"),
              "' to 'newdata', which the treatment is computed from"
            )
          },
          call. = FALSE
        )
      }
      as.numeric(perRow(treatment, "treatment"))
    }

    ## the predictions with each row at the treatment 'arm', 'isOwn' where that is
    ## the one it got
    replay <- function(arm, isOwn = FALSE, type = "ev", ...) {
      arm <- rep_len(arm, n)
      if (!is.null(object$name.p.score) && !readsScore) {
        x[[object$name.p.score]] <- rep_len(0, n)
      }
      rows <- if (is.null(record)) {
        replace(x, object$name.trt, list(arm))
      } else {
        atNewRows(record, x, "rsp", arm, isOwn)
      }
      replayBCF(
        object,
        rows,
        type,
        offset = if (type != "forest") {
          offsetOnNewRows(
            record$offsets$rsp,
            withArmSet(record, x, arm, isOwn),
            offset
          )
        },
        combineChains = FALSE,
        na.action = na.action,
        n.threads = n.threads,
        ...
      )
    }

    result <- switch(
      type,
      mu.obs = replay(z, isOwn = TRUE),
      mu.cf = replay(1 - z),
      mu.1 = replay(1),
      mu.0 = replay(0),
      icate = replay(1, type = "bart") - replay(0, type = "bart"),
      {
        ## neither forest splits on the treatment itself
        fits <- replay(
          if (is.null(z)) 0 else z,
          isOwn = TRUE,
          type = "forest",
          forest = type
        )
        array(fits, dim(fits)[1L:3L], dimnames(fits)[1L:3L]) /
          object$response.scale
      }
    )
    if (combineChains) combineChains(result, object$n.chains) else result
  }

## Bayesian causal forest.
##
## bcf() and the internal getBCFResponseFit (R/responseFit.R) are two front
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
## treatment forest is multiplied by.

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
    return(which(subset))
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

## Evaluates 'expr' with dbarts storing the indicator columns of a factor, under
## factors = "indicators", as numbers like the others: it stores those of a rare
## level sparse, which a model of several forests does not read
withDenseIndicators <- function(expr) {
  previous <- options(dbarts.sparseIndicators = "dense")
  on.exit(options(previous))
  expr
}

fitBCF <- function(
  dbartsDataCall,
  evalEnv,
  z,
  treatmentName,
  p.scoreName = NULL,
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
  keepSampler = FALSE,
  checkData = NULL
) {
  n.samples <- coerceOrError(n.samples, "integer")[1L]
  n.burn <- coerceOrError(n.burn, "integer")[1L]
  n.chains <- coerceOrError(n.chains, "integer")[1L]
  n.threads <- coerceOrError(n.threads, "integer")[1L]

  ## which interface the data call names: it decides where the row names come
  ## from, where the response is read for the missing-value refusal, and whether
  ## the formula needs the fit environment bound into it
  formulaArgument <- dbartsDataCall[[2L]]
  usesFormula <- is.call(formulaArgument) &&
    identical(formulaArgument[[1L]], quote(`~`))

  dataValue <- if (is.null(dbartsDataCall$data)) {
    NULL
  } else {
    eval(dbartsDataCall$data, evalEnv)
  }
  rowNames <-
    if (is.data.frame(dataValue)) {
      rownames(dataValue)
    } else if (!usesFormula) {
      rownames(eval(formulaArgument, evalEnv))
    } else {
      NULL
    }

  ## resolve the subset one line before the data object is built, as the bart
  ## fitter does, and normalize it to row positions: it indexes the bare
  ## treatment vector here, and dbarts reads it as an ordinary row subscript
  ## when it restricts the basis, which a character subset would not survive
  subsetExpr <- dbartsDataCall$subset
  subsetValue <-
    if (is.null(subsetExpr)) {
      NULL
    } else if (is.list(dataValue)) {
      eval(subsetExpr, dataValue, evalEnv)
    } else {
      eval(subsetExpr, evalEnv)
    }
  subset <- normalizeBCFSubset(subsetValue, length(z), rowNames)

  z <- as.vector(z)
  ## over the rows kept: a factor treatment's rows at a level it drops are
  ## coded missing, and are not modeled
  if (anyNA(z[subset]) || !all(z[subset] %in% c(0, 1))) {
    stop("'", treatmentName, "' must be a binary treatment coded 0 and 1")
  }
  if (length(unique(z[subset])) < 2L) {
    stop(
      "every observation left after subsetting has '",
      treatmentName,
      "' equal to ",
      unique(z[subset])[1L],
      "; a treatment arm with no observations is an all-zero basis column, which fits ",
      "with an amplitude nothing identifies"
    )
  }

  ## the basis is built from the FULL-LENGTH treatment and handed to the
  ## treatment forest at that length: dbarts cuts it by the data object's rows,
  ## and one arriving already at the kept-row count is refused. It is a factor
  ## of levels 0 and 1, in that order, which dbarts reads as the two indicator
  ## columns (1 - z, z): the order the run's glue channel stacks (a, b.0, b.1)
  ## in
  basis <- factor(z, levels = c(0, 1))

  fitEnv <- new.env(parent = evalEnv)
  fitEnv[["bcf.subset"]] <- subset
  dbartsDataCall$subset <- quote(bcf.subset)
  dbartsDataCall$keep.data <- FALSE
  extraArgs <- list(...)
  dbartsDataCall$factors <- extraArgs[["factors"]]
  ## model.frame re-evaluates 'subset' in the data and then in the formula's own
  ## environment, so the formula has to see the bindings installed just above
  if (usesFormula) {
    environment(formulaArgument) <- fitEnv
    dbartsDataCall[[2L]] <- formulaArgument
  }

  ## refuse a missing response ahead of dbarts, whose own refusal names the
  ## symptom rather than the reason
  responseValue <-
    if (!usesFormula) {
      dataValue
    } else if (is.list(dataValue)) {
      tryCatch(
        eval(formulaArgument[[2L]], dataValue, evalEnv),
        error = function(e) NULL
      )
    } else {
      tryCatch(eval(formulaArgument[[2L]], evalEnv), error = function(e) NULL)
    }
  if (!is.null(responseValue) && anyNA(responseValue[subset])) {
    stop(
      "a Bayesian causal forest cannot be fit with missing response values; recovering them ",
      "rides a counterfactual test surface, which a multi-forest sampler refuses at creation, ",
      "so drop the incomplete rows"
    )
  }

  responseData <- withDenseIndicators(eval(dbartsDataCall, envir = fitEnv))
  ## a check of the caller's that waits until the data has been evaluated, of
  ## the offset and the treatment on the rows modeled
  if (!is.null(checkData)) {
    checkData(responseData@offset, z[subset])
  }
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
  controlArgs <- list(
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

  samplerEnv <- new.env(parent = fitEnv)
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
  ## by bare name wherever they fall in it, in samplerEnv's chain back to the
  ## caller of bcf() - including a '..N' left by a forwarding wrapper, which
  ## is dbarts's own recovery to make, not a bare eval here.
  ## update.a and update.b are read as dbarts read them: NULL is "not stated"
  ## and draws, and anything as.logical() makes one TRUE or FALSE is taken
  asFlag <- function(value, name) {
    if (is.null(value)) {
      return(TRUE)
    }
    flag <- suppressWarnings(as.logical(value))
    if (length(flag) != 1L || is.na(flag)) {
      stop("'", name, "' must be TRUE or FALSE")
    }
    flag
  }
  update.a <- asFlag(update.a, "update.a")
  update.b <- asFlag(update.b, "update.b")
  ## the unit of the link when the family the sampler takes is a binary one
  ## (probit 1, logistic pi / sqrt(3), the latent's standard deviation), and NA
  ## otherwise; read from the family handed over where there is one and
  ## otherwise from the rule that names it below: a 0/1 response is probit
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
      return(if (all(responseData@y %in% c(0, 1))) probit else NA_real_)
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
    samplerCall$family <- if (all(responseData@y %in% c(0, 1))) {
      "probit"
    } else {
      "gaussian"
    }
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
  ## does the offset unless it reads the treatment, so only the scale survives:
  ##   mu.hat.cf = train + response.scale * (b_{1-z} - b_z) * tau
  ## and b_{1-z} - b_z is (1 - 2z) * (b.1 - b.0)
  tau.internal <- sliceBCFForest(samples$forestFits, 2L)
  b.0 <- sliceBCFGlue(samples$glue, 2L)
  b.1 <- sliceBCFGlue(samples$glue, 3L)
  mu.hat.obs <- samples$train
  mu.hat.cf <- mu.hat.obs +
    response.scale * outer(1 - 2 * trt, b.1 - b.0) * tau.internal
  offset.effect <- offsetTreatmentEffect(
    dbartsDataCall[["offset"]],
    if (usesFormula) dataValue,
    treatmentName,
    length(z),
    evalEnv
  )[subset]
  if (!is.null(offset.effect)) {
    mu.hat.cf <- mu.hat.cf + (1 - 2 * trt) * offset.effect
  }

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

  if (keepSampler) {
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
  keepSampler = FALSE
) {
  matchedCall <- match.call()
  sysCall <- sys.call()
  callingEnv <- parent.frame(1L)

  refuseKForBCF(names(matchedCall))
  seed <- resolveSeedNA(seed, "bcf")

  dataAreMissing <- missing(data)
  subsetIsMissing <- missing(subset)
  weightsAreMissing <- missing(weights)
  offsetIsMissing <- missing(offset)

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

  dataValue <- if (dataAreMissing) NULL else data
  usesFormula <- is.formula(formula)

  if (usesFormula && !dataAreMissing && !is.list(dataValue)) {
    stop(
      "for the formula interface 'data' must be a data frame or list: bcf() adds the ",
      "treatment (and propensity score) to it as columns"
    )
  }
  if (!usesFormula && dataAreMissing) {
    stop(
      "'data' must be the response vector when 'formula' is a matrix of predictors"
    )
  }

  if (usesFormula && is.list(dataValue)) {
    formula[[length(formula)]] <- dotWrittenOut(
      formula[[length(formula)]],
      names(dataValue),
      unlist(lapply(
        c(if (length(formula) > 2L) formula[[2L]], matchedCall$treatment),
        columnsMadeOf,
        dataValue,
        callingEnv
      )),
      if (is.symbol(matchedCall$treatment)) as.character(matchedCall$treatment)
    )
  }
  asBartc <- matchedCall
  if (usesFormula) {
    asBartc$formula <- formula
  } else {
    names(asBartc)[names(asBartc) == "data"] <- "response"
  }
  written <- list(
    call = matchedCall,
    env = callingEnv,
    data = if (!dataAreMissing) data
  )
  naAnswer <- withNaActionAppliedToBCF(
    asBartc,
    callingEnv,
    if (usesFormula) formula[[2L]]
  )
  if (is.null(naAnswer)) {
    withoutNaAction(asBartc, callingEnv)
  }
  if (!is.null(naAnswer$call)) {
    ## the values it returned are read in place of those given
    callingEnv <- naAnswer$env
    for (argument in c("treatment", "p.score", "weights", "offset")) {
      matchedCall[argument] <- list(naAnswer$call[[argument]])
    }
    if (usesFormula) {
      environment <- environment(formula)
      formula <- naAnswer$call[["formula"]]
      environment(formula) <- environment
      if (!dataAreMissing) {
        data <- eval(naAnswer$call[["data"]], callingEnv)
      }
    } else {
      formula <- eval(naAnswer$call[["formula"]], callingEnv)
      data <- eval(naAnswer$call[["response"]], callingEnv)
    }
    dataValue <- if (dataAreMissing) NULL else data
    subsetIsMissing <- TRUE
  }
  dots <- list(...)
  dots$na.action <- NULL

  ## as.vector: a one-column matrix would enter the model frame as a matrix
  ## column and be expanded to a differently named design column, which the
  ## masks below key on by name
  z <- as.vector(oneColumn(
    resolveBCFColumn(matchedCall$treatment, dataValue, callingEnv)
  ))
  pihat <- if (is.null(matchedCall$p.score)) {
    NULL
  } else {
    as.vector(resolveBCFColumn(matchedCall$p.score, dataValue, callingEnv))
  }

  ## the treatment and the propensity score have to reach the model matrix as
  ## columns, so each needs a name that does not collide with the design's own
  reservedNames <- if (usesFormula) {
    c(all.vars(formula), if (is.list(dataValue)) names(dataValue))
  } else {
    colnames(as.matrix(formula))
  }
  for (argument in c("weights", "offset", "subset")) {
    reservedNames <- c(reservedNames, all.vars(matchedCall[[argument]]))
  }
  name.trt <- resolveBCFName(matchedCall$treatment, "z", reservedNames)
  name.p.score <- if (is.null(pihat)) {
    NULL
  } else {
    resolveBCFName(matchedCall$p.score, "ps", c(reservedNames, name.trt))
  }

  fitEnv <- new.env(parent = callingEnv)
  dbartsDataCall <- quote(dbarts::dbartsData(
    formula = bcf.formula,
    data = bcf.data
  ))

  if (usesFormula) {
    modelFormula <- formula
    for (columnName in c(name.trt, name.p.score)) {
      newRHS <- quote(a + b)
      newRHS[[2L]] <- modelFormula[[3L]]
      newRHS[[3L]] <- as.symbol(columnName)
      modelFormula[[3L]] <- newRHS
    }
    if (is.list(dataValue)) {
      dataValue[[name.trt]] <- z
      if (!is.null(name.p.score)) {
        dataValue[[name.p.score]] <- pihat
      }
      fitEnv[["bcf.data"]] <- dataValue
    } else {
      ## no data argument: the model frame falls back to the formula's own
      ## environment, so the columns are bound there
      fitEnv[[name.trt]] <- z
      if (!is.null(name.p.score)) {
        fitEnv[[name.p.score]] <- pihat
      }
      dbartsDataCall$data <- NULL
    }
    environment(modelFormula) <- fitEnv
    dbartsDataCall$formula <- modelFormula
  } else {
    x <- as.matrix(formula)
    if (is.null(colnames(x))) {
      colnames(x) <- paste0("V", seq_len(ncol(x)))
    }
    x <- cbind(x, z)
    colnames(x)[ncol(x)] <- name.trt
    if (!is.null(name.p.score)) {
      x <- cbind(x, pihat)
      colnames(x)[ncol(x)] <- name.p.score
    }
    fitEnv[["bcf.x"]] <- x
    fitEnv[["bcf.data"]] <- data
    dbartsDataCall$formula <- quote(bcf.x)
  }

  if (!is.null(naAnswer$rows)) {
    dbartsDataCall$subset <- naAnswer$rows
  } else if (!subsetIsMissing) {
    dbartsDataCall$subset <- matchedCall$subset
  }
  if (!weightsAreMissing) {
    dbartsDataCall$weights <- matchedCall$weights
  }
  if (!offsetIsMissing) {
    ## one that names the treatment by an expression is not read at its other
    ## value, which is set by name
    if (
      !is.symbol(matchedCall$treatment) &&
        containsTerm(matchedCall$offset, matchedCall$treatment)
    ) {
      refuseOffsetOfTreatment("given by its name, as in treatment = z")
    }
    ## nor is one where either came through the arguments or the '...' of a
    ## function that calls this one, whose names are not in this call. What
    ## those were given is known once the offset is evaluated, with the data.
    recorded <- recordingReads(
      list(matchedCall$offset),
      callingEnv,
      callingEnv,
      into = fitEnv
    )
    checkOffsetRead <- function(value, z) {
      recorded$unbind()
      ## as they were written, whatever an 'na.action' made of the values
      offset <- written$call$offset
      treatment <- written$call$treatment
      frame <- if (is.list(written$data)) written$data
      readsTreatment <- containsTerm(offset, treatment)
      ## dbarts looks up every name in the offset, so an argument that its value
      ## leaves out counts as read
      unread <- recorded$unread()
      ## the treatment's own name is read at both of its values
      given <- expressionsGiven(
        offset,
        written$env,
        c(names(frame), if (readsTreatment) all.vars(treatment)),
        unread = unread
      )
      if (readsTreatment) {
        given <- given[-1L]
      }
      inValues <- nameTheTreatment(
        given,
        treatment,
        written$env,
        frame
      )
      if (inValues == "given") {
        stop(
          "'offset' uses the treatment, so its value is needed at both treatments; ",
          "write both in the call to 'bcf' itself, the treatment by its name, ",
          "as in treatment = z, offset = 2 * z",
          call. = FALSE
        )
      }
      warnOffsetHeld(
        if (!readsName(offset, as.name(name.trt))) {
          list("'offset'" = value)
        },
        z,
        function(labels) {
          "in the call to 'bcf' itself, as in treatment = z, offset = 2 * z"
        },
        if (inValues == "made") "'offset'"
      )
    }
    dbartsDataCall$offset <- matchedCall$offset
  }

  fitArgs <- list(
    dbartsDataCall = dbartsDataCall,
    evalEnv = fitEnv,
    z = z,
    treatmentName = name.trt,
    p.scoreName = name.p.score,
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
    mu.interactions = matchedCall$mu.interactions,
    tau.interactions = matchedCall$tau.interactions,
    tau.blocks = matchedCall$tau.blocks,
    n.samples = n.samples,
    n.burn = n.burn,
    n.chains = n.chains,
    n.threads = n.threads,
    combineChains = combineChains,
    keepSampler = keepSampler,
    verbose = verbose,
    seed = seed,
    call = written$call,
    checkData = if (!offsetIsMissing) checkOffsetRead
  )

  ## quote = TRUE: the data call and the matched call are language objects, and
  ## do.call would otherwise splice them into the constructed call as code
  result <- withBartcCall(
    do.call(fitBCF, c(fitArgs, dots), quote = TRUE),
    sysCall
  )
  if (!is.null(naAnswer$omitted)) {
    result[["na.action"]] <- naAnswer$omitted
  }
  result
}

## What an 'na.action' given to bcf makes of its call, with the names of bartc's
## arguments and the 'outcome' of its formula, NULL where that is a matrix: NULL
## where there is none to apply, else a list of the record of the rows left out
## ('omitted') and, where it only left rows out, the positions in the data of the
## 'rows' left, or, where it did more, the 'call' that reads the values it
## returned and the 'env' to read it in.
withNaActionAppliedToBCF <- function(call, env, outcome) {
  if ("na.action" %not_in% names(call)) {
    return(NULL)
  }
  action <- naActionToApply(call[["na.action"]], env)
  if (is.null(action)) {
    return(NULL)
  }
  if (is.null(outcome)) {
    outcome <- call[["response"]]
  }
  data <- if (!is.null(call[["data"]])) eval(call[["data"]], env)
  treatment <- call[["treatment"]]
  z <- as.vector(oneColumn(resolveBCFColumn(treatment, data, env)))
  n <- length(z)
  rowNames <- if (is.data.frame(data)) {
    rownames(data)
  } else if (is.null(data)) {
    rownames(eval(call[["formula"]], env))
  }
  rows <- if (is.null(call[["subset"]])) {
    seq_len(n)
  } else {
    normalizeBCFSubset(evalAhead(call[["subset"]], data, env), n, rowNames)
  }
  if (is.null(rowNames)) {
    rowNames <- as.character(seq_len(n))
  }
  others <- Filter(
    function(name) !is.null(call[[name]]),
    c("p.score", "weights", "offset")
  )
  variables <- c(
    asAnalysisVariables(
      c(
        structure(list(outcome), names = variableLabel(outcome, "data")),
        modelVariables(call, env, TRUE)
      ),
      call
    ),
    lapply(others, function(name) {
      analysisVariable(
        call[[name]],
        paste0("'", name, "'"),
        paste0("(", name, ")")
      )
    })
  )
  variables <- withTreatmentApart(variables, treatment)
  answer <- naActionAnswer(
    action,
    variables,
    data,
    env,
    n,
    rows,
    rowNames[rows],
    z[rows],
    treatment
  )
  if (is.null(answer)) {
    return(list())
  }
  result <- list(omitted = answer$omitted)
  if (is.null(answer$values)) {
    result$rows <- rows[answer$at]
    return(result)
  }
  changed <- withValuesReturned(
    call,
    env,
    data,
    variables,
    answer,
    rows,
    rowNames[rows],
    treatment,
    unlist(lapply(variables, function(variable) all.vars(variable$expr)))
  )
  for (argument in c("formula", "response", "treatment", others)) {
    if (!is.null(changed$call[[argument]])) {
      changed$call[[argument]] <- changed$swap(changed$call[[argument]])
    }
  }
  ## the fit names a treatment and a score that are expressions itself, and
  ## refuses an offset that has such a treatment in it
  for (argument in intersect(c("treatment", "p.score"), names(call))) {
    if (!is.symbol(call[[argument]])) {
      column <- changed$call[[argument]]
      changed$call[[argument]] <- call("(", column)
      if (argument == "treatment" && !is.null(call[["offset"]])) {
        changed$call[["offset"]] <- swapTerms(
          changed$call[["offset"]],
          list(list(from = column, to = changed$call[["treatment"]]))
        )
      }
    }
  }
  result$call <- changed$call
  result$env <- changed$env
  result
}

## Evaluate a column expression against 'data' first and the caller's frame
## second, the resolution order the rest of the package uses.
resolveBCFColumn <- function(expr, data, callingEnv) {
  if (is.list(data)) {
    value <- tryCatch(eval(expr, data, callingEnv), error = function(e) e)
    if (!inherits(value, "error")) return(value)
  }
  eval(expr, callingEnv)
}

## A column supplied as a bare symbol keeps its own name -- it may already be in
## the design, in which case adding it again is a no-op. Anything else gets the
## default name, uniquified away from the design.
resolveBCFName <- function(expr, defaultName, reservedNames) {
  if (is.symbol(expr)) {
    return(as.character(expr))
  }
  name <- defaultName
  while (name %in% reservedNames) {
    name <- paste0(name, defaultName)
  }
  name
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
    ## the link applied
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

predict.bartBCF <- function(object, newdata, type = c("mu", "tau"), ...) {
  stop(
    "predict is not available for a 'bartBCF' fit: out-of-sample mu(x) and tau(x) need ",
    "per-forest saved-tree replay, which dbarts does not expose, and the blended test ",
    "surface a multi-forest sampler would have to combine them through is refused at ",
    "creation. Use extract() or fitted() for the training-sample surfaces"
  )
}

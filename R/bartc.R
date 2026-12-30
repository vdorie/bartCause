bartc <- function(
  response,
  treatment,
  confounders,
  parametric,
  data,
  subset,
  weights,
  weights.rsp,
  method.rsp = c("bart", "bcf", "tmle", "p.weight"),
  method.trt = c("bart", "glm", "none"),
  estimand = c("ate", "att", "atc"),
  group.by = NULL,
  commonSup.rule = c("none", "sd", "chisq"),
  commonSup.cut = c(NA_real_, 1, 0.05),
  args.rsp = list(),
  args.trt = list(),
  p.scoreAsCovariate = TRUE,
  use.ranef = TRUE,
  group.effects = FALSE,
  crossvalidate = FALSE,
  verbose = TRUE,
  seed = NULL,
  ...,
  offset.rsp,
  offset.trt,
  treatment.split.prob = NULL,
  keepCall = TRUE
) {
  matchedCall <- match.call()
  writtenEnv <- parent.frame(1L)
  termsRead$known <- list()
  on.exit(termsRead$known <- NULL)
  matchedCall <- withoutNullOffsets(
    matchedCall,
    writtenEnv,
    if (!missing(data)) data
  )
  refuseOffsetNames(names(matchedCall))
  sysCall <- sys.call()
  callingEnv <- writtenEnv
  forwarded <- resolveForwardedDots(
    matchedCall,
    callingEnv,
    if (!missing(data)) data
  )
  matchedCall <- forwarded$call
  callingEnv <- forwarded$env
  ## data written as a call is evaluated once: it can be of random rows
  if (is.call(matchedCall[["data"]])) {
    bound <- withValueBound(matchedCall, callingEnv, "data", data)
    matchedCall <- bound$call
    callingEnv <- bound$env
  }
  for (argName in intersect(c("args.rsp", "args.trt"), names(matchedCall))) {
    args <- matchedCall[[argName]]
    refuseOffsetNames(
      names(if (isListCall(args)) args else get(argName)),
      argName
    )
  }

  # a dots argument can get eaten by R's argument matching algorithm, when its name is a prefix of a formal before '...'
  mismatchedArgs.sys <- names(sysCall) %not_in%
    names(matchedCall) &
    names(sysCall) != "" &
    names(sysCall) %in% names(formals(dbarts::bart))
  if (any(mismatchedArgs.sys)) {
    ## the formal that took each name is the one before '...' it is a prefix of;
    ## the arguments are not told apart by their values, which two can share
    newNames <- names(sysCall)[mismatchedArgs.sys]
    ownFormals <- names(formals(bartc))
    ownFormals <- ownFormals[seq_len(match("...", ownFormals) - 1L)]
    ownFormals <- ownFormals[ownFormals %in% names(matchedCall)]
    oldNames <- vapply(
      newNames,
      function(name) ownFormals[startsWith(ownFormals, name)][1L],
      ""
    )

    names(matchedCall)[match(
      oldNames[!is.na(oldNames)],
      names(matchedCall)
    )] <- newNames[!is.na(oldNames)]
    ## the value stays an unevaluated expression in matchedCall for the fits to
    ## read, which is where the prior vocabulary (chi, normal, ...) is defined;
    ## reading the formal here would force it in the caller's frame
    for (oldName in oldNames[!is.na(oldNames)]) {
      assign(oldName, eval(formals(bartc)[[oldName]]))
    }
  }

  refuseOffsetTerms(matchedCall, callingEnv, forwarded$written)

  givenCall <- if (keepCall) matchedCall else NULL
  if (keepCall) {
    arguments <- intersect(names(forwarded$written), names(givenCall))
    givenCall[arguments] <- forwarded$written[arguments]
  }
  ## the calls built below read the head's formals: bartc's own, whatever name
  ## the caller reached it by
  matchedCall[[1L]] <- quoteInNamespace(bartc)
  matchedCall$verbose <- NULL
  ## I() keeps a value as it is, which a treatment always is: I(zf) is fit as
  ## zf, read once here so the checks, the fits and the names agree
  while (
    is.call(matchedCall[["treatment"]]) &&
      identical(matchedCall[["treatment"]][[1L]], as.name("I")) &&
      length(matchedCall[["treatment"]]) == 2L
  ) {
    matchedCall[["treatment"]] <- matchedCall[["treatment"]][[2L]]
  }
  seed <- resolveSeedNA(seed, "bartc")
  ## a list( ) written in the call is read as its expressions, not evaluated
  listsGiven <- function() {
    list(
      args.rsp = if (!isListCall(matchedCall[["args.rsp"]])) args.rsp,
      args.trt = if (!isListCall(matchedCall[["args.trt"]])) args.trt
    )
  }
  readData <- function(call) {
    withDataRead(call, callingEnv, listsGiven(), seed)
  }
  read <- readData(matchedCall)
  ## how predict reads them, by the data as it was given
  newRows <- if (keepCall) {
    argumentsOnNewRows(
      matchedCall,
      callingEnv,
      read$data[setdiff(names(read$data), read$columns)],
      listsGiven()
    )
  }
  matchedCall <- read$call
  callingEnv <- read$env
  data <- read$data
  if (!isListCall(matchedCall[["args.rsp"]])) {
    args.rsp <- read$args$args.rsp
  }
  if (!isListCall(matchedCall[["args.trt"]])) {
    args.trt <- read$args$args.trt
  }
  besideData <- read[c("beside", "columns")]
  ## a subset of NULL keeps every row, as in lm
  subsetGiven <- matchedCall[["subset"]]
  if (is.symbol(subsetGiven)) {
    subsetGiven <- tryCatch(
      eval(subsetGiven, data, callingEnv),
      error = function(e) subsetGiven
    )
  }
  if ("subset" %in% names(matchedCall) && is.null(subsetGiven)) {
    matchedCall[["subset"]] <- NULL
  }
  ## a data frame of one column is its column, which a model frame can hold
  z <- tryCatch(
    evalAhead(matchedCall[["treatment"]], data, callingEnv),
    error = function(e) NULL
  )
  if (is.data.frame(z) && length(z) == 1L) {
    matchedCall[["treatment"]] <- call("[[", matchedCall[["treatment"]], 1L)
  }
  ## the columns that a '.' does not stand for, by the response and the
  ## treatment as they were given: each can be read from another column below
  madeOf <- lapply(
    c(response = "response", treatment = "treatment"),
    function(argument) {
      columnsMadeOf(matchedCall[[argument]], data, callingEnv)
    }
  )
  ## an 'na.action' is applied here, once, for every fit and average, before the
  ## treatment's levels in use are read
  givenAction <- as.list(matchedCall)[names(matchedCall) %in% "na.action"]
  naAnswer <- withNaActionApplied(
    matchedCall,
    callingEnv,
    args.rsp,
    args.trt,
    method.trt,
    isTRUE(p.scoreAsCovariate) || any(method.rsp[1L] %in% c("tmle", "p.weight"))
  )
  if (!is.null(naAnswer)) {
    matchedCall <- naAnswer$call
    callingEnv <- naAnswer$env
  }
  if (length(givenAction) > 0L) {
    ## the terms are read again, now that the rows they are fit to are known;
    ## what new rows need for them is known already
    read <- readData(matchedCall[names(matchedCall) %not_in% "na.action"])
    matchedCall <- read$call
    if (is.null(naAnswer)) {
      matchedCall["na.action"] <- givenAction
    }
    callingEnv <- read$env
    data <- read$data
    besideData$columns <- c(besideData$columns, read$columns)
    for (name in names(read$beside)) {
      if (length(read$beside[[name]]$read) > 0L) {
        besideData$beside[[name]]$read <- c(
          besideData$beside[[name]]$read,
          read$beside[[name]]$read
        )
      }
    }
  }
  ## the offsets are read in the treatment as it is written
  asWritten <- list(call = matchedCall, env = callingEnv)
  ## a two-level factor treatment is fit as 0/1, its second level treated, so
  ## every route and sampler reads the same numbers; its levels are kept for
  ## predict to code newdata by
  codedTreatment <- treatmentCodedInData(matchedCall, callingEnv)
  ## the variables that the treatment is computed from: one that has a single
  ## value, as the cutoff of dose > cutoff can, is none, nor is the X of X[, 3]
  treatmentVars <- Filter(
    function(value) {
      is.null(dim(value)) && length(unique(value[!is.na(value)])) > 1L
    },
    variablesReadBy(
      matchedCall[["treatment"]],
      eval(matchedCall[["data"]], callingEnv),
      callingEnv,
      NROW(z)
    )
  )
  ## stan4bart fits a parametric part or a varying intercept
  stan4bartRoute <- method.rsp[1L] %not_in%
    "bcf" &&
    (!is.null(matchedCall[["parametric"]]) ||
      (!is.null(matchedCall[["group.by"]]) && isTRUE(use.ranef)))
  treated <- withTreatedTerms(
    matchedCall,
    callingEnv,
    codedTreatment,
    stan4bartRoute,
    list(
      args.rsp = if (!isListCall(matchedCall[["args.rsp"]])) args.rsp,
      args.trt = if (!isListCall(matchedCall[["args.trt"]])) args.trt
    ),
    seed
  )
  matchedCall <- treated$call
  callingEnv <- treated$env
  ## what each column of a term was written as, by its name
  ofTerms <- besideData$beside$args.trt
  treated$written <- c(
    treated$terms,
    lapply(ofTerms$read, `[[`, 2L),
    lapply(stats::setNames(nm = ofTerms$held), str2lang)
  )
  if (!isListCall(matchedCall[["args.rsp"]])) {
    args.rsp <- treated$args$args.rsp
  }
  if (!isListCall(matchedCall[["args.trt"]])) {
    args.trt <- treated$args$args.trt
  }
  ## a missing value in subset drops its row, as in lm; read once here, so the
  ## fits and every count over the rows kept agree
  if (subsetHasMissing(matchedCall, callingEnv)) {
    matchedCall[["subset"]] <- as.call(list(
      quoteInNamespace(subsetDroppingMissing),
      matchedCall[["subset"]]
    ))
  }

  ## check validity of character vector arguments by comparing to function prototype
  for (argName in c("method.rsp", "estimand", "commonSup.rule")) {
    arg <- get(argName)
    if (
      !is.character(arg) ||
        arg[1L] %not_in% eval(formals(bartCause::bartc)[[argName]])
    ) {
      stop(
        argName,
        " must be in '",
        paste0(eval(formals(bartCause::bartc)[[argName]]), collapse = "', '"),
        "'"
      )
    }
    assign(argName, arg[1L])
  }

  ## a response of categories is refused before anything is fit, but at two
  ## under family = "ordinal", which is fit as the probit model it is there;
  ## stan4bart reads a two-category response only as 0/1
  if (!stan4bartRoute) {
    refuseOffsetNames(names(matchedCall), taken = NULL)
  }
  category <- categoryResponseCall(
    matchedCall,
    args.rsp,
    callingEnv,
    forwarded$written,
    stan4bartRoute
  )
  matchedCall <- category$call
  callingEnv <- category$env
  ## a fit's call with each '.' written out, of the response model or, where
  ## 'propensity', of the model whose response is the treatment
  withDot <- function(call, env, propensity = FALSE) {
    read <- c(
      all.vars(matchedCall[["response"]]),
      unlist(madeOf),
      naAnswer$columns,
      besideData$columns,
      treated$columns
    )
    treatment <- if (is.symbol(matchedCall[["treatment"]])) {
      as.character(matchedCall[["treatment"]])
    }
    ## one that was made a column of its own has no place among the data's
    if (propensity || !all(treatment %in% madeOf$treatment)) {
      withDotWrittenOut(call, env, c(read, treatment))
    } else {
      withDotWrittenOut(call, env, read, treatment)
    }
  }
  if ("args.rsp" %in% names(category)) {
    args.rsp <- category$args.rsp
  }

  ## weights with tmle need the package: say so before fitting anything
  if (method.rsp == "tmle" && !is.null(matchedCall[["weights"]])) {
    getTMLEFunction(TRUE)
  }

  if (
    length(crossvalidate) != 1L ||
      (!is.logical(crossvalidate) && !is.character(crossvalidate)) ||
      (is.logical(crossvalidate) && is.na(crossvalidate)) ||
      (is.character(crossvalidate) && crossvalidate %not_in% c("rsp", "trt"))
  ) {
    stop("crossvalidate must be one of TRUE, FALSE, 'rsp', or 'trt'")
  }
  ## a family that the route fitting the response cannot fit is refused here,
  ## before any fit
  refuseFamilyOffRoute(
    matchedCall,
    args.rsp,
    callingEnv,
    method.rsp,
    stan4bartRoute,
    crossvalidate
  )
  # the fits below get their own seeds, and dbarts reads seed = NA as a
  # retired spelling, so the forwarded call never carries this one
  if (!is.null(matchedCall[["seed"]])) {
    matchedCall[["seed"]] <- NULL
  }
  if (!is.null(seed)) {
    oldSeed <- .GlobalEnv[[".Random.seed"]]
    set.seed(seed)
  }

  ## what the fits report as unused is gathered with what is taken out of a
  ## fit's call because another governs, and named once, with the reason, in
  ## one warning when the fits are done
  previousReports <- as.list(argumentReports)
  argumentReports$gathered <- argumentReports$used <- character()
  on.exit(list2env(previousReports, argumentReports), add = TRUE)
  overridden <- character()
  takeOverridden <- function(call) {
    overridden <<- c(overridden, attr(call, "overridden"))
    attr(call, "overridden") <- NULL
    call
  }
  ## each fit is given a seed drawn from this one, which governs where an
  ## rngSeed is also given, as in 1.0-10; the fits would refuse the pair
  dropRngSeed <- function(call) {
    if (is.null(seed) || is.null(call[["rngSeed"]])) {
      return(call)
    }
    overridden <<- c(
      overridden,
      c(rngSeed = "seed gives each fit its own seed, which governs")
    )
    call[["rngSeed"]] <- NULL
    call
  }

  ## the population weights and the response fit's own weights are resolved
  ## once, over the rows modeled; the fits read the response fit's weights
  ## from its expression as written, and the averages read the population's
  popWeights <- resolveRowWeights(matchedCall, "weights", callingEnv)
  rspWeights <- resolveRowWeights(matchedCall, "weights.rsp", callingEnv)
  ## NULL weights are absent, and the fits' calls do not carry them
  if (is.null(popWeights) && "weights" %in% names(matchedCall)) {
    matchedCall[["weights"]] <- NULL
  }
  if (is.null(rspWeights) && "weights.rsp" %in% names(matchedCall)) {
    matchedCall[["weights.rsp"]] <- NULL
  }
  ## a row of n values, as its vector
  if (!is.null(rspWeights) && !rspWeights$isVector) {
    bound <- withValueBound(
      matchedCall,
      callingEnv,
      "weights.rsp",
      rspWeights$full
    )
    matchedCall <- bound$call
    callingEnv <- bound$env
  }
  ## an estimand that the weights and the treatment leave no weight is refused
  ## before anything is fit; a common support rule that leaves none, after
  if (!is.null(popWeights)) {
    z <- treatmentBeforeFit(
      matchedCall,
      callingEnv,
      length(popWeights$full),
      popWeights$rows
    )
    if (!is.null(z)) {
      stopIfNoWeight(popWeights$value, z, estimand)
      if (method.rsp == "tmle") {
        stopIfTMLECannotTarget(popWeights$value, z, estimand)
      }
    }
  }
  argsRspNames <- if (hasArgsList(matchedCall[["args.rsp"]], args.rsp)) {
    argsListNames(matchedCall[["args.rsp"]], args.rsp)
  } else {
    character()
  }
  ## the argument names are read from the call as matched, so a prior written
  ## as k = chi(1.25, Inf) is never evaluated here
  if (method.rsp == "bcf") {
    refuseKForBCF(c(names(matchedCall), argsRspNames))
  }
  ## what the response fit has of an argument: the entry of args.rsp, or else what
  ## the call has. An entry that is a value is quoted, for the fits to evaluate.
  givenToResponse <- function(name) {
    if (name %not_in% argsRspNames) {
      return(matchedCall[[name]])
    }
    if (isListCall(matchedCall[["args.rsp"]])) {
      return(matchedCall[["args.rsp"]][[name]])
    }
    value <- args.rsp[[name]]
    if (is.language(value)) call("quote", value) else value
  }
  ## the names that values by column can have for the treatment: what it is written
  ## as or, without data, the one that the response fit gives it
  namesTreatment <- function(names) {
    treatment <- matchedCall[["treatment"]]
    if (length(names) == 0L || !is.null(data)) {
      written <- deparse1(treatment)
      return(names %in% c(written, make.names(written)))
    }
    read <- function(argument) {
      tryCatch(
        evalAhead(matchedCall[[argument]], NULL, callingEnv),
        error = function(e) NULL
      )
    }
    written <- attr(read("treatment"), "written")
    names %in%
      literalTreatmentName(
        if (is.null(written)) treatment else written,
        c(colnames(read("confounders")), colnames(read("parametric")))
      )
  }
  ## the response fit reads its own formal, so the call has the value; one in
  ## args.rsp takes its place there
  treatment.split.prob <- treatmentSplitProbOf(treatment.split.prob)
  if ("treatment.split.prob" %in% names(matchedCall)) {
    matchedCall[["treatment.split.prob"]] <- treatment.split.prob
  }
  responseSplitProb <- if ("treatment.split.prob" %in% argsRspNames) {
    treatmentSplitProbOf(eval(
      givenToResponse("treatment.split.prob"),
      callingEnv
    ))
  } else {
    treatment.split.prob
  }
  if (!is.null(responseSplitProb)) {
    if (method.rsp == "bcf") {
      refuseSplitProbForBCF()
    }
    refuseTreatmentSplitTwiceAhead(
      givenToResponse("split.probs"),
      givenToResponse("bart_args"),
      callingEnv,
      stan4bartRoute,
      namesTreatment
    )
  }
  ## the settings of the response's trees that its 'bart_args' has
  responseBartArgs <- if (stan4bartRoute) {
    names(readAhead(readBartArgs(givenToResponse("bart_args"), callingEnv)))
  }
  familyGiven <- !is.null(matchedCall[["family"]]) || "family" %in% argsRspNames
  if (
    !is.null(rspWeights) &&
      length(rspWeights$value) > 0L &&
      !all(rspWeights$value %in% c(0, 1)) &&
      !familyGiven &&
      responseIsZeroOne(matchedCall, callingEnv)
  ) {
    stop(
      "a 0/1 response is fit as a binary model, which takes weights.rsp of 0 or 1 only, having no weighted ",
      "form; counts of identical rows are written out as repeated rows, or fit with family = \"logistic\" ",
      "and weights.type = \"frequency\"; population weights go in 'weights', which weight the average of ",
      "the unit effects, with the variables they were built from among the confounders",
      call. = FALSE
    )
  }

  ## a row out of a continuous fit is refused before any fit where the response
  ## plainly is one: without a family, a response fit is binary exactly when its
  ## response is 0/1 valued, and a family that says gaussian is continuous; any
  ## other family is read after the fit
  if (
    !is.null(rspWeights) &&
      (if (!familyGiven) {
        !responseIsZeroOne(matchedCall, callingEnv)
      } else {
        familyIsPlainlyGaussian(
          givenResponseFamily(matchedCall, args.rsp),
          callingEnv
        )
      })
  ) {
    refuseRowsOutOfResponseFit(rspWeights, popWeights)
  }

  ## the response fit's weights come by weights.rsp alone, and their reading
  ## says how it reads them; both refused before anything is fit
  if (
    "weights" %in%
      argsRspNames &&
      !argsListElementIsNull(matchedCall[["args.rsp"]], args.rsp, "weights")
  ) {
    stop(
      "args.rsp gives 'weights': the response fit's own weights are bartc's weights.rsp, and the ",
      "population weights that every average reads are 'weights'",
      call. = FALSE
    )
  }
  if (
    is.null(rspWeights) &&
      (!is.null(matchedCall[["weights.type"]]) ||
        "weights.type" %in% argsRspNames)
  ) {
    stop(
      "weights.type says how the response fit reads weights.rsp, and without weights.rsp the response ",
      "fit is unweighted; drop weights.type, or give weights.rsp",
      call. = FALSE
    )
  }

  ## a response model fit by stan4bart cannot read weights as counts, which is
  ## refused before the treatment model is fit
  if (
    !is.null(rspWeights) &&
      (!is.null(matchedCall[["parametric"]]) ||
        (!is.null(matchedCall[["group.by"]]) && use.ranef))
  ) {
    weightsType <- if (!is.null(matchedCall[["weights.type"]])) {
      eval(matchedCall[["weights.type"]], callingEnv)
    } else if ("weights.type" %in% argsRspNames) {
      if (is.call(matchedCall[["args.rsp"]])) {
        eval(matchedCall[["args.rsp"]][["weights.type"]], callingEnv)
      } else {
        args.rsp[["weights.type"]]
      }
    }
    if (identical(weightsType, "frequency")) {
      refuseFrequencyWeightsForStan4Bart(!is.null(matchedCall[["parametric"]]))
    }
  }

  ## the grouping factor is resolved once, so the treatment fit, the response
  ## fit and the group-level estimands all see the same levels; the call keeps
  ## the user's expression, which is what the model formulas name
  group.by <- if (!is.null(matchedCall[["group.by"]])) {
    eval(
      redirectCall(matchedCall, quoteInNamespace(getGroupBy)),
      envir = callingEnv
    )
  } else {
    NULL
  }

  ## the treatment is checked over the rows subset keeps, on every route: the
  ## propensity fits would read it, and with none or given scores the response
  ## fit would read any numbers as a treatment
  z <- stopIfTreatmentNotBinary(
    matchedCall,
    callingEnv,
    forwarded$written[["treatment"]]
  )
  if (
    method.rsp == "tmle" &&
      isTRUE(group.effects) &&
      !is.null(z) &&
      "group.by" %not_in% argsRspNames
  ) {
    refuseGroupsOfOneArm(group.by, z)
  }
  ## bcf refuses a parametric equation itself
  if (method.rsp != "bcf") {
    stopIfParametricMissing(
      withDot(matchedCall, callingEnv),
      callingEnv,
      use.ranef
    )
  }
  offsetOf <- function(model, args, hurdle = FALSE) {
    resolveOffset(
      model,
      asWritten$call,
      args,
      asWritten$env,
      hurdle,
      names(naAnswer$read)
    )
  }
  offsets <- list()
  offsets$rsp <- offsetOf(
    "rsp",
    args.rsp,
    identical(
      offRouteFamily(givenResponseFamily(matchedCall, args.rsp), callingEnv),
      "hurdle.lognormal"
    )
  )

  fit.trt <- p.score <- samples.p.score <- groupColumns.trt <- groupName.trt <- NULL
  ## an args.trt entry reaches no fit where there is no propensity model to fit
  ## an entry of NULL gives nothing, and is not among the names
  argsTrtGiven <- function() {
    given <- argsListNames(matchedCall[["args.trt"]], args.trt)
    given[
      !vapply(
        given,
        function(name) {
          argsListElementIsNull(matchedCall[["args.trt"]], args.trt, name)
        },
        NA
      )
    ]
  }
  reportUnusedArgsTrt <- function(reason) {
    unread <- c(
      if (!is.null(matchedCall[["offset.trt"]])) "offset.trt",
      if (hasArgsList(matchedCall[["args.trt"]], args.trt)) argsTrtGiven()
    )
    overridden <<- c(
      overridden,
      structure(rep.int(reason, length(unread)), names = unread)
    )
  }
  if (is.numeric(method.trt)) {
    method.trt <- if (!is.null(naAnswer$scores)) {
      naAnswer$scores
    } else {
      givenScoresOnRowsKept(method.trt, matchedCall, callingEnv)
    }
    refuseScoresOutOfRange(method.trt)
    refuseScoresMissing(method.trt, method.rsp)
    if (!is.null(dim(method.trt))) {
      samples.p.score <- method.trt
      p.score <- apply(samples.p.score, 1L, mean)
    } else {
      p.score <- method.trt
    }
    method.trt <- "given"
    reportUnusedArgsTrt(
      "the propensity scores are given, so no propensity model is fit"
    )
  } else if (is.character(method.trt)) {
    method.trt <- method.trt[1L]
    if (method.trt %not_in% eval(formals(bartCause::bartc)$method.trt)) {
      stop(
        "method.trt must be in '",
        paste0(eval(formals(bartCause::bartc)$method.trt), collapse = "', '"),
        "'"
      )
    }

    if (method.trt == "none") {
      reportUnusedArgsTrt("method.trt = \"none\" fits no propensity model")
    }
    treatmentCall <- switch(
      method.trt,
      glm = redirectCall(matchedCall, quoteInNamespace(getGLMTreatmentFit)),
      bart = redirectCall(matchedCall, quoteInNamespace(getBartTreatmentFit)),
      none = NULL
    )

    trtEnv <- callingEnv
    if (!is.null(treatmentCall)) {
      ## the treatment is the propensity model's response, not among its
      ## predictors
      withoutTreatment <- function(call, env) {
        withPropensityEquations(call, env, treated, treatmentVars)
      }
      treatmentCall <- withDot(treatmentCall, callingEnv, TRUE)
      ## weights.type says how the response fit reads its weights; the
      ## propensity fit is not given them
      if (!is.null(treatmentCall[["weights.type"]])) {
        treatmentCall[["weights.type"]] <- NULL
      }
      ## a family written in the call is the response fit's; the propensity
      ## fit's comes from args.trt, and is a probit BART or a binomial glm
      ## without one
      if (!is.null(treatmentCall[["family"]])) {
        treatmentCall[["family"]] <- NULL
      }
      if (method.trt == "glm" && !is.null(popWeights)) {
        ## glm's prior weights, at mean 1 over the rows modeled: its starting
        ## values are taken from the weights, and at a survey's scale it
        ## diverges; the estimate does not depend on their scale
        trtEnv <- new.env(parent = callingEnv)
        weightsName <- uniqueName("w", matchedCall, callingEnv)
        trtEnv[[weightsName]] <- popWeights$full / mean(popWeights$value)
        treatmentCall[["weights"]] <- as.symbol(weightsName)
      } else if (!is.null(treatmentCall[["weights"]])) {
        ## a BART propensity model is a probit unless args.trt gives it a
        ## family, and neither has a weighted form
        treatmentCall[["weights"]] <- NULL
        if (method.rsp %in% c("p.weight", "tmle")) {
          message(
            "the propensity score model is fit unweighted by BART, so its scores are the sample's; ",
            "if sampling depended on treatment, method.trt = \"glm\" fits it with the weights"
          )
        }
      }
      ## values that the call has by the names of columns are of both models, and
      ## can name those that the outcome's alone has. Where args.rsp has the
      ## argument, the call's is the propensity model's alone.
      if (method.trt == "bart") {
        treatmentCall <- withoutOutcomeColumns(
          treatmentCall,
          trtEnv,
          data,
          withoutTreatment(treatmentCall, trtEnv)$call[["confounders"]],
          function(names) {
            namesTreatment(names) |
              names %in% c(names(treated$terms), names(treatmentVars))
          },
          setdiff(
            c(
              "split.probs",
              "n.cuts",
              "monotone",
              if (stan4bartRoute) "bart_args"
            ),
            c(argsRspNames, responseBartArgs)
          )
        )
      }
      if (hasArgsList(matchedCall[["args.trt"]], args.trt)) {
        treatmentCall <- takeOverridden(addArgsList(
          treatmentCall,
          matchedCall[["args.trt"]],
          args.trt,
          "args.trt"
        ))
        ## a glm fit takes the arguments of glm, and the others of the list
        ## are dropped by the call's builder
        if (method.trt == "glm") {
          unread <- setdiff(
            argsTrtGiven(),
            glmTreatmentArguments(matchedCall, use.ranef)
          )
          overridden <- c(
            overridden,
            structure(
              rep.int(
                "not an argument of the glm propensity model",
                length(unread)
              ),
              names = unread
            )
          )
        } else if ("treatment.split.prob" %in% names(treatmentCall)) {
          treatmentCall[["treatment.split.prob"]] <- NULL
          if ("treatment.split.prob" %in% argsTrtGiven()) {
            overridden <- c(
              overridden,
              c(
                treatment.split.prob = "the propensity model does not split on the treatment"
              )
            )
          }
        }
      }
      treatmentCall <- withDot(treatmentCall, trtEnv, TRUE)
      hasConfounders <- !is.null(treatmentCall[["confounders"]])
      without <- withoutTreatment(treatmentCall, trtEnv)
      treatmentCall <- without$call
      if (hasConfounders && is.null(treatmentCall[["confounders"]])) {
        stop(
          "the propensity score model has no confounders: it leaves out the terms that read the ",
          "treatment, and all of them do; add a confounder that does not, or use method.trt = \"none\"",
          call. = FALSE
        )
      }
      reportVariablesLost(without)
      treatmentCall <- dropRngSeed(treatmentCall)
      treatmentCall <- withoutNaAction(treatmentCall, trtEnv, FALSE)

      if (!is.null(treatmentCall[["crossvalidate"]])) {
        treatmentCall[["crossvalidate"]] <- if (is.logical(crossvalidate)) {
          crossvalidate
        } else {
          crossvalidate == "trt"
        }
      }

      if (!is.null(seed) && method.trt == "bart") {
        treatmentCall$seed <- sample.int(.Machine$integer.max, 1L)
      }
      offsets$trt <- offsetOf("trt", args.trt)
      trtEnv <- new.env(parent = trtEnv)
      treatmentCall <- withOffset(treatmentCall, offsets$trt, trtEnv)

      if (verbose) {
        cat("fitting treatment model via method '", method.trt, "'\n", sep = "")
      }

      massign[
        fit.trt,
        p.score,
        samples.p.score,
        groupColumns.trt,
        groupName.trt
      ] <-
        withBartcCall(eval(treatmentCall, envir = trtEnv), sysCall)
    }
  } else {
    stop(
      "method.trt must be in '",
      paste0(eval(formals(bartCause::bartc)$method.trt), collapse = "', '"),
      "' or a fixed vector"
    )
  }

  if (
    !is.logical(p.scoreAsCovariate) ||
      length(p.scoreAsCovariate) != 1L ||
      is.na(p.scoreAsCovariate)
  ) {
    ## a numeric vector here is almost always p.score = <vector> partial-matching
    ## this formal, since bartc() has no p.score of its own
    hint <- if (is.numeric(p.scoreAsCovariate)) {
      "; to supply propensity scores directly, use method.trt = <vector>"
    } else {
      ""
    }
    stop("p.scoreAsCovariate must be a single TRUE or FALSE", hint)
  }
  if (method.rsp %in% c("p.weight", "tmle") && method.trt == "none") {
    stop(
      "response method '",
      method.rsp,
      "' requires propensity score estimation"
    )
  }
  if (
    method.rsp %in%
      c("bart", "bcf") &&
      p.scoreAsCovariate == FALSE &&
      method.trt != "none"
  ) {
    warning(
      "for response method '",
      method.rsp,
      "', propensity score not used unless included as covariate"
    )
  }
  if (
    !is.null(matchedCall$p.scoreAsCovariate) &&
      p.scoreAsCovariate == TRUE &&
      method.trt == "none"
  ) {
    warning("p.scoreAsCovariate == TRUE requires method.trt != 'none'")
  }

  responseCall <- switch(
    method.rsp,
    bcf = redirectCall(matchedCall, quoteInNamespace(getBCFResponseFit)),
    bart = redirectCall(matchedCall, quoteInNamespace(getBartResponseFit)),
    p.weight = redirectCall(
      matchedCall,
      quoteInNamespace(getPWeightResponseFit)
    ),
    tmle = redirectCall(matchedCall, quoteInNamespace(getTMLEResponseFit))
  )

  argsToAdd <- names(matchedCall) %in%
    names(formals(getBartResponseFit)) &
    names(matchedCall) %not_in% names(responseCall)
  if (any(argsToAdd)) {
    for (argName in names(matchedCall)[argsToAdd]) {
      responseCall[[argName]] <- matchedCall[[argName]]
    }
  }

  if (!is.null(matchedCall$commonSup.rule)) {
    if (is.null(matchedCall$commonSup.cut)) {
      commonSup.cut <- eval(formals(bartCause::bartc)$commonSup.cut)[match(
        commonSup.rule,
        eval(formals(bartCause::bartc)$commonSup.rule)
      )]
    }
    responseCall$commonSup.rule <- commonSup.rule[1L]
    responseCall$commonSup.cut <- commonSup.cut[1L]
  } else {
    responseCall$commonSup.rule <- "none"
    responseCall$commonSup.cut <- NA_real_
  }

  responseCall <- addCallDefaults(responseCall, bartCause::bartc)
  if ("verbose" %in% names(responseCall)) {
    responseCall[[which(names(responseCall) == "verbose")]] <- verbose
  }

  ## the response fit takes weights.rsp, and is unweighted without it
  if (!is.null(matchedCall[["weights.rsp"]])) {
    responseCall[["weights"]] <- matchedCall[["weights.rsp"]]
  } else if (!is.null(responseCall[["weights"]])) {
    responseCall[["weights"]] <- NULL
  }

  ## what is bound here is seen before the variables of the caller's that the
  ## response fit reads, so it goes by names that no caller writes
  evalEnv <- new.env(parent = callingEnv)
  ## the propensity-weighted estimators average with the population weights,
  ## handed over on the rows modeled
  if (method.rsp %in% c("tmle", "p.weight") && !is.null(popWeights)) {
    evalEnv$.bartc.pop.weights <- popWeights$value
    responseCall$pop.weights <- quote(.bartc.pop.weights)
  }
  if (
    (p.scoreAsCovariate || method.rsp %in% c("tmle", "p.weight")) &&
      !is.null(p.score)
  ) {
    evalEnv$.bartc.p.score <- p.score
    responseCall$p.score <- quote(.bartc.p.score)

    if ("samples.p.score" %in% names(formals(eval(responseCall[[1L]])))) {
      evalEnv$.bartc.samples.p.score <- samples.p.score
      responseCall$samples.p.score <- quote(.bartc.samples.p.score)
    }
  }

  if (hasArgsList(matchedCall[["args.rsp"]], args.rsp)) {
    responseCall <- takeOverridden(addArgsList(
      responseCall,
      matchedCall[["args.rsp"]],
      args.rsp,
      "args.rsp"
    ))
  }
  responseCall <- withDot(responseCall, evalEnv)
  ## an args.rsp weights of NULL gives nothing: the response fit's weights are weights.rsp's
  if ("weights" %in% argsRspNames) {
    responseCall[["weights"]] <- NULL
    if (!is.null(matchedCall[["weights.rsp"]])) {
      responseCall[["weights"]] <- matchedCall[["weights.rsp"]]
    }
  }
  responseCall <- withOffset(responseCall, offsets$rsp, evalEnv, TRUE)
  if (length(treated$other) > 0L) {
    evalEnv$.bartc.columns.other <- treated$other
    responseCall[["columns.other"]] <- quote(.bartc.columns.other)
  }
  ## stan4bart reads the family as written and follows the response without
  ## one, which is what "auto" says
  if (
    stan4bartRoute &&
      !is.null(responseCall[["family"]]) &&
      (is.character(responseCall[["family"]]) ||
        is.symbol(responseCall[["family"]])) &&
      identical(familyToken(responseCall[["family"]], callingEnv), "auto")
  ) {
    responseCall[["family"]] <- NULL
  }
  responseCall <- dropRngSeed(responseCall)
  responseCall <- withoutNaAction(responseCall, evalEnv)
  ## a value written in the call that a list takes the place of in the response
  ## fit reaches no fit where the propensity fit does not read it either: a glm
  ## fit, which reads only glm's arguments, or a BART fit whose own list names it
  argsTrtNames <- if (hasArgsList(matchedCall[["args.trt"]], args.trt)) {
    argsListNames(matchedCall[["args.trt"]], args.trt)
  } else {
    character()
  }
  trtReads <- switch(
    method.trt,
    bart = bartTreatmentArguments(),
    glm = glmTreatmentArguments(matchedCall, use.ranef),
    character()
  )
  if (
    !is.null(treatment.split.prob) && "treatment.split.prob" %in% argsRspNames
  ) {
    overridden <- c(
      overridden,
      c(
        treatment.split.prob = "args.rsp gives 'treatment.split.prob', which governs in the response fit"
      )
    )
  }
  ## the propensity fit reads no family written in the call, only args.trt's
  trtReads <- setdiff(trtReads, "family")
  overridden <- c(
    overridden,
    methodArgumentsUnused(
      method.rsp,
      c(setdiff(names(matchedCall), names(formals(bartc))), argsRspNames),
      if (method.trt == "bart") argsTrtGiven()
    )
  )
  for (name in intersect(
    setdiff(names(matchedCall)[-1L], c("", names(formals(bartc)))),
    argsRspNames
  )) {
    if (name %in% trtReads && name %not_in% argsTrtNames) {
      next
    }
    overridden <- c(
      overridden,
      structure(
        paste0(
          "args.rsp gives '",
          name,
          "', which governs in the response fit"
        ),
        names = name
      )
    )
    if (method.trt == "bart" && name %in% argsTrtNames && name %in% trtReads) {
      overridden <- c(
        overridden,
        structure(
          paste0(
            "args.trt gives '",
            name,
            "', which governs in the propensity fit"
          ),
          names = name
        )
      )
    }
  }

  ## crossvalidation tunes the tree prior with xbart, which has no multi-forest
  ## form; refuse it here rather than let the argument reach the fitter as a
  ## silent no-op. 'trt' still crossvalidates the treatment model only.
  if (
    method.rsp == "bcf" &&
      (isTRUE(crossvalidate) || identical(crossvalidate, "rsp"))
  ) {
    stop(
      "crossvalidate is not supported for response method 'bcf'; the crossvalidation engine has no multi-forest form, so the tree prior's 'k' cannot be tuned. Use method.rsp = 'bart' to crossvalidate the response model"
    )
  }

  if (!is.null(responseCall[["crossvalidate"]])) {
    responseCall[["crossvalidate"]] <- if (is.logical(crossvalidate)) {
      crossvalidate
    } else {
      crossvalidate == "rsp"
    }
  }

  if (!is.null(seed)) {
    responseCall$seed <- sample.int(.Machine$integer.max, 1L)
  }

  if (verbose) {
    cat("fitting response model via method '", method.rsp, "'\n", sep = "")
  }

  fit <- data <- mu.hat.obs <- name.trt <- name.p.score <- trt <- sd.obs <-
    sd.cf <- commonSup.sub <- missingRows <- newGroup <- groupColumns <- groupName <- est <- fitPars <- NULL
  assignAll(withBartcCall(eval(responseCall, envir = evalEnv), sysCall))
  ## each argument is named once for each reason, though both fits dropped it
  reports <- c(
    overridden[!duplicated(paste(names(overridden), overridden))],
    argumentReports$gathered[
      !(startsWith(argumentReports$gathered, "bart_args gives") &
        names(argumentReports$gathered) %in% argumentReports$used)
    ]
  )
  argumentReports$gathered <- NULL
  warnArgumentsNotUsed(mergeArgumentReports(reports))

  ## name.p.score is the design column the response fitter actually put the
  ## propensity score in, carried out the same way name.trt is: predict must
  ## not re-derive it, since no rule over the column names can tell the score
  ## from a confounder whose own name starts with the score's stem
  ## both weight vectors are kept over every row an effect is estimated for,
  ## the missing-response rows included, NULL where not given
  ## the posterior draws are kept once, in fit.rsp and fit.trt: mu.hat.obs,
  ## mu.hat.cf and samples.p.score are read out of them when asked for (see
  ## R/draws.R). The exception is a matrix of propensity draws that was given,
  ## which no fit holds. combineChains records how the fits' draws were laid out.
  if (!is.null(popWeights)) {
    stopIfNoWeight(
      popWeights$value[commonSup.sub],
      trt[commonSup.sub],
      estimand
    )
  }
  combineChains <- combineChainsRecord(mu.hat.obs, samples.p.score)
  fit <- restoreGeneratedNames(fit, forwarded$generated)
  fit.trt <- restoreGeneratedNames(fit.trt, forwarded$generated)
  if (inherits(fit.trt, "glm")) {
    ## a coefficient has the name of its term, as in a glm of the term itself
    for (name in besideData$columns) {
      quoted <- deparse1(as.name(name), backtick = TRUE)
      names <- names(fit.trt$coefficients)
      names(fit.trt$coefficients) <- sub(quoted, name, names, fixed = TRUE)
    }
  }
  result <- namedList(
    fit.rsp = fit,
    data.rsp = data,
    fit.trt,
    p.score,
    method.rsp,
    method.trt,
    estimand,
    commonSup.rule,
    commonSup.cut,
    name.trt,
    name.p.score,
    trt,
    sd.obs,
    sd.cf,
    commonSup.sub,
    missingRows,
    est,
    fitPars,
    weights = if (!is.null(popWeights)) popWeights$value else NULL,
    weights.rsp = if (!is.null(rspWeights)) rspWeights$value else NULL,
    combineChains,
    call = givenCall
  )
  ## keepCall = FALSE stores no call, as base R fits that keep none do
  if (is.null(result[["call"]])) {
    result[["call"]] <- NULL
  }
  if (!is.null(naAnswer$omitted)) {
    result[["na.action"]] <- naAnswer$omitted
    ## fitted puts these rows back, in the group their treatment says
    if (inherits(naAnswer$omitted, "exclude")) {
      result[["trt.excluded"]] <- treatmentOfRowsLeftOut(
        naAnswer$excluded,
        codedTreatment$levels
      )
    }
  }
  ## the expressions that predict reads on new rows for the columns made of the
  ## values an 'na.action' returned
  if (length(naAnswer$read) > 0L) {
    result[["readColumns"]] <- naAnswer$read
  }
  if (length(newRows) > 0L) {
    result[["newRows"]] <- newRows
  }
  if (length(besideData$beside) > 0L) {
    result[["besideData"]] <- besideData$beside
  }
  if (method.trt == "given" && !is.null(samples.p.score)) {
    result[["samples.p.score"]] <- samples.p.score
  }
  if (!is.null(codedTreatment)) {
    result[["levels.trt"]] <- codedTreatment$levels
  }
  ## and of the terms that read the treatment
  if (!is.null(treated$treatment)) {
    result[["treated"]] <- treated[c("treatment", "read")]
  }
  ## the draws at a new group of the rows missing both a group stan4bart fits
  ## and a response, made once and kept (newGroupDraws)
  if (!is.null(newGroup)) {
    result[["newGroup.rsp"]] <- newGroup
  }
  ## what predict reads of the models' offsets
  if (length(offsets) > 0L) {
    result[["offsets"]] <- lapply(offsets, `[[`, "record")
  }
  ## the copies of the grouping variables that the stan4bart fits' groups read,
  ## holding a group of its own for each row missing one (withOwnGroups)
  groupColumns <- c(groupColumns, groupColumns.trt)
  if (length(groupColumns) > 0L) {
    result[["groupColumns"]] <- groupColumns[!duplicated(names(groupColumns))]
  }

  ## sate, ite and the propensity weighted estimates read the response of rows
  ## of weight 0 too
  if (
    responseIsBinary(result) &&
      !all(observedResponse(result) %in% c(0, 1, NA, NaN))
  ) {
    stop(
      "the response of a binary fit must be 0 or 1 in every row, also where the weight is 0; give any other row a 0 or a 1, or leave it out with 'subset'",
      call. = FALSE
    )
  }

  ## a row out of a continuous response fit has no noise scale for its
  ## counterfactual, and one out of a hurdle fit no predicted outcomes, so
  ## it cannot be in an average; with a family given, the fit says which it is
  if (
    !is.null(rspWeights) && responseKind(result) %in% c("continuous", "hurdle")
  ) {
    refuseRowsOutOfResponseFit(
      rspWeights,
      popWeights,
      responseKind(result) == "hurdle"
    )
  }
  ## the column that predict puts new rows' groups in, for each model but where it
  ## works them out at both treatments, and the models that it is a predictor of
  groupNames <- c(
    rsp = if (!any(groupName %in% names(treated$read))) groupName,
    trt = groupName.trt
  )
  if (length(groupNames) > 0L) {
    result[["groupNames"]] <- groupNames
    isFixed <- c(
      rsp = groupIsFixed(responseCall, responseCall, evalEnv),
      trt = !is.null(groupName.trt) &&
        groupIsFixed(treatmentCall, treatmentCall, trtEnv)
    )
    result[["fixedGroups"]] <- names(isFixed)[isFixed]
  }
  if (!is.null(matchedCall[["group.by"]])) {
    result[["group.by"]] <- group.by
    if (use.ranef) {
      result[["use.ranef"]] <- use.ranef
    }
    if (group.effects) result[["group.effects"]] <- group.effects
  }
  ## combineChains = TRUE collapses mu.hat.obs to 2-D, so its own dims cannot
  ## be trusted for the chain count; every response fitter's own object
  ## (dbarts's bart/bartBCF, both of which record n.chains directly) survives
  ## that collapse, so read it from there and fall back to the old dim-based
  ## guess only when a fit object does not carry one
  result$n.chains <- if (!is.null(fit[["n.chains"]])) {
    fit[["n.chains"]]
  } else if (length(dim(mu.hat.obs)) > 2L) {
    dim(mu.hat.obs)[1L]
  } else {
    1L
  }

  if (!is.null(seed)) {
    result$seed <- .GlobalEnv$.Random.seed

    restoreSeed(oldSeed)
  } else {
    if (!exists(".Random.seed", .GlobalEnv)) {
      runif(1L)
    }
    result$seed <- .GlobalEnv$.Random.seed
  }

  ## a counted Student t fit carries a marker for its tables (studentTablesOf)
  if (responseIsStudent(result) && responseFitWeightsAreCounts(result)) {
    result[["studentMarker"]] <- new.env(parent = emptyenv())
  }

  class(result) <- "bartcFit"
  result
}

## What the response fit's outcome is, read from its family: "binary" (probit
## or logistic), "count" (negative binomial), "hurdle" (a zero part and a
## lognormal positive part, whose outcomes dbarts draws), "continuous", which
## has a residual standard deviation, drawn or held, or "other", whose
## outcomes bartc does not draw. A fit that names no family, as one made
## before dbarts 1.0-0, is binary where it has no sigma.
responseKind <- function(object) {
  fit <- object$fit.rsp
  if (inherits(fit, "stan4bartFit")) {
    return(if (fit$family$family != "gaussian") "binary" else "continuous")
  }
  family <- fit[["family"]]
  named <- is.character(family) && length(family) == 1L
  if (named && family %in% c("probit", "logistic")) {
    return("binary")
  }
  if (named && family == "nbinom") {
    return("count")
  }
  if (inherits(fit, "bartHurdle")) {
    return("hurdle")
  }
  ## a held sigma lives only in the fit's $fixed
  hasSigma <- !is.null(fit[["sigma"]]) || !is.null(heldSigma(object))
  if (hasSigma) {
    "continuous"
  } else if (named) {
    "other"
  } else {
    "binary"
  }
}

## The refusal of what needs draws of the outcome of a response fit bartc
## does not draw them for: the summary 'target' named, or else any result.
## Every family bartc fits is drawn; a fit of another kind is refused here.
stopIfNoOutcomeDraws <- function(object, target = NULL) {
  if (responseKind(object) != "other") {
    return(invisible(NULL))
  }
  family <- object$fit.rsp[["family"]]
  if (is.null(target)) {
    stop(
      "bartc cannot draw outcomes of a ",
      family,
      " fit. Use extract(fit, \"mu.1\") for expected outcomes, ",
      "or summary(fit, target = \"cate\")",
      call. = FALSE
    )
  }
  stop(
    "bartc cannot draw outcomes of a ",
    family,
    " fit, which target = \"",
    target,
    "\" needs. ",
    "Use target = \"cate\"",
    if (identical(target, "pate")) {
      ", or pate.style = \"var.exp\" with ci.style = \"norm\""
    },
    ", or extract(fit, \"mu.1\") for expected outcomes",
    call. = FALSE
  )
}

responseIsBinary <- function(object) responseKind(object) == "binary"

## Whether the response fit's residuals are Student t, whose scale is sigma
## and whose degrees of freedom are drawn or held with it
responseIsStudent <- function(object) {
  !inherits(object$fit.rsp, "stan4bartFit") &&
    identical(object$fit.rsp[["family"]], "student")
}

## Whether dbarts draws the response fit's outcomes, as its posterior
## predictive distribution, rather than bartc from the expected values: those
## of a hurdle fit, which are not a function of their expected value alone, and
## those of a Student t fit, whose noise is t
outcomesDrawnByDbarts <- function(object) {
  responseKind(object) == "hurdle" || responseIsStudent(object)
}

## A Student t response fit's degrees of freedom, one per draw, the chains one
## after another as summary combines sigma
studentDfDraws <- function(object) as.vector(t(studentDfByChain(object)))

## Whether the response fit has a residual standard deviation, drawn or held
responseHasSigma <- function(object) responseKind(object) == "continuous"

## The negative binomial shape draws of a count response fit, in the layout
## [n.chains, n.samples], a held shape repeated 'n.samples' times.
shapeDraws <- function(object, n.samples) {
  fit <- object$fit.rsp
  held <- fit[["fixed"]][["shape"]]
  if (!is.null(held)) {
    return(matrix(held, object$n.chains, n.samples))
  }
  matrix(extract(fit, "shape", combineChains = FALSE), object$n.chains)
}

## The residual standard deviation a dbarts response fit holds fixed
## (family = gaussian(sigma = fixed(v)), or aft), a single number, else NULL.
heldSigma <- function(object) {
  fit <- object$fit.rsp
  if (inherits(fit, "stan4bartFit") || is.null(fit)) {
    return(NULL)
  }
  fit[["fixed"]][["sigma"]]
}


## A row with weights.rsp 0 is out of a continuous response fit, so it has no
## noise scale for its counterfactual and cannot be in an average its
## population weight is positive in; out of a hurdle fit ('hurdle'), it has no
## predicted outcomes.
refuseRowsOutOfResponseFit <- function(rspWeights, popWeights, hurdle = FALSE) {
  outOfFit <- rspWeights$value <= 0 &
    (if (is.null(popWeights)) TRUE else popWeights$value > 0)
  if (!any(outOfFit)) {
    return(invisible(NULL))
  }
  bad <- rspWeights$rows[outOfFit]
  stop(
    if (length(bad) > 1L) "rows " else "row ",
    paste0(head(bad, 5L), collapse = ", "),
    if (length(bad) > 5L) paste0(" and ", length(bad) - 5L, " more") else "",
    if (length(bad) > 1L) " have" else " has",
    " weights.rsp 0 but a positive population weight: a row out of the response fit has no ",
    if (hurdle) "predicted outcomes" else "noise scale for its counterfactual",
    "; give it a positive weights.rsp, or a population weight of 0; a row that is to be in the treatment ",
    "model only is given an NA response and a population weight of 0",
    call. = FALSE
  )
}

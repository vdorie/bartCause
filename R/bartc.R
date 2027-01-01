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
  sysCall <- sys.call()
  env <- parent.frame()
  matchedCall <- withoutNullOffsets(
    matchedCall,
    env,
    if (!missing(data)) data
  )
  refuseOffsetNames(names(matchedCall))
  seed <- resolveSeedNA(seed, "bartc")
  for (name in c("method.rsp", "estimand", "commonSup.rule")) {
    choices <- eval(formals(bartCause::bartc)[[name]])
    chosen <- get(name)
    if (!is.character(chosen) || chosen[1L] %not_in% choices) {
      stop(name, " must be in '", paste0(choices, collapse = "', '"), "'")
    }
    assign(name, chosen[1L])
  }
  scores <- NULL
  if (is.numeric(method.trt)) {
    scores <- method.trt
    method.trt <- "given"
  } else {
    choices <- eval(formals(bartCause::bartc)$method.trt)
    if (!is.character(method.trt) || method.trt[1L] %not_in% choices) {
      stop(
        "method.trt must be in '",
        paste0(choices, collapse = "', '"),
        "'",
        if (!is.character(method.trt)) " or a fixed vector"
      )
    }
    method.trt <- method.trt[1L]
  }
  if (
    length(crossvalidate) != 1L ||
      crossvalidate %not_in% c(TRUE, FALSE, "rsp", "trt")
  ) {
    stop("crossvalidate must be one of TRUE, FALSE, 'rsp', or 'trt'")
  }
  readsScores <- method.rsp %in% c("p.weight", "tmle")
  checkScoreAsCovariate(
    p.scoreAsCovariate,
    !is.null(matchedCall$p.scoreAsCovariate),
    method.rsp,
    method.trt
  )

  ## the arguments as the user wrote them: those of the models, and the settings
  ## of the fits, which each evaluates itself
  written <- writtenArguments(matchedCall, env)
  givenCall <- if (keepCall) {
    asWritten(matchedCall[[1L]], written)
  }
  isSetting <- names(written) %not_in%
    c(names(formals(bartCause::bartc)), "na.action")
  settings <- lapply(written[isSetting], settingFrom, env)
  own <- lapply(c(rsp = "args.rsp", trt = "args.trt"), function(name) {
    of <- written[[name]]
    readArgsList(of, if (!isListCall(of$expr)) get(name), name, env)
  })
  if (!is.null(own$rsp$model$weights$expr)) {
    stop(
      "args.rsp gives 'weights': the response fit's own weights are bartc's weights.rsp, and the ",
      "population weights that every average reads are 'weights'",
      call. = FALSE
    )
  }
  own$rsp$model$weights <- NULL
  action <- if ("na.action" %in% names(written)) {
    asNaAction(eval(written$na.action$expr, written$na.action$env), env)
  }

  ## what a list or the call has that no fit reads is named, with the reason, in
  ## one warning when the fits are done
  notUsed <- character()
  addNotUsed <- function(names, reason) {
    reasons <- structure(rep.int(reason, length(names)), names = names)
    notUsed <<- c(notUsed, reasons)
  }
  previousReports <- as.list(argumentReports)
  argumentReports$gathered <- argumentReports$used <- character()
  on.exit(list2env(previousReports, argumentReports), add = TRUE)
  for (model in names(own)) {
    ofList <- own[[model]]$settings
    if ("na.action" %in% names(ofList)) {
      ofModelAlone <- asNaAction(eval(ofList$na.action, env), env)
      if (identical(ofModelAlone, stats::na.fail) && is.null(action)) {
        action <- ofModelAlone
      } else if (
        !is.null(ofModelAlone) && !identical(ofModelAlone, stats::na.pass)
      ) {
        addNotUsed(
          "na.action",
          paste0(
            "it is not applied to one model alone; to apply it to the whole ",
            "analysis, give 'na.action' to 'bartc' itself"
          )
        )
      }
      own[[model]]$settings$na.action <- NULL
    }
  }
  ## those that an args list gives, but for a NULL, which gives nothing
  givenBy <- lapply(own, function(of) {
    c(
      names(Filter(function(e) !is.null(e$expr), of$model)),
      names(Filter(Negate(is.null), of$settings))
    )
  })

  models <- c("rsp", if (method.trt %not_in% c("none", "given")) "trt")
  isOfModel <- names(written) %in%
    c(modelArguments, "weights.rsp", "offset.rsp", "offset.trt")
  isUnread <- names(written) == "offset.trt" & !"trt" %in% models
  data.expr <- written$data$expr
  written <- written[isOfModel & !isUnread & names(written) != "data"]
  for (model in models) {
    ofList <- own[[model]]$model
    isOffset <- names(ofList) == "offset"
    names(ofList)[isOffset] <- "own.offset"
    names(ofList) <- sprintf("%s.%s", names(ofList), model)
    written[names(ofList)] <- ofList
  }

  dataValue <- if (!missing(data)) data
  rows <- withSeedGiven(
    seed,
    readRows(
      written,
      dataValue,
      models,
      env,
      action,
      scores,
      readsScores || p.scoreAsCovariate
    )
  )

  ## what the response model is, and whether it can be fit
  responseFamily <- own$rsp$settings$family
  if (is.null(responseFamily)) {
    responseFamily <- settings$family
  }
  byStan4bart <- method.rsp != "bcf" && isSemiparametricOf(rows, "rsp")
  rows <- withCategoriesCoded(rows, responseFamily, env, byStan4bart)
  if (rows$isProbit) {
    responseFamily <- if (byStan4bart) quote(binomial("probit")) else "probit"
  }
  if (!byStan4bart) {
    refuseOffsetNames(names(matchedCall), taken = NULL)
    refuseFamilyOffRoute(responseFamily, env, method.rsp, crossvalidate)
  }
  ## the names alone are read of a prior written as k = chi(1.25, Inf)
  responseNames <- c(names(settings), names(own$rsp$settings))
  if (method.rsp == "bcf") {
    refuseKForBCF(responseNames)
  }
  popWeights <- rowWeights(rows, "weights")
  rspWeights <- rowWeights(rows, "weights.rsp")
  z <- rows$z$arm[rows$keptBy$rsp]
  groups <- ofModel(rows, "values", "group.by", "rsp")
  if (!is.null(groups)) {
    groups <- factor(groups[rows$keptBy$rsp])
  }
  ## the rows that an estimate is over, and those whose response the fit reads
  isIn <- if (is.null(popWeights)) {
    rep_len(TRUE, length(z))
  } else {
    popWeights$value > 0
  }
  isRecorded <- !is.na(rows$table[[rows$response]][rows$keptBy$rsp])
  if (!is.null(rspWeights)) {
    isRecorded <- isRecorded & rspWeights$value > 0
  }
  weightsType <- own$rsp$settings$weights.type
  if (is.null(weightsType)) {
    weightsType <- settings$weights.type
  }
  modelsRecorded <- method.rsp == "tmle" && !all(isRecorded[isIn])
  ## weights, counts and missing responses need the package
  if (method.rsp == "tmle") {
    isCounted <- !is.null(rspWeights) &&
      !byStan4bart &&
      weightsAreCounts(weightsType, responseFamily, env)
    if (!is.null(popWeights) || isCounted || modelsRecorded) {
      getTMLEFunction(!is.null(popWeights) || isCounted, modelsRecorded)
    }
    if (isCounted) {
      reportCountsNotWhole(rspWeights$value[isIn], rspWeights$rows[isIn], stop)
    }
  }
  ## an estimand that the weights and the treatment leave no weight is refused
  ## before anything is fit; a common support rule that leaves none, after
  if (!is.null(popWeights)) {
    stopIfNoWeight(popWeights$value, z, estimand)
  }
  if (method.rsp == "tmle") {
    stopIfTMLECannotTarget(popWeights$value, z, estimand, isRecorded)
  }
  if (method.rsp == "tmle" && isTRUE(group.effects) && !is.null(groups)) {
    refuseGroupsOfOneArm(groups, z, popWeights$value, estimand, isRecorded)
  }
  refuseResponseWeights(
    rows,
    rspWeights,
    popWeights,
    responseFamily,
    weightsType,
    env,
    byStan4bart
  )
  ## bcf refuses a parametric equation itself
  if (method.rsp != "bcf") {
    stopIfParametricMissing(rows)
  }
  if (!is.null(scores)) {
    refuseScoresOutOfRange(rows$scores)
    refuseScoresMissing(rows$scores, method.rsp)
  }

  ## the settings of a model's fit: those of the call, 'shared', and of its list,
  ## which governs
  settingsOf <- function(model, shared) {
    ofList <- own[[model]]$settings
    left <- overriddenSpellings(
      names(shared),
      names(ofList),
      paste0("args.", model)
    )
    notUsed <<- c(notUsed, left)
    shared <- shared[names(shared) %not_in% names(left)]
    shared[names(ofList)] <- ofList
    if (!is.null(seed) && !is.null(shared[["rngSeed"]])) {
      addNotUsed("rngSeed", "seed gives each fit its own seed, which governs")
      shared[["rngSeed"]] <- NULL
    }
    shared
  }
  isTreatment <- function(names) {
    names %in% c(rows$treatment, if (rows$hasData) deparse1(rows$z$expr))
  }
  ## and those that are worked out from it, which the propensity model leaves out
  isOfTreatment <- function(names) {
    isTreatment(names) |
      names %in%
        c(rows$reads, rows$computed, names(rows$sets), rows$treatmentFrom)
  }

  ## the propensity model
  propensity <- NULL
  trtReads <- character()
  if (method.trt %in% c("none", "given")) {
    addNotUsed(
      c(if ("offset.trt" %in% names(matchedCall)) "offset.trt", givenBy$trt),
      if (method.trt == "none") {
        "method.trt = \"none\" fits no propensity model"
      } else {
        "the propensity scores are given, so no propensity model is fit"
      }
    )
  } else {
    ## a BART propensity model has no weighted form. glm's prior weights are at
    ## mean 1 over the rows modeled: its starting values are taken from them, and
    ## at a survey's scale it diverges; the estimate does not depend on the scale.
    weights.trt <- rows$values$weights.trt
    if (method.trt == "glm" && "weights.trt" %not_in% names(written)) {
      if (!is.null(popWeights)) {
        weights.trt <- popWeights$full / mean(popWeights$value)
      }
    } else if (method.trt == "bart") {
      if (!is.null(weights.trt)) {
        weights.trt <- NULL
        message(
          "propensity score model is fit unweighted: BART's probit has no weighted form"
        )
      } else if (!is.null(popWeights) && readsScores) {
        message(
          "the propensity score model is fit unweighted by BART, so its scores are the sample's; ",
          "if sampling depended on treatment, method.trt = \"glm\" fits it with the weights"
        )
      }
    }
    model.trt <- modelOf(
      rows,
      "trt",
      env,
      weights = weights.trt,
      taken = all.vars(as.call(c(quote(c), settings, own$trt$settings)))
    )
    ## a family in the call is the response fit's, as weights.type is
    shared <- settings[names(settings) %not_in% c("weights.type", "family")]
    ## and values by the names of columns are of both models, and can name those
    ## that the outcome's alone has
    if (method.trt == "bart") {
      bartArgs.rsp <- if (byStan4bart) {
        given <- if ("bart_args" %in% names(own$rsp$settings)) {
          own$rsp$settings$bart_args
        } else {
          settings$bart_args
        }
        names(readAhead(readBartArgs(given, env)))
      }
      shared <- withoutOutcomeColumns(
        shared,
        env,
        model.trt,
        isOfTreatment,
        setdiff(
          c("split.probs", "n.cuts", "monotone", if (byStan4bart) "bart_args"),
          c(names(own$rsp$settings), bartArgs.rsp)
        )
      )
      trtReads <- setdiff(bartTreatmentArguments(), "family")
      if ("treatment.split.prob" %in% givenBy$trt) {
        addNotUsed(
          "treatment.split.prob",
          "the propensity model does not split on the treatment"
        )
      }
    } else {
      reads <- glmTreatmentArguments(model.trt)
      trtReads <- setdiff(reads, "family")
      addNotUsed(
        setdiff(givenBy$trt, reads),
        "not an argument of the glm propensity model"
      )
    }
    shared$crossvalidate <- isTRUE(crossvalidate) || crossvalidate == "trt"
    settings.trt <- settingsOf("trt", shared)
    settings.trt$treatment.split.prob <- NULL
    reportVariablesLost(model.trt$notes)
  }

  ## the response model's own settings
  treatment.split.prob <- treatmentSplitProbOf(treatment.split.prob)
  shared <- settings
  shared$commonSup.rule <- commonSup.rule
  if (is.null(matchedCall[["commonSup.rule"]])) {
    shared$commonSup.cut <- NA_real_
  } else {
    if (is.null(matchedCall[["commonSup.cut"]])) {
      choices <- eval(formals(bartCause::bartc)$commonSup.rule)
      commonSup.cut <- commonSup.cut[match(commonSup.rule, choices)]
    }
    shared$commonSup.cut <- commonSup.cut[1L]
  }
  shared$crossvalidate <- isTRUE(crossvalidate) || crossvalidate == "rsp"
  shared$treatment.split.prob <- treatment.split.prob
  settings.rsp <- settingsOf("rsp", shared)
  settings.rsp$family <- responseFamily
  ## stan4bart follows the response without a family, which is what "auto" says
  isAuto <- !is.null(responseFamily) &&
    (is.character(responseFamily) || is.symbol(responseFamily)) &&
    identical(familyToken(responseFamily, env), "auto")
  if (byStan4bart && isAuto) {
    settings.rsp$family <- NULL
  }
  if (method.rsp == "bcf" && isTRUE(eval(settings.rsp$crossvalidate, env))) {
    stop(
      "crossvalidate is not supported for response method 'bcf'; the crossvalidation engine has no multi-forest form, so the tree prior's 'k' cannot be tuned. Use method.rsp = 'bart' to crossvalidate the response model"
    )
  }
  prob <- treatmentSplitProbOf(eval(settings.rsp$treatment.split.prob, env))
  if (!is.null(prob)) {
    if (method.rsp == "bcf") {
      refuseSplitProbForBCF()
    }
    refuseTreatmentSplitTwiceAhead(
      settings.rsp$split.probs,
      settings.rsp$bart_args,
      env,
      byStan4bart,
      isTreatment
    )
  }
  if (
    !is.null(treatment.split.prob) && "treatment.split.prob" %in% givenBy$rsp
  ) {
    addNotUsed(
      "treatment.split.prob",
      "args.rsp gives 'treatment.split.prob', which governs in the response fit"
    )
  }
  given <- c(names(settings), givenBy$rsp)
  toTrt <- if (method.trt == "bart") givenBy$trt
  notUsed <- c(
    notUsed,
    notOfLists[names(notOfLists) %in% c(given, toTrt)],
    methodArgumentsUnused(method.rsp, given, toTrt)
  )
  ## a value in the call that args.rsp has too reaches no fit where the propensity
  ## fit does not read it either
  names.trt <- c(names(own$trt$model), names(own$trt$settings))
  for (name in intersect(names(settings), givenBy$rsp)) {
    if (name %in% trtReads && name %not_in% names.trt) {
      next
    }
    addNotUsed(
      name,
      paste0("args.rsp gives '", name, "', which governs in the response fit")
    )
    if (method.trt == "bart" && name %in% names.trt && name %in% trtReads) {
      addNotUsed(
        name,
        paste0(
          "args.trt gives '",
          name,
          "', which governs in the propensity fit"
        )
      )
    }
  }

  ## who has a response is modeled as who is treated is, or, for scores that are given,
  ## by BART with the settings of the response fit. What is said of single columns
  ## is said of another response.
  if (modelsRecorded) {
    method.rec <- if ("trt" %in% models) method.trt else "bart"
    settings.rec <- if ("trt" %in% models) settings.trt else settings.rsp
    notRead <- c(
      c("split.probs", "monotone", "keepTrees"),
      if (!"trt" %in% models) {
        c("family", "crossvalidate", "treatment.split.prob", "weights.type")
      },
      c("sigdf", "sigquant")
    )
    settings.rec <- settings.rec[names(settings.rec) %not_in% notRead]
    model.rec <- recordedModel(
      rows,
      isRecorded,
      isIn,
      env,
      if (method.rec == "glm") popWeights,
      all.vars(as.call(c(quote(c), settings.rec)))
    )
    if (method.rec == "glm") {
      refuseMissingForGLM(model.trt)
      refuseMissingForGLM(model.rec, ofRecorded = TRUE)
    }
  }

  keepsTrees <- function(settings) {
    isTRUE(as.logical(eval(settings$keepTrees, env)))
  }
  warnOfHeldTerms(
    rows,
    c(
      if (keepsTrees(settings.rsp)) "rsp",
      if (method.trt == "bart" && keepsTrees(settings.trt)) "trt"
    )
  )

  ## a bad n.threads of a fit by stan4bart is refused before any fit, that of
  ## the other model among them
  ofStan4bart <- c(
    if (byStan4bart) list(settings.rsp),
    if (method.trt == "bart" && isSemiparametricOf(rows, "trt")) {
      list(settings.trt)
    }
  )
  for (each in ofStan4bart) {
    checkedThreads(eval(each$n.threads, env))
  }

  ## the fits
  if (!is.null(seed)) {
    restoreSession <- seedRestorer()
    on.exit(restoreSession(), add = TRUE)
    set.seed(seed)
  }
  p.score <- samples.p.score <- NULL
  if (!is.null(scores)) {
    p.score <- rows$scores
    if (!is.null(dim(p.score))) {
      samples.p.score <- p.score
      p.score <- apply(samples.p.score, 1L, mean)
    }
  } else if ("trt" %in% models) {
    if (!is.null(seed) && method.trt == "bart") {
      settings.trt$seed <- sample.int(.Machine$integer.max, 1L)
    }
    if (verbose) {
      cat("fitting treatment model via method '", method.trt, "'\n", sep = "")
    }
    propensity <- withBartcCall(
      withGroupsExplained(
        fitPropensity(
          method.trt,
          model.trt,
          as.call(c(quote(bartc), settings.trt)),
          env
        ),
        isOfTreatment
      ),
      sysCall
    )
    if (method.trt == "glm") {
      propensity$fit <- withDataAsWritten(
        propensity$fit,
        rows,
        dataValue,
        data.expr
      )
    }
    p.score <- propensity$p.score
    samples.p.score <- propensity$samples
  }
  if (!is.null(seed)) {
    settings.rsp$seed <- sample.int(.Machine$integer.max, 1L)
  }
  if (verbose) {
    cat("fitting response model via method '", method.rsp, "'\n", sep = "")
  }
  responseCall <- as.call(c(quote(bartc), settings.rsp))
  outcome <- withBartcCall(
    fitOutcome(
      method.rsp,
      rows,
      responseCall,
      env,
      if (p.scoreAsCovariate || readsScores) p.score,
      rspWeights$full
    ),
    sysCall
  )
  if (modelsRecorded) {
    if (verbose) {
      cat(
        "fitting model of missing responses via method '",
        method.rec,
        "'\n",
        sep = ""
      )
    }
    if (!is.null(seed)) {
      settings.rec$seed <- sample.int(.Machine$integer.max, 1L)
    }
    outcome$p.recorded <- withBartcCall(
      fitRecorded(
        method.rec,
        model.rec,
        z,
        isIn,
        as.call(c(quote(bartc), settings.rec)),
        env,
        byDraw = !is.null(samples.p.score)
      ),
      sysCall
    )
  }
  if (readsScores) {
    ofScores <- readScoreSettings(
      method.rsp,
      responseCall,
      env,
      group.effects,
      verbose
    )
    kept <- c("fitPars", "seed.est", "n.threads")
    outcome[kept] <- ofScores[kept]
    group.effects <- ofScores$group.effects
  }
  ## each argument is named once for each reason, though both fits dropped it
  gathered <- argumentReports$gathered
  isGoverned <- startsWith(gathered, "bart_args gives") &
    names(gathered) %in% argumentReports$used
  argumentReports$gathered <- NULL
  warnArgumentsNotUsed(mergeArgumentReports(c(
    notUsed[!duplicated(paste(names(notUsed), notUsed))],
    gathered[!isGoverned]
  )))
  if (!is.null(popWeights)) {
    isKept <- outcome$commonSup.sub
    stopIfNoWeight(popWeights$value[isKept], outcome$trt[isKept], estimand)
  }

  fit <- outcome$fit
  fit.trt <- propensity$fit
  if (inherits(fit.trt, "glm")) {
    ## a coefficient has the name of its term, as in a glm of the term itself
    for (name in c(names(rows$made), names(rows$groups))) {
      quoted <- deparse1(as.name(name), backtick = TRUE)
      names <- names(fit.trt$coefficients)
      names(fit.trt$coefficients) <- sub(quoted, name, names, fixed = TRUE)
    }
  }
  ## name.p.score is the column that the response fit has the score in, which no
  ## rule over the columns' names can tell from a confounder. Both weight vectors
  ## are kept over every row an effect is estimated for, those with a missing
  ## response included. The posterior draws are kept once, in fit.rsp and fit.trt
  ## (see R/draws.R), but for a matrix of propensity draws that was given, which
  ## no fit holds; combineChains records how the fits' draws were laid out.
  result <- namedList(
    fit.rsp = fit,
    data.rsp = outcome$data,
    fit.trt,
    p.score,
    method.rsp,
    method.trt,
    estimand,
    commonSup.rule,
    commonSup.cut,
    name.trt = outcome$name.trt,
    name.p.score = outcome$name.p.score,
    trt = outcome$trt,
    sd.obs = outcome$sd.obs,
    sd.cf = outcome$sd.cf,
    commonSup.sub = outcome$commonSup.sub,
    missingRows = outcome$missingRows,
    est = outcome$est,
    fitPars = outcome$fitPars,
    weights = popWeights$value,
    weights.rsp = rspWeights$value,
    combineChains = combineChainsRecord(outcome$mu.hat.obs, samples.p.score),
    call = givenCall
  )
  ## keepCall = FALSE stores no call, as base R fits that keep none do
  if (is.null(givenCall)) {
    result[["call"]] <- NULL
  }
  optional <- list(
    na.action = rows$omitted,
    ## fitted puts these rows back, in the group their treatment says
    trt.excluded = if (inherits(rows$omitted, "exclude")) {
      match(as.vector(rows$z.omitted), as.vector(rows$z$both)) - 1
    },
    samples.p.score = if (method.trt == "given") samples.p.score,
    levels.trt = rows$z$levels,
    ## the draws at a new group of the rows missing both a group stan4bart fits
    ## and a response, made once and kept (newGroupDraws)
    newGroup.rsp = outcome$newGroup,
    ## how predict reads new rows
    newRows = recordOf(
      rows,
      Filter(
        Negate(is.null),
        list(rsp = outcome$model, trt = propensity$model)
      )
    ),
    group.by = groups,
    use.ranef = if (isFALSE(rows$groupOf$rsp$isFixed)) TRUE,
    group.effects = if (group.effects && !is.null(groups)) TRUE,
    seed.est = outcome$seed.est,
    n.threads = outcome$n.threads,
    ## tmle's pDelta1, for refit
    p.recorded = outcome$p.recorded,
    ## a counted Student t fit has a marker for its tables (studentTablesOf)
    studentMarker = if (
      responseIsStudent(result) && responseFitWeightsAreCounts(result)
    ) {
      new.env(parent = emptyenv())
    }
  )
  result <- c(result, Filter(Negate(is.null), optional))

  ## sate and ite read the response of rows of weight 0 too
  if (responseIsBinary(result)) {
    refuseOtherThanZeroOne(observedResponse(result))
  }
  ## a row out of a continuous response fit has no noise scale for its
  ## counterfactual, and one out of a hurdle fit no predicted outcomes, so
  ## it cannot be in an average; with a family given, the fit says which it is
  kind <- responseKind(result)
  if (!is.null(rspWeights) && kind %in% c("continuous", "hurdle")) {
    refuseRowsOutOfResponseFit(rspWeights, popWeights, kind == "hurdle")
  }
  ## without a weights.type, the call does not say that it means counts
  if (method.rsp == "tmle") {
    reportCountsNotWhole(
      peopleOfRows(result)[isIn],
      rows$keptBy$rsp[isIn],
      stop
    )
  } else if (is.null(weightsType)) {
    reportCountsNotWhole(peopleOfRows(result), rows$keptBy$rsp, warning)
  }
  ## combineChains = TRUE collapses mu.hat.obs to 2-D, so its own dims cannot
  ## be trusted for the chain count, which the fit records
  result$n.chains <- if (!is.null(fit[["n.chains"]])) {
    fit[["n.chains"]]
  } else if (length(dim(outcome$mu.hat.obs)) > 2L) {
    dim(outcome$mu.hat.obs)[1L]
  } else {
    1L
  }
  result$seed <- seedInUse()

  class(result) <- "bartcFit"
  if (readsScores) {
    ## what is drawn after the estimates does not depend on them
    result$est <- withSeedKept(estimatesOfFit(result))
  }
  result
}

## Stops where 'p.scoreAsCovariate' is no choice or a 'method.rsp' has no scores to
## read, and warns where a method leaves them out or has none, 'isGiven' saying
## whether the call has the choice
checkScoreAsCovariate <- function(
  p.scoreAsCovariate,
  isGiven,
  method.rsp,
  method.trt
) {
  if (!isTRUE(p.scoreAsCovariate) && !isFALSE(p.scoreAsCovariate)) {
    ## a numeric vector here is almost always p.score = <vector> partial-matching
    ## this formal, since bartc() has no p.score of its own
    stop(
      "p.scoreAsCovariate must be a single TRUE or FALSE",
      if (is.numeric(p.scoreAsCovariate)) {
        "; to supply propensity scores directly, use method.trt = <vector>"
      },
      call. = FALSE
    )
  }
  hasScores <- method.trt != "none"
  if (method.rsp %in% c("p.weight", "tmle")) {
    if (!hasScores) {
      stop(
        "response method '",
        method.rsp,
        "' requires propensity score estimation",
        call. = FALSE
      )
    }
  } else if (!p.scoreAsCovariate && hasScores) {
    warning(
      "for response method '",
      method.rsp,
      "', propensity score not used unless included as covariate",
      call. = FALSE
    )
  }
  if (isGiven && p.scoreAsCovariate && !hasScores) {
    warning(
      "p.scoreAsCovariate == TRUE requires method.trt != 'none'",
      call. = FALSE
    )
  }
}

## Whether only stan4bart fits a 'model' of 'rows', as isSemiparametric has it
isSemiparametricOf <- function(rows, model) {
  !is.null(ofModel(rows, "equations", "parametric", model)) ||
    isFALSE(rows$groupOf[[model]]$isFixed)
}

## Refuses, before anything is fit, what the response fit cannot do with the weights
## that it was given, 'rspWeights', by its 'family' and 'weights.type', expressions of
## 'env': weights of a binary model that are not 0 or 1, counts for stan4bart, and
## a weight of 0 in a continuous fit
refuseResponseWeights <- function(
  rows,
  rspWeights,
  popWeights,
  family,
  weightsType,
  env,
  byStan4bart
) {
  if (is.null(rspWeights)) {
    if (!is.null(weightsType)) {
      stop(
        "weights.type says how the response fit reads weights.rsp, and without weights.rsp the response ",
        "fit is unweighted; drop weights.type, or give weights.rsp",
        call. = FALSE
      )
    }
    return(invisible(NULL))
  }
  isZeroOne <- is.null(family) && responseIsZeroOne(rows, rspWeights)
  if (isZeroOne && !all(rspWeights$value %in% c(0, 1))) {
    stop(
      "a 0/1 response is fit as a binary model, which takes weights.rsp of 0 or 1 only, having no weighted ",
      "form; counts of identical rows are written out as repeated rows, or fit with family = \"logistic\" ",
      "and weights.type = \"frequency\"; population weights go in 'weights', which weight the average of ",
      "the unit effects, with the variables they were built from among the confounders",
      call. = FALSE
    )
  }
  ## without a family a response fit is binary exactly when its response is 0/1
  ## valued; one that is not plainly gaussian is read after the fit
  isContinuous <- if (is.null(family)) {
    !isZeroOne
  } else {
    familyIsPlainlyGaussian(family, env)
  }
  if (isContinuous) {
    refuseRowsOutOfResponseFit(rspWeights, popWeights)
  }
  if (byStan4bart && identical(eval(weightsType, env), "frequency")) {
    refuseFrequencyWeightsForStan4Bart(
      !is.null(ofModel(rows, "equations", "parametric", "rsp"))
    )
  }
}

## Whether the response of 'rows' is 0 or 1 where the fit with 'weights' reads it
responseIsZeroOne <- function(rows, weights = NULL) {
  zeroOneValues(rows$table[[rows$response]][rows$keptBy$rsp], weights$value)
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
      ", or pate.style = \"var.exp\""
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
    listRows(bad),
    if (length(bad) > 1L) " have" else " has",
    " weights.rsp 0 but a positive population weight: a row out of the response fit has no ",
    if (hurdle) "predicted outcomes" else "noise scale for its counterfactual",
    "; give it a positive weights.rsp, or a population weight of 0; a row that is to be in the treatment ",
    "model only is given an NA response and a population weight of 0",
    call. = FALSE
  )
}

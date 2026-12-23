## whether the glm propensity model is a mixed one, fit by lme4::glmer
glmTreatmentUsesLmer <- function(matchedCall, use.ranef) {
  (!is.null(matchedCall[["group.by"]]) && use.ranef) ||
    (!is.null(matchedCall[["parametric"]]) &&
      anyBars(matchedCall[["parametric"]]))
}

## the arguments a glm propensity model reads: its own fit function's, and the
## ones the fitter that builds the call takes
glmTreatmentArguments <- function(matchedCall, use.ranef) {
  fn <- if (
    glmTreatmentUsesLmer(matchedCall, use.ranef) &&
      requireNamespace("lme4", quietly = TRUE)
  ) {
    lme4::glmer
  } else {
    stats::glm
  }
  setdiff(c(names(formals(fn)), names(formals(getGLMTreatmentFit))), "...")
}

## the arguments a BART propensity model reads, written in a call to bartc
bartTreatmentArguments <- function() {
  setdiff(
    c(
      names(formals(dbarts::bart)),
      names(formals(dbarts::dbartsControl)),
      names(formals(getBartTreatmentFit))
    ),
    "..."
  )
}

getGLMTreatmentFit <- function(
  response,
  treatment,
  confounders,
  parametric,
  data,
  subset,
  weights,
  group.by = NULL,
  use.ranef = TRUE,
  ...
) {
  treatmentIsMissing <- missing(treatment)
  confoundersAreMissing <- missing(confounders)
  dataAreMissing <- missing(data)

  matchedCall <- match.call()
  callingEnv <- parent.frame(1L)

  if (treatmentIsMissing) {
    stop("'treatment' variable must be specified")
  }
  if (confoundersAreMissing) {
    stop("'confounders' variable must be specified")
  }

  useLmer <- glmTreatmentUsesLmer(matchedCall, use.ranef)

  if (!useLmer) {
    fn <- quote(stats::glm)
  } else {
    if (requireNamespace("lme4", quietly = TRUE) == FALSE) {
      stop(
        "random effect model for glm treatment requires lme4 package to be available"
      )
    }
    fn <- quote(lme4::glmer)
  }

  glmCall <- evalEnv <- NULL
  if (!dataAreMissing && is.data.frame(data)) {
    dataEnv <- NULL
    if (
      grepl(
        "(?<![\\w\\.])\\.(?![\\w\\.])",
        paste0(deparse(matchedCall$confounders), collapse = " "),
        perl = TRUE
      )
    ) {
      mfCall <- quote(stats::model.frame(a ~ b, data = data))
      mfCall[[2L]][[2L]] <- matchedCall$response
      mfCall[[2L]][[3L]] <- matchedCall$confounders
      mf <- eval(mfCall)
      data <- data[, setdiff(
        colnames(data),
        deparse(attr(attr(mf, "terms"), "variables")[[2L]])
      )]
      dataEnv <- new.env(parent = callingEnv)
      dataEnv[[deparse(matchedCall$data)]] <- data
    }

    evalEnv <- NULL
    dataCall <- addCallArgument(
      redirectCall(matchedCall, quoteInNamespace(getTreatmentDataCall)),
      "fn",
      fn
    )
    dataCall <- addCallDefaults(
      dataCall,
      eval(quoteInNamespace(getGLMTreatmentFit))
    )
    ## a glm or glmer formula takes every term as it is, with no bart() term
    dataCall[["use.lmer"]] <- TRUE

    grouped <- resolveGroupColumn(
      matchedCall,
      dataCall,
      data,
      callingEnv,
      use.ranef
    )
    dataCall <- grouped$call

    massign[glmCall, evalEnv] <- eval(dataCall, envir = grouped$env)

    if (!identical(grouped$env, callingEnv)) {
      evalEnv <- grouped$env
    } else if (!is.null(dataEnv)) {
      evalEnv <- dataEnv
    }
  } else {
    df <- NULL
    literalCall <- addCallArgument(
      redirectCall(matchedCall, quoteInNamespace(getTreatmentLiteralCall)),
      "fn",
      fn
    )
    literalCall <- addCallDefaults(
      literalCall,
      eval(quoteInNamespace(getGLMTreatmentFit))
    )

    dataEnv <- if (dataAreMissing) {
      callingEnv
    } else {
      list2env(data, parent = callingEnv)
    }
    literalCall[["use.lmer"]] <- TRUE

    massign[glmCall, df] <- eval(literalCall, envir = dataEnv)

    evalEnv <- new.env(parent = callingEnv)
    evalEnv[["df"]] <- df
    if (!is.null(matchedCall[["offset"]])) {
      ## the fit reads its offset where its formula was written
      environment(glmCall[[2L]]) <- evalEnv
    }
  }

  extraArgs <- matchedCall[
    names(matchedCall) %not_in% names(glmCall) | names(matchedCall) == ""
  ]

  glmCall <- addCallArguments(glmCall, extraArgs)
  shownFamily <- NULL
  if (is.null(glmCall[["family"]])) {
    glmCall[["family"]] <- quote(stats::binomial)
  } else {
    read <- readGLMFamily(glmCall[["family"]], evalEnv)
    glmCall[["family"]] <- read$fit
    shownFamily <- read$shown
  }

  offset <- glmCall[["offset"]]
  glmCall <- withOffsetForEachRow(glmCall, evalEnv)
  refuseMissingInGLMFrame(glmCall, evalEnv)

  ## weights that are not counts are a binomial glm's pseudo-likelihood, as a
  ## survey's are, and glm's complaint of non-integer successes does not apply
  glmFit <- withCallingHandlers(
    eval(glmCall, envir = evalEnv),
    warning = function(w) {
      if (
        !is.null(glmCall[["weights"]]) &&
          grepl("non-integer #successes", conditionMessage(w), fixed = TRUE)
      ) {
        invokeRestart("muffleWarning")
      }
    }
  )

  ## the fit's call reads as the user wrote the family, where it was not
  ## translated
  if (!is.null(shownFamily)) {
    if (isS4(glmFit)) {
      glmFit@call[["family"]] <- shownFamily
    } else {
      glmFit$call[["family"]] <- shownFamily
    }
  }

  list(
    fit = glmFit,
    p.score = fitted(glmFit),
    samples = NULL,
    groupColumns = NULL,
    offset = glmOffsetRecord(
      offset,
      eval(glmCall[["data"]], evalEnv),
      environment(formula(glmFit))
    )
  )
}

## The treatment is binary, so its model's family must be: the message for a
## family that is not, naming the families that are.
refuseNonBinaryFamily <- function(name, bart) {
  stop(
    gettextf(
      "args.trt gives the family '%s', but the treatment is binary. Use %s",
      name,
      if (bart) {
        "\"probit\" or \"logistic\""
      } else {
        "\"probit\", \"logistic\", binomial or quasibinomial"
      }
    ),
    call. = FALSE
  )
}

## The names of the families a propensity fit reads in args.trt: dbarts's own,
## and the ones base R's glm names.
knownFamilyNames <- function() {
  unique(c(
    eval(formals(dbarts::bart)[["family"]]),
    "binomial",
    "quasibinomial",
    "gaussian",
    "poisson",
    "Gamma",
    "inverse.gaussian",
    "quasi",
    "quasipoisson"
  ))
}

## The name of the family a BART propensity fit is given in args.trt, as dbarts
## reads it, or NA where it is not read here and so left to the fit. Only a
## plain name or a family object is evaluated, never a call, which the fit
## evaluates once itself.
bartTreatmentFamilyName <- function(family, env) {
  known <- knownFamilyNames()
  if (is.null(family)) {
    return(NA_character_)
  }
  if (is.call(family) && identical(family[[1L]], quote(quote))) {
    family <- family[[2L]]
  }
  if (is.character(family)) {
    if (length(family) != 1L || is.na(family)) {
      return(NA_character_)
    }
    tokens <- eval(formals(dbarts::bart)[["family"]])
    hit <- pmatch(family, tokens)
    if (!is.na(hit)) {
      return(tokens[hit])
    }
    return(if (family %in% known) family else NA_character_)
  }
  if (inherits(family, "dbartsFamily")) {
    return(methods::slot(family, "token"))
  }
  if (inherits(family, "family")) {
    return(family$family)
  }
  if (is.function(family)) {
    for (name in intersect(known, getNamespaceExports("stats"))) {
      if (identical(family, get(name, envir = asNamespace("stats")))) {
        return(name)
      }
    }
    for (name in names(dbarts::dbartsFamilies)) {
      if (identical(family, dbarts::dbartsFamilies[[name]])) return(name)
    }
    return(NA_character_)
  }
  if (is.symbol(family)) {
    if (as.character(family) %in% known) {
      return(as.character(family))
    }
    value <- tryCatch(eval(family, env), error = function(e) NULL)
    if (is.language(value) || is.null(value)) {
      return(NA_character_)
    }
    return(bartTreatmentFamilyName(value, env))
  }
  if (is.call(family)) {
    fn <- family[[1L]]
    if (
      is.call(fn) &&
        length(fn) == 3L &&
        (identical(fn[[1L]], quote(`::`)) ||
          identical(fn[[1L]], quote(`:::`)) ||
          identical(fn[[1L]], quote(`$`)))
    ) {
      fn <- fn[[3L]]
    }
    if (is.symbol(fn) && as.character(fn) %in% known) return(as.character(fn))
  }
  NA_character_
}

## A BART propensity fit is a probit or a logistic model; dbarts's binomial is
## the logistic one. A name or family object dbarts reads is checked as it is.
## A function, or a call that is not of a name dbarts reads, is evaluated here
## once, as the glm route does, and its value is checked and given to the fit:
## 'shown' is then the expression to put back in the fit's call.
readBartFamily <- function(family, env) {
  check <- function(name) {
    if (!is.na(name) && name %not_in% c("probit", "logistic", "binomial")) {
      refuseNonBinaryFamily(name, bart = TRUE)
    }
  }
  name <- bartTreatmentFamilyName(family, env)
  if (!is.na(name)) {
    check(name)
    return(list(value = family, shown = NULL))
  }
  expr <- family
  if (is.call(expr) && identical(expr[[1L]], quote(quote))) {
    expr <- expr[[2L]]
  }
  value <- if (is.function(expr)) {
    expr
  } else if (is.call(expr) || is.symbol(expr)) {
    tryCatch(eval(expr, env), error = function(e) {
      ## a name that is not a value here is the fit's to read
      if (is.symbol(expr)) NULL else stop(e)
    })
  }
  if (is.function(value)) {
    value <- value()
  }
  if (is.null(value) || is.language(value)) {
    return(list(value = family, shown = NULL))
  }
  check(bartTreatmentFamilyName(value, env))
  list(value = value, shown = family)
}

## The family args.trt gives a glm fit, read once. The spellings the BART
## propensity model reads, "logistic", "probit" and "ordinal" (the probit
## model at two categories), and dbarts's own family
## objects of those tokens, name the model they name there; anything else is
## glm's to read, so base R's families, functions, calls and its own stops
## stand as they are, except that the treatment is binary and a family that is
## not binomial (or quasibinomial) is refused. Returns what the fit is given,
## and what the fit's call shows afterward: NULL where the fit's own call
## stands, which is where bartc translated the spelling, since update() would
## stop on the original.
readGLMFamily <- function(family, evalEnv, shown = family) {
  translated <- function(token) {
    switch(
      token,
      logistic = quote(stats::binomial),
      probit = ,
      ordinal = quote(stats::binomial("probit")),
      NULL
    )
  }
  checked <- function(object) {
    if (!inherits(object, "family")) {
      return(object)
    }
    if (object$family %not_in% c("binomial", "quasibinomial")) {
      refuseNonBinaryFamily(object$family, bart = FALSE)
    }
    object
  }
  if (is.character(family)) {
    if (
      length(family) == 1L && family %in% c("logistic", "probit", "ordinal")
    ) {
      return(list(fit = translated(family), shown = NULL))
    }
    ## as glm reads a name: a function of that name, called
    ## a name glm cannot resolve to a function, a dbarts family's included, is
    ## not a binary family
    if (
      length(family) == 1L &&
        !is.na(family) &&
        !exists(family, mode = "function", envir = evalEnv)
    ) {
      refuseNonBinaryFamily(family, bart = FALSE)
    }
    if (length(family) == 1L && !is.na(family)) {
      object <- get(family, mode = "function", envir = evalEnv)()
      return(list(fit = checked(object), shown = shown))
    }
    return(list(fit = family, shown = shown))
  }
  if (is.function(family)) {
    object <- family()
    ## a dbarts family generator gives the instance, read by its token
    if (inherits(object, "dbartsFamily")) {
      return(readGLMFamily(object, evalEnv, shown = shown))
    }
    return(list(fit = checked(object), shown = shown))
  }
  if (inherits(family, "dbartsFamily")) {
    mapped <- translated(family@token)
    if (is.null(mapped)) {
      refuseNonBinaryFamily(family@token, bart = FALSE)
    }
    return(list(fit = mapped, shown = NULL))
  }
  if (!is.language(family)) {
    return(list(fit = checked(family), shown = shown))
  }
  ## a two-category ordinal model is the probit one, as for the response; glm
  ## has no function of that name. A call is read by its name, not evaluated.
  if (identical(bartTreatmentFamilyName(family, evalEnv), "ordinal")) {
    return(list(fit = translated("ordinal"), shown = NULL))
  }
  ## any other expression is evaluated here once and its value goes into the
  ## fit; an error stands as it was raised
  value <- eval(family, envir = evalEnv, enclos = parent.frame())
  readGLMFamily(value, evalEnv, shown = shown)
}

## glm and glmer leave out a row with a missing value and score the rest, so
## the scores would not line up with the rows; the variables are named before
## the fit. The model frame is read as the fit's, evaluated where the fit is,
## a random-effect term by its variables; a row a missing value in 'subset'
## drops is dropped, as the fit's frame drops it.
refuseMissingInGLMFrame <- function(glmCall, evalEnv) {
  fitEnv <- parent.frame()
  noBars <- function(e) {
    if (!is.call(e)) {
      return(e)
    }
    if (identical(e[[1L]], as.name("|")) || identical(e[[1L]], as.name("||"))) {
      e[[1L]] <- as.name("+")
    }
    for (i in seq_along(e)[-1L]) {
      e[[i]] <- noBars(e[[i]])
    }
    e
  }
  ## a frame that cannot be read is the fit's to report
  frame <- tryCatch(
    {
      formula <- glmCall[[2L]]
      formula[[3L]] <- noBars(formula[[3L]])
      mfCall <- quote(stats::model.frame(
        formula = formula,
        na.action = stats::na.pass
      ))
      mfCall$formula <- formula
      if (!is.null(glmCall[["data"]])) {
        mfCall$data <- glmCall[["data"]]
      }
      frame <- eval(mfCall, envir = evalEnv, enclos = fitEnv)
      terms <- as.list(attr(attr(frame, "terms"), "variables"))[-1L]
      if (!is.null(glmCall[["subset"]])) {
        data <- if (!is.null(glmCall[["data"]])) {
          eval(glmCall[["data"]], envir = evalEnv, enclos = fitEnv)
        }
        subset <- eval(glmCall[["subset"]], data, environment(formula))
        frame <- frame[
          normalizeBCFSubset(subset, nrow(frame), rownames(frame)),
          ,
          drop = FALSE
        ]
      }
      frame
    },
    error = function(e) NULL
  )
  if (is.null(frame)) {
    return(invisible(NULL))
  }
  incomplete <- !stats::complete.cases(frame)
  if (!any(incomplete)) {
    return(invisible(NULL))
  }
  ## a term is named by its variables, so log(x1) names x1
  columns <- unique(unlist(lapply(terms[vapply(frame, anyNA, NA)], all.vars)))
  stop(
    "method.trt = \"glm\" cannot use a row with a missing value, and ",
    paste0("'", columns, "'", collapse = ", "),
    if (length(columns) == 1L) " is" else " are",
    " missing in ",
    sum(incomplete),
    if (sum(incomplete) == 1L) " row" else " rows",
    "; leave them out with subset, or use method.trt = \"bart\"",
    call. = FALSE
  )
}

getBartTreatmentFit <- function(
  response,
  treatment,
  confounders,
  parametric,
  data,
  subset,
  weights,
  group.by = NULL,
  use.ranef = TRUE,
  crossvalidate = FALSE,
  ...
) {
  treatmentIsMissing <- missing(treatment)
  confoundersAreMissing <- missing(confounders)
  dataAreMissing <- missing(data)

  matchedCall <- match.call()
  callingEnv <- parent.frame(1L)

  if (treatmentIsMissing) {
    stop("'treatment' variable must be specified")
  }
  if (confoundersAreMissing) {
    stop("'confounders' variable must be specified")
  }

  ## a parametric equation or a modeled group intercept both make the propensity
  ## model semiparametric, and stan4bart is the only sampler that fits one; its
  ## binary family is probit, matching the dbarts binary route
  bartMethod <- "bart"
  fn <- quote(dbarts::bart)
  if (
    !is.null(matchedCall[["parametric"]]) ||
      (!is.null(matchedCall[["group.by"]]) && use.ranef)
  ) {
    if (requireNamespace("stan4bart", quietly = TRUE) == FALSE) {
      stop(
        "semiparametric BART treatment model, including a varying intercept from 'group.by' with use.ranef = TRUE, requires stan4bart package to be available; pass use.ranef = FALSE to enter the grouping factor as a fixed effect instead"
      )
    }
    fn <- quote(stan4bart::stan4bart)
    bartMethod <- "stan4bart"
  }

  if (crossvalidate && bartMethod %not_in% "bart") {
    stop(
      "crossvalidation not yet supported for varying intercept or semiparametric BART models"
    )
  }

  bartCall <- NULL
  if (!dataAreMissing && is.data.frame(data)) {
    # if the confounders contain a '.', they can end up including the response variable.
    # This regex looks for dots that are not preceeded or followed by valid variable name
    # name characters. It can miss some cases, e.g. '_.' doesn't parse, but it should work
    # most of the time.
    dataEnv <- NULL
    if (
      grepl(
        "(?<![\\w\\.])\\.(?![\\w\\.])",
        paste0(deparse(matchedCall$confounders), collapse = " "),
        perl = TRUE
      )
    ) {
      mfCall <- quote(stats::model.frame(a ~ b, data = data))
      mfCall[[2L]][[2L]] <- matchedCall$response
      mfCall[[2L]][[3L]] <- matchedCall$confounders
      mf <- eval(mfCall)
      data <- data[, setdiff(
        colnames(data),
        deparse(attr(attr(mf, "terms"), "variables")[[2L]])
      )]
      dataEnv <- new.env(parent = callingEnv)
      dataEnv[[deparse(matchedCall$data)]] <- data
    }
    dataCall <- addCallArgument(
      redirectCall(matchedCall, quoteInNamespace(getTreatmentDataCall)),
      "fn",
      fn
    )
    dataCall <- addCallDefaults(
      dataCall,
      eval(quoteInNamespace(getBartTreatmentFit))
    )
    dataCall[["use.lmer"]] <- FALSE

    grouped <- resolveGroupColumn(
      matchedCall,
      dataCall,
      data,
      callingEnv,
      use.ranef
    )
    dataCall <- grouped$call

    massign[bartCall, evalEnv] <- eval(dataCall, envir = grouped$env)

    if (!identical(grouped$env, callingEnv)) {
      evalEnv <- grouped$env
    } else if (!is.null(dataEnv)) {
      evalEnv <- dataEnv
    }
  } else {
    df <- NULL
    literalCall <- addCallArgument(
      redirectCall(matchedCall, quoteInNamespace(getTreatmentLiteralCall)),
      "fn",
      fn
    )
    literalCall <- addCallDefaults(
      literalCall,
      eval(quoteInNamespace(getBartTreatmentFit))
    )
    literalCall[["use.lmer"]] <- FALSE

    dataEnv <- if (dataAreMissing) {
      callingEnv
    } else {
      list2env(data, parent = callingEnv)
    }

    massign[bartCall, df] <- eval(literalCall, envir = dataEnv)

    evalEnv <- new.env(parent = callingEnv)
    evalEnv[["df"]] <- df
    if (!is.null(matchedCall[["offset"]])) {
      ## the fit reads its offset where its formula was written
      environment(bartCall[[2L]]) <- evalEnv
    }
  }
  extraArgs <- matchedCall[
    names(matchedCall) %not_in% names(bartCall) | names(matchedCall) == ""
  ]

  ## the treatment is binary, so its model's family must be
  ## a function or a call that is not a name dbarts reads is evaluated here once,
  ## its value checked and given to the fit, and the expression put back in the
  ## fit's call afterward
  shownFamily <- NULL
  ## the treatment has two values, where a two-category ordinal model is the
  ## probit one; stan4bart reads no "ordinal" and is handed it written out
  if (
    !is.null(extraArgs[["family"]]) &&
      identical(
        bartTreatmentFamilyName(extraArgs[["family"]], callingEnv),
        "ordinal"
      )
  ) {
    extraArgs[["family"]] <- if (bartMethod %in% "stan4bart") {
      quote(binomial("probit"))
    } else {
      "probit"
    }
  }
  if (!is.null(extraArgs[["family"]])) {
    read <- readBartFamily(extraArgs[["family"]], callingEnv)
    if (!is.null(read$shown)) {
      extraArgs[["family"]] <- read$value
      shownFamily <- read$shown
    }
  }

  bartCall$verbose <- if (bartMethod %in% "stan4bart") -1L else FALSE

  ## the dbarts fit takes the spellings of 1.0-0; a retired one is rewritten,
  ## and an argument it has no place for is said so rather than dropped. A
  ## propensity model is binary, so sigdf and sigquant have nothing to prior.
  notUsed <- character()
  if (bartMethod %in% "bart") {
    translated <- translateRetiredBartArguments(extraArgs, binary = TRUE)
    extraArgs <- translated$call
    ## bartc's '...' reaches the response and the propensity fits alike, and the
    ## response's sigdf and sigquant are not the propensity model's to report
    notUsed <- translated$notUsed[
      names(translated$notUsed) %not_in% c("sigdf", "sigquant")
    ]

    ## the fit keeps every row, and cannot leave out one missing a confounder;
    ## na.fail asks for no more than a stop where there is one
    action <- eval(extraArgs[["na.action"]], callingEnv)
    if (!is.null(action) && !identical(match.fun(action), stats::na.fail)) {
      notUsed[["na.action"]] <- dataArgumentsUnread[["na.action"]]
      extraArgs[["na.action"]] <- NULL
    }

    extraNames <- names(extraArgs)
    ## dbartsControl's arguments reach the sampler through bart's '...'
    dropped <- extraNames[-1L][
      extraNames[-1L] != "" &
        extraNames[-1L] %not_in% names(formals(dbarts::bart)) &
        extraNames[-1L] %not_in% names(formals(dbarts::dbartsControl)) &
        extraNames[-1L] %not_in%
          c(names(formals(getBartTreatmentFit)), responseMethodArguments())
    ]
    notUsed[dropped] <- "not an argument of dbarts::bart or dbartsControl"
    warnArgumentsNotUsed(notUsed)
  }
  bartCall <- addCallArguments(bartCall, extraArgs)

  if (bartMethod %in% "stan4bart") {
    bartCall <- addStan4BartSamplingArguments(
      bartCall,
      matchedCall,
      callingEnv,
      ownFormals = c(
        names(formals(getBartTreatmentFit)),
        responseMethodArguments()
      ),
      residualScale = FALSE
    )
  } else if (is.null(bartCall[["n.chains"]])) {
    bartCall[["n.chains"]] <- 10L
  }

  ## a propensity model has no counterfactual surface, so the treatment name the
  ## redirect carries over is dropped rather than fit as a test set
  if (bartMethod %in% "stan4bart") {
    bartCall[["treatment"]] <- NULL
  }

  ## the treatment is binary, so a BART-backed propensity model is a probit
  ## unless args.trt gives it another family, and dbarts refuses a weighted
  ## probit (no tractable latent form) whether it is reached directly or
  ## through stan4bart; the weights carry the design information in the treatment-effect estimators (p.weights, tmle).
  if (
    bartMethod %in% c("bart", "stan4bart") && !is.null(bartCall[["weights"]])
  ) {
    bartCall[["weights"]] <- NULL
    message(
      "propensity score model is fit unweighted: BART's probit has no weighted form"
    )
  }

  if (crossvalidate) {
    bartCall <- optimizeBARTCall(bartCall, evalEnv)
  }

  ## a row missing its group is fit at a group of its own, its treatment, the
  ## model's response, informing that group's effect
  groupColumns <- NULL
  if (bartMethod %in% "stan4bart") {
    own <- withOwnGroups(bartCall, evalEnv)
    bartCall <- own$call
    evalEnv <- own$env
    groupColumns <- own$columns
    bartCall <- withOffsetForEachRow(bartCall, evalEnv)
  }

  bartFit <- eval(bartCall, envir = evalEnv)
  if (!is.null(shownFamily) && !is.null(bartFit[["call"]])) {
    bartFit[["call"]][["family"]] <- shownFamily
  }
  combineChains <- getDotsArgument(
    matchedCall,
    "combineChains",
    callingEnv,
    FALSE
  )

  samples <- treatmentDraws(bartFit, combineChains)

  result <-
    list(
      fit = bartFit,
      p.score = apply(samples, length(dim(samples)), mean),
      samples = samples,
      groupColumns = groupColumns,
      offset = NULL
    )

  if (crossvalidate) {
    result[["k"]] <- bartCall[["k"]]
  }

  result
}

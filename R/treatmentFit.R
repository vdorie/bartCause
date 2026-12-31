## the arguments a glm propensity model reads: its own fit function's, and those
## that say what the model is
glmTreatmentArguments <- function(model) {
  usesLmer <- isMixedModel(model) && requireNamespace("lme4", quietly = TRUE)
  fn <- if (usesLmer) lme4::glmer else stats::glm
  setdiff(c(names(formals(fn)), modelArguments), "...")
}

## the arguments a BART propensity model reads, written in a call to bartc
bartTreatmentArguments <- function() {
  setdiff(
    c(
      names(formals(dbarts::bart)),
      names(formals(dbarts::dbartsControl)),
      modelArguments,
      "crossvalidate"
    ),
    "..."
  )
}

## The propensity 'model' of bartc by 'method', "glm" or "bart", with the settings of
## 'call', which are expressions of 'env': the 'fit', each row's 'p.score' and, for
## BART, their draws, 'samples'
fitPropensity <- function(method, model, call, env) {
  if (method == "bart" && isSemiparametric(model)) {
    model <- stan4bartModel(model)
  }
  fitModel <- if (method == "glm") fitPropensityGLM else fitPropensityBART
  result <- fitModel(model, call, env)
  result$model <- model
  result
}

fitPropensityGLM <- function(model, call, env) {
  fn <- quote(stats::glm)
  if (isMixedModel(model)) {
    if (!requireNamespace("lme4", quietly = TRUE)) {
      stop(
        "random effect model for glm treatment requires lme4 package to be available"
      )
    }
    fn <- quote(lme4::glmer)
  }
  glmCall <- withSettings(
    modelCall(model, fn),
    call,
    names(formals(eval(fn)))
  )
  shownFamily <- NULL
  if (is.null(glmCall[["family"]])) {
    glmCall[["family"]] <- quote(stats::binomial)
  } else {
    read <- readGLMFamily(glmCall[["family"]], env)
    glmCall[["family"]] <- read$fit
    shownFamily <- read$shown
  }
  refuseMissingForGLM(model)

  ## weights that are not counts are a binomial glm's pseudo-likelihood, as a
  ## survey's are, and glm's complaint of non-integer successes does not apply
  fit <- withCallingHandlers(
    eval(glmCall, model$env),
    warning = function(w) {
      if (
        !is.null(glmCall[["weights"]]) &&
          grepl("non-integer #successes", conditionMessage(w), fixed = TRUE)
      ) {
        invokeRestart("muffleWarning")
      }
    }
  )
  fit <- withNewRowsRead(fit, model$data)
  ## the fit's call reads as the user wrote the family, where it was not
  ## translated
  if (!is.null(shownFamily)) {
    if (isS4(fit)) {
      fit@call[["family"]] <- shownFamily
    } else {
      fit$call[["family"]] <- shownFamily
    }
  }
  list(fit = fit, p.score = fitted(fit))
}

## A glm or glmer 'fit' to 'data' whose predict evaluates its terms on new rows
## by newdataVars: one number is the fit's
withNewRowsRead <- function(fit, data) {
  if (!isS4(fit)) {
    environment(fit$terms) <- newdataVars(fit$terms, data)$env
    return(fit)
  }
  env <- newdataVars(attr(fit@frame, "terms"), data)$env
  for (part in c("terms", "formula")) {
    environment(attr(fit@frame, part)) <- env
  }
  fit
}

## A glm or glmer 'fit' to the table of 'rows', whose call has the caller's 'data', by
## its expression 'expr', where the fit is one to that, for update() and step()
withDataAsWritten <- function(fit, rows, data, expr) {
  terms <- if (isS4(fit)) attr(fit@frame, "terms") else fit$terms
  read <- setdiff(all.vars(terms), rows$treatment)
  isSame <- is.data.frame(data) &&
    is.language(expr) &&
    all(c(rows$treatment, read) %in% names(data)) &&
    identical(as.list(rows$table[read]), as.list(data)[read]) &&
    identical(rows$keptBy$trt, seq_len(nrow(data)))
  if (isSame && isS4(fit)) {
    fit@call[["data"]] <- expr
  } else if (isSame) {
    fit$call[["data"]] <- expr
  }
  fit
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

## The 'call' of a fit to a binary response by BART, with its family as readBartFamily
## has it, and what the fit's own call is to have in its place, 'shown'. A two-category
## ordinal model is the probit one, which stan4bart, having no "ordinal", is handed
## written out.
withFamilyRead <- function(call, env, byStan4bart) {
  family <- call[["family"]]
  if (is.null(family)) {
    return(list(call = call, shown = NULL))
  }
  if (identical(bartTreatmentFamilyName(family, env), "ordinal")) {
    family <- if (byStan4bart) quote(binomial("probit")) else "probit"
  }
  read <- readBartFamily(family, env)
  call[["family"]] <- read$value
  list(call = call, shown = read$shown)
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
## the fit, a random-effect term by its own. 'ofRecorded' says that the model is
## that of who has a response.
refuseMissingForGLM <- function(model, ofRecorded = FALSE) {
  formula <- modelFormula(model)
  formula[[3L]] <- withoutBars(formula[[3L]])
  ## a frame that cannot be read is the fit's to report
  frame <- tryCatch(
    stats::model.frame(formula, model$data, na.action = stats::na.pass),
    error = function(e) NULL
  )
  if (is.null(frame)) {
    return(invisible(NULL))
  }
  terms <- as.list(attr(attr(frame, "terms"), "variables"))[-1L]
  frame <- frame[model$rows, , drop = FALSE]
  incomplete <- !stats::complete.cases(frame)
  if (!any(incomplete)) {
    return(invisible(NULL))
  }
  ## a term is named by its variables, so log(x1) names x1
  columns <- unique(unlist(lapply(terms[vapply(frame, anyNA, NA)], all.vars)))
  stop(
    if (ofRecorded) {
      "with missing responses, \"tmle\" needs a model of who has a response, by the outcome's confounders; "
    },
    "method.trt = \"glm\" cannot use a row with a missing value, and ",
    paste0("'", columns, "'", collapse = ", "),
    if (length(columns) == 1L) " is" else " are",
    " missing in ",
    sum(incomplete),
    if (sum(incomplete) == 1L) " row" else " rows",
    if (ofRecorded) {
      "; use method.trt = \"bart\", or fill them in with na.action"
    } else {
      "; leave them out with subset, or use method.trt = \"bart\""
    },
    call. = FALSE
  )
}

## A propensity model by BART: by stan4bart, the only sampler that fits one, where
## the model is semiparametric. The family is a probit unless args.trt gives one.
fitPropensityBART <- function(model, call, env) {
  byStan4bart <- isSemiparametric(model)
  crossvalidate <- getDotsArgument(call, "crossvalidate", env, FALSE)
  if (crossvalidate && byStan4bart) {
    refuseCrossvalidation()
  }

  read <- withFamilyRead(call, env, byStan4bart)
  call <- read$call
  shownFamily <- read$shown

  if (byStan4bart) {
    fit <- withCutsRefused(
      fitStan4bart(model, call, env),
      !is.null(model$group)
    )
  } else {
    given <- withBartSettings(
      modelCall(model, quote(dbarts::bart)),
      call,
      binary = TRUE
    )
    ## bartc's '...' reaches the response and the propensity fits alike, and the
    ## response's sigdf and sigquant are not the propensity model's to report
    warnArgumentsNotUsed(given$notUsed[
      names(given$notUsed) %not_in% c("sigdf", "sigquant")
    ])
    fit <- withCutsRefused(
      eval(
        if (crossvalidate) {
          optimizeBARTCall(given$call, model$env)
        } else {
          given$call
        },
        model$env
      ),
      !is.null(model$group)
    )
  }
  if (!is.null(shownFamily) && !is.null(fit[["call"]])) {
    fit[["call"]][["family"]] <- shownFamily
  }
  samples <- treatmentDraws(
    fit,
    getDotsArgument(call, "combineChains", env, FALSE)
  )
  list(
    fit = fit,
    p.score = apply(samples, length(dim(samples)), mean),
    samples = samples
  )
}

## The model of whether the response of each row of 'rows' 'isRecorded': it has the terms
## of the outcome's, the treatment among them, and the rows that are 'isIn' an estimate.
## 'taken' are names that its fit reads.
recordedModel <- function(rows, isRecorded, isIn, env, weights, taken) {
  kept <- rows$keptBy$rsp
  name <- freeName("recorded", c(names(rows$table), rows$taken))
  rows$table[[name]] <- replace(numeric(rows$n), kept, as.numeric(isRecorded))
  rows$response <- name
  rows$offsets <- NULL
  rows$keptBy$rsp <- kept[isIn]
  if (!is.null(weights)) {
    weights <- weights$full / mean(weights$value)
  }
  modelOf(rows, "rsp", env, weights = weights, taken = taken)
}

## The probability that a response is recorded, under control, 'ctl', and under
## treatment, 'trt', by 'model', that of recordedModel. The fit is of the kind that
## 'method' names, "glm" or "bart", with the settings of 'call', read in 'env'. 'z' is
## the treatment of every row, and one that is not 'isIn' has NA. Each is a value for each
## row, or by BART, with 'byDraw', draws laid out as the outcome's.
fitRecorded <- function(method, model, z, isIn, call, env, byDraw = TRUE) {
  if (method == "glm") {
    fit <- fitPropensityGLM(model, call, env)$fit
    own <- rbind(fitted(fit))
    other <- rbind(predict(fit, testRows(model), type = "response"))
  } else {
    byStan4bart <- isSemiparametric(model)
    call <- withFamilyRead(call, env, byStan4bart)$call
    fit <- if (byStan4bart) {
      fitOutcomeStan4bart(stan4bartModel(model), call, env)
    } else {
      fitOutcomeBART(model, call, env)
    }
    own <- fit$mu.hat.obs
    other <- fit$mu.hat.cf
  }
  p <- list(
    ctl = bcfObsCfToTrtCtl(other, own, z[isIn]),
    trt = bcfObsCfToTrtCtl(own, other, z[isIn])
  )
  ## a row that is in no estimate has no place among those that are
  places <- match(seq_along(isIn), which(isIn))
  lapply(p, function(p) {
    if (method == "glm" || !byDraw) {
      p <- unname(apply(p, length(dim(p)), mean))
    }
    onRows(p, places)
  })
}

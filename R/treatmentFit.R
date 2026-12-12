## whether the glm propensity model is a mixed one, fit by lme4::glmer
glmTreatmentUsesLmer <- function(matchedCall, use.ranef)
  (!is.null(matchedCall[["group.by"]]) && use.ranef) ||
    (!is.null(matchedCall[["parametric"]]) && anyBars(matchedCall[["parametric"]]))

## the arguments a glm propensity model reads: its own fit function's, and the
## ones the fitter that builds the call takes
glmTreatmentArguments <- function(matchedCall, use.ranef)
{
  fn <- if (glmTreatmentUsesLmer(matchedCall, use.ranef) && requireNamespace("lme4", quietly = TRUE))
    lme4::glmer else stats::glm
  setdiff(c(names(formals(fn)), names(formals(getGLMTreatmentFit))), "...")
}

## the arguments a BART propensity model reads, written in a call to bartc
bartTreatmentArguments <- function()
  setdiff(c(names(formals(dbarts::bart)), names(formals(dbarts::dbartsControl)),
            names(formals(getBartTreatmentFit))), "...")

getGLMTreatmentFit <- function(response, treatment, confounders, parametric, data, subset, weights, group.by = NULL, use.ranef = TRUE, ...)
{
  treatmentIsMissing    <- missing(treatment)
  confoundersAreMissing <- missing(confounders)
  parametricIsMissing   <- missing(parametric)
  dataAreMissing        <- missing(data)
  
  matchedCall <- match.call()
  callingEnv <- parent.frame(1L)
  
  if (treatmentIsMissing)
    stop("'treatment' variable must be specified")
  if (confoundersAreMissing)
    stop("'confounders' variable must be specified")
  
  useLmer <- glmTreatmentUsesLmer(matchedCall, use.ranef)
  
  if (!useLmer) {
    fn <- quote(stats::glm)
  } else {
    if (requireNamespace("lme4", quietly = TRUE) == FALSE)
      stop("random effect model for glm treatment requires lme4 package to be available")
    fn <- quote(lme4::glmer)
  }

  glmCall <- evalEnv <- NULL
  if (!dataAreMissing && is.data.frame(data)) {
    dataEnv <- NULL
    if (grepl("(?<![\\w\\.])\\.(?![\\w\\.])", paste0(deparse(matchedCall$confounders), collapse = " "), perl = TRUE)) {
      mfCall <- quote(stats::model.frame(a ~ b, data = data))
      mfCall[[2L]][[2L]] <- matchedCall$response
      mfCall[[2L]][[3L]] <- matchedCall$confounders
      mf <- eval(mfCall)
      data <- data[,setdiff(colnames(data), deparse(attr(attr(mf, "terms"), "variables")[[2L]]))]
      dataEnv <- new.env(parent = callingEnv)
      dataEnv[[deparse(matchedCall$data)]] <- data
    }
    
    evalEnv <- NULL
    dataCall <- addCallArgument(redirectCall(matchedCall, quoteInNamespace(getTreatmentDataCall)), "fn", fn)
    dataCall <- addCallDefaults(dataCall, eval(quoteInNamespace(getGLMTreatmentFit)))
    ## a glm or glmer formula takes every term as it is, with no bart() term
    dataCall[["use.lmer"]] <- TRUE
    
    grouped <- resolveGroupColumn(matchedCall, dataCall, data, callingEnv, use.ranef)
    dataCall <- grouped$call
    
    massign[glmCall, evalEnv] <- eval(dataCall, envir = grouped$env)
    
    if (!identical(grouped$env, callingEnv)) evalEnv <- grouped$env
    else if (!is.null(dataEnv)) evalEnv <- dataEnv

  } else {
    df <- NULL
    literalCall <- addCallArgument(redirectCall(matchedCall, quoteInNamespace(getTreatmentLiteralCall)), "fn", fn)
    literalCall <- addCallDefaults(literalCall, eval(quoteInNamespace(getGLMTreatmentFit)))
    
    dataEnv <- if (dataAreMissing) callingEnv else list2env(data, parent = callingEnv)
    literalCall[["use.lmer"]] <- TRUE
    
    massign[glmCall, df] <- eval(literalCall, envir = dataEnv)
    
    evalEnv <- new.env(parent = callingEnv)
    evalEnv[["df"]] <- df
  }
  
  extraArgs <- matchedCall[names(matchedCall) %not_in% names(glmCall) | names(matchedCall) == ""]
  
  glmCall <- addCallArguments(glmCall, extraArgs)
  if (is.null(glmCall[["family"]])) glmCall[["family"]] <- quote(stats::binomial)
  else glmCall[["family"]] <- readGLMFamily(glmCall[["family"]], evalEnv)
  
  refuseMissingInGLMFrame(glmCall, evalEnv)
  
  ## weights that are not counts are a binomial glm's pseudo-likelihood, as a
  ## survey's are, and glm's complaint of non-integer successes does not apply
  glmFit <- withCallingHandlers(eval(glmCall, envir = evalEnv), warning = function(w) {
    if (!is.null(glmCall[["weights"]]) && grepl("non-integer #successes", conditionMessage(w), fixed = TRUE))
      invokeRestart("muffleWarning")
  })
  
  list(fit = glmFit, p.score = fitted(glmFit), samples = NULL, groupColumns = NULL)
}

## The family args.trt gives a glm fit. The spellings the BART propensity
## model reads, "logistic" and "probit", and dbarts's own family objects of
## those tokens (and gaussian), name the model they name there; anything else
## is glm's to read, so base R's families, functions, calls and its own stops
## stand as they are.
readGLMFamily <- function(family, evalEnv)
{
  fromToken <- function(token) {
    switch(token,
           logistic = quote(stats::binomial),
           probit   = quote(stats::binomial("probit")),
           gaussian = quote(stats::gaussian()),
           NULL)
  }
  if (is.character(family)) {
    if (length(family) == 1L && family %in% c("logistic", "probit")) return(fromToken(family))
    return(family)
  }
  if (!is.language(family) && !inherits(family, "dbartsFamily")) return(family)
  ## a plain lookup, and a call of a base family constructor on constants, are
  ## pure to evaluate twice and are left to glm as written; any other
  ## expression is evaluated here once and its value goes into the call
  constructors <- c("binomial", "gaussian", "quasibinomial", "poisson", "Gamma",
                    "inverse.gaussian", "quasi", "quasipoisson")
  isConstant <- function(e) is.numeric(e) || is.character(e) || is.logical(e) || is.name(e)
  head <- if (is.call(family)) family[[1L]]
  if (is.call(head) && length(head) == 3L && identical(head[[1L]], as.name("::")) &&
      identical(head[[2L]], as.name("stats")))
    head <- head[[3L]]
  isLookup <- is.name(family) || (is.call(family) && length(family) == 3L &&
    (identical(family[[1L]], as.name("::")) || identical(family[[1L]], as.name(":::"))) &&
    is.name(family[[2L]]) && is.name(family[[3L]])) ||
    (is.name(head) && as.character(head) %in% constructors &&
     all(vapply(as.list(family)[-1L], isConstant, NA)))
  value <- family
  if (is.language(family)) {
    ## an error stands as it was raised, before anything runs twice
    value <- eval(family, envir = evalEnv, enclos = parent.frame())
  }
  if (is.character(value)) return(readGLMFamily(value, evalEnv))
  if (!inherits(value, "dbartsFamily")) return(if (isLookup) family else value)
  mapped <- fromToken(value@token)
  if (is.null(mapped))
    stop(gettextf("family '%s' is not a family glm fits; see ?glm", value@token), call. = FALSE)
  mapped
}

## glm and glmer leave out a row with a missing value and score the rest, so
## the scores would not line up with the rows; the variables are named before
## the fit. The model frame is read as the fit's, evaluated where the fit is,
## a random-effect term by its variables; a row a missing value in 'subset'
## drops is dropped, as the fit's frame drops it.
refuseMissingInGLMFrame <- function(glmCall, evalEnv)
{
  fitEnv <- parent.frame()
  noBars <- function(e) {
    if (!is.call(e)) return(e)
    if (identical(e[[1L]], as.name("|")) || identical(e[[1L]], as.name("||"))) e[[1L]] <- as.name("+")
    for (i in seq_along(e)[-1L]) e[[i]] <- noBars(e[[i]])
    e
  }
  ## a frame that cannot be read is the fit's to report
  frame <- tryCatch({
    formula <- glmCall[[2L]]
    formula[[3L]] <- noBars(formula[[3L]])
    mfCall <- quote(stats::model.frame(formula = formula, na.action = stats::na.pass))
    mfCall$formula <- formula
    if (!is.null(glmCall[["data"]])) mfCall$data <- glmCall[["data"]]
    frame <- eval(mfCall, envir = evalEnv, enclos = fitEnv)
    terms <- as.list(attr(attr(frame, "terms"), "variables"))[-1L]
    if (!is.null(glmCall[["subset"]])) {
      data <- if (!is.null(glmCall[["data"]])) eval(glmCall[["data"]], envir = evalEnv, enclos = fitEnv)
      subset <- eval(glmCall[["subset"]], data, environment(formula))
      frame <- frame[normalizeBCFSubset(subset, nrow(frame), rownames(frame)), , drop = FALSE]
    }
    frame
  }, error = function(e) NULL)
  if (is.null(frame)) return(invisible(NULL))
  incomplete <- !stats::complete.cases(frame)
  if (!any(incomplete)) return(invisible(NULL))
  ## a term is named by its variables, so log(x1) names x1
  columns <- unique(unlist(lapply(terms[vapply(frame, anyNA, NA)], all.vars)))
  stop("method.trt = \"glm\" cannot use a row with a missing value, and ", paste0("'", columns, "'", collapse = ", "),
       if (length(columns) == 1L) " is" else " are", " missing in ", sum(incomplete),
       if (sum(incomplete) == 1L) " row" else " rows",
       "; leave them out with subset, or use method.trt = \"bart\"",
       call. = FALSE)
}

getBartTreatmentFit <- function(response, treatment, confounders, parametric, data, subset, weights, group.by = NULL, use.ranef = TRUE,
                                crossvalidate = FALSE, ...)
{
  treatmentIsMissing    <- missing(treatment)
  confoundersAreMissing <- missing(confounders)
  dataAreMissing        <- missing(data)
  
  matchedCall <- match.call()
  callingEnv <- parent.frame(1L)
  
  if (treatmentIsMissing)
    stop("'treatment' variable must be specified")
  if (confoundersAreMissing)
    stop("'confounders' variable must be specified")
  
  ## a parametric equation or a modeled group intercept both make the propensity
  ## model semiparametric, and stan4bart is the only sampler that fits one; its
  ## binary family is probit, matching the dbarts binary route
  bartMethod <- "bart"
  fn <- quote(dbarts::bart)
  if (!is.null(matchedCall[["parametric"]]) || (!is.null(matchedCall[["group.by"]]) && use.ranef)) {
    if (requireNamespace("stan4bart", quietly = TRUE) == FALSE)
      stop("semiparametric BART treatment model, including a varying intercept from 'group.by' with use.ranef = TRUE, requires stan4bart package to be available; pass use.ranef = FALSE to enter the grouping factor as a fixed effect instead")
    fn <- quote(stan4bart::stan4bart)
    bartMethod <- "stan4bart"
  }
  
  if (crossvalidate && bartMethod %not_in% "bart")
    stop("crossvalidation not yet supported for varying intercept or semiparametric BART models")
  
  bartCall <- NULL
  if (!dataAreMissing && is.data.frame(data)) {
    # if the confounders contain a '.', they can end up including the response variable.
    # This regex looks for dots that are not preceeded or followed by valid variable name
    # name characters. It can miss some cases, e.g. '_.' doesn't parse, but it should work
    # most of the time.
    dataEnv <- NULL
    if (grepl("(?<![\\w\\.])\\.(?![\\w\\.])", paste0(deparse(matchedCall$confounders), collapse = " "), perl = TRUE)) {
      mfCall <- quote(stats::model.frame(a ~ b, data = data))
      mfCall[[2L]][[2L]] <- matchedCall$response
      mfCall[[2L]][[3L]] <- matchedCall$confounders
      mf <- eval(mfCall)
      data <- data[,setdiff(colnames(data), deparse(attr(attr(mf, "terms"), "variables")[[2L]]))]
      dataEnv <- new.env(parent = callingEnv)
      dataEnv[[deparse(matchedCall$data)]] <- data
    }
    dataCall <- addCallArgument(redirectCall(matchedCall, quoteInNamespace(getTreatmentDataCall)), "fn", fn)
    dataCall <- addCallDefaults(dataCall, eval(quoteInNamespace(getBartTreatmentFit)))
    dataCall[["use.lmer"]] <- FALSE
    
    grouped <- resolveGroupColumn(matchedCall, dataCall, data, callingEnv, use.ranef)
    dataCall <- grouped$call
    
    massign[bartCall, evalEnv] <- eval(dataCall, envir = grouped$env)
    
    if (!identical(grouped$env, callingEnv)) evalEnv <- grouped$env
    else if (!is.null(dataEnv)) evalEnv <- dataEnv
  } else {
    df <- NULL
    literalCall <- addCallArgument(redirectCall(matchedCall, quoteInNamespace(getTreatmentLiteralCall)), "fn", fn)
    literalCall <- addCallDefaults(literalCall, eval(quoteInNamespace(getBartTreatmentFit)))
    literalCall[["use.lmer"]] <- FALSE
    
    dataEnv <- if (dataAreMissing) callingEnv else list2env(data, parent = callingEnv)
    
    massign[bartCall, df] <- eval(literalCall, envir = dataEnv)
    
    evalEnv <- new.env(parent = callingEnv)
    evalEnv[["df"]] <- df
  }
  extraArgs <- matchedCall[names(matchedCall) %not_in% names(bartCall) | names(matchedCall) == ""]
  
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
    notUsed   <- translated$notUsed[names(translated$notUsed) %not_in% c("sigdf", "sigquant")]
    
    extraNames <- names(extraArgs)
    ## dbartsControl's arguments reach the sampler through bart's '...'
    dropped <- extraNames[-1L][extraNames[-1L] != "" &
                               extraNames[-1L] %not_in% names(formals(dbarts::bart)) &
                               extraNames[-1L] %not_in% names(formals(dbarts::dbartsControl)) &
                               extraNames[-1L] %not_in% c(names(formals(getBartTreatmentFit)), responseMethodArguments())]
    notUsed[dropped] <- "not an argument of dbarts::bart or dbartsControl"
    warnArgumentsNotUsed(notUsed)
  }
  bartCall <- addCallArguments(bartCall, extraArgs)
  
  if (bartMethod %in% "stan4bart") {
    bartCall <- addStan4BartSamplingArguments(bartCall, matchedCall, callingEnv, ownFormals = c(names(formals(getBartTreatmentFit)), responseMethodArguments()),
                                                residualScale = FALSE)
  } else if (is.null(bartCall[["n.chains"]])) {
    bartCall[["n.chains"]] <- 10L
  }

  ## a propensity model has no counterfactual surface, so the treatment name the
  ## redirect carries over is dropped rather than fit as a test set
  if (bartMethod %in% "stan4bart") bartCall[["treatment"]] <- NULL

  ## the treatment is binary, so a BART-backed propensity model is a probit
  ## unless args.trt gives it another family, and dbarts refuses a weighted
  ## probit (no tractable latent form) whether it is reached directly or
  ## through stan4bart; the weights carry the design information in the treatment-effect estimators (p.weights, tmle).
  if (bartMethod %in% c("bart", "stan4bart") && !is.null(bartCall[["weights"]])) {
    bartCall[["weights"]] <- NULL
    message("propensity score model is fit unweighted: BART's probit has no weighted form")
  }

  if (crossvalidate)
    bartCall <- optimizeBARTCall(bartCall, evalEnv)
  
  ## a row missing its group is fit at a group of its own, its treatment, the
  ## model's response, informing that group's effect
  groupColumns <- NULL
  if (bartMethod %in% "stan4bart") {
    own <- withOwnGroups(bartCall, evalEnv)
    bartCall <- own$call
    evalEnv <- own$env
    groupColumns <- own$columns
  }
  
  bartFit <- eval(bartCall, envir = evalEnv)
  combineChains <- getDotsArgument(matchedCall, "combineChains", callingEnv, FALSE)
  
  samples <- treatmentDraws(bartFit, combineChains)
  
  result <- 
    list(fit = bartFit,
         p.score = apply(samples, length(dim(samples)), mean),
         samples = samples,
         groupColumns = groupColumns)
  
  if (crossvalidate)
    result[["k"]] <- bartCall[["k"]]
  
  result
}


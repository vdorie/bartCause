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

## The treatment that a fit's call names 'treatmentName', as an expression: a
## variable, whatever its name, or one written as an expression.
treatmentExpression <- function(treatmentName, data, env) {
  if (treatmentName %in% names(data) || exists(treatmentName, envir = env)) {
    as.symbol(treatmentName)
  } else {
    str2lang(treatmentName)
  }
}

## 'e' with each symbol among 'from' replaced by the element of 'to' there
swapSymbols <- function(e, from, to) {
  if (is.symbol(e) && as.character(e) %in% from) {
    return(to[[match(as.character(e), from)]])
  }
  if (is.call(e)) {
    for (i in seq_along(e)[-1L]) {
      if (!identical(e[[i]], quote(expr = ))) {
        e[[i]] <- swapSymbols(e[[i]], from, to)
      }
    }
  }
  e
}

## A stan4bart fit's call that reads each column whose name needs backticks,
## which stan4bart does not find, from a copy under a name that needs none;
## 'columns' names the column each copy is of, as withOwnGroups does. Nor does
## it find an outcome written with a string, as d[["z"]], which is made a
## column too.
withSyntacticNames <- function(call, env) {
  data <- eval(call$data, envir = env)
  outcome <- call[[2L]][[2L]]
  hasString <- function(e) {
    is.character(e) ||
      (is.call(e) && any(vapply(givenArguments(e), hasString, NA)))
  }
  if (hasString(outcome)) {
    name <- make.names(deparse1(outcome))
    while (name %in% c(names(data), all.vars(call))) {
      name <- paste0(name, "_")
    }
    data[[name]] <- eval(outcome, data, environment(call[[2L]]))
    call[[2L]][[2L]] <- as.symbol(name)
    withOutcome <- withData(call, env, data)
    call <- withOutcome$call
    env <- withOutcome$env
  }
  read <- intersect(all.vars(call), names(data))
  read <- read[make.names(read) != read]
  if (length(read) == 0L) {
    return(list(call = call, env = env, columns = NULL))
  }
  taken <- c(names(data), all.vars(call))
  columns <- character()
  for (name in read) {
    copy <- make.names(name)
    while (copy %in% taken) {
      copy <- paste0(copy, "_")
    }
    taken <- c(taken, copy)
    columns[[copy]] <- name
    data[[copy]] <- data[[name]]
  }
  copies <- lapply(names(columns), as.symbol)
  for (argument in intersect(names(call), c("weights", "offset", "subset"))) {
    call[[argument]] <- swapSymbols(call[[argument]], columns, copies)
  }
  for (i in seq_along(call[[2L]])[-1L]) {
    call[[2L]][[i]] <- swapSymbols(call[[2L]][[i]], columns, copies)
  }
  c(withData(call, env, data), list(columns = columns))
}

## A treatment is set by its column of data: stan4bart takes the counterfactual
## rows' treatment from one, and predict sets it in newdata. A treatment given
## beside data becomes a column of a copy of it, and one written as an
## expression of the columns (z > 0) a column of its own, which the formula
## reads in its place.
treatmentAsColumn <- function(call, env, treatmentName) {
  dataValue <- eval(call$data, envir = env)
  if (!is.data.frame(dataValue) || treatmentName %in% names(dataValue)) {
    return(NULL)
  }
  treatment <- treatmentExpression(
    treatmentName,
    dataValue,
    environment(call[[2L]])
  )
  columnName <- if (is.symbol(treatment)) {
    treatmentName
  } else {
    make.names(treatmentName)
  }
  while (
    !is.symbol(treatment) && columnName %in% c(names(dataValue), all.vars(call))
  ) {
    columnName <- paste0(columnName, "_")
  }
  replace <- function(e) {
    if (identical(e, treatment)) {
      return(as.symbol(columnName))
    }
    if (is.call(e)) {
      for (i in seq_along(e)[-1L]) {
        e[[i]] <- replace(e[[i]])
      }
    }
    e
  }
  formula <- call[[2L]]
  dataValue[[columnName]] <- oneColumn(
    eval(treatment, dataValue, environment(formula))
  )
  formula[[3L]] <- replace(formula[[3L]])
  call[[2L]] <- formula
  c(withData(call, env, dataValue), name = columnName)
}

## 'call' reading 'dataValue' as its data, by a name bound in a child of 'env'
withData <- function(call, env, dataValue) {
  dataEnv <- new.env(parent = env)
  dataName <- "data"
  while (dataName %in% c(names(dataValue), all.vars(call))) {
    dataName <- paste0(dataName, "_")
  }
  dataEnv[[dataName]] <- dataValue
  call$data <- as.symbol(dataName)
  list(call = call, env = dataEnv)
}

## A fit's call whose data has a column for each predictor that is not in
## 'data' but beside it, one value for each row, and the environment to read it
## in; NULL where there is none. The test rows are cut and repeated from the
## data's rows, and dbarts holds a predictor from beside the data as the values
## it had in training, which are then of other rows.
withVariablesBesideData <- function(call, env) {
  formula <- call[[2L]]
  data <- eval(call$data, envir = env)
  beside <- mget(
    setdiff(all.vars(formula[[3L]]), names(data)),
    envir = environment(formula),
    ifnotfound = list(NULL),
    inherits = TRUE
  )
  ofRows <- vapply(
    beside,
    function(x) !is.function(x) && !is.null(x) && NROW(x) == nrow(data),
    NA
  )
  if (!any(ofRows)) {
    return(NULL)
  }
  data[names(beside)[ofRows]] <- beside[ofRows]
  withData(call, env, data)
}

getStan4BartResponseFit <- function(
  response,
  treatment,
  confounders,
  parametric,
  data,
  subset,
  weights,
  offset,
  estimand,
  group.by = NULL,
  use.ranef = TRUE,
  commonSup.rule,
  commonSup.cut,
  p.score,
  calculateEstimates = TRUE,
  ...
) {
  treatmentIsMissing <- missing(treatment)
  responseIsMissing <- missing(response)
  confoundersAreMissing <- missing(confounders)
  weightsAreMissing <- missing(weights)
  offsetIsMissing <- missing(offset)
  dataAreMissing <- missing(data)

  matchedCall <- match.call()
  callingEnv <- parent.frame(1L)

  if (treatmentIsMissing) {
    stop("'treatment' variable must be specified")
  }
  if (responseIsMissing) {
    stop("'response' variable must be specified")
  }
  if (confoundersAreMissing) {
    stop("'confounders' variable must be specified")
  }

  if (requireNamespace("stan4bart", quietly = TRUE) == FALSE) {
    stop(
      "semiparametric BART response model, including a varying intercept from 'group.by' with use.ranef = TRUE, requires stan4bart package to be available; pass use.ranef = FALSE to enter the grouping factor as a fixed effect instead"
    )
  }

  if (!is.character(estimand) || estimand[1L] %not_in% c("ate", "att", "atc")) {
    stop("estimand must be one of 'ate', 'att', or 'atc'")
  }
  estimand <- estimand[1L]

  ## stan4bart's model-frame builder reaches back into its caller's frame for
  ## 'weights' and 'offset', which is this one, so the promises are resolved
  ## against the data here rather than forced where the user's expressions
  ## cannot be evaluated
  if (weightsAreMissing) {
    weights <- NULL
  } else if (!dataAreMissing) {
    weights <- eval(matchedCall$weights, envir = data, enclos = callingEnv)
  }
  if (!offsetIsMissing && !dataAreMissing) {
    offset <- eval(matchedCall$offset, envir = data, enclos = callingEnv)
  }

  ## stan4bart reads its weights as precisions, and has no reading of them as
  ## counts
  weightsType <- getDotsArgument(matchedCall, "weights.type", callingEnv, NULL)
  if (identical(weightsType, "frequency")) {
    refuseFrequencyWeightsForStan4Bart(!is.null(matchedCall[["parametric"]]))
  }
  if (!is.null(matchedCall[["weights.type"]])) {
    matchedCall[["weights.type"]] <- NULL
  }

  stan4bartCall <- NULL
  treatmentName <- NULL
  missingRows <- NULL
  p.scoreName <- NULL
  if (!dataAreMissing && is.data.frame(data)) {
    evalEnv <- NULL
    dataCall <- addCallArgument(
      redirectCall(matchedCall, quoteInNamespace(getResponseDataCall)),
      "fn",
      quote(stan4bart::stan4bart)
    )
    dataCall <- addCallDefaults(
      dataCall,
      eval(quoteInNamespace(getStan4BartResponseFit))
    )

    grouped <- resolveGroupColumn(
      matchedCall,
      dataCall,
      data,
      callingEnv,
      use.ranef
    )

    massign[
      stan4bartCall,
      evalEnv,
      treatmentName,
      missingRows,
      p.scoreName
    ] <- eval(grouped$call, envir = grouped$env)
  } else {
    df <- NULL
    literalCall <- addCallArgument(
      redirectCall(matchedCall, quoteInNamespace(getResponseLiteralCall)),
      "fn",
      quote(stan4bart::stan4bart)
    )
    literalCall <- addCallDefaults(
      literalCall,
      eval(quoteInNamespace(getStan4BartResponseFit))
    )

    dataEnv <- if (dataAreMissing) {
      callingEnv
    } else {
      list2env(data, parent = callingEnv)
    }

    massign[stan4bartCall, df, treatmentName, missingRows, p.scoreName] <- eval(
      literalCall,
      envir = dataEnv
    )

    ## stan4bart names the weights variable by deparsing its own call, so a
    ## literal vector has to reach it as a named column of the frame instead
    if (
      !is.null(stan4bartCall[["weights"]]) &&
        !is.language(stan4bartCall[["weights"]])
    ) {
      weightsName <- "wts"
      while (weightsName %in% colnames(df)) {
        weightsName <- paste0(weightsName, "wts")
      }
      df[[weightsName]] <- stan4bartCall[["weights"]]
      stan4bartCall[["weights"]] <- str2lang(weightsName)
    }

    evalEnv <- sys.frame(sys.nframe())
  }
  asColumn <- treatmentAsColumn(stan4bartCall, evalEnv, treatmentName)
  if (!is.null(asColumn)) {
    stan4bartCall <- asColumn$call
    evalEnv <- asColumn$env
    treatmentName <- asColumn$name
  }
  named <- withSyntacticNames(stan4bartCall, evalEnv)
  stan4bartCall <- named$call
  evalEnv <- named$env
  if (treatmentName %in% named$columns) {
    treatmentName <- names(named$columns)[match(treatmentName, named$columns)]
  }
  ## stan4bart takes one number for every row only where it is written out for
  ## each, here on whatever rows the treatment's column has
  if (!offsetIsMissing && length(offset) == 1L) {
    stan4bartCall$offset <- call(
      "rep_len",
      stan4bartCall$offset,
      call("length", as.symbol(treatmentName))
    )
  }
  ## a row missing its group is at a group of its own
  own <- withOwnGroups(stan4bartCall, evalEnv)
  stan4bartCall <- own$call
  evalEnv <- own$env
  groupColumns <- c(named$columns, own$columns)
  ## the rows modeled are those of the subset, and the missing responses are
  ## counted among them alone
  dataValue <- eval(stan4bartCall$data, envir = evalEnv)
  rows <- callRows(stan4bartCall, dataValue, evalEnv)
  missingRows <- missingRows[rows]
  if (!any(missingRows)) {
    stan4bartCall$treatment <- as.symbol(treatmentName)
  } else {
    ## stan4bart drops a row with a missing response from the fit, and with it
    ## the counterfactual its 'treatment' argument would give; as on the dbarts
    ## route, the test rows are every row modeled with the treatment flipped,
    ## then the rows with a missing response at the treatment they got
    withColumns <- withVariablesBesideData(stan4bartCall, evalEnv)
    if (!is.null(withColumns)) {
      stan4bartCall <- withColumns$call
      evalEnv <- withColumns$env
      dataValue <- eval(stan4bartCall$data, envir = evalEnv)
    }
    modeled <- dataValue[rows, , drop = FALSE]
    flipped <- modeled
    flipped[[treatmentName]] <- otherTreatment(modeled[[treatmentName]])
    testEnv <- new.env(parent = evalEnv)
    testName <- "test"
    while (testName %in% c(names(dataValue), all.vars(stan4bartCall))) {
      testName <- paste0(testName, "_")
    }
    testEnv[[testName]] <- rbind(flipped, modeled[missingRows, , drop = FALSE])
    stan4bartCall$test <- as.symbol(testName)
    ## 'treatment' would read the counterfactual rows' offset itself
    offset.test <- offsetOfTestRows(
      stan4bartCall[["offset"]],
      environment(stan4bartCall[[2L]]),
      dataValue,
      treatmentName,
      rows,
      missingRows
    )
    if (!is.null(offset.test)) {
      offsetName <- "offset_test"
      while (offsetName %in% c(testName, all.vars(stan4bartCall))) {
        offsetName <- paste0(offsetName, "_")
      }
      testEnv[[offsetName]] <- offset.test
      stan4bartCall$offset_test <- as.symbol(offsetName)
    }
    evalEnv <- testEnv
  }

  extraArgs <- matchedCall[
    names(matchedCall) %not_in% names(stan4bartCall) | names(matchedCall) == ""
  ]

  stan4bartCall$verbose <- -1L
  stan4bartCall <- addCallArguments(stan4bartCall, extraArgs)
  ## stan4bart takes the counterfactual rows from 'treatment' or 'test', not both
  if (!is.null(stan4bartCall$test)) {
    stan4bartCall$treatment <- NULL
  }

  stan4bartCall <- addStan4BartSamplingArguments(
    stan4bartCall,
    matchedCall,
    callingEnv,
    ownFormals = responseMethodArguments()
  )

  bartFit <- eval(stan4bartCall, envir = evalEnv)

  trt <- bartFit$frame[[treatmentName]]
  combineChains <- getDotsArgument(
    matchedCall,
    "combineChains",
    callingEnv,
    FALSE
  )

  newGroup <- if (any(missingRows)) newGroupDraws(bartFit, combineChains)
  draws <- stan4bartResponseDraws(bartFit, combineChains, missingRows, newGroup)
  mu.hat.obs <- draws$mu.hat.obs
  mu.hat.cf <- draws$mu.hat.cf

  sd.obs <- apply(mu.hat.obs, length(dim(mu.hat.obs)), sd)
  sd.cf <- apply(mu.hat.cf, length(dim(mu.hat.obs)), sd)

  commonSup.sub <- getCommonSupportSubset(
    sd.obs,
    sd.cf,
    commonSup.rule,
    commonSup.cut,
    trt,
    missingRows
  )

  result <- namedList(
    fit = bartFit,
    data = bartFit$frame,
    mu.hat.obs,
    mu.hat.cf,
    name.trt = treatmentName,
    name.p.score = p.scoreName,
    trt,
    sd.obs,
    sd.cf,
    commonSup.sub,
    missingRows,
    est = NULL,
    fitPars = NULL
  )
  if (!is.null(newGroup)) {
    result$newGroup <- newGroup
  }
  if (!is.null(groupColumns)) {
    result$groupColumns <- groupColumns
  }

  result
}

getBartResponseFit <- function(
  response,
  treatment,
  confounders,
  parametric,
  data,
  subset,
  weights,
  offset,
  estimand,
  group.by = NULL,
  use.ranef = TRUE,
  commonSup.rule,
  commonSup.cut,
  p.score,
  crossvalidate = FALSE,
  calculateEstimates = TRUE,
  ...
) {
  treatmentIsMissing <- missing(treatment)
  responseIsMissing <- missing(response)
  confoundersAreMissing <- missing(confounders)
  dataAreMissing <- missing(data)

  matchedCall <- match.call()
  callingEnv <- parent.frame(1L)

  if (treatmentIsMissing) {
    stop("'treatment' variable must be specified")
  }
  if (responseIsMissing) {
    stop("'response' variable must be specified")
  }
  if (confoundersAreMissing) {
    stop("'confounders' variable must be specified")
  }

  ## a parametric equation or a modeled group intercept both make the response
  ## surface semiparametric, and stan4bart is the only sampler that fits one
  bartMethod <- "bart"
  if (
    !is.null(matchedCall[["parametric"]]) ||
      (!is.null(matchedCall[["group.by"]]) && use.ranef)
  ) {
    if (requireNamespace("stan4bart", quietly = TRUE) == FALSE) {
      stop(
        "semiparametric BART response model, including a varying intercept from 'group.by' with use.ranef = TRUE, requires stan4bart package to be available; pass use.ranef = FALSE to enter the grouping factor as a fixed effect instead"
      )
    }
    bartMethod <- "stan4bart"
  }

  if (crossvalidate && bartMethod %not_in% "bart") {
    stop(
      "crossvalidation not yet supported for varying intercept or semiparametric BART models"
    )
  }

  if (!is.character(estimand) || estimand[1L] %not_in% c("ate", "att", "atc")) {
    stop("estimand must be one of 'ate', 'att', or 'atc'")
  }
  estimand <- estimand[1L]

  if (bartMethod == "stan4bart") {
    stan4bartCall <- redirectCall(
      matchedCall,
      quoteInNamespace(getStan4BartResponseFit)
    )
    return(eval(stan4bartCall, envir = callingEnv))
  }

  dbartsDataCall <- NULL
  treatmentName <- NULL
  missingRows <- NULL
  p.scoreName <- NULL
  if (!dataAreMissing && is.data.frame(data)) {
    evalEnv <- NULL
    dataCall <- addCallArgument(
      redirectCall(matchedCall, quoteInNamespace(getResponseDataCall)),
      "fn",
      quote(dbarts::dbartsData)
    )
    dataCall <- addCallDefaults(
      dataCall,
      eval(quoteInNamespace(getBartResponseFit))
    )
    massign[
      dbartsDataCall,
      evalEnv,
      treatmentName,
      missingRows,
      p.scoreName
    ] <- eval(dataCall, envir = callingEnv)
  } else {
    df <- NULL
    literalCall <- addCallArgument(
      redirectCall(matchedCall, quoteInNamespace(getResponseLiteralCall)),
      "fn",
      quote(dbarts::dbartsData)
    )
    literalCall <- addCallDefaults(
      literalCall,
      eval(quoteInNamespace(getBartResponseFit))
    )

    dataEnv <- if (dataAreMissing) {
      callingEnv
    } else {
      list2env(data, parent = callingEnv)
    }

    massign[
      dbartsDataCall,
      df,
      treatmentName,
      missingRows,
      p.scoreName
    ] <- eval(literalCall, envir = dataEnv)

    evalEnv <- sys.frame(sys.nframe())
  }
  ## as on the stan4bart routes, so the design's treatment column can be set
  ## at prediction beside a factor, which dbarts reads from a data frame only
  asColumn <- treatmentAsColumn(dbartsDataCall, evalEnv, treatmentName)
  if (!is.null(asColumn)) {
    dbartsDataCall <- asColumn$call
    evalEnv <- asColumn$env
    treatmentName <- asColumn$name
  }

  ## dbarts >= 1.0-0 no longer silently drops rows with a missing response, so
  ## restrict the training data to the complete cases ourselves; the missing rows
  ## are carried through the test set below to recover their counterfactuals
  n <- length(missingRows)
  ## subset is read as the model frame reads it, within data first
  dataValue <- eval(dbartsDataCall$data, envir = evalEnv)
  callSubset <- if (is.null(dbartsDataCall$subset)) {
    seq_len(n)
  } else {
    eval(dbartsDataCall$subset, dataValue, evalEnv)
  }
  ## the rows modeled are those of the subset, as positions (a logical subset
  ## is not), and the missing ones are counted among them alone, as the
  ## treatment and the draws are
  callSubset <- normalizeBCFSubset(callSubset, n, rownames(dataValue))
  missingRows <- missingRows[callSubset]
  if (any(missingRows) || !identical(callSubset, seq_len(n))) {
    withColumns <- withVariablesBesideData(dbartsDataCall, evalEnv)
    if (!is.null(withColumns)) {
      dbartsDataCall <- withColumns$call
      evalEnv <- withColumns$env
      dataValue <- eval(dbartsDataCall$data, envir = evalEnv)
    }
  }
  n <- length(callSubset)
  if (any(missingRows)) {
    dbartsDataCall$subset <- callSubset[!missingRows]
  }
  dbartsDataCall$keep.data <- FALSE
  dbartsDataCall$factors <- getDotsArgument(
    matchedCall,
    "factors",
    callingEnv,
    NULL
  )
  ## the test rows are every row modeled with the treatment flipped, then the
  ## rows with a missing response at the treatment they got; dbarts reads the
  ## missing rows' predictors from them, where the fit has no training row
  modeled <- dataValue[callSubset, , drop = FALSE]
  flipped <- modeled
  flipped[[treatmentName]] <- otherTreatment(modeled[[treatmentName]])
  testEnv <- new.env(parent = evalEnv)
  ## dbarts looks for the test rows where the formula was written before it
  ## looks here, so the name is also of no variable seen from there
  testName <- "test"
  while (
    testName %in%
      c(names(dataValue), all.vars(dbartsDataCall)) ||
      exists(testName, envir = environment(dbartsDataCall[[2L]]))
  ) {
    testName <- paste0(testName, "_")
  }
  ## a confounder observed in every row with a response but missing in some
  ## row without one has no route for its missing values in the trees, so that
  ## row's counterfactual cannot be predicted
  if (any(missingRows)) {
    predictors <- intersect(
      all.vars(dbartsDataCall[[2L]][[3L]]),
      names(modeled)
    )
    noRoute <- predictors[vapply(
      predictors,
      function(name) {
        anyNA(modeled[[name]][missingRows]) &&
          !anyNA(modeled[[name]][!missingRows])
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
  testRows <- rbind(flipped, modeled[missingRows, , drop = FALSE])
  ## the test rows carry the data's row names, as the training rows do, the
  ## missing-response rows' repeated after the others' made unique
  rownames(testRows) <- make.unique(c(
    rownames(flipped),
    rownames(modeled)[missingRows]
  ))
  testEnv[[testName]] <- testRows
  dbartsDataCall$test <- as.symbol(testName)
  offsetEnv <- environment(dbartsDataCall[[2L]])
  ## dbarts reads an offset for each part of a hurdle fit from a formula and its
  ## data, and holds the positive part's alone in a data object
  offsetParts <- if (isListCall(dbartsDataCall[["offset"]])) {
    as.list(dbartsDataCall[["offset"]])[-1L]
  }
  if (!is.null(offsetParts)) {
    dbartsDataCall$offset <- NULL
    dbartsDataCall$offset <- offsetParts[["positive"]]
  }
  dbartsDataCall$offset.test <- offsetOfTestRows(
    dbartsDataCall[["offset"]],
    offsetEnv,
    dataValue,
    treatmentName,
    callSubset,
    missingRows
  )
  responseData <- eval(dbartsDataCall, envir = testEnv)

  ## redirect to pull in any args passed
  bartCall <- redirectCall(matchedCall, dbarts::bart)

  ## names 1.0-10's dbarts took that 1.0-0 spells another way go into that
  ## spelling; whatever is left that dbarts has no argument for is said so
  translated <- translateRetiredBartArguments(
    bartCall,
    binary = all(responseData@y %in% c(0, 1))
  )
  bartCall <- translated$call
  notUsed <- translated$notUsed

  invalidArgs <- names(bartCall)[-1L] %not_in%
    names(eval(formals(eval(bartCall[[1L]])))) &
    names(bartCall)[-1L] %not_in% names(eval(formals(dbarts::dbartsControl)))
  ## bartc's own arguments, and those of the other response methods, ride the
  ## same call and are not for dbarts
  dropped <- names(bartCall)[-1L][invalidArgs]
  dropped <- dropped[dropped != "" & dropped %not_in% responseMethodArguments()]
  notUsed[dropped] <- "not an argument of dbarts::bart or dbartsControl"
  notUsed[intersect("test", names(bartCall))] <- testUnused
  warnArgumentsNotUsed(notUsed)

  bartCall <- bartCall[c(1L, 1L + which(!invalidArgs))]
  bartCall$test <- NULL

  bartCall$formula <- quote(responseData)
  bartCall$data <- NULL
  ## arguments already carried by responseData are used from it alone
  bartCall$factors <- NULL
  for (argName in c("subset", "weights", "offset")) {
    if (!is.null(dbartsDataCall[[argName]]) && !is.null(bartCall[[argName]])) {
      bartCall[[argName]] <- NULL
    }
  }
  bartCall$verbose <- FALSE
  if (is.null(bartCall[["n.chains"]])) {
    bartCall[["n.chains"]] <- 10L
  }

  evalEnv <- new.env(parent = callingEnv)
  evalEnv[["responseData"]] <- responseData

  if (!is.null(offsetParts)) {
    dataName <- uniqueName("data", matchedCall, callingEnv)
    testName <- uniqueName("test", matchedCall, callingEnv)
    offsetTestName <- uniqueName("offset.test", matchedCall, callingEnv)
    evalEnv[[dataName]] <- dataValue
    evalEnv[[testName]] <- testRows
    evalEnv[[offsetTestName]] <- lapply(
      offsetParts,
      offsetOfTestRows,
      offsetEnv,
      dataValue,
      treatmentName,
      callSubset,
      missingRows
    )
    bartCall$formula <- dbartsDataCall[[2L]]
    bartCall$data <- as.symbol(dataName)
    bartCall$test <- as.symbol(testName)
    if (!is.null(dbartsDataCall$subset)) {
      bartCall$subset <- callSubset[!missingRows]
    }
    bartCall$weights <- dbartsDataCall$weights
    bartCall$factors <- dbartsDataCall$factors
    ## parts that are vectors go by a name, which keeps them out of the call
    bartCall$offset <- if (
      !any(vapply(offsetParts, is.language, NA)) &&
        any(lengths(offsetParts) > 1L)
    ) {
      offsetName <- uniqueName("offset", matchedCall, callingEnv)
      evalEnv[[offsetName]] <- offsetParts
      as.symbol(offsetName)
    } else {
      as.call(c(list(quote(list)), offsetParts))
    }
    bartCall$offset.test <- as.symbol(offsetTestName)
  }

  #responseIsBinary <- unique(responseData@y)
  #responseIsBinary <- length(responseIsBinary) == 2L && min(responseIsBinary) == 0 && max(responseIsBinary) == 1

  if (crossvalidate) {
    bartCall <- optimizeBARTCall(bartCall, evalEnv)
  }

  bartFit <- eval(bartCall, envir = evalEnv)

  trt <- responseData@x[, treatmentName]
  if (any(missingRows)) {
    ## the training rows leave out the missing ones, whose treatment is read
    ## from the rows of the test set that kept it
    trt <- numeric(n)
    trt[!missingRows] <- responseData@x[, treatmentName]
    trt[missingRows] <- responseData@x.test[
      n + seq_len(sum(missingRows)),
      treatmentName
    ]
  }
  combineChains <- getDotsArgument(
    matchedCall,
    "combineChains",
    callingEnv,
    FALSE
  )
  draws <- bartResponseDraws(bartFit, combineChains, missingRows)
  mu.hat.obs <- draws$mu.hat.obs
  mu.hat.cf <- draws$mu.hat.cf

  sd.obs <- apply(mu.hat.obs, length(dim(mu.hat.obs)), sd)
  sd.cf <- apply(mu.hat.cf, length(dim(mu.hat.obs)), sd)

  commonSup.sub <- getCommonSupportSubset(
    sd.obs,
    sd.cf,
    commonSup.rule,
    commonSup.cut,
    trt,
    missingRows
  )

  if (is.null(bartFit[["y"]])) {
    bartFit[["y"]] <- responseData@y
  }

  result <- namedList(
    fit = bartFit,
    data = responseData,
    mu.hat.obs,
    mu.hat.cf,
    name.trt = treatmentName,
    name.p.score = p.scoreName,
    trt,
    sd.obs,
    sd.cf,
    commonSup.sub,
    missingRows,
    est = NULL,
    fitPars = NULL
  )

  if (crossvalidate) {
    result[["k"]] <- bartCall[["k"]]
  }

  result
}

## The Bayesian causal forest arm of bartc. Mirrors getBartResponseFit's
## assembly half -- the same data/literal branch, the same two argParse
## builders, the same subset resolution, trt, common support and y backfill --
## and skips its test half entirely: a multi-forest sampler refuses a test
## surface at creation, so the counterfactual comes from swapping the treatment
## forest's amplitude instead (see R/bcf.R) and there is no missing-row
## bookkeeping riding it.
getBCFResponseFit <- function(
  response,
  treatment,
  confounders,
  parametric,
  data,
  subset,
  weights,
  offset,
  estimand,
  group.by = NULL,
  use.ranef = TRUE,
  commonSup.rule,
  commonSup.cut,
  p.score,
  crossvalidate = FALSE,
  calculateEstimates = TRUE,
  ...
) {
  treatmentIsMissing <- missing(treatment)
  responseIsMissing <- missing(response)
  confoundersAreMissing <- missing(confounders)
  dataAreMissing <- missing(data)

  matchedCall <- match.call()
  callingEnv <- parent.frame(1L)

  refuseKForBCF(names(matchedCall))
  if (treatmentIsMissing) {
    stop("'treatment' variable must be specified")
  }
  if (responseIsMissing) {
    stop("'response' variable must be specified")
  }
  if (confoundersAreMissing) {
    stop("'confounders' variable must be specified")
  }

  if (!is.null(matchedCall[["parametric"]])) {
    stop(
      "response method 'bcf' does not support 'parametric'; semiparametric surfaces are fit by stan4bart, which has no multi-forest form"
    )
  }
  if (!is.null(matchedCall[["group.by"]]) && use.ranef) {
    stop(
      "response method 'bcf' does not support 'group.by' with use.ranef = TRUE; a varying intercept is fit by stan4bart, which has no multi-forest form, so pass use.ranef = FALSE to enter the grouping factor as a fixed effect"
    )
  }
  if (isTRUE(crossvalidate)) {
    stop(
      "crossvalidation is not supported for response method 'bcf'; the crossvalidation engine has no multi-forest form"
    )
  }

  if (!is.character(estimand) || estimand[1L] %not_in% c("ate", "att", "atc")) {
    stop("estimand must be one of 'ate', 'att', or 'atc'")
  }
  estimand <- estimand[1L]

  dbartsDataCall <- NULL
  treatmentName <- NULL
  missingRows <- NULL
  p.scoreName <- NULL
  if (!dataAreMissing && is.data.frame(data)) {
    evalEnv <- NULL
    dataCall <- addCallArgument(
      redirectCall(matchedCall, quoteInNamespace(getResponseDataCall)),
      "fn",
      quote(dbarts::dbartsData)
    )
    dataCall <- addCallDefaults(
      dataCall,
      eval(quoteInNamespace(getBCFResponseFit))
    )
    massign[
      dbartsDataCall,
      evalEnv,
      treatmentName,
      missingRows,
      p.scoreName
    ] <- eval(dataCall, envir = callingEnv)
  } else {
    df <- NULL
    literalCall <- addCallArgument(
      redirectCall(matchedCall, quoteInNamespace(getResponseLiteralCall)),
      "fn",
      quote(dbarts::dbartsData)
    )
    literalCall <- addCallDefaults(
      literalCall,
      eval(quoteInNamespace(getBCFResponseFit))
    )

    dataEnv <- if (dataAreMissing) {
      callingEnv
    } else {
      list2env(data, parent = callingEnv)
    }

    massign[
      dbartsDataCall,
      df,
      treatmentName,
      missingRows,
      p.scoreName
    ] <- eval(literalCall, envir = dataEnv)

    evalEnv <- sys.frame(sys.nframe())
  }

  responseFrame <- eval(dbartsDataCall$data, evalEnv)
  if (any(missingRows[callRows(dbartsDataCall, responseFrame, evalEnv)])) {
    stop(
      "response method 'bcf' cannot fit with missing response values; recovering them rides a counterfactual test surface, which a multi-forest sampler refuses at creation, so drop the incomplete rows or use method.rsp = 'bart'"
    )
  }

  ## the full-length treatment, which the basis is built from before it is subset
  z <- as.vector(oneColumn(
    eval(
      treatmentExpression(treatmentName, responseFrame, evalEnv),
      responseFrame,
      evalEnv
    )
  ))
  ## as on the other routes: the masks go by the name of the design's column,
  ## which for an expression of the treatment need not be the expression
  asColumn <- treatmentAsColumn(dbartsDataCall, evalEnv, treatmentName)
  if (!is.null(asColumn)) {
    dbartsDataCall <- asColumn$call
    evalEnv <- asColumn$env
    treatmentName <- asColumn$name
  }

  fitArgs <- list(...)
  if (is.null(fitArgs[["n.chains"]])) {
    fitArgs[["n.chains"]] <- 10L
  }
  ## the response sampler never prints under bartc, as the bart arm's
  ## bartCall$verbose <- FALSE has it not
  fitArgs[["verbose"]] <- FALSE

  ## quote = TRUE: the data call and the matched call are language objects, and
  ## do.call would otherwise splice them into the constructed call as code
  fit <- do.call(
    fitBCF,
    c(
      list(
        dbartsDataCall = dbartsDataCall,
        evalEnv = evalEnv,
        z = z,
        treatmentName = treatmentName,
        p.scoreName = p.scoreName,
        call = matchedCall
      ),
      fitArgs
    ),
    quote = TRUE
  )

  responseData <- fit$data
  mu.hat.obs <- fit$mu.hat.obs
  mu.hat.cf <- fit$mu.hat.cf
  trt <- fit$trt

  ## missing responses are refused above, so every fitted row is complete; the
  ## vector is the length of the fitted data rather than of the original frame
  ## so that the common support cutoffs (and refit's recomputation of them) line
  ## up with sd.obs under a subset
  missingRows <- rep_len(FALSE, length(trt))

  sd.obs <- apply(mu.hat.obs, length(dim(mu.hat.obs)), sd)
  sd.cf <- apply(mu.hat.cf, length(dim(mu.hat.obs)), sd)

  commonSup.sub <- getCommonSupportSubset(
    sd.obs,
    sd.cf,
    commonSup.rule,
    commonSup.cut,
    trt,
    missingRows
  )

  namedList(
    fit = fit,
    data = responseData,
    mu.hat.obs,
    mu.hat.cf,
    name.trt = treatmentName,
    name.p.score = p.scoreName,
    trt,
    sd.obs,
    sd.cf,
    commonSup.sub,
    missingRows,
    est = NULL,
    fitPars = NULL
  )
}

boundValues <- function(x, bounds) {
  if (is.null(bounds)) {
    return(x)
  }
  x[x > max(bounds)] <- max(bounds)
  x[x < min(bounds)] <- min(bounds)
  x
}

# expects inputs with permuted dims: n.obs x n.chains x n.samples
getPWeightEstimates <- function(
  y,
  z,
  weights,
  estimand,
  mu.hat.0,
  mu.hat.1,
  p.score,
  yBounds,
  p.scoreBounds
) {
  flattenSamples.perm <- function(y) {
    x <- NULL ## R CMD check
    if (!is.null(dim(y)) && length(dim(y)) > 2L) {
      evalx(dim(y), matrix(y, nrow = x[1L], ncol = x[2L] * x[3L]))
    } else {
      y
    }
  }

  if (!is.character(estimand) || estimand[1L] %not_in% c("ate", "att", "atc")) {
    stop("estimand must be one of 'ate', 'att', or 'atc'")
  }
  estimand <- estimand[1L]

  if (!is.null(weights)) {
    weights <- rep_len(weights, length(y))
    weights <- weights / sum(weights)
  }

  m <- min(y, na.rm = TRUE)
  M <- max(y, na.rm = TRUE)

  r <- range(y, na.rm = TRUE)
  r <- r + 0.1 * c(-abs(r[1L]), abs(r[2L]))
  y.st <- boundValues(y, r)
  r.st <- range(y.st, na.rm = TRUE)
  y.st <- (y.st - min(r.st)) / diff(r.st)

  origDims <- dim(mu.hat.0)

  ## map mu.hat to (0, 1)
  mu.hat.0 <- flattenSamples.perm(boundValues(
    (boundValues(mu.hat.0, c(m, M)) - m) / (M - m),
    yBounds
  ))
  mu.hat.1 <- flattenSamples.perm(boundValues(
    (boundValues(mu.hat.1, c(m, M)) - m) / (M - m),
    yBounds
  ))

  icate <- mu.hat.1 - mu.hat.0

  p.score <- boundValues(p.score, p.scoreBounds)

  if (!is.null(dim(p.score))) {
    if (!all(dim(p.score) == origDims)) {
      stop("dimensions of p.score samples must match that of observations")
    }

    p.score <- flattenSamples.perm(p.score)
  }

  getPWeightEstimate <- getPWeightFunction(estimand, weights, icate, p.score)
  tmleFuncs <- getTMLEFunctions(estimand)
  mu.hat.1.deriv <- tmleFuncs$mu.hat.1.deriv
  mu.hat.0.deriv <- tmleFuncs$mu.hat.0.deriv
  ## the estimate's own divisor, one per draw: the (weighted) mean score
  # nolint next: object_usage_linter. called by the body installed in getIC below
  scoreMean <- function(score) {
    if (!is.null(weights)) {
      score <- score * weights
    }
    total <- if (is.null(dim(score))) sum(score) else colSums(score)
    if (is.null(weights)) total / length(y) else total
  }
  if (!is.null(weights)) {
    icBody <- switch(
      estimand,
      att = quote(t(
        t(
          length(y) * weights * a.weight * (y - mu.hat) + z * t(t(icate) - psi)
        ) /
          scoreMean(p.score)
      )),
      atc = quote(t(
        t(
          length(y) *
            weights *
            a.weight *
            (y - mu.hat) +
            (1 - z) * t(t(icate) - psi)
        ) /
          scoreMean(1 - p.score)
      )),
      ate = quote(
        length(y) * weights * a.weight * (y - mu.hat) + t(t(icate) - psi)
      )
    )
  } else {
    icBody <- switch(
      estimand,
      att = quote(t(
        t(a.weight * (y - mu.hat) + z * t(t(icate) - psi)) / scoreMean(p.score)
      )),
      atc = quote(t(
        t(a.weight * (y - mu.hat) + (1 - z) * t(t(icate) - psi)) /
          scoreMean(1 - p.score)
      )),
      ate = quote(a.weight * (y - mu.hat) + t(t(icate) - psi))
    )
  }
  getIC <- function(y, mu.hat, icate, psi, a.weight) {}
  body(getIC) <- icBody

  mu.hat <- mu.hat.1 * z + mu.hat.0 * (1 - z)

  psi <- getPWeightEstimate(z, weights, icate, p.score)

  a.weight <- z *
    mu.hat.1.deriv(z, weights, p.score) +
    (1 - z) * mu.hat.0.deriv(z, weights, p.score)
  ic <- getIC(y.st, mu.hat, icate, psi, a.weight)

  ## the estimate and its standard error both go back from the unit interval to the response's scale
  se <- apply(ic, 2L, sd, na.rm = TRUE) / sqrt(sum(!is.na(y))) * (M - m)

  if (!is.null(origDims) && length(origDims) > 2L) {
    array(
      c(psi * (M - m), se),
      c(origDims[2L], origDims[3L], 2L),
      dimnames = list(NULL, NULL, c("est", "se"))
    )
  } else {
    matrix(
      c(psi * (M - m), se),
      length(psi),
      2L,
      dimnames = list(NULL, c("est", "se"))
    )
  }
}

# TODO: rewrite this so it doesn't have to permute/transpose the samples
getPWeightResponseFit <-
  function(
    response,
    treatment,
    confounders,
    data,
    subset,
    weights,
    estimand,
    group.by = NULL,
    use.ranef = TRUE,
    group.effects = FALSE,
    p.score,
    samples.p.score,
    pop.weights = NULL,
    yBounds = c(.005, .995),
    p.scoreBounds = c(0.025, 0.975),
    ...
  ) {
    matchedCall <- match.call()
    callingEnv <- parent.frame(1L)

    if (is.null(matchedCall$p.score) || is.null(p.score)) {
      stop(
        "propensity score weighting only possible if propensity score provided"
      )
    }

    ## the estimator averages with the population weights, which bartc hands
    ## over on the rows modeled; 'weights' are the response fit's own
    weights <- pop.weights

    bartCall <- redirectCall(matchedCall, quoteInNamespace(getBartResponseFit))
    bartCall$calculateEstimates <- FALSE

    fit <- data <- mu.hat.obs <- mu.hat.cf <- name.trt <- name.p.score <- trt <- sd.obs <- sd.cf <- commonSup.sub <- missingRows <- newGroup <-
      groupColumns <- NULL
    assignAll(eval(bartCall, envir = callingEnv))

    ## the estimates, the treatment and the scores run over every row
    y.all <- responseOnRows(fit, data, missingRows)

    mu.hat.obs.orig <- mu.hat.obs
    mu.hat.cf.orig <- mu.hat.cf
    # input dims are n.chains x n.samples x n.obs
    # permuate to n.obs x n.chains x n.samples
    if (length(dim(mu.hat.obs)) > 2L) {
      mu.hat.obs <- aperm(mu.hat.obs, c(3L, 1L, 2L))
      mu.hat.cf <- aperm(mu.hat.cf, c(3L, 1L, 2L))
    } else {
      mu.hat.obs <- t(mu.hat.obs)
      mu.hat.cf <- t(mu.hat.cf)
    }

    mu.hat.1 <- mu.hat.obs * trt + mu.hat.cf * (1 - trt)
    mu.hat.0 <- mu.hat.obs * (1 - trt) + mu.hat.cf * trt

    p.score <- if (
      !is.null(matchedCall$samples.p.score) && !is.null(samples.p.score)
    ) {
      samples.p.score
    } else {
      p.score
    }
    if (
      !is.null(dim(p.score)) &&
        length(dim(p.score)) < length(dim(mu.hat.obs.orig))
    ) {
      # chains were collapsed
      n.chains <- dim(mu.hat.obs.orig)[1L]
      n.samples <- dim(mu.hat.obs.orig)[2L]
      n.obs <- dim(mu.hat.obs.orig)[3L]
      p.score <- aperm(
        array(p.score, c(n.chains, n.obs, n.samples)),
        c(3L, 1L, 2L)
      )
    } else {
      if (!is.null(dim(p.score))) {
        p.score <- if (length(dim(p.score)) > 2L) {
          aperm(p.score, c(3L, 1L, 2L))
        } else {
          t(p.score)
        }
      }
    }

    if (is.null(matchedCall[["group.by"]]) || !group.effects) {
      if (any(commonSup.sub != TRUE)) {
        addDimsToSubset(mu.hat.0 <- mu.hat.0[commonSup.sub, drop = FALSE])
        addDimsToSubset(mu.hat.1 <- mu.hat.1[commonSup.sub, drop = FALSE])
        addDimsToSubset(p.score <- p.score[commonSup.sub, drop = FALSE])

        if (!is.null(weights)) weights <- weights[commonSup.sub]
      }
      stopIfNoWeight(weights, trt[commonSup.sub], estimand)

      est <- getPWeightEstimates(
        y.all[commonSup.sub],
        trt[commonSup.sub],
        weights,
        estimand,
        mu.hat.0,
        mu.hat.1,
        p.score,
        yBounds,
        p.scoreBounds
      )
    } else {
      # we might have been given fixed effects which would live in a data frame, but we need
      # a literal to estimate within subsets
      group.by <- eval(
        redirectCall(matchedCall, quoteInNamespace(getGroupBy)),
        envir = callingEnv
      )

      est <- lapply(levels(group.by), function(level) {
        levelRows <- group.by %in% level & commonSup.sub

        addDimsToSubset(mu.hat.0 <- mu.hat.0[levelRows, drop = FALSE])
        addDimsToSubset(mu.hat.1 <- mu.hat.1[levelRows, drop = FALSE])
        addDimsToSubset(p.score <- p.score[levelRows, drop = FALSE])

        if (!is.null(weights)) {
          weights <- weights[levelRows]
        }
        if (groupHasNoWeight(weights, trt[levelRows], estimand)) {
          return(NULL)
        }

        getPWeightEstimates(
          y.all[levelRows],
          trt[levelRows],
          weights,
          estimand,
          mu.hat.0,
          mu.hat.1,
          p.score,
          yBounds,
          p.scoreBounds
        )
      })
      est <- fillEmptyGroups(est)
      names(est) <- levels(group.by)
    }

    namedList(
      fit,
      data,
      mu.hat.obs = mu.hat.obs.orig,
      mu.hat.cf = mu.hat.cf.orig,
      name.trt,
      name.p.score,
      trt,
      sd.obs,
      sd.cf,
      commonSup.sub,
      missingRows,
      newGroup,
      groupColumns,
      est,
      fitPars = namedList(yBounds, p.scoreBounds)
    )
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
  n.threads
) {
  if (!is.character(estimand) || estimand[1L] %not_in% c("ate", "att", "atc")) {
    stop("estimand must be one of 'ate', 'att', or 'atc'")
  }
  estimand <- estimand[1L]

  ## The per-draw loop below calls tmle::tmle, which draws on R's rng for its
  ## own nuisance fits, so the order the draws are visited in is part of the
  ## answer rather than a permutation of it. Lay a chain-separated fit out the
  ## way dbarts and combineChains() lay a combined one out - chain block by
  ## chain block, samples fastest - so the same fit gives the same estimate
  ## whether or not it was fit with the chains combined.
  flattenSamples.perm <- function(y) {
    x <- NULL ## R CMD check
    if (!is.null(dim(y)) && length(dim(y)) > 2L) {
      evalx(
        dim(y),
        matrix(aperm(y, c(1L, 3L, 2L)), nrow = x[1L], ncol = x[2L] * x[3L])
      )
    } else {
      y
    }
  }
  ## the inverse of that flattening: rows run sample-fastest within a chain,
  ## and the estimates are reported as [n.chains, n.samples, 2]
  unflattenSamples.perm <- function(result, dims) {
    result <- aperm(array(result, c(dims[3L], dims[2L], 2L)), c(2L, 1L, 3L))
    dimnames(result) <- list(NULL, NULL, c("est", "se"))
    result
  }

  if (anyNA(y)) {
    completeRows <- !is.na(y)
    y <- y[completeRows]
    z <- z[completeRows]
    if (!is.null(weights)) {
      weights <- weights[completeRows]
    }
    addDimsToSubset(mu.hat.0 <- mu.hat.0[completeRows, drop = FALSE])
    addDimsToSubset(mu.hat.1 <- mu.hat.1[completeRows, drop = FALSE])
    addDimsToSubset(p.score <- p.score[completeRows, drop = FALSE])
  }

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
      p.score <- boundValues(flattenSamples.perm(p.score), p.scoreBounds)
      W <- matrix(0, length(y), 1L)
      Q <- aperm(
        array(
          c(flattenSamples.perm(mu.hat.0), flattenSamples.perm(mu.hat.1)),
          c(length(y), prod(dim(mu.hat.0)[-1L]), 2L),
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
      if (length(dim(mu.hat.0)) > 2L) {
        result <- unflattenSamples.perm(result, dim(mu.hat.0))
      } else {
        colnames(result) <- c("est", "se")
      }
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

  mu.hat.0.samp <- flattenSamples.perm(mu.hat.0.st)
  mu.hat.1.samp <- flattenSamples.perm(mu.hat.1.st)
  if (is.null(dim(mu.hat.0.samp))) {
    ## one set of means rather than draws, as posteriorOfTMLE = FALSE passes
    mu.hat.0.samp <- matrix(mu.hat.0.samp, ncol = 1L)
    mu.hat.1.samp <- matrix(mu.hat.1.samp, ncol = 1L)
  }

  p.score.samp <- boundValues(flattenSamples.perm(p.score), p.scoreBounds)

  origDims <- dim(mu.hat.0)

  getPWeightEstimate <- getTMLEPWeightFunction(estimand, numeric(), numeric())

  mu.hat.0.deriv <- mu.hat.1.deriv <- p.score.deriv <- getIC <- calcLoss <- NULL
  assignAll(getTMLEFunctions(estimand))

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
      return(psi)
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

  if (!is.null(origDims) && length(origDims) > 2L) {
    result <- unflattenSamples.perm(result, origDims)
  } else if (is.null(origDims)) {
    result <- result[1L, ]
  }

  result
}

getTMLEResponseFit <-
  function(
    response,
    treatment,
    confounders,
    data,
    subset,
    weights,
    estimand,
    group.by = NULL,
    use.ranef = TRUE,
    group.effects = FALSE,
    p.score,
    samples.p.score,
    verbose,
    posteriorOfTMLE = TRUE,
    pop.weights = NULL,
    yBounds = c(.005, .995),
    p.scoreBounds = c(0.025, 0.975),
    depsilon = 0.001,
    maxIter = max(1000, 2 / depsilon),
    ...
  ) {
    matchedCall <- match.call()
    callingEnv <- parent.frame(1L)

    if (is.null(matchedCall$p.score) || is.null(p.score)) {
      stop("TMLE only possible if propensity score provided")
    }

    ## the estimator averages with the population weights, which bartc hands
    ## over on the rows modeled; 'weights' are the response fit's own
    weights <- pop.weights

    bartCall <- redirectCall(matchedCall, quoteInNamespace(getBartResponseFit))
    bartCall$calculateEstimates <- FALSE

    fit <- data <- mu.hat.obs <- mu.hat.cf <- name.trt <- name.p.score <- trt <- sd.obs <- sd.cf <- commonSup.sub <- missingRows <- newGroup <-
      groupColumns <- NULL
    assignAll(eval(bartCall, envir = callingEnv))

    ## the estimates, the treatment and the scores run over every row
    y.all <- responseOnRows(fit, data, missingRows)

    mu.hat.obs.orig <- mu.hat.obs
    mu.hat.cf.orig <- mu.hat.cf
    # input dims are n.chains x n.samples x n.obs
    if (length(dim(mu.hat.obs)) > 2L) {
      mu.hat.obs <- aperm(mu.hat.obs, c(3L, 1L, 2L))
      mu.hat.cf <- aperm(mu.hat.cf, c(3L, 1L, 2L))
    } else {
      mu.hat.obs <- t(mu.hat.obs)
      mu.hat.cf <- t(mu.hat.cf)
    }

    mu.hat.1 <- mu.hat.obs * trt + mu.hat.cf * (1 - trt)
    mu.hat.0 <- mu.hat.obs * (1 - trt) + mu.hat.cf * trt

    p.score <- if (
      !is.null(matchedCall$samples.p.score) && !is.null(samples.p.score)
    ) {
      samples.p.score
    } else {
      p.score
    }
    if (
      !is.null(dim(p.score)) &&
        length(dim(p.score)) < length(dim(mu.hat.obs.orig))
    ) {
      n.chains <- dim(mu.hat.obs.orig)[1L]
      n.samples <- dim(mu.hat.obs.orig)[2L]
      n.obs <- dim(mu.hat.obs.orig)[3L]
      p.score <- aperm(
        array(p.score, c(n.samples, n.chains, n.obs)),
        c(2L, 1L, 3L)
      )
    }
    if (!is.null(dim(p.score))) {
      p.score <- if (length(dim(p.score)) > 2L) {
        aperm(p.score, c(3L, 1L, 2L))
      } else {
        t(p.score)
      }
    }

    maxIter <- round(maxIter, 0)

    if (verbose) {
      cat("calculating TMLE adjustment\n")
    }

    if (is.null(matchedCall$group.by) || !group.effects) {
      if (any(commonSup.sub != TRUE)) {
        addDimsToSubset(mu.hat.0 <- mu.hat.0[commonSup.sub, drop = FALSE])
        addDimsToSubset(mu.hat.1 <- mu.hat.1[commonSup.sub, drop = FALSE])

        addDimsToSubset(p.score <- p.score[commonSup.sub, drop = FALSE])

        if (!is.null(weights)) weights <- weights[commonSup.sub]
      }
      stopIfNoWeight(weights, trt[commonSup.sub], estimand)

      if (posteriorOfTMLE) {
        n.threads <- getDotsArgument(
          matchedCall,
          "n.threads",
          callingEnv,
          dbarts::guessNumCores()
        )
        est <- getTMLEEstimates(
          y.all[commonSup.sub],
          trt[commonSup.sub],
          weights,
          estimand,
          mu.hat.0,
          mu.hat.1,
          p.score,
          yBounds,
          p.scoreBounds,
          depsilon,
          maxIter,
          n.threads = n.threads
        )
      } else {
        est <- getTMLEEstimates(
          y.all[commonSup.sub],
          trt[commonSup.sub],
          weights,
          estimand,
          apply(mu.hat.0, 1L, mean),
          apply(mu.hat.1, 1L, mean),
          if (!is.null(dim(p.score))) apply(p.score, 1L, mean) else p.score,
          yBounds,
          p.scoreBounds,
          depsilon,
          maxIter,
          n.threads = 1L
        )
      }
    } else {
      group.by <- eval(
        redirectCall(matchedCall, quoteInNamespace(getGroupBy)),
        envir = callingEnv
      )

      est <- lapply(levels(group.by), function(level) {
        levelRows <- group.by %in% level & commonSup.sub

        addDimsToSubset(mu.hat.0 <- mu.hat.0[levelRows, drop = FALSE])
        addDimsToSubset(mu.hat.1 <- mu.hat.1[levelRows, drop = FALSE])

        addDimsToSubset(p.score <- p.score[levelRows, drop = FALSE])

        if (!is.null(weights)) {
          weights <- weights[levelRows]
        }
        if (groupHasNoWeight(weights, trt[levelRows], estimand)) {
          return(NULL)
        }

        if (posteriorOfTMLE) {
          n.threads <- getDotsArgument(
            matchedCall,
            "n.threads",
            callingEnv,
            dbarts::guessNumCores()
          )
          getTMLEEstimates(
            y.all[levelRows],
            trt[levelRows],
            weights,
            estimand,
            mu.hat.0,
            mu.hat.1,
            p.score,
            yBounds,
            p.scoreBounds,
            depsilon,
            maxIter,
            n.threads = n.threads
          )
        } else {
          getTMLEEstimates(
            y.all[levelRows],
            trt[levelRows],
            weights,
            estimand,
            apply(mu.hat.0, 1L, mean),
            apply(mu.hat.1, 1L, mean),
            if (!is.null(dim(p.score))) apply(p.score, 1L, mean) else p.score,
            yBounds,
            p.scoreBounds,
            depsilon,
            maxIter,
            n.threads = 1L
          )
        }
      })
      est <- fillEmptyGroups(est)
      names(est) <- levels(group.by)
    }

    namedList(
      fit,
      data,
      mu.hat.obs = mu.hat.obs.orig,
      mu.hat.cf = mu.hat.cf.orig,
      name.trt,
      name.p.score,
      trt,
      sd.obs,
      sd.cf,
      commonSup.sub,
      missingRows,
      newGroup,
      groupColumns,
      est,
      fitPars = namedList(yBounds, p.scoreBounds, depsilon, maxIter)
    )
  }

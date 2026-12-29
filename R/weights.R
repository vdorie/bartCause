## bartc takes two weight vectors. 'weights' are population weights: a row's
## share of the population the effects are averaged over, read only in those
## averages (and by a glm propensity model). 'weights.rsp' are the response
## fit's own weights, read by dbarts under its weights.type. Each is one value
## per row of data, read as a model frame reads its weights: within data first,
## then in the caller's frame. Each is checked against the rows of data and cut
## to the subset, so that it runs over every row an effect is estimated for,
## those with a missing response included. Returns NULL where the argument is
## absent or NULL, else a list of the values on the rows modeled ('value'), on
## every row of data ('full'), the positions of the rows modeled ('rows'), and
## whether they were given as a model frame takes them ('isVector').
resolveRowWeights <- function(matchedCall, argName, env) {
  expr <- matchedCall[[argName]]
  if (is.null(expr)) {
    return(NULL)
  }

  data <- if (!is.null(matchedCall[["data"]])) {
    eval(matchedCall[["data"]], env)
  } else {
    NULL
  }
  value <- eval(expr, data, env)
  if (is.null(value)) {
    return(NULL)
  }

  n <- if (is.data.frame(data)) {
    nrow(data)
  } else {
    NROW(eval(matchedCall[["response"]], data, env))
  }
  given <- value
  value <- rowValues(given, n)
  if (!is.numeric(value) || !is.null(dim(value))) {
    stop(
      "'",
      argName,
      "' must be a numeric vector with one value for each row",
      if (argName == "weights") {
        paste0(
          "; for a survey design, pass weights(design), with the strata among ",
          "the confounders and the clusters in group.by"
        )
      } else {
        ""
      },
      call. = FALSE
    )
  }
  if (length(value) != n) {
    stop(
      "'",
      argName,
      "' must have one value for each row (",
      n,
      "), but its length is ",
      length(value),
      call. = FALSE
    )
  }

  full <- value
  rows <- seq_len(n)
  if (!is.null(matchedCall[["subset"]])) {
    rows <- normalizeBCFSubset(
      eval(matchedCall[["subset"]], data, env),
      n,
      if (is.data.frame(data)) rownames(data) else NULL
    )
    value <- value[rows]
  }

  if (anyNA(value)) {
    stop(
      "'",
      argName,
      "' is missing at ",
      listRows(rows[is.na(value)]),
      "; give every row a weight, or leave the rows out with subset",
      call. = FALSE
    )
  }
  if (any(!is.finite(value) | value < 0)) {
    stop(
      "'",
      argName,
      "' must be finite and non-negative, which ",
      listRows(rows[!is.finite(value) | value < 0]),
      if (sum(!is.finite(value) | value < 0) > 1L) " are not" else " is not",
      call. = FALSE
    )
  }
  if (sum(value) <= 0) {
    stop(
      "'",
      argName,
      "' must be positive for at least one of the rows modeled",
      call. = FALSE
    )
  }

  list(
    value = value,
    full = full,
    rows = rows,
    isVector = !isS4(given) && NROW(given) == n
  )
}

## "row 3" or "rows 3, 9", naming up to five
listRows <- function(rows) {
  paste0(
    if (length(rows) > 1L) "rows " else "row ",
    paste0(head(rows, 5L), collapse = ", "),
    if (length(rows) > 5L) paste0(" and ", length(rows) - 5L, " more") else ""
  )
}

## Whether the response, on the rows modeled, is read as binary by dbarts when
## no family is given: a numeric response of 0s and 1s, a logical one, or a
## factor of two levels, which it fits by probit. A character response of two
## values is refused before this is read.
responseIsZeroOne <- function(matchedCall, env) {
  data <- if (!is.null(matchedCall[["data"]])) {
    eval(matchedCall[["data"]], env)
  } else {
    NULL
  }
  y <- eval(matchedCall[["response"]], data, env)
  if (!is.null(matchedCall[["subset"]])) {
    y <- y[normalizeBCFSubset(
      eval(matchedCall[["subset"]], data, env),
      NROW(y),
      if (is.data.frame(data)) rownames(data) else NULL
    )]
  }
  if (
    is.logical(y) ||
      (is.factor(y) && nlevels(y) == 2L)
  ) {
    return(TRUE)
  }
  y <- as.vector(y)
  is.numeric(y) && all(y[!is.na(y)] %in% c(0, 1))
}

## Whether a family, as written in a call or given in a list of arguments
## (an expression or its value), plainly says gaussian: the string, a family
## object, a call of gaussian(), or a name whose value is stats::gaussian, as
## glm takes it. Any other spelling is not read here.
familyIsPlainlyGaussian <- function(family, env) {
  if (is.character(family)) {
    return(identical(family, "gaussian"))
  }
  if (inherits(family, "family")) {
    return(identical(family$family, "gaussian"))
  }
  if (is.call(family)) {
    fn <- family[[1L]]
    if (
      is.call(fn) &&
        (identical(fn[[1L]], quote(`::`)) || identical(fn[[1L]], quote(`:::`)))
    ) {
      fn <- fn[[3L]]
    }
    return(identical(fn, quote(gaussian)))
  }
  if (is.symbol(family)) {
    value <- tryCatch(eval(family, env), error = function(e) NULL)
    if (identical(value, stats::gaussian)) {
      return(TRUE)
    }
    return(
      !is.symbol(value) &&
        !is.call(value) &&
        familyIsPlainlyGaussian(value, env)
    )
  }
  FALSE
}

## The family the response fit is given, as written, through args.rsp, which
## governs, or 'family'; NULL where it is not given.
givenResponseFamily <- function(matchedCall, args.rsp) {
  family <- argsListFamily(matchedCall[["args.rsp"]], args.rsp)
  if (!is.null(family)) {
    return(family)
  }
  matchedCall[["family"]]
}

## The family a list of arguments (args.rsp or args.trt) gives, as written
## where the list is written in the call, or its value; NULL for none.
argsListFamily <- function(argsExpr, args) {
  if (is.call(argsExpr) && identical(argsExpr[[1L]], quote(list))) {
    if ("family" %in% names(argsExpr)) {
      return(argsExpr[["family"]])
    }
    return(NULL)
  }
  if (is.list(args) && "family" %in% names(args)) {
    return(args[["family"]])
  }
  NULL
}

## A name for a variable that the fits read by name, taken by no column of data
## and by no variable the call or its equations name.
uniqueName <- function(
  stem,
  matchedCall,
  env,
  data = if (!is.null(matchedCall[["data"]])) eval(matchedCall[["data"]], env)
) {
  ## without data the equations are values, and are not read ahead of the fits
  taken <- if (is.null(data)) {
    all.vars(matchedCall)
  } else {
    c(names(data), namesRead(matchedCall, env))
  }
  name <- stem
  while (name %in% taken) {
    name <- paste0(name, stem)
  }
  name
}

## 'call' with 'value' as its 'argument', by a name bound in a child of 'env'
withValueBound <- function(call, env, argument, value) {
  name <- if (argument == "data") {
    uniqueName(argument, call, env, value)
  } else {
    uniqueName(argument, call, env)
  }
  env <- new.env(parent = env)
  env[[name]] <- value
  call[[argument]] <- as.symbol(name)
  list(call = call, env = env)
}

## The population weights of a fit over every row an effect is estimated for,
## or NULL for equal weights. A fit made before bartc stored them, by bartCause
## 1.0-10, read its weights back from the response fit, which there had them
## as precisions; it is read as it was.
populationWeights <- function(object) {
  if ("weights" %in% names(object)) {
    return(object[["weights"]])
  }

  weights <- if (inherits(object$fit.rsp, "stan4bartFit")) {
    object$fit.rsp$weights
  } else {
    object$data.rsp@weights
  }
  if (length(weights) == 0L) NULL else weights
}

## Whether the population weights were stored over every row, which a fit made
## before bartc stored them does not have for its missing-response rows.
populationWeightsAreStored <- function(object) {
  "weights" %in% names(object)
}

## The response fit's own weights over every row an effect is estimated for, or
## NULL for an unweighted fit. A fit made before bartc stored them had one
## vector in both jobs, the response fit's precisions.
responseFitWeights <- function(object) {
  if ("weights.rsp" %in% names(object)) {
    object[["weights.rsp"]]
  } else {
    populationWeights(object)
  }
}

## Whether the response fit reads its weights as counts of identical rows
## (dbarts's weights.type = "frequency"); stan4bart reads them as precisions.
responseFitWeightsAreCounts <- function(object) {
  fit <- object$fit.rsp
  if (inherits(fit, "stan4bartFit") || is.null(fit)) {
    return(FALSE)
  }
  identical(fit[["weights.type"]], "frequency")
}

## The factor each row's noise standard deviation is sigma times, in the
## response fit as fit: a precision weight w gives sigma / sqrt(w), and a row
## of weight 0 has no noise scale, so its draws are NA. A count c is c
## identical rows, each drawn as one unit at sigma; where the draws are of a
## row's average over its units ('average'), that average is at
## sigma / sqrt(c). NULL where every row is at sigma.
noiseScale <- function(object, average = FALSE) {
  weights <- responseFitWeights(object)
  if (is.null(weights)) {
    return(NULL)
  }

  scale <- if (responseFitWeightsAreCounts(object) && !average) {
    rep_len(1, length(weights))
  } else {
    1 / sqrt(weights)
  }
  scale[weights <= 0] <- NA_real_
  scale
}

## The noise variance, in units of sigma^2, of a weighted average of rows
## whose shares are 'shares' (summing to one), each row's noise in the
## response fit as fit: sum(a_i^2 / w_i). Kish's 1 / n_eff for an unweighted
## fit, it is free of the population weights' scale, and of the fit weights'
## too when they are precisions, which sigma's units follow. Rows of no share
## add nothing.
averageNoiseVariance <- function(shares, fitWeights) {
  if (is.null(fitWeights)) {
    return(sum(shares^2))
  }
  rows <- shares > 0
  sum(shares[rows]^2 / fitWeights[rows])
}

## Whether a group of a grouped fit has no population weight over the rows
## its estimand averages ('weights' and 'trt' on the group's rows), so that
## its estimate is NA, the other groups estimated.
groupHasNoWeight <- function(weights, trt, estimand) {
  if (is.null(weights)) {
    return(FALSE)
  }
  rows <- switch(
    estimand[1L],
    ate = rep_len(TRUE, length(trt)),
    att = trt > 0,
    atc = trt <= 0
  )
  !(sum(weights[rows]) > 0)
}

## Whether a treatment is binary: 0s and 1s or a logical vector, or a factor of
## two levels (the second is treated). A character vector is not: which of its
## values is treated is not stated, and sorting would choose it by locale.
## Nothing read is vacuously binary; a missing value is not binary.
treatmentIsBinary <- function(z) {
  ## I() states the value is used as is: its class would turn a logical into
  ## the strings match() compares
  if (inherits(z, "AsIs")) {
    class(z) <- setdiff(class(z), "AsIs")
  }
  if (anyNA(z)) {
    return(FALSE)
  }
  if (is.factor(z)) {
    return(nlevels(z) == 2L)
  }
  if (is.character(z)) {
    return(FALSE)
  }
  all(z %in% c(0, 1))
}

## A factor treatment coded as every fit reads it: 0 for the first of its
## levels in use, 1 for the second (the treated one), missing values kept, and
## a row at a level not in use missing; any other treatment as given, without
## the AsIs class of I(). 'used' defaults to the levels of a two-level factor.
treatmentCoded <- function(z, used = levels(z)) {
  if (inherits(z, "AsIs")) {
    class(z) <- setdiff(class(z), "AsIs")
  }
  if (is.factor(z) && length(used) == 2L && nlevels(z) >= 2L) {
    as.numeric(factor(z, levels = used)) - 1
  } else {
    z
  }
}

## The column of data holding a factor treatment coded 0/1, a copy of data in
## a new frame, where the treatment is a factor with two levels in use among
## the rows 'subset' keeps: a variable keeps its name, and an expression of
## the columns is named by make.names as the response fits name it. A level no
## row modeled holds is dropped, as glm and lm drop it. Without data, or where
## data cannot be read by row, the coding is bound in a new frame of the
## environment, and only where a level is dropped. NULL for any other
## treatment. The call's levels are the two in use, and 'given' is the treatment
## as written where the data has its coding.
treatmentCodedInData <- function(matchedCall, env) {
  z <- tryCatch(
    {
      data <- if (!is.null(matchedCall[["data"]])) {
        eval(matchedCall[["data"]], env)
      } else {
        NULL
      }
      eval(matchedCall[["treatment"]], data, env)
    },
    error = function(e) NULL
  )
  if (inherits(z, "AsIs")) {
    class(z) <- setdiff(class(z), "AsIs")
  }
  if (!is.factor(z) || !is.null(dim(z))) {
    return(NULL)
  }
  read <- treatmentAndRows(matchedCall, env)
  modeled <- if (!is.null(read) && length(z) == read$n) z[read$rows] else z
  used <- levels(droplevels(modeled))
  if (length(used) != 2L) {
    return(NULL)
  }
  result <- list(call = matchedCall, env = env, levels = used)
  byRow <- !is.null(data) && is.list(data) && NROW(z) == NROW(data)
  if (!byRow && nlevels(z) == 2L) {
    return(result)
  }
  treatment <- matchedCall[["treatment"]]
  taken <- all.vars(matchedCall)
  if (byRow) {
    taken <- c(names(data), taken)
  }
  name <- if (is.symbol(treatment)) {
    as.character(treatment)
  } else {
    make.names(paste0(deparse(treatment), collapse = ""))
  }
  while (!(byRow && is.symbol(treatment)) && name %in% taken) {
    name <- paste0(name, "_")
  }
  result$env <- new.env(parent = env)
  coded <- treatmentCoded(z, used)
  if (byRow) {
    data[[name]] <- coded
    dataName <- "data"
    while (dataName %in% c(taken, name)) {
      dataName <- paste0(dataName, "_")
    }
    result$env[[dataName]] <- data
    result$call[["data"]] <- as.symbol(dataName)
    result$given <- treatment
  } else {
    ## the fits without a data frame name a treatment for its expression
    attr(coded, "written") <- treatment
    result$env[[name]] <- coded
  }
  result$call[["treatment"]] <- as.symbol(name)
  result
}

## The 'call' of bartc, read in 'env', with each term of its equations and each
## group.by that is worked out from the treatment, as I(z * x) and paste(z, g)
## are, a column of the data under its own text. The fits have the treatment as 0
## and 1, while a term is of the caller's own variables, with their types and their
## levels. 'coded' is what treatmentCodedInData has of the call, and what else reads
## a factor that is coded in its place, as a group can, is worked out before that.
## 'args' are the lists of arguments that were given by value. A fit of the
## 'stan4bartRoute' has no coefficient for a label that no row of it has.
##
## 'other' has the columns with each row at the treatment it did not get, 'columns'
## the names that the data gained, and 'read', by the name of each model's list,
## what predict needs to work the model's columns out on new rows.
withTreatedTerms <- function(call, env, coded, stan4bartRoute, args, seed) {
  result <- if (is.null(coded)) {
    list(call = call, env = env)
  } else {
    coded[c("call", "env")]
  }
  result$args <- args
  data <- if (!is.null(call[["data"]])) eval(call[["data"]], env)
  treatment <- if (is.data.frame(data)) treatmentOfCall(call, data, env)
  if (is.null(treatment) || anyNA(treatment$arm[treatment$rows])) {
    return(result)
  }
  if (!is.null(seed)) {
    around <- .GlobalEnv[[".Random.seed"]]
    on.exit(restoreSeed(around))
    set.seed(seed)
  }
  ## numbers name groups where they are a predictor, at both treatments
  withGroupsRead <- function(arguments, label, call) {
    expr <- arguments[["group.by"]]
    if (is.null(expr)) {
      expr <- call[["group.by"]]
    }
    if (
      is.language(expr) &&
        groupIsFixed(arguments, call, env) &&
        is.numeric(evalAhead(expr, data, env)) &&
        changesWithTreatment(expr, treatment, data, env)
    ) {
      arguments[["group.by"]] <- call("factor", expr)
    }
    arguments
  }
  result[c("call", "args")] <- withListsRead(
    result$call,
    args,
    withGroupsRead
  )
  args <- result$args
  newData <- eval(result$call[["data"]], result$env)
  generated <- get0("generated names", env)
  written <- function(e) deparse1(asWritten(e, generated))
  freeName <- function(name) {
    while (name %in% names(newData)) {
      name <- paste0(name, ".")
    }
    name
  }

  equations <- groups <- list()
  read <- function(arguments, label, call) {
    given <- list(arguments[["confounders"]], arguments[["parametric"]])
    names(given) <- c("confounders", "parametric")
    equations[[label]] <<- Filter(is.language, given)
    ## a group is one expression, of which z * g is a product
    groups <<- c(groups, Filter(is.call, list(arguments[["group.by"]])))
    arguments
  }
  withListsRead(result$call, args, read)
  termsIn <- function(equations, ...) {
    do.call(c, c(list(list()), lapply(unname(equations), termsOf, ...)))
  }
  isAmong <- function(e, terms) any(vapply(terms, identical, NA, e))
  all <- do.call(c, unname(equations))
  ofEquations <- termsIn(all)
  terms <- c(ofEquations, groups)
  ofFixed <- termsIn(all, withGroups = FALSE)
  ofParametric <- termsIn(do.call(c, lapply(equations, `[`, "parametric")))
  columns <- lapply(terms[!duplicated(terms)], function(e) {
    treatedColumn(
      e,
      written(e),
      treatment,
      data,
      env,
      isGroup = !isAmong(e, ofEquations),
      isParametric = isAmong(e, ofParametric),
      needsRow = stan4bartRoute && isAmong(e, ofFixed)
    )
  })
  columns <- Filter(Negate(is.null), columns)
  for (i in seq_along(columns)) {
    ## a variable keeps its name, and is what the caller has
    if (!is.symbol(columns[[i]]$term)) {
      columns[[i]]$name <- freeName(columns[[i]]$name)
    }
    newData[[columns[[i]]$name]] <- columns[[i]]$value
  }
  names(columns) <- vapply(columns, `[[`, "", "name")

  swaps <- lapply(columns, function(column) {
    list(from = column$term, to = as.name(column$name))
  })
  if (is.call(coded$given)) {
    swaps <- c(
      swaps,
      list(list(from = coded$given, to = coded$call[["treatment"]]))
    )
  }
  observed <- c("response", "subset", "group.by", "weights", "weights.rsp")
  withSwaps <- function(arguments, label, call) {
    for (argument in names(equations[[label]])) {
      arguments[[argument]] <- swapTerms(arguments[[argument]], swaps)
    }
    for (swap in swaps) {
      if (identical(arguments[["group.by"]], swap$from)) {
        arguments[["group.by"]] <- swap$to
      }
    }
    for (argument in if (is.symbol(coded$given)) observed) {
      expr <- arguments[[argument]]
      factorName <- as.character(coded$given)
      if (!is.call(expr) || factorName %not_in% namesAndStrings(expr)) {
        next
      }
      name <- freeName(written(expr))
      refuseFactorAsNumber(expr, written(expr), treatment, data, env)
      value <- eval(expr, data, env)
      if (NROW(value) == nrow(data)) {
        newData[[name]] <<- value
      } else {
        assign(name, value, result$env)
      }
      arguments[[argument]] <- as.name(name)
    }
    arguments
  }
  result[c("call", "args")] <- withListsRead(result$call, args, withSwaps)

  if (length(names(newData)) == length(names(data)) && length(columns) == 0L) {
    return(result)
  }
  bound <- withValueBound(result$call, result$env, "data", newData)
  result[c("call", "env")] <- bound
  result$columns <- setdiff(names(newData), names(data))
  result$other <- lapply(columns, `[[`, "other")
  result$terms <- lapply(columns, `[[`, "term")
  ofResponse <- equationsOfModel(equations$args.rsp, equations$call)
  ofResponse <- c(termsIn(ofResponse), groups)
  isRead <- vapply(columns, function(of) isAmong(of$term, ofResponse), NA)
  result$read <- lapply(columns[isRead], `[[`, "read")
  result$treatment <- treatment[c("expr", "values", "variables")]
  result
}

## The column that is read in the place of 'e', a term of an equation written as
## 'text', NULL where it does not read the 'treatment' and stays: its 'value' at
## the treatment that each row got and the one at the 'other', and what predict
## needs to 'read' it on new rows. What it draws is a row's at both. One of an
## equation, and not a group, stops where its value in a row depends on other rows.
treatedColumn <- function(
  e,
  text,
  treatment,
  data,
  env,
  isGroup,
  isParametric,
  needsRow
) {
  isVariable <- is.symbol(e) && as.character(e) %in% names(treatment$variables)
  if (isSameTerm(e, treatment$expr) || !is.call(e) && !isVariable) {
    return(NULL)
  }
  if (!mayReadTreatment(e, treatment, data, env)) {
    return(NULL)
  }
  refuseFactorAsNumber(e, text, treatment, data, env)
  before <- .GlobalEnv[[".Random.seed"]]
  value <- tryCatch(eval(e, data, env), error = function(e) NULL)
  after <- .GlobalEnv[[".Random.seed"]]
  restoreSeed(before)
  if (!is.atomic(value) || NROW(value) != nrow(data)) {
    return(NULL)
  }
  kept <- stats::makepredictcall(value, e)
  valueAt <- function(arm) evalAtTreatment(kept, treatment, arm, data, env)
  other <- withSeedKept(tryCatch(
    suppressWarnings(valueAt(1L - treatment$arm)),
    error = identity
  ))
  if (!isGroup) {
    refuseTreatmentOfOthers(e, treatment, data, env, text)
  }
  if (sameOnRows(as.vector(value), as.vector(other))) {
    refuseSameAtBoth(e, treatment, get0("generated names", env), value)
    return(NULL)
  }
  refuseNoValue(
    value,
    other,
    text,
    treatment$rows,
    isParametric,
    needsRow
  )
  needsBoth <- needsBothArms(valueAt, treatment$arm)
  if (!isGroup) {
    ## as predict works it out on rows of either treatment
    has <- which(!is.na(treatment$arm))
    valueOn <- function(rows, at) {
      onRows <- function(arm, rows) {
        evalAtTreatment(kept, treatment, arm, rows, env)
      }
      onNewRows(onRows, treatment$arm[has][at], rows, needsBoth)
    }
    columns <- columnsOfTerm(e, data, env)
    columns <- columns[names(columns) %not_in% names(treatment$variables)]
    refuseOfAllRows(
      rowsOfValue(value, nrow(data), has),
      valueOn,
      rowsOfValue(columns, nrow(data), has),
      text,
      variableRoles(e, data, env)$isHeld,
      "its part without the treatment"
    )
  }
  restoreSeed(after)
  list(
    term = e,
    name = text,
    value = value,
    other = other,
    read = list(
      expr = kept,
      env = envReadBy(e, data, env),
      columns = setdiff(
        intersect(all.vars(e), names(data)),
        c(names(treatment$variables), all.vars(treatment$expr))
      ),
      needsBoth = needsBoth
    )
  )
}

## Stops for a term, written as 'text', that has a 'value' in one of the 'rows'
## modeled and none at the 'other' treatment: no finite one for one that
## 'isParametric'. A confounder can be missing there where it is in other rows too.
## One that 'needsRow' stops for a label that no row of the fit has as well.
refuseNoValue <- function(
  value,
  other,
  text,
  rows,
  isParametric,
  needsRow
) {
  hasNone <- function(x) {
    x <- rowsOfValue(x, NROW(x), rows)
    isNone <- if (isParametric && is.numeric(x)) !is.finite(x) else is.na(x)
    rowSums(as.matrix(isNone)) > 0L
  }
  new <- if (needsRow && (is.factor(value) || is.character(value))) {
    setdiff(as.character(other[rows]), c(as.character(value[rows]), NA))
  }
  why <- if (inherits(other, "error")) {
    conditionMessage(other)
  } else if (length(new) > 0L) {
    paste0(
      "it has values there that no row of the fit has, '",
      paste(head(new, 5L), collapse = "', '"),
      "'"
    )
  } else if (isParametric || !any(hasNone(value))) {
    at <- unique(rows[!hasNone(value) & hasNone(other)])
    if (length(at) > 0L) {
      paste0(
        "it has no value there in ",
        listRows(at),
        "; change the data in those rows, or leave them out with subset"
      )
    }
  }
  if (!is.null(why)) {
    stop(
      "'",
      text,
      "' cannot be worked out at the other treatment: ",
      why,
      call. = FALSE
    )
  }
}

## The names in 'e' and its strings, which get("v") and sapply(x, "f") read as names
namesAndStrings <- function(e) {
  strings <- character()
  mapTerms(e, function(e, hidden, mode) {
    if (is.character(e)) {
      strings <<- c(strings, e)
    }
    NULL
  })
  c(all.names(e), strings)
}

## The environment to evaluate 'e' in on new rows: the one that variableRoles has
## for it where a name in it is the caller's, outside of 'data', and otherwise the
## workspace or the package that calls, so that a fit does not keep what is there
envReadBy <- function(e, data, env) {
  read <- setdiff(namesAndStrings(e), names(data))
  top <- topenv(env)
  frame <- env
  while (!identical(frame, top)) {
    if (any(read %in% ls(frame, all.names = TRUE))) {
      return(variableRoles(e, data, env)$env)
    }
    frame <- parent.env(frame)
  }
  top
}

## New rows 'x' with the columns that 'treated', what withTreatedTerms has of a
## fit, has of the response model's terms that read the treatment, worked out with
## each row at the treatment 'arm', 0 or 1
withTreatedColumns <- function(x, treated, arm) {
  given <- x
  for (name in names(treated$read)) {
    of <- treated$read[[name]]
    lacking <- setdiff(of$columns, names(given))
    if (length(lacking) > 0L) {
      stop(
        "newdata lacks the column '",
        lacking[1L],
        "', which '",
        name,
        "' is computed from",
        call. = FALSE
      )
    }
    valueAt <- function(arm, rows) {
      evalAtTreatment(of$expr, treated$treatment, arm, rows, of$env)
    }
    value <- onNewRows(valueAt, arm, given, of$needsBoth)
    if (NROW(value) != nrow(given)) {
      stop(
        "'",
        name,
        "' cannot be worked out for the rows of newdata",
        if (nrow(given) == 1L) paste0(": ", needsMoreRows),
        call. = FALSE
      )
    }
    x[[name]] <- value
  }
  x
}

## Stops for 'e', written as 'text', where it reads a factor that the treatment is,
## or is made of, as a number, as f * x and ifelse(f, x, 0) do
refuseFactorAsNumber <- function(e, text, treatment, data, env) {
  name <- Filter(
    function(name) {
      is.factor(treatment$variables[[name]]) && readsTerm(e, as.name(name))
    },
    names(treatment$variables)
  )
  if (length(name) == 0L) {
    return(invisible(NULL))
  }
  treated <- as.character(treatment$variables[[name[1L]]][2L])
  ## R warns of 2 * f, and ifelse(f, x, 0) has a value if f is 0 and 1 alone
  isNumber <- FALSE
  value <- valueIfAny(withCallingHandlers(
    eval(e, data, env),
    warning = function(w) {
      from <- deparse1(as.list(conditionCall(w))[1L][[1L]])
      isNumber <<- isNumber || from %in% c("Ops.factor", "Ops.ordered")
    }
  ))
  if (!isNumber && all(is.na(value))) {
    treatment$variables[name] <- list(0:1)
    value <- valueIfAny(evalAtTreatment(e, treatment, treatment$arm, data, env))
    isNumber <- !all(is.na(value))
  }
  if (!isNumber) {
    return(invisible(NULL))
  }
  name <- asWritten(as.name(name[1L]), get0("generated names", env))
  stop(
    "'",
    text,
    "' has no value: the treatment '",
    deparse1(name),
    "' is a factor, which is not a number; write ",
    deparse1(call("==", name, treated)),
    " for 1 if treated and 0 if not",
    call. = FALSE
  )
}

## The refusal of a treatment that is not binary, written from its values: a
## character treatment is shown the factor() call that states its treated
## value, and a missing value the way to leave its rows out.
treatmentMessage <- function(z, expr) {
  base <- "treatment must be binary and not missing: 0/1 or logical, or a factor of two levels"
  if (anyNA(z)) {
    return(paste0(base, "; leave such rows out with subset or na.action"))
  }
  if (is.character(z)) {
    values <- sort(unique(z))
    if (length(values) == 2L) {
      ## the values are written as code that parses, and a dots placeholder is
      ## not an expression the caller wrote
      code <- function(x) paste0(deparse(x), collapse = "")
      name <- if (isDotsElement(expr)) {
        "the treatment"
      } else {
        code(expr)
      }
      return(paste0(
        "treatment must be binary, and a character treatment does not say which value is treated: ",
        "write factor(",
        name,
        ", levels = ",
        code(rev(values)),
        ") if ",
        code(values[1L]),
        " is the treated one, or factor(",
        name,
        ", levels = ",
        code(values),
        ") if ",
        code(values[2L]),
        " is, or 0/1"
      ))
    }
    return(paste0(
      "treatment must be binary: a character treatment has ",
      length(values),
      " values; give a factor of two levels, with the untreated value first, or 0/1"
    ))
  }
  base
}

## Whether 'subset', read within data first, holds a missing value.
subsetHasMissing <- function(matchedCall, env) {
  if (is.null(matchedCall[["subset"]])) {
    return(FALSE)
  }
  tryCatch(
    {
      data <- if (!is.null(matchedCall[["data"]])) {
        eval(matchedCall[["data"]], env)
      } else {
        NULL
      }
      anyNA(eval(matchedCall[["subset"]], data, env))
    },
    error = function(e) FALSE
  )
}

## A subset without its missing values: a logical one keeps its length, with
## FALSE where it was missing, and a numeric one loses those positions; mixed
## with negative positions it is left to R's own refusal.
subsetDroppingMissing <- function(subset) {
  if (is.logical(subset)) {
    return(subset & !is.na(subset))
  }
  if (is.numeric(subset) && !any(subset < 0, na.rm = TRUE)) {
    return(subset[!is.na(subset)])
  }
  subset
}

## A treatment given as a matrix or a data frame of one column, as the vector
## it holds; anything else as it is.
oneColumn <- function(z) {
  if (is.data.frame(z) && length(z) == 1L) {
    z[[1L]]
  } else if (is.atomic(z) && !is.null(dim(z)) && NCOL(z) == 1L) {
    as.vector(z)
  } else {
    z
  }
}

## The treatment as written, with the number of rows of the data and the
## positions 'subset' keeps (every row without one), or NULL where it cannot be
## read as one value for each row (the fits then find any problem with it).
treatmentAndRows <- function(matchedCall, env) {
  tryCatch(
    {
      data <- if (!is.null(matchedCall[["data"]])) {
        eval(matchedCall[["data"]], env)
      } else {
        NULL
      }
      z <- oneColumn(eval(matchedCall[["treatment"]], data, env))
      if (!is.null(dim(z))) {
        return(NULL)
      }
      n <- if (is.data.frame(data)) nrow(data) else length(z)
      rows <- if (is.null(matchedCall[["subset"]])) {
        seq_len(n)
      } else {
        normalizeBCFSubset(
          eval(matchedCall[["subset"]], data, env),
          n,
          if (is.data.frame(data)) rownames(data) else NULL
        )
      }
      list(z = z, n = n, rows = rows)
    },
    error = function(e) NULL
  )
}

## The treatment on the rows 'subset' keeps, read from its expression as
## written, or NULL where it cannot be read as one value for each row (the
## fits then find any problem with it).
treatmentOnRowsKept <- function(matchedCall, env) {
  read <- treatmentAndRows(matchedCall, env)
  if (is.null(read)) NULL else read$z[read$rows]
}

## Given propensity scores, one for each row of the data or one for each row
## subset keeps (what a fit on that subset stores), as a vector or a matrix of
## draws with a row for each; returned on the rows kept. Where the two lengths
## are equal, as when a subset repeats or reorders rows, they are read as one
## for each row of the data. Any other length is refused.
givenScoresOnRowsKept <- function(scores, matchedCall, env) {
  read <- treatmentAndRows(matchedCall, env)
  if (is.null(read) || length(dim(scores)) > 2L) {
    return(scores)
  }
  isMatrix <- !is.null(dim(scores))
  nScores <- NROW(scores)
  kept <- length(read$rows)
  if (nScores == read$n) {
    return(
      if (isMatrix) scores[read$rows, , drop = FALSE] else scores[read$rows]
    )
  }
  if (nScores == kept) {
    return(scores)
  }
  stop(
    "'method.trt' must have one score for each row (",
    read$n,
    ")",
    if (!is.null(matchedCall[["subset"]])) {
      paste0(" or for each row subset keeps (", kept, ")")
    } else {
      ""
    },
    ", but ",
    if (isMatrix) "it has " else "its length is ",
    nScores,
    if (isMatrix) " rows" else "",
    call. = FALSE
  )
}

## Refuses given propensity scores outside 0 to 1, naming the range found. A
## score of exactly 0 or 1 is taken, as the estimators bound the scores; a
## missing score is not looked at here.
refuseScoresOutOfRange <- function(scores) {
  if (all(is.na(scores))) {
    return(invisible(NULL))
  }
  found <- range(scores, na.rm = TRUE)
  if (found[1L] >= 0 && found[2L] <= 1) {
    return(invisible(NULL))
  }
  ## digits are added until a bound that breaks the rule does not print as 0 or 1
  show <- function(value, bound) {
    for (digits in 3:17) {
      text <- format(value, digits = digits)
      if (as.numeric(text) != bound || value == bound) break
    }
    text
  }
  stop(
    "method.trt gives propensity scores from ",
    show(found[1L], 0),
    " to ",
    show(found[2L], 1),
    ", but scores must be between 0 and 1",
    call. = FALSE
  )
}

## Refuses given propensity scores with a missing value where the response
## method reads them (p.weight and tmle weight each row by its score), naming
## how many rows lack one. The BART response fit takes a missing score as it
## takes a missing confounder, so it is not looked at there. A matrix of draws
## counts the rows with a missing value in any draw.
refuseScoresMissing <- function(scores, method.rsp) {
  if (method.rsp %not_in% c("p.weight", "tmle")) {
    return(invisible(NULL))
  }
  missingRows <- if (is.null(dim(scores))) {
    is.na(scores)
  } else {
    apply(is.na(scores), 1L, any)
  }
  nMissing <- sum(missingRows)
  if (nMissing == 0L) {
    return(invisible(NULL))
  }
  stop(
    "method.rsp = \"",
    method.rsp,
    "\" cannot use a row with a missing propensity score, and method.trt gives none for ",
    nMissing,
    if (nMissing == 1L) " row" else " rows",
    "; leave ",
    if (nMissing == 1L) "it" else "them",
    " out with subset, or use method.rsp = \"bart\"",
    call. = FALSE
  )
}

## Refuses a treatment that is not binary, over the rows 'subset' keeps, before
## any propensity model is fit or given scores are used. Returns it there, as
## treatmentOnRowsKept does.
stopIfTreatmentNotBinary <- function(matchedCall, env, written) {
  z <- treatmentOnRowsKept(matchedCall, env)
  if (!is.null(z)) {
    ## one level of a factor is told from a factor that has no more
    values <- unique(as.vector(z))
    if (length(values) == 1L && !is.na(values)) {
      stop(
        "the treatment is ",
        if (is.character(values)) paste0("'", values, "'") else values,
        " in every row that is fit, and an effect needs both treatments",
        call. = FALSE
      )
    }
    if (!treatmentIsBinary(z)) {
      stop(treatmentMessage(z, written), call. = FALSE)
    }
  }
  invisible(z)
}

## The variables of a 'parametric' equation: those of its random-effect
## grouping factors, right of a '|', and those of the rest.
parametricVariables <- function(expr) {
  groups <- character()
  strip <- function(e) {
    if (isBar(e)) {
      groups <<- c(groups, all.vars(e[[3L]]))
      return(strip(e[[2L]]))
    }
    if (!isFormulaOperator(e)) {
      return(e)
    }
    for (i in seq_along(e)[-1L]) {
      e[[i]] <- strip(e[[i]])
    }
    e
  }
  rest <- strip(expr)
  list(covariates = all.vars(rest), groups = unique(groups))
}

## The positions of the rows of 'data' a fit's call models: those its 'subset'
## keeps, read within data first, or every row.
callRows <- function(call, data, env) {
  if (is.null(call$subset)) {
    return(seq_len(nrow(data)))
  }
  normalizeBCFSubset(eval(call$subset, data, env), nrow(data), rownames(data))
}

## 'x', the values of the grouping variable 'name' at the rows named 'rows',
## with each missing value given a level that no row holds, nor any of 'held':
## "new.<name>.<row>", so that a model with a varying intercept or slope reads
## each such row as at a new group of its own, and a reader of the fit's groups
## sees it as no group of the data. A numeric or other variable becomes a
## factor of its values, in their order, so that no new level reads as a value.
withNewLevels <- function(x, name, rows, held = character()) {
  missing <- which(is.na(x))
  if (length(missing) == 0L) {
    return(x)
  }
  if (!is.factor(x) && !is.character(x)) {
    x <- factor(x)
  }
  taken <- c(held, if (is.factor(x)) levels(x) else unique(as.character(x)))
  new <- paste0("new.", name, ".", rows[missing])
  while (any(new %in% taken)) {
    new <- paste0(new, ".")
  }
  if (is.factor(x)) {
    levels(x) <- c(levels(x), new)
  }
  x[missing] <- new
  x
}

## 'frame' with each row missing a variable of a grouping factor of 'formula'
## at a new group of its own (withNewLevels), none of 'held', the levels of a
## fit's groups. A grouping variable the formula reads elsewhere too keeps its
## missing value, which the rest of the model reads; it is a fit's copy that
## its groups read where a row it was fit on was missing it (withOwnGroups).
withNewGroups <- function(frame, formula, held = character()) {
  read <- parametricVariables(formula[[length(formula)]])
  groups <- intersect(
    setdiff(
      read$groups,
      if ("." %in% read$covariates) names(frame) else read$covariates
    ),
    names(frame)
  )
  for (name in groups) {
    frame[[name]] <- withNewLevels(frame[[name]], name, rownames(frame), held)
  }
  frame
}

## A stan4bart fit's call, with each row it models that is missing a variable
## of a grouping factor at a group of its own (withNewLevels): fit there where
## the row has a response, so that its response informs its group's effect,
## the trees and the groups' spread, and predicted at a new group where it has
## none (newGroupDraws). No two such rows share a group. The groups read a copy
## of each such variable, "<name>.group", which holds the new levels, so that
## the variable itself, as data holds it, is what the rest of the model reads
## (a confounder of the bart() part its missing value, as of any confounder),
## what a 'subset' reads and what the fit's frame shows; a '.' is written out
## as the columns of data it stood for, none of the copies. 'columns' names,
## for each copy, the variable it copies, by which predict fills newdata's
## (withGroupColumns); the copies of data are bound in a child of 'env'. The
## call as it is, and NULL columns, where no row modeled is missing a group.
withOwnGroups <- function(call, env) {
  dataValue <- eval(call$data, envir = env)
  rows <- callRows(call, dataValue, env)
  formula <- call[[2L]]
  rhs <- formula[[length(formula)]]
  groups <- intersect(parametricVariables(rhs)$groups, names(dataValue))
  groups <- groups[vapply(
    groups,
    function(name) anyNA(dataValue[[name]][rows]),
    FALSE
  )]
  if (length(groups) == 0L) {
    return(list(call = call, env = env, columns = NULL))
  }

  if ("." %in% all.vars(rhs)) {
    read <- setdiff(names(dataValue), all.vars(formula[[2L]]))
    written <- sumOf(lapply(read, as.symbol))
    rhs <- swapTerms(rhs, list(list(from = quote(.), to = written)))
  }

  taken <- c(names(dataValue), all.vars(call))
  freeName <- function(name) {
    while (name %in% taken) {
      name <- paste0(name, "_")
    }
    taken <<- c(taken, name)
    name
  }
  columns <- character()
  for (name in groups) {
    copy <- freeName(paste0(name, ".group"))
    columns[[copy]] <- name
    dataValue[[copy]] <- as.factor(withNewLevels(
      dataValue[[name]],
      name,
      rownames(dataValue)
    ))
  }
  swaps <- lapply(names(columns), function(copy) {
    list(from = as.symbol(columns[[copy]]), to = as.symbol(copy))
  })
  inGroups <- function(e) {
    if (isBar(e)) {
      e[[3L]] <- swapTerms(e[[3L]], swaps)
      return(e)
    }
    if (!isFormulaOperator(e)) {
      return(e)
    }
    for (i in seq_along(e)[-1L]) {
      e[[i]] <- inGroups(e[[i]])
    }
    e
  }
  formula[[length(formula)]] <- inGroups(rhs)
  call[[2L]] <- formula

  dataEnv <- new.env(parent = env)
  dataName <- freeName("data")
  dataEnv[[dataName]] <- dataValue
  call$data <- as.symbol(dataName)
  list(call = call, env = dataEnv, columns = columns)
}

## newdata given the copies of its columns that a fit's groups read
## (withOwnGroups), where it does not hold them.
withGroupColumns <- function(x, columns) {
  for (copy in names(columns)) {
    if (is.null(x[[copy]]) && !is.null(x[[columns[[copy]]]])) {
      x[[copy]] <- x[[columns[[copy]]]]
    }
  }
  x
}

## The levels of the groups of a stan4bart fit, which a new group's value avoids.
fittedGroupLevels <- function(fit) {
  unlist(lapply(fit$reTrms$flist, levels), use.names = FALSE)
}

## The name of group.by's column in the call of a fit, taken as the call is made:
## that of the last term, where addGroupTerm puts it, a column g or the factor of
## an intercept (1 | g). The fit keeps it, since what a model makes of a formula
## does not say which of its terms or factors is the group's: dbarts keeps a
## repeated term once, at its first place, and stan4bart and lmer list factors by
## their number of groups.
groupName <- function(call) {
  equation <- call[[2L]]
  term <- equation[[length(equation)]]
  term <- term[[length(term)]]
  if (!is.symbol(term)) {
    term <- term[[2L]][[3L]]
  }
  as.character(term)
}

## Stops where 'groups', those of new rows, hold one that no row fit took, under
## group.by as a fixed effect of a stan4bart, glm or glmer fit, in the words that
## dbarts has for its own. A group that is a number has no levels.
checkFixedGroups <- function(fit, column, groups) {
  if (inherits(fit, "bart")) {
    return(invisible(NULL))
  }
  frame <- if (inherits(fit, "stan4bartFit")) {
    fit$frame
  } else {
    stats::model.frame(fit)
  }
  seen <- frame[[column]]
  if (!is.factor(seen) && !is.character(seen)) {
    return(invisible(NULL))
  }
  groups <- as.character(groups)
  unseen <- unique(groups[!is.na(groups) & groups %not_in% as.character(seen)])
  if (length(unseen) == 0L) {
    return(invisible(NULL))
  }
  several <- length(unseen) > 1L
  shown <- paste0("'", utils::head(unseen, 5L), "'")
  shown <- if (length(unseen) > 5L) {
    paste0(toString(shown), " and ", length(unseen) - 5L, " more")
  } else if (several) {
    paste(toString(utils::head(shown, -1L)), "and", utils::tail(shown, 1L))
  } else {
    shown
  }
  stop(
    "test data factor '",
    column,
    "' has ",
    if (several) "levels" else "a level",
    " not present in the training data: ",
    shown,
    ". Recode ",
    if (several) "them to training levels" else "it to a training level",
    " or drop the rows that take ",
    if (several) "them" else "it",
    ".",
    call. = FALSE
  )
}

## The parametric equation 'expr' as the fits read it (equationOf)
parametricEquation <- function(expr, data, env) {
  if (is.null(expr) || isKnownTerm(expr)) {
    return(expr)
  }
  value <- tryCatch(
    eval(expr, env),
    error = function(e) NULL,
    warning = function(w) NULL
  )
  tryCatch(equationOf(expr, data, env, value), error = function(e) expr)
}

## The variables with a value for each of the 'n' rows that 'e' reads in 'data' and
## 'env', by name, with a column that it takes out of a list or a matrix. Those that
## are a function's own are not among them, nor is another list's column of the name
## of one of 'variables', which has other values.
variablesReadBy <- function(e, data, env, n, variables = list()) {
  valueOf <- function(e) valueIfAny(eval(e, data, env))
  isOther <- function(value, name) {
    !is.atomic(value) ||
      NROW(value) != n ||
      name %in%
        names(variables) &&
        !sameOnRows(as.vector(value), as.vector(variables[[name]]))
  }
  nameIn <- function(e) {
    if (is.symbol(e)) {
      return(as.character(e))
    }
    head <- if (is.call(e) && is.symbol(e[[1L]])) as.character(e[[1L]]) else ""
    if (head == "$") {
      as.character(e[[3L]])
    } else if (head %in% c("[", "[[")) {
      unlist(Filter(is.character, as.list(e)[-(1:2)]))
    }
  }
  found <- list()
  mapTerms(
    e,
    function(e, hidden, mode) {
      name <- if (mode == "any") nameIn(e)
      if (length(name) != 1L || is.symbol(e) && name %in% c("", hidden)) {
        return(NULL)
      }
      value <- valueOf(e)
      ## a variable of the data can be coded since the values were taken
      isRead <- if (is.symbol(e)) {
        is.atomic(value) && NROW(value) == n
      } else {
        !isOther(value, name)
      }
      if (isRead) {
        found[[name]] <<- value
        e
      }
    },
    hidden = setdiff(namesAssigned(e), namesReadFirst(e)),
    namesOf = function(e) {
      value <- as.list(valueOf(e))
      names(value)[as.logical(mapply(isOther, value, names(value)))]
    }
  )
  found
}

## The terms of the sum 'e', by its expansion as a formula, and whether it has an
## intercept. Without data an argument is arithmetic, which can be no formula and
## is then one term.
expandedTerms <- function(e) {
  expanded <- tryCatch(
    stats::terms(eval(call("~", e), baseenv())),
    error = function(error) NULL
  )
  if (is.null(expanded)) {
    return(structure(list(e), intercept = TRUE))
  }
  structure(
    lapply(attr(expanded, "term.labels"), str2lang),
    intercept = attr(expanded, "intercept") == 1L
  )
}

## The equation 'expr' without its terms that read the treatment, as 'reads' says:
## its fixed terms, by their expansion, and the varying terms of each group, a group
## left with no varying term or itself read from the treatment dropped. A cbind()
## or data.frame() keeps its columns that do not read it; 'terms' has by name the
## terms that are columns of the data. NULL where no term remains.
withoutTreatmentTerms <- function(expr, reads, terms = list()) {
  if (is.null(expr) || !reads(expr)) {
    return(expr)
  }
  withoutColumns <- function(e) {
    if (!reads(e)) {
      return(e)
    }
    if (is.symbol(e) && as.character(e) %in% names(terms)) {
      e <- terms[[as.character(e)]]
    }
    isBound <- is.call(e) &&
      (identical(e[[1L]], quote(cbind)) ||
        identical(e[[1L]], quote(data.frame)))
    if (isBound) {
      kept <- Filter(Negate(reads), as.list(e)[-1L])
      isWhole <- length(kept) == length(e) - 1L
      if (!isWhole && length(unlist(lapply(kept, all.vars))) > 0L) {
        as.call(c(e[[1L]], kept))
      }
    }
  }
  ## the terms of a sum that do not read the treatment, with its intercept:
  ## NULL where none remains but an intercept that 'implied' adds by itself
  keptTerms <- function(e, implied) {
    expanded <- expandedTerms(e)
    kept <- Filter(Negate(is.null), lapply(expanded, withoutColumns))
    intercept <- attr(expanded, "intercept")
    if (length(kept) == 0L) {
      return(
        if (intercept && !implied) {
          quote(1)
        } else if (!intercept && implied) {
          quote(0)
        }
      )
    }
    sumOf(c(if (!intercept) list(quote(0)), kept))
  }
  isGroup <- function(e) isBar(unparen(e))
  parts <- list()
  split <- function(e) {
    if (is.call(e) && identical(e[[1L]], as.name("+")) && length(e) == 3L) {
      split(e[[2L]])
      split(e[[3L]])
    } else {
      parts[[length(parts) + 1L]] <<- e
    }
  }
  split(expr)
  groups <- vapply(parts, isGroup, FALSE)
  kept <- if (any(!groups)) list(keptTerms(sumOf(parts[!groups]), TRUE))
  for (term in parts[groups]) {
    group <- unparen(term)
    if (reads(group[[3L]])) {
      next
    }
    if (reads(group[[2L]])) {
      varying <- keptTerms(group[[2L]], FALSE)
      if (is.null(varying)) {
        next
      }
      group[[2L]] <- varying
      term <- call("(", group)
    }
    kept[[length(kept) + 1L]] <- term
  }
  kept <- kept[!vapply(kept, is.null, FALSE)]
  if (length(kept) == 0L) NULL else sumOf(kept)
}

## The propensity model's 'call' without the terms of its equations that read the
## treatment, that model's response, and without a group.by that does. 'treated' is
## what withTreatedTerms has of the treatment, with what each column of a term was
## 'written' as, by its name, and 'madeOf' the variables it is
## computed from: with all of them among its predictors the model has its answer
## there, and with some it does not. 'lost' and 'madeOf' name the variables that no
## equation has any longer, the latter those of 'madeOf'.
withPropensityEquations <- function(call, env, treated, madeOf) {
  data <- eval(call[["data"]], env)
  treatment <- call[["treatment"]]
  n <- NROW(valueIfAny(eval(treatment, data, env)))
  ## a column of a term is what the term was written as
  asWritten <- lapply(
    stats::setNames(nm = names(treated$written)),
    function(name) {
      list(from = as.name(name), to = treated$written[[name]])
    }
  )
  readBy <- function(e) {
    names(variablesReadBy(swapTerms(e, asWritten), data, env, n, madeOf))
  }
  readByEquation <- function(expr) {
    if (is.language(expr)) {
      unique(unlist(lapply(expandedTerms(withoutBars(expr)), readBy)))
    }
  }
  arguments <- c("confounders", "parametric")
  given <- lapply(call[arguments[arguments %in% names(call)]], function(e) {
    parametricEquation(e, data, env)
  })
  group <- call[["group.by"]]
  read <- c(unlist(lapply(given, readByEquation)), readBy(group))
  isAnswer <- length(madeOf) > 0L && all(names(madeOf) %in% read)
  ofTreatment <- c(
    if (is.symbol(treatment)) as.character(treatment),
    names(treated$treatment$variables),
    if (isAnswer) names(madeOf)
  )
  reads <- function(e) {
    any(all.vars(e) %in% names(treated$other)) ||
      any(readBy(e) %in% ofTreatment) ||
      is.call(treatment) && readsTerm(e, treatment)
  }
  kept <- lapply(given, withoutTreatmentTerms, reads, treated$written)
  for (argument in names(given)) {
    without <- swapTerms(kept[[argument]], asWritten[names(treated$other)])
    if (!identical(without, given[[argument]])) {
      ## an intercept is no confounder
      hasTerms <- argument != "confounders" || length(all.vars(without)) > 0L
      call[[argument]] <- if (hasTerms) without
    }
  }
  if (!is.null(group) && reads(group)) {
    call[["group.by"]] <- group <- NULL
  }
  has <- c(unlist(lapply(kept, readByEquation)), readBy(group))
  list(
    call = call,
    lost = setdiff(read, c(ofTreatment, has)),
    madeOf = if (isAnswer) names(madeOf)
  )
}

## Says which variables the propensity model has lost, by what 'without' has,
## withPropensityEquations's
reportVariablesLost <- function(without) {
  quoted <- function(names) paste0("'", names, "'", collapse = ", ")
  lost <- without$lost
  if (length(lost) > 0L) {
    message(
      "the propensity score model does not have ",
      quoted(lost),
      ", since it leaves out the terms that read the treatment; add ",
      if (length(lost) > 1L) "each as a term" else "it as a term",
      " of its own to have it there"
    )
  }
  ## a single one is the treatment by another name
  if (length(without$madeOf) > 1L) {
    message(
      "the propensity score model leaves out ",
      quoted(without$madeOf),
      ", since the treatment is computed from them; confounders in args.trt can ",
      "have some of them"
    )
  }
}

## For each of 'exprs', a named list of expressions read within data first,
## the number of rows 'subset' keeps where its value is missing, those with
## none left out. The names are for messages alone, and two can be the same. A value that cannot be read as one for each row of the data
## is left to the fits.
missingCounts <- function(exprs, matchedCall, env) {
  counts <- integer()
  if (length(exprs) == 0L) {
    return(counts)
  }
  read <- treatmentAndRows(matchedCall, env)
  if (is.null(read)) {
    return(counts)
  }
  data <- tryCatch(
    if (!is.null(matchedCall[["data"]])) eval(matchedCall[["data"]], env),
    error = function(e) NULL
  )
  exprs <- exprs[!duplicated(exprs)]
  for (i in seq_along(exprs)) {
    value <- tryCatch(eval(exprs[[i]], data, env), error = function(e) NULL)
    if (is.null(value) || is.function(value) || NROW(value) != read$n) {
      next
    }
    missing <- if (is.null(dim(value))) {
      is.na(value)
    } else {
      rowSums(is.na(as.matrix(value))) > 0
    }
    if (any(missing[read$rows])) {
      count <- sum(missing[read$rows])
      counts <- c(counts, structure(count, names = names(exprs)[i]))
    }
  }
  counts
}

## The covariates of a 'parametric' equation, those outside its grouping
## factors, as expressions named by them, or none where the equation cannot be
## read. An equation held in a variable or written as a string is read as the
## call builders read it. Without a data frame it is a value, not an equation.
parametricCovariates <- function(matchedCall, env) {
  data <- if (!is.null(matchedCall[["data"]])) {
    eval(matchedCall[["data"]], env)
  }
  expr <- parametricEquation(matchedCall[["parametric"]], data, env)
  if (is.null(expr)) {
    return(list())
  }
  if (!is.data.frame(data)) {
    return(structure(list(expr), names = variableLabel(expr, "parametric")))
  }
  names <- tryCatch(parametricVariables(expr)$covariates, error = function(e) {
    character()
  })
  if (length(names) == 0L) {
    return(list())
  }
  structure(lapply(names, as.name), names = paste0("'", names, "'"))
}

## How many rows each of 'counts' is missing in, as a message reads it.
missingCountsText <- function(counts) {
  paste0(
    names(counts),
    " is missing in ",
    counts,
    ifelse(counts == 1L, " row", " rows"),
    collapse = ", "
  )
}

## Refuses a row 'subset' keeps that is missing a covariate of a 'parametric'
## equation, before any fit: stan4bart fits the equation and leaves such a row
## out, so it has no estimate to average. A 'group.by' beside the equation with
## use.ranef = FALSE is one of its covariates.
stopIfParametricMissing <- function(matchedCall, env, use.ranef) {
  if (is.null(matchedCall[["parametric"]])) {
    return(invisible(NULL))
  }
  exprs <- parametricCovariates(matchedCall, env)
  if (!is.null(matchedCall[["group.by"]]) && !isTRUE(use.ranef)) {
    exprs <- c(list(group.by = matchedCall[["group.by"]]), exprs)
  }
  counts <- missingCounts(exprs, matchedCall, env)
  if (length(counts) == 0L) {
    return(invisible(NULL))
  }
  stop(
    "a 'parametric' equation cannot use a row with a missing value, and ",
    missingCountsText(counts),
    "; leave those rows out with subset, or move the variable to the confounders",
    if ("group.by" %in% names(counts)) {
      ", or pass use.ranef = TRUE for group.by"
    },
    call. = FALSE
  )
}

## The treatment on the rows modeled, read from its expression as written
## before any fit as 0/1 (a factor treatment as treatmentIsBinary reads it), or NULL where it cannot be read as a vector with one value for
## each row of data; the fits then find any problem with it.
treatmentBeforeFit <- function(matchedCall, env, n, rows) {
  tryCatch(
    {
      data <- if (!is.null(matchedCall[["data"]])) {
        eval(matchedCall[["data"]], env)
      } else {
        NULL
      }
      z <- eval(matchedCall[["treatment"]], data, env)
      if (is.factor(z) && nlevels(z) == 2L) {
        z <- as.integer(z) - 1L
      }
      if (is.logical(z)) {
        z <- as.numeric(z)
      }
      if (!is.numeric(z) || !is.null(dim(z)) || length(z) != n || anyNA(z)) {
        NULL
      } else {
        as.vector(z)[rows]
      }
    },
    error = function(e) NULL
  )
}

## tmle estimates from both arms, which each group of a grouped fit has to have.
## 'z' is the treatment, 0/1, a logical or a factor, on the rows of 'group.by'.
refuseGroupsOfOneArm <- function(group.by, z) {
  counts <- table(group.by, z)
  isOne <- rowSums(counts > 0) == 1L
  if (!any(isOne)) {
    return(invisible(NULL))
  }
  stop(
    "method.rsp = \"tmle\" with group.effects = TRUE needs both treatments in every group, but ",
    if (all(isOne)) {
      "no group has both"
    } else {
      paste0("group '", rownames(counts)[isOne][1L], "' has only one")
    },
    "; use other groups, or method.rsp = \"bart\"",
    call. = FALSE
  )
}

## An estimand of no population weight over the rows it averages is an error.
stopIfNoWeight <- function(weights, trt, estimand) {
  if (groupHasNoWeight(weights, trt, estimand)) {
    stop(
      "the population weights are 0 on every row the estimate averages over",
      call. = FALSE
    )
  }
}

## tmle's targeting of the att and the atc divides by the weight of the treated
## rows, and fails where either arm has none: for the att with weight 0 on the
## controls it stops with a message about an object it cannot find, and for the
## atc it prints errors and returns the untargeted estimate. Refused before any
## fit, naming the arm and the estimand.
stopIfTMLECannotTarget <- function(weights, trt, estimand) {
  if (is.null(weights) || estimand[1L] == "ate") {
    return(invisible(NULL))
  }
  for (arm in c("treated", "control")) {
    rows <- if (arm == "treated") trt > 0 else trt <= 0
    if (!(sum(weights[rows]) > 0)) {
      stop(
        "method.rsp = \"tmle\" cannot target the ",
        estimand[1L],
        " when the population weights are 0 on every ",
        arm,
        " row. Use method.rsp = \"bart\", which can",
        call. = FALSE
      )
    }
  }
  invisible(NULL)
}

## The estimates of a grouped propensity-weighted fit, NULL for the groups of
## no weight, given NA draws in the shape of the others; every group of no
## weight is an estimand of no weight, an error.
fillEmptyGroups <- function(est) {
  empty <- vapply(est, is.null, NA)
  if (all(empty)) {
    stop(
      "the population weights are 0 on every row the estimate averages over",
      call. = FALSE
    )
  }
  template <- est[[which(!empty)[1L]]]
  template[] <- NA_real_
  est[empty] <- list(template)
  est
}

## The shares of the population weights over 'rows', a logical vector over
## every row; NULL weights are equal.
weightShares <- function(weights, rows) {
  if (is.null(weights)) {
    return(rep_len(1 / sum(rows), sum(rows)))
  }
  weights <- weights[rows]
  total <- sum(weights)
  if (!(total > 0)) {
    stop(
      "the population weights are 0 on every row the estimate averages over",
      call. = FALSE
    )
  }
  weights / total
}

## The response over every row an effect is estimated for, NA where it is
## missing: a stan4bart fit's frame holds every row, read as stan4bart reads
## its response, and the data of a dbarts fit the rows with a response only.
responseOnRows <- function(fit, data, missingRows) {
  if (inherits(fit, "stan4bartFit")) {
    return(as.double(model.response(fit$frame)))
  }
  y <- data@y
  if (length(y) == length(missingRows) || !any(missingRows)) {
    return(y)
  }
  result <- rep_len(NA_real_, length(missingRows))
  result[!missingRows] <- y
  result
}

observedResponse <- function(object) {
  responseOnRows(object$fit.rsp, object$data.rsp, object$missingRows)
}

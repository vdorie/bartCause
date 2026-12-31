## How bartc and bcf read their data. Every variable of a call is a column of one
## data frame, the 'table', which has a row for each row of the data. The terms of a
## model stay as they were written, and the fits are given the table and a copy of
## it with each row at the treatment it did not get.
##
## What is read is 'rows', a list with
## - written, values: the arguments as they were written, and their values
## - table: the data frame; 'n', its number of rows, 'hasData', whether the call has
##   'data', 'isList', whether that is no data frame, 'given', the names of the
##   data's own columns, and 'others', what a list has beside these
## - named: the variables from outside the data that the equations name, and the
##   values that they have there; no other column has the name of one
## - taken: the names in the equations, which no generated name may be
## - found: the values of the caller's variables from outside the data that are
##   columns too, by name
## - kept: the positions of the rows that are modeled; 'keptBy', those of each model
## - isAlone: TRUE where 'na.action' did not say which rows it returned, so that no
##   variable from outside the data can be matched to them
## - response, treatment: the names of their columns
## - parts: what the treatment is written as, by the name of its column, and then
##   the variables that it is computed from, as z or d$z is in d$z == 1, by theirs
##   (withParts)
## - z: the treatment as it was given (armsOf)
## - sets: the values under control and treatment of each of the 'parts' that has one
##   in each arm, by name; 'treatmentFrom', the names of the others
## - equations: the confounders and the parametric part, as readEquation has them,
##   and for new rows what an 'na.action' is 'shown' of each and how its 'terms' are
##   read (withSettled)
## - groups: what each column of groups was written as (withGroup), and 'groupOf',
##   the column of each model and whether it 'isFixed'
## - offsets: those of each model, as readOffset has them
## - labels: how a message names a column that a matrix had
## - leftOut: what the warning says of each confounder left out (withoutLeftOut)
## - scores: the propensity scores that were given, on the rows that are kept
## - ofAction: the terms that 'na.action' gave other values, as readVariable has them
## - made: what each column that is a term of an equation was written as
##   (readVariable), 'computed', those of them that change with the treatment
## - reads: the terms, as text, that change with the treatment
## - env: where the terms find what is no column, as a constant or a function
##
## An argument of one model alone, from args.rsp or args.trt, has its model's name
## after its own, as confounders.trt, in 'written', 'values' and 'equations'. A
## treatment has beside what was written the name of its 'column' where bcf calls,
## and an offset or a response the 'label' that a message has for it.

## What was written

## The arguments of 'call', each as writtenAt has it, but those left empty
writtenArguments <- function(call, env) {
  Filter(Negate(is.null), lapply(givenArguments(call), writtenAt, env))
}

## 'expr', an argument of a call that was made in 'env', as the user wrote it, and
## the environment that they wrote it in. One that a function handed on in its '...'
## is ..1 here, and was written where that function was called, or further out: NULL
## for one left empty there.
writtenAt <- function(expr, env) {
  asIs <- list(expr = expr, env = env)
  forwarded <- if (isDotsElement(expr)) expr
  frameOf <- function(env) {
    match(TRUE, vapply(sys.frames(), identical, NA, env))
  }
  callerOf <- function(at) {
    parent <- sys.parents()[at]
    if (parent != at) {
      return(sys.frame(parent))
    }
    ## called from an environment that is no function's, which parent.frame misses
    ## where 'at' has an eval of its own under way: NULL then
    env <- do.call(parent.frame, list(), envir = sys.frame(at))
    if (is.na(frameOf(env))) env
  }
  while (isDotsElement(expr)) {
    while (!exists("...", env, inherits = FALSE)) {
      env <- parent.env(env)
    }
    at <- frameOf(env)
    if (is.na(at)) {
      return(asIs)
    }
    ## the arguments that Recall gives a function are in the call of Recall, and
    ## name what is there, which can be another variable here
    isRecalled <- at > 1L && identical(sys.function(at - 1L), Recall)
    made <- if (isRecalled) at - 1L else at
    env <- callerOf(made)
    if (is.null(env)) {
      return(asIs)
    }
    call <- match.call(sys.function(at), sys.call(made), FALSE, env)
    index <- as.integer(substring(as.character(expr), 3L))
    expr <- call[["..."]][index]
    if (length(givenArguments(c(list, expr))) == 0L) {
      return(NULL)
    }
    expr <- expr[[1L]]
  }
  ## the X[[i]] of lapply is no user's: it is its value, where lapply was called
  isOfBase <- function() {
    identical(parent.env(env), .BaseNamespaceEnv) && !is.na(frameOf(env))
  }
  if (!isOfBase()) {
    return(list(expr = expr, env = env, forwarded = forwarded))
  }
  asIs$expr <- eval(expr, env)
  while (isOfBase()) {
    caller <- callerOf(frameOf(env))
    if (is.null(caller)) {
      break
    }
    env <- caller
  }
  list(expr = asIs$expr, env = env, asWritten = expr)
}

## The call of 'fn' with its arguments as they were 'written'
asWritten <- function(fn, written) {
  as.call(c(
    fn,
    lapply(written, function(of) {
      if (is.null(of$asWritten)) of$expr else of$asWritten
    })
  ))
}

## The expression that a fit evaluates in 'env' for an argument that is no part of
## a model. One that was written elsewhere is its value, but for one in the fits'
## own words, as chi(1.25, Inf), which has none here: that is the ..1 that dbarts
## follows to where it was written.
settingFrom <- function(written, env) {
  expr <- written$expr
  if (!is.language(expr) || identical(written$env, env)) {
    return(expr)
  }
  value <- tryCatch(eval(expr, written$env), error = identity)
  isError <- inherits(value, "error")
  if (!isError && !is.null(value) && !is.language(value)) {
    value
  } else if (!is.null(written$forwarded)) {
    written$forwarded
  } else if (isError && !hasPriorCall(expr)) {
    ## for the fit to stop with where it reads this
    call("stop", conditionMessage(value), call. = FALSE)
  } else {
    expr
  }
}

## The elements of the list of arguments 'name', args.rsp or args.trt, whose value
## is 'args' where it was not written out in the call: those that say what a model
## is, 'model', each as writtenAt has it, and the 'settings' of its fit, for it to
## evaluate in 'env'
readArgsList <- function(written, args, name, env) {
  isWritten <- isListCall(written$expr)
  if (isWritten) {
    args <- as.list(written$expr)[-1L]
  } else if (!is.null(args) && !is.list(args)) {
    stop(
      "'",
      name,
      "' must be a list of arguments, each element named for the argument it gives",
      call. = FALSE
    )
  }
  if (length(args) == 0L) {
    return(list(model = list(), settings = list()))
  }
  if (is.null(names(args)) || anyNA(names(args)) || any(names(args) == "")) {
    stop(
      "every element of '",
      name,
      "' must be named for the argument it gives",
      call. = FALSE
    )
  }
  refuseOffsetNames(names(args), name)
  ofBoth <- intersect(c("data", "response", "treatment"), names(args))
  if (length(ofBoth) > 0L) {
    stop(
      "'",
      ofBoth[1L],
      "' cannot be given in '",
      name,
      "', since both models have the same; give it to bartc itself",
      call. = FALSE
    )
  }
  isOfModel <- names(args) %in% modelArguments
  from <- if (isWritten) written$env else env
  list(
    model = lapply(args[isOfModel], function(e) list(expr = e, env = from)),
    settings = lapply(args[!isOfModel], function(e) {
      if (isWritten) {
        settingFrom(list(expr = e, env = from), env)
      } else if (is.language(e)) {
        call("quote", e)
      } else {
        e
      }
    })
  )
}

## What 'model', "rsp" or "trt", has as its 'argument' in 'of', a part of 'rows':
## its own, from args.rsp or args.trt, or else the call's
ofModel <- function(rows, of, argument, model) {
  rows[[of]][[argumentOf(rows, argument, model)]]
}

argumentOf <- function(rows, argument, model) {
  own <- paste0(argument, ".", model)
  if (own %in% names(rows$written)) own else argument
}

## The table

## Reads the arguments of a call. 'written' has them by name, each as writtenAt
## does, and 'data' the value of that one. The table is of the 'models', "rsp" and
## "trt", and 'action' is an 'na.action' to put it through, NULL for none. Propensity
## 'scores' that were given come out on the rows that are kept; the action is shown
## them where an estimate 'readsScores'.
readRows <- function(
  written,
  data,
  models,
  env,
  action = NULL,
  scores = NULL,
  readsScores = TRUE
) {
  hasData <- !is.null(data)
  if (is.matrix(data)) {
    data <- as.data.frame(data)
  }
  if (hasData && !is.list(data)) {
    stop("'data' must be a data frame, a matrix or a list", call. = FALSE)
  }
  for (argument in c("response", "treatment")) {
    if (is.null(written[[argument]]$expr)) {
      stop("'", argument, "' variable must be specified", call. = FALSE)
    }
  }
  z <- eval(written$treatment$expr, data, written$treatment$env)
  z <- oneColumn(withoutAsIs(z))
  read <- readTable(data, NROW(z))
  written <- lapply(written, function(of) {
    of$env <- besideColumns(read$others, of$env)
    of
  })
  rows <- list(
    written = written,
    table = read$table,
    others = read$others,
    n = nrow(read$table),
    hasData = hasData,
    isList = hasData && !is.data.frame(data),
    given = names(read$table),
    models = models,
    env = new.env(parent = parent.env(globalenv()))
  )
  if (is.null(z) || is.function(z) || NROW(z) != rows$n) {
    stop(
      "the treatment must have one value for each row (",
      rows$n,
      "), but its length is ",
      NROW(z),
      call. = FALSE
    )
  }
  treatment <- written$treatment$expr
  while (is.call(treatment) && identical(treatment[[1L]], quote(I))) {
    treatment <- treatment[[2L]]
  }
  rows$written$treatment$expr <- treatment
  rows <- withParts(rows, z)
  rows <- withEquations(rows)
  rows <- withValues(rows, z)
  if (identical(action, stats::na.fail)) {
    refuseAnyMissing(rows)
  } else if (!is.null(action) && !identical(action, stats::na.pass)) {
    rows <- withNaAction(rows, action, scores, readsScores)
  }
  if (!is.null(scores)) {
    ## the action has cut those that were given for the rows it was shown
    isCut <- !is.null(rows$scores)
    given <- if (isCut) rows$scores else scores
    rows$scores <- scoresOnRows(given, rows, isCut)
  }
  rows <- withTreatment(rows)
  for (model in models) {
    rows$offsets[[model]] <- readOffset(rows, model)
  }
  for (model in models) {
    rows <- withGroupBy(rows, model)
  }
  for (argument in names(rows$equations)) {
    rows <- withSettled(withoutLeftOut(rows, argument), argument)
  }
  warnLeftOut(rows)
  response <- written$response$expr
  value <- rows$values$response
  isColumn <- is.symbol(response) && as.character(response) %in% rows$given
  name <- if (isColumn) {
    as.character(response)
  } else {
    isNamed <- hasData && is.language(response)
    freeName(
      if (isNamed) make.names(deparse1(response)) else "y",
      c(names(rows$table), rows$taken)
    )
  }
  rows$table[[name]] <- value
  rows$response <- name
  rows
}

## 'data' as a data frame, one of 'n' rows without columns for NULL, and as
## 'others' what a list has beside its columns, as a number that its terms use
readTable <- function(data, n) {
  if (is.null(data)) {
    data <- structure(list(), names = character())
  }
  if (is.data.frame(data)) {
    if (!identical(class(data), "data.frame")) {
      data <- as.data.frame(data)
    }
    return(list(table = data))
  }
  isBeside <- vapply(data, NROW, 0L) != n
  read <- listAsDataFrame(data[!isBeside], n)
  others <- data[isBeside & nzchar(names(data))]
  list(table = read$data, others = c(read$others, others))
}

## 'env' with the 'others' that a list has beside its columns
besideColumns <- function(others, env) {
  if (length(others) > 0L) list2env(others, parent = env) else env
}

## 'x' without the class of I(), which keeps a value as it is
withoutAsIs <- function(x) {
  if (inherits(x, "AsIs")) {
    class(x) <- setdiff(class(x), "AsIs")
  }
  x
}

## 'rows' with the values of the arguments that have one for each row, 'z' that of
## the treatment, each evaluated this once, and the rows that 'subset' keeps
withValues <- function(rows, z) {
  isEquation <- names(rows$written) %in%
    c("treatment", names(rows$equations)) |
    grepl("^(use.ranef|confounders|parametric)", names(rows$written))
  for (argument in names(rows$written)[!isEquation]) {
    of <- rows$written[[argument]]
    rows$written[[argument]]$restore <- seedRestorer()
    rows$values[argument] <- list(eval(
      of$expr,
      visibleIn(rows, of$env),
      of$env
    ))
  }
  rows$values$treatment <- z
  y <- rows$values$response
  if (NCOL(y) > 1L) {
    stop(
      "bartc takes a response of one column, and ",
      responseLabel(rows$written$response$expr),
      " has ",
      NCOL(y),
      " columns. A matrix response is not supported, successes and failures ",
      "included. Give a continuous, count or binary response",
      call. = FALSE
    )
  }
  rows$values$response <- oneColumn(withoutAsIs(y))
  if (length(rows$values$response) != rows$n) {
    stop(
      "the response must have one value for each row (",
      rows$n,
      "), but its length is ",
      length(rows$values$response),
      call. = FALSE
    )
  }
  for (argument in names(rows$values)) {
    if (startsWith(argument, "group.by")) {
      groups <- oneColumn(rows$values[[argument]])
      if (!is.null(groups)) {
        checkGroupByLength(groups, rows$n, rows$table)
      }
      rows$values[[argument]] <- groups
    }
  }
  for (model in rows$models) {
    subset <- normalizeBCFSubset(
      ofModel(rows, "values", "subset", model),
      rows$n,
      if (rows$hasData) rownames(rows$table)
    )
    rows$keptBy[[model]] <- subset
  }
  rows$kept <- rows$keptBy[[1L]]
  rows
}

## 'rows' with a new column, under 'name' or, where another is so named, with
## 'suffix' after it, and that name
withColumn <- function(rows, value, name, suffix = ".") {
  isOther <- function(of) !is.null(of[[name]]) && !sameColumn(of[[name]], value)
  while (isOther(rows$table) || isOther(rows$named)) {
    name <- paste0(name, suffix)
  }
  rows$table[[name]] <- value
  list(rows = rows, name = name)
}

## 'rows' with the columns of 'value', a vector, a matrix or a data frame, in the
## table, and the sum of them
withColumnsOf <- function(rows, value, argument, suffix = "") {
  isValue <- is.atomic(value) || is.data.frame(value) || isS4(value)
  if (is.null(value) || !isValue || NROW(value) != rows$n) {
    stop(
      "'",
      argument,
      "' must have a value for each row (",
      rows$n,
      ")",
      if (isValue) paste0(", but has ", NROW(value)),
      call. = FALSE
    )
  }
  asNumber <- function(x) if (is.logical(x)) as.numeric(x) else x
  columns <- if (is.data.frame(value)) {
    as.list(value)
  } else if (is.null(dim(value))) {
    list(asNumber(value))
  } else {
    lapply(seq_len(ncol(value)), function(j) {
      if (methods::is(value, "sparseMatrix")) {
        methods::as(value[, j, drop = FALSE], "sparseVector")
      } else {
        asNumber(as.vector(value[, j]))
      }
    })
  }
  names <- columnLabels(value, suffix)
  labels <- if (!is.null(dim(value))) labelsOfColumns(value)
  for (i in seq_along(names)) {
    ## the treatment gives up its name, which predict has for the column
    part <- match(names[i], names(rows$parts))
    if (
      !nzchar(suffix) &&
        !is.na(part) &&
        !sameColumn(rows$table[[names[i]]], columns[[i]]) &&
        names[i] %not_in% rows$given
    ) {
      new <- freeName(names[i], c(names(rows$table), names, rows$taken))
      for (of in intersect(c("parts", "table", "found"), names(rows))) {
        names(rows[[of]])[names(rows[[of]]) == names[i]] <- new
      }
    }
    added <- withColumn(
      rows,
      columns[[i]],
      names[i],
      if (nzchar(suffix)) suffix else "."
    )
    rows <- added$rows
    names[i] <- added$name
    rows$labels[[added$name]] <- labels[i]
  }
  list(rows = rows, expr = sumOf(lapply(names, as.name)))
}

## The columns of 'value', a matrix or a data frame, as a message names them
labelsOfColumns <- function(value) {
  names <- colnames(value, do.NULL = FALSE, prefix = "")
  isNamed <- !is.null(colnames(value)) & !is.na(names) & nzchar(names)
  ifelse(isNamed, paste0("'", names, "'"), paste("column", seq_along(names)))
}

## The equations

## 'rows' with the equations of its models, their variables in the table
withEquations <- function(rows) {
  arguments <- lapply(rows$models, function(model) {
    vapply(c("parametric", "confounders"), argumentOf, "", rows = rows, model)
  })
  arguments <- unique(unlist(arguments))
  given <- rows$written[arguments[arguments %in% names(rows$written)]]
  given <- Filter(function(of) !is.null(of$expr), given)
  for (model in rows$models) {
    if (argumentOf(rows, "confounders", model) %not_in% names(given)) {
      stop("'confounders' variable must be specified", call. = FALSE)
    }
  }
  hasParametric <- any(startsWith(names(given), "parametric"))
  equations <- Map(
    readEquation,
    given,
    names(given),
    list(rows),
    rows$isList && !hasParametric
  )
  ## without data a name is read as a term beside another equation
  if (!rows$hasData && any(vapply(equations, `[[`, NA, "isTerms"))) {
    equations <- lapply(equations, function(of) {
      of$isTerms <- of$isTerms || is.symbol(of$expr)
      of
    })
  }
  rows$taken <- unique(unlist(lapply(equations, function(of) {
    all.vars(of$expr)
  })))
  for (of in Filter(function(of) of$isTerms, equations)) {
    for (name in setdiff(all.vars(of$expr), rows$given)) {
      value <- get0(name, of$env)
      isColumn <- is.atomic(value) && NROW(value) == rows$n
      if (isColumn) rows$named[[name]] <- value
    }
  }
  madeOf <- unlist(lapply(
    rows$written[c("response", "treatment")],
    function(of) {
      columnsMadeOf(of$expr, rows$table, of$env)
    }
  ))
  for (argument in names(equations)) {
    of <- equations[[argument]]
    if (!of$isTerms) {
      isAfter <- hasParametric && startsWith(argument, "confounders")
      suffix <- if (isAfter) "_bart" else ""
      if (is.null(dim(of$value))) {
        of$label <- if (is.language(of$expr)) deparse1(of$expr) else argument
      }
      added <- withColumnsOf(rows, of$value, argument, suffix)
      rows <- added$rows
      names <- if (!rows$hasData) rownames(of$value)
      if (!is.null(names) && anyDuplicated(names) == 0L) {
        rownames(rows$table) <- names
      }
      of$value <- NULL
      of$written <- of$expr <- added$expr
    } else {
      if (rows$hasData && "." %in% all.vars(of$expr)) {
        of$expr <- dotWrittenOut(of$expr, rows$given, madeOf)
      }
      if (argument == argumentOf(rows, "confounders", "rsp")) {
        refuseInteraction(of$expr)
      }
      added <- withOutside(rows, of)
      rows <- added$rows
      of$expr <- added$expr
    }
    rows$equations[[argument]] <- of
  }
  rows
}

## The equation that an argument, 'written', gives: a formula, a string or an
## expression, which a variable or a function can hold too, or the argument itself.
## Its terms are read as those of a formula, 'isTerms', where there is data and, in
## a call without, where it is written with ~ or as a sum, or is computed from the
## treatment. Anything else is a 'value', used as it is given, and so is a matrix
## that is an element of a list given as data, where it can be, 'isList'.
readEquation <- function(written, argument, rows, isList) {
  expr <- written$expr
  env <- written$env
  value <- NULL
  if (is.character(expr)) {
    value <- expr
  } else if (is.symbol(expr) || is.call(expr) && !isFormulaOperator(expr)) {
    if (!rows$hasData) {
      value <- eval(expr, visibleIn(rows, env), env)
    } else {
      ## for whether it is an equation or a data frame; the fits read its values
      value <- valueIfAny(quietly(eval(expr, visibleIn(rows, env), env)))
    }
  } else if (!is.language(expr)) {
    value <- expr
  }
  isHeld <- is.language(value) || is.character(value) && length(value) == 1L
  if (isHeld) {
    expr <- if (is.character(value)) str2lang(value) else value
  }
  isFormula <- is.call(expr) && identical(expr[[1L]], quote(`~`))
  if (isFormula) {
    if (length(expr) == 3L) {
      stop(
        "a formula given as '",
        argument,
        "' must have no left side, as in ~ x1 + x2",
        call. = FALSE
      )
    }
    if (!is.null(environment(expr))) {
      env <- besideColumns(rows$others, environment(expr))
    }
    expr <- expr[[2L]]
  }
  if (hasOffsetTerm(expr)) {
    refuseOffsetTerm(argument)
  }
  if (!startsWith(argument, "parametric") && hasBarTerm(expr)) {
    stop(
      "'confounders' cannot have groups, as (1 | g) has; give such a term in ",
      "'parametric', or the groups as 'group.by'",
      call. = FALSE
    )
  }
  isSum <- is.call(unparen(expr)) &&
    identical(unparen(expr)[[1L]], quote(`+`)) &&
    length(unparen(expr)) == 3L
  isWhole <- isList && length(dim(value)) == 2L
  ## what is computed from the treatment has another value at the other one
  isOfTreatment <- is.call(expr) &&
    changesElsewhere(expr, rows, visibleIn(rows, env), env)
  names <- colnames(value)
  if (is.data.frame(value) && isOfTreatment) {
    expr <- sumOf(lapply(names, function(name) call("[[", expr, name)))
  } else if (is.data.frame(value) || is.matrix(value) && !is.null(names)) {
    ## a matrix can have columns of the data as they are
    isGiven <- function(name) sameColumn(rows$table[[name]], value[, name])
    isWhole <- isWhole ||
      is.data.frame(value) ||
      all(names %in% rows$given) && all(vapply(names, isGiven, NA))
  }
  isTerms <- is.language(expr) &&
    !isWhole &&
    (rows$hasData ||
      isFormula ||
      isHeld ||
      isSum ||
      isOfTreatment ||
      startsWith(argument, "parametric") && hasBarTerm(expr))
  if (isTerms && !rows$hasData && !isOfTreatment && "." %in% all.vars(expr)) {
    stop("'.' in formula and no 'data' argument", call. = FALSE)
  }
  if (!isTerms && is.null(value)) {
    value <- eval(expr, visibleIn(rows, env), env)
  }
  list(
    expr = expr,
    written = expr,
    env = env,
    isTerms = isTerms,
    value = value
  )
}

## Stops for an interaction in the sum 'expr', which the trees of the response model
## do not take
refuseInteraction <- function(expr) {
  if (is.call(expr) && deparse1(expr[[1L]]) %in% c("+", "-", "(")) {
    lapply(as.list(expr)[-1L], refuseInteraction)
  } else if (any(vapply(expandedTerms(expr), isFormulaOperator, NA))) {
    isArithmetic <- deparse1(expr[[1L]]) %in% c("*", "/", "^")
    stop(
      variableLabel(expr, "confounders"),
      " is read as an interaction; ",
      if (isArithmetic) {
        paste0("write ", deparse1(call("I", expr)), " if it is arithmetic, or ")
      },
      "name each variable, as in x1 + x2: trees find interactions by themselves",
      call. = FALSE
    )
  }
}

## 'expr' without the names in it that name no variable: of an element, as the x1 of
## held$x1 is, and of an argument of a function written in it
withoutElements <- function(expr) {
  if (is.call(expr) && identical(expr[[1L]], quote(`function`))) {
    own <- lapply(expr[[2L]], function(e) NULL)
    return(do.call(substitute, list(withoutElements(expr[[3L]]), as.list(own))))
  }
  if (is.call(expr) && deparse1(expr[[1L]]) %in% c("$", "@")) {
    return(withoutElements(expr[[2L]]))
  }
  for (i in if (is.call(expr)) seq_along(expr)[-1L]) {
    if (is.language(expr[[i]]) && !identical(expr[[i]], quote(expr = ))) {
      expr[[i]] <- withoutElements(expr[[i]])
    }
  }
  expr
}

## 'expr' with 'f' of each of its variables, what a model frame has as one, in its
## place; those that name a group, right of a bar, too
mapVariables <- function(expr, f) {
  if (isFormulaOperator(expr) || isBar(expr)) {
    for (i in seq_along(expr)[-1L]) {
      expr[[i]] <- mapVariables(expr[[i]], f)
    }
    expr
  } else if (is.language(expr)) {
    f(expr)
  } else {
    expr
  }
}

variablesOf <- function(expr) {
  found <- list()
  mapVariables(expr, function(e) {
    found[[length(found) + 1L]] <<- e
    e
  })
  unique(found)
}

## The columns of 'table' that 'expr' is made of: those it names, and those it takes
## out of the data under another name, as d$z does, which are told by their values
columnsMadeOf <- function(expr, table, env) {
  if (is.symbol(expr)) {
    return(intersect(as.character(expr), names(table)))
  }
  if (!is.call(expr)) {
    return(NULL)
  }
  if (identical(expr[[1L]], quote(`function`))) {
    return(intersect(all.vars(withoutElements(expr)), names(table)))
  }
  parts <- givenArguments(expr)
  if (!isPart(expr)) {
    return(unique(unlist(lapply(parts, columnsMadeOf, table, env))))
  }
  value <- valueIfAny(eval(expr, table, env))
  isSame <- function(name) {
    one <- if (is.list(value)) value[[name]] else oneColumn(value)
    identical(as.vector(one), as.vector(table[[name]]))
  }
  c(
    Filter(isSame, intersect(elementNames(expr), names(table))),
    columnsMadeOf(parts[[1L]], table, env)
  )
}

## The names in 'expr', a part of a variable, of what it takes: the z of d$z
elementNames <- function(expr) {
  parts <- givenArguments(expr)
  if (as.character(expr[[1L]]) %in% c("$", "@")) {
    as.character(parts[[2L]])
  } else {
    unlist(Filter(is.character, parts[-1L]))
  }
}

## An equation with its '.' written out as the columns 'columns' of the data
## but those of 'madeOf', what the response and the treatment are made of
dotWrittenOut <- function(expr, columns, madeOf) {
  twice <- anyDuplicated(columns)
  if (twice > 0L) {
    stop(
      "duplicated name '",
      columns[twice],
      "' in data frame using '.'",
      call. = FALSE
    )
  }
  columns <- setdiff(columns, madeOf)
  written <- if (length(columns) > 0L) sumOf(lapply(columns, as.name)) else 1
  do.call(substitute, list(expr, list(. = written)))
}

## 'rows' with the values that the 'equation' has for its variables that are no
## column: one with a value for each row is put in the table. A data frame is its
## columns, and so is a sparse matrix or, in a call without data, any matrix.
withOutside <- function(rows, equation) {
  expr <- mapVariables(equation$expr, function(e) {
    isThere <- is.symbol(e) && as.character(e) %in% rows$given
    isOther <- is.call(e) && (rows$hasData || !isPart(e))
    value <- if (!isThere && !isOther) {
      valueIfAny(eval(e, rows$table[rows$given], equation$env))
    }
    isValue <- is.atomic(value) || is.data.frame(value) || isS4(value)
    if (is.null(value) || !isValue || NROW(value) != rows$n) {
      return(e)
    }
    given <- visibleIn(rows, equation$env)
    if (is.call(e) && changesElsewhere(e, rows, given, equation$env)) {
      return(e)
    }
    isColumns <- !rows$hasData || is.data.frame(value) || isS4(value)
    if (isColumns && length(dim(value)) == 2L) {
      added <- withColumnsOf(rows, value, "confounders")
      rows <<- added$rows
      return(added$expr)
    }
    if (is.symbol(e)) {
      rows <<- withFound(rows, as.character(e), value)
    }
    e
  })
  list(rows = rows, expr = expr)
}

## 'rows' with a variable from outside the data, 'name', as a column of the table.
## The models find every variable there, so that two of one name have to be the
## same.
withFound <- function(rows, name, value) {
  if (name %in% names(rows$table)) {
    ## an 'na.action' can have changed the column
    was <- c(rows$found[name], rows$table[name])
    if (!any(vapply(was, sameColumn, NA, value))) {
      refuseTwoOfOneName(name)
    }
  } else {
    rows$table[[name]] <- value
    rows$found[[name]] <- value
  }
  rows
}

## The columns of the table that what is written in 'env' has by their names: the
## data's own, those of a variable from outside where 'env' has the same one, and
## the treatment's, but where 'env' has another variable of that name
visibleIn <- function(rows, env) {
  isVisible <- function(name) {
    if (name %in% rows$given) {
      return(TRUE)
    }
    found <- rows$found[[name]]
    x <- get0(name, env)
    if (name %in% names(rows$parts)) {
      is.null(found) || is.null(x) || is.function(x) || sameColumn(x, found)
    } else {
      !is.null(found) && identical(x, found)
    }
  }
  rows$table[vapply(names(rows$table), isVisible, NA)]
}

## Whether 'expr', written in 'env', has a name that is another variable among the
## columns, so that new rows cannot say which of the two theirs is
hasOtherOfName <- function(expr, rows, env) {
  hidden <- setdiff(names(rows$table), names(visibleIn(rows, env)))
  any(setdiff(hidden, names(rows$groups)) %in% all.vars(expr))
}

refuseTwoOfOneName <- function(name) {
  stop(
    "'",
    name,
    "' is one thing in one argument and another in the next; give each a name ",
    "of its own",
    call. = FALSE
  )
}

## 'rows' with what 'needs', newdataVars's, has of the variables and the constants
## that terms read outside the data
withNeeds <- function(rows, needs, env) {
  for (name in needs$outside) {
    value <- get(name, env)
    isList <- is.list(value) && !is.data.frame(value)
    if (isList || length(dim(value)) > 2L) {
      ## no column that a fit takes: its terms are evaluated here alone
      rows$env[[name]] <- value
    } else {
      rows <- withFound(rows, name, value)
    }
  }
  for (name in ls(needs$env, all.names = TRUE)) {
    value <- needs$env[[name]]
    isOther <- exists(name, rows$env, inherits = FALSE) &&
      !identical(rows$env[[name]], value)
    ## the fits look in the table first
    if (isOther || !is.function(value) && name %in% names(rows$table)) {
      refuseTwoOfOneName(name)
    }
    rows$env[[name]] <- value
  }
  rows
}

## What the variables of 'formula', a formula or a named list of expressions, need
## of new rows
newdataVars <- function(formula, data, env = environment(formula)) {
  quietly(dbartsInternal("newdataVars")(formula, data, env))
}

## What 'needs', newdataVars's, has of the variable 'name': whether it 'isHeld', its
## values being those of the rows that are fit alone, or else the 'columns' that it
## needs of others, and the 'place' to evaluate it in for these
neededBy <- function(name, needs) {
  isHeld <- name %in% needs$held
  list(
    isHeld = isHeld,
    columns = if (!isHeld) needs$columns[[name]],
    place = alone(needs$env)
  )
}

## The same of 'expr', an argument with one value for each row, read in 'data' and
## then in 'env'
neededAlone <- function(expr, data, env) {
  needs <- newdataVars(list(value = expr), data, env)
  c(list(expr = expr), neededBy("value", needs))
}

## 'expr', an evaluation that is not the first one of what the user wrote, without
## what it says, which was said
quietly <- function(expr) suppressWarnings(suppressMessages(expr))

## Stops where an 'na.action' did not say which of the rows it returned and what is
## read is not of these alone: its other values are of the rows that were given
refuseHeldAlone <- function(rows, needs) {
  isElsewhere <- c(setdiff(needs$held, needs$byRows), needs$outside)
  if (isTRUE(rows$isAlone) && length(isElsewhere) > 0L) {
    stopRowsUnknown()
  }
}

## 'env', where newdataVars has what it needs, by itself: without the frame of the
## caller, which a fit would keep
alone <- function(env) {
  list2env(as.list(env, all.names = TRUE), parent = parent.env(globalenv()))
}

## The treatment

## The treatment 'z' on the rows that each model has 'keptBy': its 'value' as it was
## given, 'arm', 0 or 1 for each row, NA for one with neither, 'both', the values
## that these stand for, and 'levels', the labels of a factor. Stops where it is not
## binary; 'expr' is what it was written as. One that 'isCoded' has to be 0 and 1.
armsOf <- function(z, keptBy, expr, isCoded = FALSE) {
  for (kept in keptBy) {
    values <- unique(as.vector(z[kept]))
    if (length(values) == 1L && !is.na(values)) {
      stop(
        "the treatment is ",
        if (is.character(values)) paste0("'", values, "'") else values,
        " in every row that is fit, and an effect needs both treatments",
        call. = FALSE
      )
    }
  }
  kept <- unique(unlist(keptBy))
  values <- unique(as.vector(z[kept]))
  used <- if (is.factor(z)) levels(droplevels(z[kept]))
  isBinary <- length(kept) == 0L ||
    !anyNA(values) &&
      if (is.factor(z)) {
        length(used) == 2L
      } else {
        !is.character(z) && all(values %in% c(0, 1))
      }
  if (isCoded && (!isBinary || is.factor(z))) {
    stop(
      "'",
      deparse1(expr),
      "' must be a binary treatment coded 0 and 1",
      if (anyNA(values)) {
        ", without missing values; leave such rows out with subset or na.action"
      },
      call. = FALSE
    )
  }
  if (!isBinary || !is.null(dim(z))) {
    stop(treatmentMessage(z[kept], expr), call. = FALSE)
  }
  both <- if (is.factor(z)) {
    z[match(used, z)]
  } else if (is.logical(z)) {
    c(FALSE, TRUE)
  } else {
    c(0, 1)
  }
  arm <- match(as.vector(z), as.vector(both)) - 1L
  list(value = z, expr = expr, arm = arm, both = both, levels = used)
}

## 'rows' with the 'parts' of its treatment, each in a column as it was given, 'z'
## that of the treatment itself. One that is no variable has a name that nothing in
## the call has.
withParts <- function(rows, z) {
  of <- rows$written$treatment
  expr <- of$expr
  given <- rows$table[rows$given]
  beside <- rows$written[names(rows$written) != "treatment"]
  named <- lapply(beside, function(of) all.vars(withoutElements(of$expr)))
  taken <- c(names(given), unlist(named))
  ## a call without data, or with values in it, has no better name than z
  isNamed <- is.call(expr) && (rows$hasData || !isPart(expr))
  name <- if (is.symbol(expr)) {
    as.character(expr)
  } else if (is.null(of$column) && isNamed) {
    freeName(make.names(deparse1(expr)), taken)
  } else if (sameColumn(given[["z"]], z)) {
    "z"
  } else {
    freeName("z", taken)
  }
  add <- function(part, name, value) {
    rows$parts <<- c(rows$parts, structure(list(part), names = name))
    if (name %not_in% rows$given) {
      rows$table[[name]] <<- value
      if (is.symbol(part) || isBeside(name, value)) {
        rows$found[[name]] <<- get0(name, of$env)
      }
    }
  }
  isBeside <- function(name, value) {
    name %not_in% rows$given && sameColumn(get0(name, of$env), value)
  }
  add(expr, name, z)
  ## dose in c(0, 0, 1)[dose] is such a variable; z and i in z[i] are other rows
  isOfRows <- function(part) {
    deparse1(part) %in%
      rows$given ||
      goesWith(valueIfAny(eval(part, given, of$env)), z)
  }
  for (part in if (!is.symbol(expr)) unique(partsOf(expr, isOfRows))) {
    value <- valueIfAny(eval(part, given, of$env))
    if (is.atomic(value) && is.null(dim(value)) && length(value) == rows$n) {
      ## d$z is the column z where 'data' is d, and the caller's z where that has
      ## the same values
      name <- c(
        if (is.symbol(part)) as.character(part),
        if (is.call(part)) columnsMadeOf(part, given, of$env),
        if (is.call(part)) {
          Filter(function(name) isBeside(name, value), elementNames(part))
        },
        if (!identical(part, expr)) freeName(make.names(deparse1(part)), taken)
      )
      if (length(name) > 0L) add(part, name[1L], value)
    }
  }
  rows
}

## The variables that 'expr' has in it, each a name or a part of one, as d$z is
partsOf <- function(expr, isOfRows) {
  if (!is.call(expr)) {
    return(if (is.symbol(expr)) list(expr))
  }
  inside <- givenArguments(expr)
  if (identical(expr[[1L]], quote(with)) && length(inside) == 2L) {
    names <- lapply(all.vars(inside[[2L]]), as.name)
    return(lapply(names, function(name) call("$", inside[[1L]], name)))
  }
  if (as.character(expr[[1L]])[1L] %in% c("$", "@")) {
    inside <- inside[1L]
  }
  parts <- unlist(lapply(unname(inside), partsOf, isOfRows))
  if (isPart(expr)) c(expr, Filter(isOfRows, parts)) else parts
}

## 'e' with the column of each part of the treatment in the place of that, as it was
## written, which is how a term that has the treatment is known: (dose > 5) * x reads
## dose...5. These are the parts that change with the treatment, or all of them where
## it is not known yet which do, or the 'columns' that are asked for.
inColumns <- function(
  e,
  rows,
  columns = names(if (is.null(rows$sets)) rows$parts else rows$sets)
) {
  if (is.symbol(e) && as.character(e) %in% names(rows$table)) {
    return(e)
  }
  for (i in which(names(rows$parts) %in% columns)) {
    if (is.language(rows$parts[[i]])) {
      e <- swapTerm(e, rows$parts[[i]], as.name(names(rows$parts)[i]))
    }
  }
  e
}

## Whether 'e' has the treatment in it, or what that is computed from
readsTreatment <- function(e, rows) {
  columns <- names(if (is.null(rows$sets)) rows$parts else rows$sets)
  any(columns %in% all.vars(withoutElements(inColumns(e, rows))))
}

## Whether 'x' and 'z' have one value for each value of the other
goesWith <- function(x, z) {
  is.atomic(x) && identical(match(x, unique(x)), match(z, unique(z)))
}

## The columns of 'x', a table, a matrix or a list, and the one 'at' a name or number
columnNames <- function(x) {
  if (is.list(x)) {
    names(x)
  } else if (length(dim(x)) == 2L) {
    colnames(x)
  }
}
columnAt <- function(x, at) if (is.list(x)) x[[at]] else x[, at]

## The treatment as the columns that it is: under its own name, and as the z of
## z == 1, d$z, d$z[i] and d[i, ]$z, for these last with the rows that d has. The
## dose of dose > 5 is not the treatment.
treatmentColumns <- function(rows) {
  of <- rows$written$treatment
  given <- visibleIn(rows, of$env)
  z <- rows$table[[names(rows$parts)[1L]]]
  isIt <- function(name) goesWith(rows$table[[name]], z)
  own <- Filter(isIt, names(rows$parts))
  columns <- rows$table[own]
  add <- function(name, value) {
    columns <<- c(columns, stats::setNames(list(value), name))
  }
  for (part in rows$parts[own]) {
    names <- NULL
    while (isPart(part)) {
      names <- c(names, elementNames(part))
      part <- part[[2L]]
      from <- valueIfAny(eval(part, given, of$env))
      for (name in intersect(names, columnNames(from))) {
        add(name, columnAt(from, name))
      }
      if (is.symbol(part) && is.atomic(from) && is.null(dim(from))) {
        add(as.character(part), from)
      }
    }
  }
  columns
}

## Whether 'expr' has another value where the treatment has: among the variables that
## 'expr' names, in 'given' or 'env', and as a column of one that is a table, as the d
## of d$z is. The residuals of lm(x ~ z) have another only where some rows have the
## other treatment and not all. A column of its value that is the treatment itself
## does not count.
changesElsewhere <- function(expr, rows, given, env) {
  restoreAfter <- seedRestorer()
  on.exit(restoreAfter())
  columns <- treatmentColumns(rows)
  ## the two values that are fit: a missing one and a third arm stay as they are, so
  ## that rows picked by the treatment are the same ones
  parts <- rows$table[names(rows$parts)]
  if (!is.null(rows$z)) {
    parts[[1L]] <- rows$z$value
  }
  isFit <- function(x) as.character(x) %in% unlist(lapply(parts, as.character))
  switched <- function(x, by) {
    for (name in intersect(names(columns), columnNames(x))) {
      was <- columnAt(x, name)
      if (any(vapply(columns[names(columns) == name], goesWith, NA, was))) {
        values <- Filter(isFit, stats::na.omit(unique(was)))
        at <- which(was %in% values & seq_along(was) %% by == 0L)
        was[at] <- values[match(was[at], values) %% length(values) + 1L]
        if (is.list(x)) x[[name]] <- was else x[, name] <- was
      }
    }
    x
  }
  scope <- list2env(given, parent = env)
  valueOf <- function(name) valueIfAny(get0(name, scope))
  read <- lapply(stats::setNames(nm = all.vars(expr)), valueOf)
  read <- Filter(Negate(is.null), read)
  now <- lapply(1:2, function(by) lapply(switched(read, by), switched, by))
  if (identical(now[[1L]], read)) {
    return(FALSE)
  }
  valueWith <- function(read) {
    restoreAfter()
    valueIfAny(quietly(eval(expr, list2env(read, parent = scope))))
  }
  value <- valueWith(read)
  differs <- function(other) {
    if (length(dim(value)) != 2L || !identical(dim(value), dim(other))) {
      return(!identical(value, other))
    }
    isOther <- function(j) {
      x <- columnAt(value, j)
      !identical(x, columnAt(other, j)) && !goesWith(x, columns[[1L]])
    }
    any(vapply(seq_len(ncol(value)), isOther, NA))
  }
  ## some rows alone can leave one treatment, which a contrast does not take
  some <- valueWith(now[[2L]])
  differs(valueWith(now[[1L]])) || !is.null(some) && differs(some)
}

## The values of 'x' under control and under treatment, NULL where it does not have
## one for each on the rows that are fit, and by that is not the treatment
armValues <- function(rows, x) {
  arm <- rows$z$arm[rows$kept]
  x <- ordinaryValue(x)[rows$kept]
  both <- x[match(0:1, arm)]
  if (length(arm) > 0L && identical(match(x, both) - 1L, arm)) both
}

## 'rows' with its treatment read: in its column as 0 and 1, or as FALSE and TRUE
withTreatment <- function(rows) {
  of <- rows$written$treatment
  isCoded <- !is.null(of$column)
  rows$z <- armsOf(rows$values$treatment, rows$keptBy, of$expr, isCoded)
  columns <- names(rows$parts)
  for (name in intersect(columns[-1L], names(rows$table))) {
    x <- rows$table[[name]]
    both <- armValues(rows, x)
    if (!is.null(both)) {
      rows$sets[[name]] <- both
    } else if (length(unique(stats::na.omit(x[rows$kept]))) > 1L) {
      rows$treatmentFrom <- union(rows$treatmentFrom, name)
    }
  }
  rows$treatment <- columns[1L]
  rows$sets[[rows$treatment]] <- rows$z$both
  arm <- rows$z$arm
  isLogical <- is.logical(rows$z$value)
  arm <- if (isLogical) as.logical(arm) else as.numeric(arm)
  rows$table[[rows$treatment]] <- arm
  rows
}

## The table of 'rows', or 'table', with each row at the treatment 'arm', 0 or 1,
## and the columns that are computed from it. 'asGiven' has the treatment itself as
## the caller's terms read it, with its own class, and not as 0 and 1.
atArm <- function(rows, arm, table = rows$table, asGiven = FALSE) {
  sets <- rows$sets
  if (!asGiven) {
    isLogical <- is.logical(rows$table[[rows$treatment]])
    sets[[rows$treatment]] <- if (isLogical) c(FALSE, TRUE) else c(0, 1)
  }
  for (name in intersect(names(sets), names(table))) {
    x <- sets[[name]][arm + 1L]
    was <- table[[name]]
    if (anyNA(arm) && identical(class(was), class(x))) {
      x[is.na(arm)] <- was[is.na(arm)]
    }
    table[[name]] <- x
  }
  if (!asGiven && length(rows$computed) > 0L) {
    given <- atArm(rows, arm, table, asGiven = TRUE)
    for (name in rows$computed) {
      of <- rows$made[[name]]
      table[[name]] <- eval(of$kept, given, of$env)
    }
  }
  table
}

## The table as what is written in 'env' reads it, the treatment with its own class
tableAsGiven <- function(rows, env) {
  table <- visibleIn(rows, env)
  if (rows$treatment %in% names(table)) {
    table[[rows$treatment]] <- rows$z$value
  }
  table
}

## 'expr', which 'env' has the variables of beside the table as 'given' and which was
## 'value', worked out again with the random numbers that 'restoreStart' puts back:
## what it is at the 'other' treatment, and whether it 'changes' with that. Stops for
## one that has a 'label' in a message and reads the treatment of other rows, as
## z - mean(z) does. 'asRows' makes its value one for each row.
atBoth <- function(
  expr,
  value,
  rows,
  given,
  env,
  restoreStart,
  label = NULL,
  asRows = identity
) {
  arm <- rows$z$arm
  restoreAfter <- seedRestorer()
  on.exit(restoreAfter())
  valueAt <- function(arm) {
    restoreStart()
    at <- atArm(rows, arm, given, asGiven = TRUE)
    valueIfAny(quietly(eval(expr, at, env)))
  }
  other <- valueAt(1L - arm)
  ## an 'na.action' can have changed the value, and poly() with its coefficients
  ## kept is not to the last digit what it was
  changes <- !sameColumn(value, other) && !sameColumn(valueAt(arm), other)
  mayRead <- !is.null(label) && (changes || readsTreatment(expr, rows))
  readsOtherRows <- dbartsInternal("readsOtherRows")
  if (mayRead && readsOtherRows(arm, function(arm) asRows(valueAt(arm)))) {
    refuseOtherRows(label, rows$z)
  }
  list(other = other, changes = changes)
}

## 'e' with 'to' in place of each 'from' in it, but not as the name of an element
swapTerm <- function(e, from, to) {
  if (isSameTerm(e, from)) {
    return(to)
  }
  if (!is.call(e) || identical(e[[1L]], quote(`function`))) {
    return(e)
  }
  isElement <- is.symbol(e[[1L]]) && as.character(e[[1L]]) %in% c("$", "@")
  for (i in if (isElement) 2L else seq_along(e)) {
    if (is.language(e[[i]]) && !identical(e[[i]], quote(expr = ))) {
      e[[i]] <- swapTerm(e[[i]], from, to)
    }
  }
  e
}

## What is no confounder

## For each column of 'x', a vector or a matrix, what it is that no confounder can be:
## the treatment, under any coding or labels, a variable that has one value in each of
## its groups, or the response; NA for the others. This goes by the values on the rows
## that are fit.
whyLeftOut <- function(rows, x) {
  labels <- c("0", "1", "FALSE", "TRUE", rows$z$levels)
  y <- as.vector(rows$values$response)[rows$kept]
  isWhat <- function(x) {
    both <- if (length(x) == rows$n) armValues(rows, x)
    x <- as.vector(ordinaryValue(x))[rows$kept]
    if (!is.null(both) && all(as.character(both) %in% labels)) {
      "is the treatment"
    } else if (!is.null(both)) {
      "takes one value in each treatment group"
    } else if (any(x == y, na.rm = TRUE) && sameColumn(x, y)) {
      "is the response"
    } else {
      NA_character_
    }
  }
  if (length(dim(x)) == 2L) {
    vapply(seq_len(ncol(x)), function(j) isWhat(x[, j]), "")
  } else if (is.atomic(x) || isOpaque(x)) {
    isWhat(x)
  }
}

## 'rows' without the columns among the confounders that are the treatment or the
## response: those added in the equation 'argument', and the columns of a matrix that
## is. The linear part has the treatment itself.
withoutLeftOut <- function(rows, argument) {
  equation <- rows$equations[[argument]]
  isLinear <- startsWith(argument, "parametric")
  given <- tableAsGiven(rows, equation$env)
  leftOf <- function(e) {
    operator <- if (is.call(e)) deparse1(e[[1L]]) else ""
    if (operator == "(" || operator %in% c("+", "-") && length(e) == 3L) {
      at <- if (operator == "+") 2:3 else 2L
      parts <- lapply(as.list(e)[at], leftOf)
      isGone <- vapply(parts, is.null, NA)
      if (any(isGone)) {
        return(if (!all(isGone)) parts[[which(!isGone)]])
      }
      e[at] <- parts
      return(e)
    }
    if (!is.language(e) || isFormulaOperator(e)) {
      return(e)
    }
    named <- inColumns(e, rows)
    value <- if (is.symbol(named)) {
      rows$table[[as.character(named)]]
    } else {
      valueIfAny(quietly(eval(named, given, equation$env)))
    }
    isMatrix <- length(dim(value)) == 2L
    isOwn <- isLinear && identical(named, as.name(rows$treatment))
    is <- if (!isOwn) whyLeftOut(rows, value)
    if (is.call(named) && readsTreatment(e, rows)) {
      ## what is computed from the treatment can change with it
      is[is != "is the treatment"] <- NA
    }
    isLeft <- is.na(is)
    if (all(isLeft)) {
      return(e)
    }
    labels <- if (isMatrix) {
      labelsOfColumns(value)
    } else {
      rows$labels[[deparse1(e)]]
    }
    if (is.null(labels)) {
      labels <- paste0("'", c(equation$label, deparse1(e))[1L], "'")
    }
    said <- paste("confounder", labels, is, "and is left out")[!isLeft]
    rows$leftOut <<- union(rows$leftOut, said)
    if (any(isLeft)) {
      names <- colnames(value)
      isNamed <- length(setdiff(names, c(NA, ""))) == ncol(value)
      left <- if (isNamed) names[isLeft] else -which(!isLeft)
      call("[", e, quote(expr = ), left, drop = FALSE)
    }
  }
  expr <- leftOf(equation$expr)
  if (is.null(expr) && !isLinear) {
    warnLeftOut(rows)
    stop("'confounders' variable must be specified", call. = FALSE)
  }
  equation$expr <- if (is.null(expr)) as.name(rows$treatment) else expr
  rows$equations[[argument]] <- equation
  rows
}

warnLeftOut <- function(rows) {
  if (length(rows$leftOut) > 0L) {
    warning(paste(rows$leftOut, collapse = "; "), call. = FALSE)
  }
}

## The groups

## 'rows' with the groups 'value' as a column, and how new rows have theirs: from
## the expression 'written', where the values are not those of the rows alone,
## 'isHeld'
withGroup <- function(rows, written, value, name) {
  isOther <- hasOtherOfName(written$expr, rows, written$env)
  added <- withColumn(rows, value, name)
  rows <- added$rows
  expr <- written$expr
  of <- list(expr = expr, isHeld = TRUE)
  if (is.language(expr)) {
    given <- tableAsGiven(rows, written$env)
    of <- neededAlone(expr, given, written$env)
    of$isHeld <- of$isHeld || isOther
  }
  restoreStart <- seedRestorer()
  of$reads <- is.language(expr) &&
    any(
      names(rows$sets) %in%
        columnsMadeOf(inColumns(expr, rows), given, written$env)
    ) ||
    is.call(expr) &&
      atBoth(expr, value, rows, given, written$env, restoreStart)$changes
  rows$groups[[added$name]] <- of
  list(rows = rows, name = added$name)
}

## 'rows' with a 'model''s group.by as a column. The groups are a predictor where
## use.ranef is FALSE, which has numbers, as the ids of clinics are, as names.
withGroupBy <- function(rows, model) {
  argument <- argumentOf(rows, "group.by", model)
  groups <- rows$values[[argument]]
  if (is.null(groups)) {
    return(rows)
  }
  if (!is.null(armValues(rows, groups))) {
    stop(
      "'group.by' has one group for the treated and one for the untreated, so no ",
      "group has both; for the effect in one of these use estimand = \"att\" or ",
      "\"atc\"",
      call. = FALSE
    )
  }
  use.ranef <- ofModel(rows, "written", "use.ranef", model)
  use.ranef <- eval(use.ranef$expr, use.ranef$env)
  isFixed <- !is.null(use.ranef) && !isTRUE(as.logical(use.ranef))
  written <- rows$written[[argument]]
  ## a term is named without its parentheses
  expr <- written$expr <- unparen(written$expr)
  isColumn <- is.symbol(expr) && as.character(expr) %in% rows$given
  taken <- c(names(rows$table), rows$taken, if (rows$hasData) all.vars(expr))
  ## what is among the terms goes by what was written
  isNamed <- isColumn || isFixed && rows$hasData && is.language(expr)
  name <- if (isColumn && !isFixed) {
    as.character(expr)
  } else if (!isNamed) {
    freeName("g", taken)
  } else {
    deparse1(expr)
  }
  if (isFixed) {
    given <- groups
    groups <- if (is.numeric(given)) factor(given) else given
    terms <- unlist(lapply(rows$equations, function(of) variablesOf(of$expr)))
    others <- c(vapply(terms, deparse1, ""), rows$taken, names(rows$sets))
    isTerm <- name %in% others
    if (!identical(groups, given) && isTerm) {
      name <- deparse1(call("factor", expr))
    } else if (!identical(groups, given) && isColumn) {
      rows$table[[name]] <- groups
    }
  } else if (!isColumn) {
    groups <- factor(groups)
  }
  ## the other model can have it
  isKnown <- function(name) {
    identical(rows$groups[[name]]$expr, expr) &&
      identical(rows$table[[name]], groups)
  }
  known <- Filter(isKnown, if (isNamed) name else names(rows$groups))
  added <- if (length(known) > 0L) {
    list(rows = rows, name = known[1L])
  } else {
    withGroup(rows, written, groups, name)
  }
  rows <- added$rows
  rows$groupOf[[model]] <- list(
    name = added$name,
    isFixed = isFixed,
    argument = argument
  )
  rows
}

## The terms

## 'rows' with the variables of an equation settled by their values. Most stay as
## they are written, for the fits to read. One is made a column of the table, under
## its own text, where
## - its values belong to the rows that are fit, as those of cut(age, 4) do, which
##   goes by all of the ages, or of rates$v, which has no value for any other row,
##   or where it needs what no name in it says, as get("k") does: it is evaluated
##   this once, and 'isHeld';
## - it reads a treatment that the table has in another form than it does.
withSettled <- function(rows, argument) {
  equation <- rows$equations[[argument]]
  if (!equation$isTerms) {
    return(rows)
  }
  env <- equation$env
  equation$shown <- equation$expr
  ## a term that is what group.by is written as is the group's column
  expr <- mapVariables(equation$expr, function(e) {
    group <- if (is.call(e)) rows$groups[[deparse1(e)]]
    if (isTRUE(group$reads)) {
      stop(
        "'",
        deparse1(e),
        "' is 'group.by' and a term as well, and changes with the treatment; ",
        "leave the term out",
        call. = FALSE
      )
    }
    if (is.null(group)) e else as.name(deparse1(e))
  })
  isRead <- function(e) {
    !is.symbol(e) || as.character(e) %not_in% names(rows$table)
  }
  variables <- Filter(isRead, variablesOf(expr))
  names(variables) <- vapply(variables, deparse1, "")
  given <- tableAsGiven(rows, env)
  isOfAction <- names(variables) %in% names(rows$ofAction)
  ofAction <- rows$ofAction[names(variables)[isOfAction]]
  variables <- variables[!isOfAction]
  isGroup <- names(variables) %in% groupVariables(expr)
  roles <- if (startsWith(argument, "parametric")) "effect" else "confounder"
  read <- Map(
    function(e, role) readVariable(e, rows, given, env, role),
    variables,
    ifelse(isGroup, "group", roles)
  )
  if (length(read) > 0L) {
    needs <- newdataVars(lapply(read, `[[`, "kept"), given, env)
    refuseHeldAlone(rows, needs)
    rows <- withNeeds(rows, needs, env)
    given <- tableAsGiven(rows, env)
    read <- lapply(structure(names(read), names = names(read)), function(text) {
      of <- c(read[[text]], neededBy(text, needs))
      isOfTable <- all(needs$columns[[text]] %in% names(rows$table))
      of$isRecast <- of$isRecast || !isOfTable
      ## what get("k") reads is in 'env' alone
      again <- if (!of$isHeld) {
        quietly(valueIfAny(eval(of$kept, given, of$place)))
      }
      isKnown <- all.equal(of$value, again, check.attributes = FALSE)
      of$isHeld <- of$isHeld || !isTRUE(isKnown)
      of
    })
  }
  read <- c(read, ofAction)
  equation$terms <- lapply(read, `[`, c("kept", "place"))
  for (text in names(read)) {
    of <- read[[text]]
    if (of$reads) {
      rows$reads <- union(rows$reads, text)
    }
    if (of$isHeld || of$isRecast) {
      added <- withColumn(rows, of$value, text)
      rows <- added$rows
      rows$made[[added$name]] <- c(of[names(of) != "value"], list(env = env))
      if (of$reads) {
        rows$computed <- union(rows$computed, added$name)
      }
      read[[text]]$name <- added$name
    }
  }
  equation$expr <- mapVariables(expr, function(e) {
    name <- if (isRead(e)) read[[deparse1(e)]]$name
    if (is.null(name)) e else as.name(name)
  })
  rows$equations[[argument]] <- equation
  rows
}

## A variable 'e' of an equation evaluated on the table, which is 'given' with the
## treatment as the caller has it, once with the rows as they are and once with them
## at the other treatment: its 'value', the expression with what it 'kept' of these
## rows, as the center of scale(x), whether it 'reads' the treatment and whether the
## table has that in another form, or it is to be evaluated here alone, 'isRecast', as
## u | v inside a function is, which lme4 takes for a group. Stops for one that reads
## the treatment of other rows, as z - mean(z) does, or that has no value at the other
## one. Its 'role' is a "confounder", an "effect" of the parametric part or a "group",
## as z:id is in (1 | z:id).
readVariable <- function(e, rows, given, env, role) {
  text <- deparse1(e)
  now <- inColumns(e, rows)
  isSwapped <- !identical(now, e)
  restoreStart <- seedRestorer()
  ## a term that says something is made a column, for that to be said once
  said <- FALSE
  value <- withCallingHandlers(
    tryCatch(eval(now, given, env), error = function(c) {
      stop(conditionMessage(c), call. = FALSE)
    }),
    warning = function(c) said <<- TRUE,
    message = function(c) said <<- TRUE
  )
  if (is.function(value) || NROW(value) != rows$n) {
    stop("variable lengths differ (found for '", text, "')", call. = FALSE)
  }
  kept <- keptCall(value, now)
  label <- if (is.call(e)) paste0("'", text, "'")
  at <- atBoth(kept, value, rows, given, env, restoreStart, label)
  reads <- is.call(e) && at$changes
  if (reads) {
    refuseNoValue(text, value, at$other, rows, role)
  } else if (is.call(e) && changesElsewhere(now, rows, given, env)) {
    columns <- names(treatmentColumns(rows))
    column <- c(intersect(columns, all.vars(e)), rev(columns))[1L]
    dbartsInternal("refuseSameAtBoth")(
      as.name(column),
      text,
      column,
      rowsOfValue(value, rows$n, rows$kept)
    )
  }
  isFactor <- is.factor(rows$z$value) && (reads || readsTreatment(e, rows))
  list(
    value = value,
    expr = e,
    kept = kept,
    reads = reads,
    isRecast = said || hasBar(e) || isFactor || reads && isSwapped
  )
}

## The variables of 'expr' that stand after the bar of a group's term, as text
groupVariables <- function(expr) {
  if (isBar(expr)) {
    return(vapply(variablesOf(expr[[3L]]), deparse1, ""))
  }
  parts <- if (isFormulaOperator(expr)) as.list(expr)[-1L]
  as.character(unlist(lapply(parts, groupVariables)))
}

hasBar <- function(e) any(c("|", "||") %in% all.names(e))

## The term 'e' with what its 'value' keeps of the rows that were fit, as the center
## of scale(x), which makepredictcall adds by name, beside one given by place
keptCall <- function(value, e) {
  isScale <- is.call(e) && identical(e[[1L]], quote(scale))
  if (isScale && !is.null(attributes(value))) {
    e <- match.call(scale, e)
  }
  stats::makepredictcall(value, e)
}

## Stops for a term, 'text', that has a value 'now' and none that a fit to the
## 'rows' kept can use at the 'other' treatment: a missing one, or a label that none
## of them has. Trees take one that is a level of the factor, and a varying
## intercept is drawn for a group that no row is in.
refuseNoValue <- function(text, now, other, rows, role) {
  kept <- rows$keptBy[[1L]]
  hasParametric <- any(startsWith(names(rows$equations), "parametric"))
  now <- rowsOfValue(now, NROW(now), kept)
  other <- rowsOfValue(other, NROW(other), kept)
  isLabel <- is.factor(now) || is.character(now)
  isTaken <- is.factor(now) && !hasParametric
  known <- if (isTaken) levels(now) else as.character(now)
  new <- if (isLabel && role != "group") {
    setdiff(as.character(other), c(known, NA))
  }
  hasNone <- function(x) {
    isNone <- if (role == "effect" && is.numeric(x)) !is.finite(x) else is.na(x)
    rowSums(as.matrix(isNone)) > 0L
  }
  ## trees that were fit with missing values take one
  canLack <- role == "confounder" && any(hasNone(now))
  at <- if (!canLack) kept[hasNone(other) & !hasNone(now)]
  if (length(new) + length(at) > 0L) {
    stop(
      "'",
      text,
      "' cannot be worked out at the other treatment: it has ",
      if (length(new) > 0L) {
        paste0(
          "values there that no row of the fit has, '",
          paste(head(new, 5L), collapse = "', '"),
          "'"
        )
      } else {
        paste0(
          "no value there in ",
          listRows(at),
          "; change the data in those rows, or leave them out with subset"
        )
      },
      call. = FALSE
    )
  }
}

## Stops for an offset or a term, 'label' in a message, that reads the treatment of
## other rows. The mean of a factor is that of whether a row is treated.
refuseOtherRows <- function(label, z) {
  arm <- if (is.factor(z$value)) call("==", z$expr, z$levels[2L]) else z$expr
  stop(
    label,
    " cannot be worked out at the other treatment: its value in a row ",
    "depends on the treatment of other rows, as mean(",
    deparse1(arm),
    ") does. Work out before the call what it takes from the other rows, as a ",
    "mean or the breaks of cut(), and write those numbers in it",
    call. = FALSE
  )
}

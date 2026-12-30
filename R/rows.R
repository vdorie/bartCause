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
## - kept: the positions of the rows that are modeled
## - isAlone: TRUE where 'na.action' did not say which rows it returned, so that no
##   variable from outside the data can be matched to them
## - response, treatment: the names of their columns
## - z: the treatment as it was given (armsOf)
## - sets: the values under control and treatment of each variable that changes with
##   the treatment, by name: the treatment, and z where it is z == 1; 'hiddenSets',
##   those of a name that another column has
## - treatmentNames: the variables that the treatment is computed from, and
##   'treatmentParts', those of them that are a part of another, as d$z is, by the
##   names of their columns
## - equations: the confounders and the parametric part, as readEquation has them
## - groups: what each column of groups was written as (withGroup), and 'groupOf',
##   the column of each model and whether it 'isFixed'
## - offsets: those of each model, as readOffset has them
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
    ## the arguments that Recall gives a function are in the call of Recall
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
  rows$treatmentNames <- namesOfTreatment(treatment, rows)
  rows <- withTreatmentParts(rows)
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
    rows <- withSettled(rows, argument)
  }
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
    rows$written[[argument]]$seed <- .GlobalEnv[[".Random.seed"]]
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
  isOther <- vapply(rows$table, Negate(identical), NA, value)
  others <- names(rows$table)[isOther]
  if (!is.null(rows$named[[name]]) && !sameColumn(rows$named[[name]], value)) {
    others <- c(others, name)
  }
  name <- freeName(name, others, suffix)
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
  for (i in seq_along(names)) {
    added <- withColumn(
      rows,
      columns[[i]],
      names[i],
      if (nzchar(suffix)) suffix else "."
    )
    rows <- added$rows
    names[i] <- added$name
  }
  list(rows = rows, expr = sumOf(lapply(names, as.name)))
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
    for (name in rows$treatmentNames) {
      rows$named[[name]] <- get0(name, rows$written$treatment$env)
    }
    for (name in setdiff(all.vars(of$expr), rows$given)) {
      value <- get0(name, of$env)
      isColumn <- is.atomic(value) && NROW(value) == rows$n
      if (isColumn) rows$named[[name]] <- value
    }
  }
  treatment <- rows$written$treatment
  madeOf <- unlist(lapply(
    rows$written[c("response", "treatment")],
    function(of) {
      columnsMadeOf(of$expr, rows$table, of$env)
    }
  ))
  isOwn <- is.symbol(treatment$expr) &&
    as.character(treatment$expr) %in% rows$given
  for (argument in names(equations)) {
    of <- equations[[argument]]
    if (!of$isTerms) {
      isAfter <- hasParametric && startsWith(argument, "confounders")
      suffix <- if (isAfter) "_bart" else ""
      added <- withColumnsOf(rows, of$value, argument, suffix)
      rows <- added$rows
      names <- if (!rows$hasData) rownames(of$value)
      if (!is.null(names) && anyDuplicated(names) == 0L) {
        rownames(rows$table) <- names
      }
      of$label <- if (is.null(dim(of$value))) {
        if (is.language(of$expr)) deparse1(of$expr) else argument
      }
      of$value <- NULL
      of$written <- of$expr <- added$expr
    } else {
      if ("." %in% all.vars(of$expr)) {
        of$expr <- dotWrittenOut(
          of$expr,
          rows$given,
          madeOf,
          if (isOwn) as.character(treatment$expr) else character()
        )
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
## treatment. Anything else is a
## 'value', used as it is given, and so is a matrix that is an element of a list
## given as data, where it can be, 'isList'.
readEquation <- function(written, argument, rows, isList) {
  expr <- written$expr
  env <- written$env
  value <- NULL
  if (is.character(expr)) {
    value <- expr
  } else if (is.symbol(expr) || is.call(expr) && !isFormulaOperator(expr)) {
    isOfColumns <- any(c(".", rows$given) %in% all.vars(withoutElements(expr)))
    isOfLanguage <- any(c("quote", "~") %in% all.names(expr))
    if (!rows$hasData) {
      value <- eval(expr, env)
    } else if (!isOfColumns || isList || isOfLanguage) {
      ## evaluated for whether it is an equation; the fits read its values
      value <- withSeedKept(valueIfAny(eval(expr, rows$table, env)))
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
  isSum <- is.call(unparen(expr)) &&
    identical(unparen(expr)[[1L]], quote(`+`)) &&
    length(unparen(expr)) == 3L
  isWhole <- isList && length(dim(value)) == 2L
  ## what is computed from the treatment has another value at the other one
  isOfTreatment <- is.call(expr) &&
    (any(rows$treatmentNames %in% all.vars(expr)) || hasTreatment(expr, rows))
  isTerms <- is.language(expr) &&
    !isWhole &&
    (rows$hasData ||
      isFormula ||
      isHeld ||
      isSum ||
      isOfTreatment ||
      startsWith(argument, "parametric") && hasBarTerm(expr))
  if (isTerms && !rows$hasData && "." %in% all.vars(expr)) {
    stop("'.' in formula and no 'data' argument", call. = FALSE)
  }
  if (!isTerms && is.null(value)) {
    value <- eval(expr, rows$table, env)
  }
  list(
    expr = expr,
    written = expr,
    env = env,
    isTerms = isTerms,
    value = value
  )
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
    if (!identical(expr[[i]], quote(expr = ))) {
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
  byName <- if (as.character(expr[[1L]]) %in% c("$", "@")) {
    as.character(parts[[2L]])
  } else {
    unlist(Filter(is.character, parts[-1L]))
  }
  value <- valueIfAny(eval(expr, table, env))
  isSame <- function(name) {
    one <- if (is.list(value)) value[[name]] else oneColumn(value)
    identical(as.vector(one), as.vector(table[[name]]))
  }
  c(
    Filter(isSame, intersect(byName, names(table))),
    columnsMadeOf(parts[[1L]], table, env)
  )
}

## An equation with its '.' written out as the columns 'columns' of the data
## but those of 'madeOf', what the response and the treatment are made of. A
## 'treatment' that is a column by itself keeps its place among them where the '.'
## is only added to other terms, where it adds nothing.
dotWrittenOut <- function(expr, columns, madeOf, treatment = character()) {
  isAdded <- function(e) {
    if (!is.call(e) || "." %not_in% all.vars(e)) {
      return(TRUE)
    }
    deparse1(e[[1L]]) %in%
      c("+", "-", "(") &&
      all(vapply(as.list(e)[-1L], isAdded, NA))
  }
  twice <- anyDuplicated(columns)
  if (twice > 0L) {
    stop(
      "duplicated name '",
      columns[twice],
      "' in data frame using '.'",
      call. = FALSE
    )
  }
  leftOut <- if (isAdded(expr)) setdiff(madeOf, treatment) else madeOf
  columns <- setdiff(columns, leftOut)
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
    if (!sameColumn(rows$table[[name]], value)) {
      refuseTwoOfOneName(name)
    }
  } else {
    rows$table[[name]] <- value
    rows$found[[name]] <- value
  }
  rows
}

## The columns of the table that what is written in 'env' has by their names: the
## data's own, and those of a variable from outside where 'env' has the same one
visibleIn <- function(rows, env) {
  isSame <- function(name) {
    name %in%
      rows$given ||
      !is.null(rows$found[[name]]) &&
        identical(get0(name, env), rows$found[[name]])
  }
  rows$table[vapply(names(rows$table), isSame, NA)]
}

## Whether 'expr', written in 'env', has a name that is another variable among the
## columns, so that new rows cannot say which of the two theirs is
hasOtherOfName <- function(expr, rows, env) {
  hidden <- setdiff(names(rows$table), names(tableAsGiven(rows, env)))
  hidden <- setdiff(hidden, names(rows$groups))
  any(c(hidden, names(rows$hiddenSets)) %in% all.vars(expr))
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
    if (
      exists(name, rows$env, inherits = FALSE) &&
        !identical(rows$env[[name]], value)
    ) {
      refuseTwoOfOneName(name)
    }
    rows$env[[name]] <- value
  }
  rows
}

## What the variables of 'formula', a formula or a named list of expressions, need
## of new rows. A function that one names by a string, as sapply(x, "f") does, is
## among them.
newdataVars <- function(formula, data, env = environment(formula)) {
  needs <- quietly(dbartsInternal("newdataVars")(formula, data, env))
  for (name in if (is.list(formula)) unlist(lapply(formula, stringsIn))) {
    f <- get0(name, env, mode = "function")
    isOwn <- is.function(f) && !is.primitive(f) && !isNamespace(environment(f))
    if (isOwn) assign(name, f, needs$env)
  }
  needs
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

## The treatment 'z' on the rows that each model has 'keptBy': its 'value' as it was given, 'arm', 0 or 1
## for each row, NA for one with neither, 'both', the values that these stand for,
## and 'levels', the labels of a factor. Stops where it is not binary; 'expr' is
## what it was written as. One that 'isCoded' has to be 0 and 1.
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

## Whether an 'equation' of 'rows' is a value that no data frame has
isByValue <- function(rows, equation) {
  !equation$isTerms && !(rows$hasData && !rows$isList)
}

## 'rows' with the treatment in a column that has it as 0 and 1, or as FALSE and
## TRUE, under the name it was written with
withTreatment <- function(rows) {
  expr <- rows$written$treatment$expr
  env <- rows$written$treatment$env
  isCoded <- !is.null(rows$written$treatment$column)
  rows$z <- armsOf(rows$values$treatment, rows$keptBy, expr, isCoded)
  arm <- rows$z$arm
  isByValue <- isByValue(rows, rows$equations[[1L]])
  taken <- c(names(rows$table), rows$taken)
  column <- rows$written$treatment$column
  name <- if (is.symbol(expr) && (!isByValue || !is.null(column))) {
    as.character(expr)
  } else if (!is.null(column)) {
    freeName(column, taken)
  } else if (is.call(expr) && (rows$hasData || !isPart(expr))) {
    freeName(make.names(deparse1(expr)), taken)
  } else {
    isIt <- "z" %in% rows$given && sameColumn(rows$table$z, rows$z$value)
    beside <- rows$written[
      names(rows$written) %not_in% c("response", "treatment")
    ]
    named <- lapply(beside, function(of) all.vars(withoutElements(of$expr)))
    others <- setdiff(unlist(named), rows$treatmentNames)
    if (isIt) "z" else freeName("z", c(names(rows$table), others))
  }
  ## z in z == 1 has one value in each arm too, and is known by it
  for (other in rows$treatmentNames) {
    isOfTable <- other %in% c(rows$given, names(rows$treatmentParts))
    x <- if (isOfTable) rows$table[[other]] else get(other, env)
    ## a column of the confounders can have its name and be no such variable
    isOther <- other %in%
      names(rows$table) &&
      !sameColumn(rows$table[[other]], x)
    if (isOther && other %in% rows$taken) {
      refuseTwoOfOneName(other)
    }
    both <- x[rows$kept][match(0:1, arm[rows$kept])]
    isOne <- identical(match(x[rows$kept], both) - 1L, arm[rows$kept])
    if (isOne && isOther) {
      rows$hiddenSets[[other]] <- both
    } else if (isOne) {
      rows$sets[[other]] <- both
      rows$table[[other]] <- x
    } else if (
      !isOther &&
        (isOfTable || other %in% all.vars(withoutElements(expr))) &&
        length(unique(stats::na.omit(x[rows$kept]))) > 1L
    ) {
      rows$treatmentFrom <- c(rows$treatmentFrom, other)
    }
  }
  rows$treatment <- name
  rows$sets[[name]] <- rows$z$both
  isLogical <- is.logical(rows$z$value) && !isByValue
  rows$table[[name]] <- if (isLogical) as.logical(arm) else as.numeric(arm)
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
  } else {
    sets[names(rows$hiddenSets)] <- rows$hiddenSets
    ## a name of the treatment can be another variable where a term was written
    sets <- sets[names(sets) %in% names(table)]
  }
  for (name in names(sets)) {
    x <- sets[[name]][arm + 1L]
    was <- table[[name]]
    if (anyNA(arm) && !is.null(was) && identical(class(was), class(x))) {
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
  sets <- c(rows$sets, rows$hiddenSets)
  for (name in setdiff(names(sets), names(table))) {
    was <- get0(name, rows$written$treatment$env)
    isIt <- name %not_in% rows$treatmentNames || identical(get0(name, env), was)
    if (isIt) {
      isHidden <- name %in% names(rows$hiddenSets)
      table[[name]] <- if (isHidden) was else rows$table[[name]]
    }
  }
  if (rows$treatment %in% names(table)) {
    table[[rows$treatment]] <- rows$z$value
  }
  table
}

## The variables that the treatment 'expr' is or is computed from, those that have
## one value for each of the 'rows', as the X of X[, 3] does not
namesOfTreatment <- function(expr, rows) {
  env <- rows$written$treatment$env
  isOne <- function(name) {
    x <- if (name %in% rows$given) rows$table[[name]] else get0(name, env)
    is.atomic(x) && is.null(dim(x)) && length(x) == rows$n
  }
  Filter(isOne, union(all.vars(expr), columnsMadeOf(expr, rows$table, env)))
}

## 'rows' with a column, of a name of its own, for each part of the caller's data that
## the treatment is computed from, as the d$z of d$z == 1, by which the terms that
## have it are known
withTreatmentParts <- function(rows) {
  env <- rows$written$treatment$env
  partsOf <- function(e) {
    if (is.call(e) && !isPart(e)) {
      inside <- givenArguments(e)
      if (identical(e[[1L]], quote(with)) && length(inside) == 2L) {
        names <- lapply(all.vars(inside[[2L]]), as.name)
        inside <- lapply(names, function(name) call("$", inside[[1L]], name))
      }
      return(do.call(c, lapply(inside, partsOf)))
    }
    value <- if (is.call(e)) valueIfAny(eval(e, rows$table, env))
    isOne <- is.atomic(value) && is.null(dim(value)) && length(value) == rows$n
    isOwn <- length(columnsMadeOf(e, rows$table, env)) > 0L
    if (isOne && !isOwn) list(e)
  }
  expr <- rows$written$treatment$expr
  for (part in if (!isPart(expr)) unique(partsOf(expr))) {
    written <- lapply(rows$written, function(of) all.vars(of$expr))
    name <- make.names(deparse1(part))
    name <- freeName(name, c(names(rows$table), unlist(written)))
    rows$table[[name]] <- eval(part, rows$table, env)
    rows$treatmentParts[[name]] <- part
    rows$treatmentNames <- c(rows$treatmentNames, name)
  }
  rows
}

## 'e' with the columns of the parts that the treatment is computed from, or of
## the 'columns' among them
withPartsNamed <- function(e, rows, columns = names(rows$treatmentParts)) {
  for (name in columns) {
    e <- swapTerm(e, rows$treatmentParts[[name]], as.name(name))
  }
  e
}

## Whether 'e' has a name of the treatment of 'rows' in it, or of what that is
## computed from, by which it can read it: of a variable, or as a string, as
## get("z") has it
mayReadTreatment <- function(e, rows) {
  names <- c(names(rows$sets), rows$treatmentNames)
  any(c(all.vars(e), stringsIn(e)) %in% names)
}

## Whether 'e' has the treatment in it as that was written, as d$z
hasTreatment <- function(e, rows) {
  named <- withPartsNamed(e, rows)
  !identical(swapTerm(named, rows$written$treatment$expr, quote(.)), e)
}

stringsIn <- function(e) {
  if (is.character(e)) {
    e
  } else if (is.call(e)) {
    unlist(lapply(givenArguments(e), stringsIn))
  }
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

## 'e' with the column of the treatment where that is an expression that 'e' has
## in it, as (dose > 5) * x does, and of each part of it that changes with it
withTreatmentNamed <- function(e, rows) {
  if (is.call(rows$z$expr)) {
    e <- swapTerm(e, rows$z$expr, as.name(rows$treatment))
  }
  withPartsNamed(
    e,
    rows,
    intersect(names(rows$treatmentParts), names(rows$sets))
  )
}

## The groups

## 'rows' with the groups 'value' as a column, and how new rows have theirs: from
## the expression 'written', where the values are not those of the rows alone,
## 'isHeld'
withGroup <- function(rows, written, value, name) {
  isKnown <- identical(rows$groups[[name]]$expr, written$expr) &&
    identical(rows$table[[name]], value)
  if (isKnown) {
    return(list(rows = rows, name = name))
  }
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
  of$reads <- is.language(expr) &&
    mayReadTreatment(withTreatmentNamed(expr, rows), rows)
  if (is.call(expr) && !of$reads) {
    valueAt <- function(arm) {
      at <- atArm(rows, arm, given, asGiven = TRUE)
      as.character(valueIfAny(quietly(eval(expr, at, written$env))))
    }
    other <- valueAt(1L - rows$z$arm)
    ## an 'na.action' can have changed the value
    of$reads <- !identical(other, as.character(value)) &&
      !identical(other, valueAt(rows$z$arm))
  }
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
  isSame <- vapply(
    names(rows$groups),
    function(name) {
      identical(rows$groups[[name]]$expr, expr) &&
        identical(rows$table[[name]], groups)
    },
    NA
  )
  if (!isNamed && any(isSame)) {
    name <- names(rows$groups)[isSame][1L]
  }
  added <- withGroup(rows, written, groups, name)
  rows <- added$rows
  rows$groupOf[[model]] <- list(
    name = added$name,
    isFixed = isFixed,
    argument = argument
  )
  rows
}

## 'rows' with a column of the values of a variable of a group's term, (1 | z:id),
## that reads the treatment, and the term with it. The groups are what the rows
## got, which stay theirs at the other treatment.
withGroupOf <- function(rows, bar, env) {
  group <- unparen(bar[[3L]])
  if (!mayReadTreatment(group, rows)) {
    return(list(rows = rows, bar = bar))
  }
  if (identical(group[[1L]], quote(`/`))) {
    outer <- inner <- bar
    outer[[3L]] <- group[[2L]]
    group[[1L]] <- quote(`:`)
    inner[[3L]] <- group
    outer <- withGroupOf(rows, outer, env)
    inner <- withGroupOf(outer$rows, inner, env)
    bars <- call("+", call("(", outer$bar), call("(", inner$bar))
    return(list(rows = inner$rows, bar = bars))
  }
  read <- group
  if (is.call(read) && identical(read[[1L]], quote(`:`))) {
    ## as the fits have it, of variables that need be no factors
    read[[1L]] <- quote(interaction)
    read[c("drop", "sep", "lex.order")] <- list(TRUE, ":", TRUE)
  }
  added <- withGroup(
    rows,
    list(expr = read, env = env),
    eval(read, tableAsGiven(rows, env), env),
    deparse1(group)
  )
  bar[[3L]] <- as.name(added$name)
  list(rows = added$rows, bar = bar)
}

## The terms

## 'rows' with the variables of an equation settled by their values. Most stay as
## they are written, for the fits to read. One is made a column of the table, under
## its own text, where
## - its values belong to the rows that are fit, as those of cut(age, 4) do, which
##   goes by all of the ages, or of rates$v, which has no value for any other row:
##   it is evaluated this once, and 'isHeld';
## - it has the user's function by a string, which the fits do not find;
## - it reads a treatment that the table has in another form than it does.
withSettled <- function(rows, argument) {
  equation <- rows$equations[[argument]]
  if (!equation$isTerms) {
    return(rows)
  }
  env <- equation$env
  mapBars <- function(e) {
    if (isBar(e)) {
      found <- withGroupOf(rows, e, env)
      rows <<- found$rows
      return(found$bar)
    }
    for (i in if (isFormulaOperator(e)) seq_along(e)[-1L]) {
      e[[i]] <- mapBars(e[[i]])
    }
    e
  }
  expr <- mapBars(equation$expr)
  ## a term that is what group.by is written as is the group's column
  expr <- mapVariables(expr, function(e) {
    text <- deparse1(e)
    if (is.call(e) && text %in% names(rows$groups)) as.name(text) else e
  })
  isRead <- function(e) {
    !is.symbol(e) || as.character(e) %not_in% names(rows$table)
  }
  variables <- Filter(isRead, variablesOf(expr))
  names(variables) <- vapply(variables, deparse1, "")
  given <- tableAsGiven(rows, env)
  isAnswered <- names(variables) %in% names(rows$answered)
  read <- lapply(variables[!isAnswered], readVariable, rows, given, env)
  read <- Filter(Negate(is.null), read)
  if (length(read) > 0L) {
    needs <- newdataVars(lapply(read, `[[`, "kept"), given, env)
    refuseHeldAlone(rows, needs)
    rows <- withNeeds(rows, needs, env)
    read <- lapply(structure(names(read), names = names(read)), function(text) {
      of <- c(read[[text]], neededBy(text, needs))
      isOfTable <- all(of$columns %in% names(rows$table))
      byString <- any(stringsIn(of$kept) %in% names(needs$env))
      of$isRecast <- of$isRecast || !isOfTable || byString
      of
    })
  }
  read <- c(read, rows$answered[names(variables)[isAnswered]])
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

## What 'needs', newdataVars's, has of the variable 'name': whether its values are
## of the rows that are fit alone, the columns that it needs of others and the
## 'place' to evaluate it in for these
neededBy <- function(name, needs) {
  list(
    isHeld = name %in% needs$held,
    columns = needs$columns[[name]],
    place = alone(needs$env)
  )
}

## A variable 'e' of an equation evaluated on the table, which is 'given' with the
## treatment as the caller has it, once with the rows as they are and once with them
## at the other treatment: its 'value', the expression with what it 'kept' of these
## rows, as the center of scale(x), whether it 'reads' the treatment and whether the
## table has that in another form, or it is to be evaluated here alone, 'isRecast', as
## u | v inside a function is, which lme4 takes for a group. Stops for one that reads the treatment
## of other rows, as z - mean(z) does, or that has no value at the other one. NULL
## for one that has no value at all, which the fits report.
readVariable <- function(e, rows, given, env) {
  text <- deparse1(e)
  now <- withTreatmentNamed(e, rows)
  isSwapped <- !identical(now, e)
  before <- .GlobalEnv[[".Random.seed"]]
  ## a term that says something is made a column, for that to be said once
  said <- FALSE
  value <- withCallingHandlers(
    tryCatch(eval(now, given, env), error = function(c) NULL),
    warning = function(c) said <<- TRUE,
    message = function(c) said <<- TRUE
  )
  after <- .GlobalEnv[[".Random.seed"]]
  isFactor <- is.factor(rows$z$value) && mayReadTreatment(now, rows)
  if (is.null(value)) {
    asNumber <- if (isFactor) atArm(rows, rows$z$arm, given)
    if (isFactor && !is.null(valueIfAny(eval(now, asNumber, env)))) {
      refuseFactorAsNumber(text, rows$z)
    }
    return(NULL)
  }
  if (is.function(value) || NROW(value) != rows$n) {
    stop("variable lengths differ (found for '", text, "')", call. = FALSE)
  }
  kept <- keptCall(value, now)
  valueAt <- function(arm) {
    restoreSeed(before)
    valueIfAny(quietly(
      eval(kept, atArm(rows, arm, given, asGiven = TRUE), env)
    ))
  }
  arm <- rows$z$arm
  ## poly() with its coefficients kept is not to the last digit what it was
  now <- if (identical(kept, now)) value else valueAt(arm)
  other <- valueAt(1L - arm)
  reads <- is.call(e) && !haveSameValues(now, other)
  if (isFactor && all(is.na(value))) {
    refuseFactorAsNumber(text, rows$z)
  }
  mayRead <- reads || is.call(e) && mayReadTreatment(kept, rows)
  if (mayRead && dbartsInternal("readsOtherRows")(arm, valueAt)) {
    refuseOtherRows(paste0("'", text, "'"), rows$z)
  }
  if (reads) {
    refuseNoValue(text, now, other, rows)
  }
  if (is.call(e) && !reads) {
    dbartsInternal("refuseSameAtBoth")(
      e,
      text,
      names(rows$sets),
      rowsOfValue(value, rows$n, rows$kept)
    )
  }
  restoreSeed(after)
  list(
    value = value,
    expr = e,
    kept = kept,
    reads = reads,
    isRecast = said || hasBar(e) || isFactor || reads && isSwapped
  )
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

## Stops for a term, written as 'text', that reads a treatment that is a factor as a
## number
refuseFactorAsNumber <- function(text, z) {
  stop(
    "'",
    text,
    "' has no value: the treatment '",
    deparse1(z$expr),
    "' is a factor, which is not a number; write ",
    deparse1(call("==", z$expr, z$levels[2L])),
    " for 1 if treated and 0 if not",
    call. = FALSE
  )
}

## Stops for a term, 'text', that has a value 'now' and none that a fit to the
## 'rows' kept can use at the 'other' treatment: a missing one, or a label that none
## of them has. Trees take one that is a level of the factor.
refuseNoValue <- function(text, now, other, rows) {
  kept <- rows$keptBy[[1L]]
  hasParametric <- any(startsWith(names(rows$equations), "parametric"))
  now <- rowsOfValue(now, NROW(now), kept)
  other <- rowsOfValue(other, NROW(other), kept)
  isLabel <- is.factor(now) || is.character(now)
  isTaken <- is.factor(now) && !hasParametric
  known <- if (isTaken) levels(now) else as.character(now)
  new <- if (isLabel) setdiff(as.character(other), c(known, NA))
  at <- if (!anyNA(now)) kept[rowSums(is.na(as.matrix(other))) > 0L]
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
## other rows. The treatment has a center as a number: that of a factor is of
## whether a row is treated.
refuseOtherRows <- function(label, z) {
  centered <- z$expr
  if (is.factor(z$value)) {
    centered <- call("==", centered, z$levels[2L])
  }
  minus <- if (is.call(centered)) call("(", centered) else centered
  stop(
    label,
    " cannot be worked out at the other treatment: its value in a row ",
    "depends on the treatment of other rows, as mean(",
    deparse1(centered),
    ") does. Work the center out before the fit and write ",
    deparse1(call("-", minus, quote(m))),
    call. = FALSE
  )
}

## Whether 'a' and 'b' have the same values in the same shape, whatever the names
haveSameValues <- function(a, b) {
  identical(a, b) ||
    is.atomic(a) &&
      is.atomic(b) &&
      identical(dim(a), dim(b)) &&
      identical(as.vector(a), as.vector(b))
}

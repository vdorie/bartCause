## An 'na.action' given to bartc or bcf does what one given to dbarts's bart or
## to lm does, for the whole analysis: it is applied once, before anything is
## fit, to every variable the analysis uses on the rows of 'subset', and each
## model and average reads the values and the rows it returns. Only one written
## in the call counts, never R's option of that name.

## The function that 'expr', an 'na.action' as written, gives, or NULL where it
## returns the data as it is: for NULL, na.pass and na.fail, which
## withoutNaAction reads.
naActionToApply <- function(expr, env) {
  action <- eval(expr, env)
  if (is.null(action)) {
    return(NULL)
  }
  if (is.character(action) && length(action) == 1L && !is.na(action)) {
    name <- action
    action <- tryCatch(
      get(name, envir = env, mode = "function"),
      error = function(e) {
        stop(
          "'na.action' is \"",
          name,
          "\", and there is no function of that name",
          call. = FALSE
        )
      }
    )
  }
  if (!is.function(action)) {
    stop(
      "'na.action' must be a function, the name of one, or NULL",
      call. = FALSE
    )
  }
  if (identical(action, stats::na.fail) || identical(action, stats::na.pass)) {
    return(NULL)
  }
  action
}

## The variables of a model, 'exprs' named by their labels for a message, each
## once, as the columns of the data frame that an 'na.action' reads: each an expression, its
## label and its name there, which is that of a model frame. A value goes by the
## argument it was given as, which is its label.
modelColumns <- function(exprs) {
  exprs <- exprs[!duplicated(exprs)]
  unname(Map(
    function(expr, label) {
      name <- if (is.language(expr)) {
        paste(as.character(as.expression(expr)), collapse = " ")
      } else {
        gsub("'", "", label, fixed = TRUE)
      }
      list(expr = expr, label = label, name = name)
    },
    exprs,
    names(exprs)
  ))
}

## The columns of an argument that is no variable of a model, as weights are:
## one named "(weights)" whatever it reads, or one for each part of the list( )
## of a hurdle fit's offsets. 'path' says where the call has it.
argumentColumns <- function(expr, argument, path = argument) {
  if (is.null(expr)) {
    return(list())
  }
  if (isListCall(expr)) {
    parts <- as.list(expr)[-1L]
    return(unlist(
      Map(
        function(part, name) {
          argumentColumns(part, paste0(argument, ".", name), c(path, name))
        },
        unname(parts),
        names(parts)
      ),
      recursive = FALSE
    ))
  }
  list(list(
    expr = expr,
    label = paste0("'", argument, "'"),
    name = paste0("(", argument, ")"),
    path = path
  ))
}

## Whether a value is read as columns of its own: a data frame, a list or a
## matrix is, and one of a class, as poly(x, 2) has, is one variable
holdsColumns <- function(value) {
  is.data.frame(value) ||
    (is.list(value) && !is.object(value)) ||
    (is.atomic(value) && !is.object(value) && length(dim(value)) == 2L)
}

## The columns of 'value' with one value for each of 'n' rows, named for 'name',
## or by their own names alone where 'bare'
columnsOf <- function(value, n, name, bare) {
  isObject <- is.list(value) && is.object(value) && !is.data.frame(value)
  if (is.function(value) || isObject || NROW(value) != n && !is.list(value)) {
    ## a list that has a class, as a fitted model, is no list of columns
    return(list())
  }
  if (!holdsColumns(value)) {
    if (!is.atomic(value)) {
      value <- whereMissing(value)
    }
    return(structure(list(value), names = name))
  }
  columns <- if (is.list(value)) {
    as.list(value)
  } else {
    lapply(seq_len(ncol(value)), function(j) as.vector(value[, j]))
  }
  labels <- if (is.list(value)) names(value) else colnames(value)
  names(columns) <- if (is.null(labels)) {
    paste0(name, seq_along(columns))
  } else if (bare) {
    labels
  } else {
    paste(name, labels, sep = ".")
  }
  Filter(function(column) is.atomic(column) && NROW(column) == n, columns)
}

## 'value' with 'f' of each object in it that is no vector and no function, as a
## sparse matrix or a sparse column of a data frame is
mapObjects <- function(value, f) {
  if (is.list(value) && (is.data.frame(value) || !is.object(value))) {
    isObject <- vapply(value, isOpaque, NA) & !vapply(value, is.list, NA)
    value[isObject] <- lapply(value[isObject], f)
    value
  } else if (!is.list(value) && isOpaque(value)) {
    f(value)
  } else {
    value
  }
}

## 0 for each row of the object 'x', and NA where one of its values is missing.
## Of a sparse one the values stored are read, so that it is never copied whole.
whereMissing <- function(x) {
  n <- NROW(x)
  rows <- if (methods::is(x, "sparseFactor")) {
    x@i[is.na(x@values)]
  } else if (methods::is(x, "sparseVector")) {
    if (.hasSlot(x, "x")) x@i[is.na(x@x)]
  } else if (methods::is(x, "sparseMatrix")) {
    x <- methods::as(methods::as(x, "CsparseMatrix"), "generalMatrix")
    if (.hasSlot(x, "x")) x@i[is.na(x@x)] + 1L
  } else {
    which(rowSums(is.na(as.matrix(x))) > 0)
  }
  replace(numeric(n), rows, NA_real_)
}

## A vector or matrix of the Matrix package, or a sparse factor, as the ordinary
## one; anything else as it is
ordinaryValue <- function(x) {
  if (methods::is(x, "sparseFactor")) {
    factor(as.character(x), levels = x@levels)
  } else if (methods::is(x, "Matrix")) {
    as.matrix(x)
  } else if (methods::is(x, "sparseVector")) {
    as.vector(x)
  } else {
    x
  }
}

## 'value', the ordinary form of 'was' with what an 'na.action' returned in it,
## with each part that was sparse stored so again where it still can be and that
## takes less memory. The fits read the rows 'left' alone, and any other is 0.
sparseAgain <- function(value, was, left) {
  if (is.list(was)) {
    if (is.list(value)) {
      isSparse <- vapply(was, isOpaque, NA)
      value[isSparse] <- Map(
        sparseAgain,
        value[isSparse],
        was[isSparse],
        list(left)
      )
    }
    return(value)
  }
  if (methods::is(was, "sparseFactor")) {
    canBe <- identical(oldClass(value), "factor") &&
      !anyNA(levels(value)) &&
      was@reference %in% levels(value)
    return(
      if (canBe) {
        dbarts::sparseFactor(value, reference = was@reference)
      } else {
        value
      }
    )
  }
  isMatrix <- methods::is(was, "sparseMatrix")
  if (
    !isMatrix &&
      !methods::is(was, "sparseVector") ||
      is.object(value) ||
      !is.numeric(value) && !is.logical(value) ||
      isMatrix != is.matrix(value)
  ) {
    return(value)
  }
  others <- seq_len(NROW(value)) %not_in% left
  if (isMatrix) {
    value[others, ] <- 0
  } else {
    value[others] <- 0
  }
  stored <- sum(is.na(value) | value != 0)
  if (stored > max(length(was@i), length(value) / 5)) {
    value
  } else {
    methods::as(value, if (isMatrix) "CsparseMatrix" else "sparseVector")
  }
}

## 'value' with its columns, as columnsOf gives them, replaced by 'columns'
withColumns <- function(value, columns, label) {
  if (!holdsColumns(value)) {
    if (!is.atomic(value)) {
      stop(
        "'na.action' can leave out rows of ",
        label,
        " but not change its values, as it is of class \"",
        class(value)[1L],
        "\"",
        call. = FALSE
      )
    }
    return(columns[[1L]])
  }
  if (is.list(value)) {
    n <- NROW(columns[[1L]])
    isColumn <- vapply(value, function(x) is.atomic(x) && NROW(x) == n, NA)
    value[isColumn] <- columns
    return(value)
  }
  isEntries <- function(x) (is.numeric(x) || is.logical(x)) && is.null(dim(x))
  if (all(vapply(columns, isEntries, NA))) {
    value[] <- unlist(columns, use.names = FALSE)
    return(value)
  }
  names(columns) <- colnames(value)
  attr(columns, "row.names") <- .set_row_names(nrow(value))
  class(columns) <- "data.frame"
  columns
}

## The rows 'at' of a column or of a matrix that is one
rowsOfColumn <- function(x, at) {
  if (is.null(dim(x))) x[at] else x[at, , drop = FALSE]
}

## Whether 'after' has the values of 'before', in the same class and levels
sameColumn <- function(before, after) {
  identical(as.vector(before), as.vector(after)) &&
    identical(class(before), class(after)) &&
    identical(levels(before), levels(after))
}

## What 'action' returns for 'columns', a named list with the outcome first, of
## the rows 'rowNames'. It is called once: those columns, in the order given;
## 'names', its rows' names, NULL where they are only numbered; 'at', the
## positions of its rows, by those names, or all in place where no value that was
## there has changed, else NULL; 'omitted', its own record of the rows it left
## out, or one made from the names; and 'isChanged', whether each column has
## other values than those rows had, or nothing tells the rows.
applyNaAction <- function(action, columns, rowNames) {
  n <- NROW(columns[[1L]])
  frame <- structure(
    columns,
    names = make.unique(names(columns)),
    ## as text, also where they are numbers, to be told apart from those of rows
    ## that a function numbers anew
    row.names = make.unique(as.character(rowNames)),
    class = "data.frame"
  )
  ## an action can read which column is the outcome, as na.keepPredictors does
  attr(frame, "terms") <- stats::terms(outcome ~ 1)
  ## as lm calls it, where a function sees none of the variables here
  kept <- eval(as.call(list(action, frame)), globalenv())
  refuse <- function(...) stop("'na.action' must return ", ..., call. = FALSE)
  if (!is.data.frame(kept)) {
    refuse(
      "a data frame, but it returned an object of class \"",
      class(kept)[1L],
      "\""
    )
  }
  if (!setequal(names(kept), names(frame))) {
    listed <- function(what, names) {
      if (length(names) > 0L) {
        paste0(what, " '", paste0(names, collapse = "', '"), "'")
      }
    }
    did <- c(
      listed("left out", setdiff(names(frame), names(kept))),
      listed("added", setdiff(names(kept), names(frame)))
    )
    refuse("the columns it is given, but it ", paste(did, collapse = " and "))
  }

  count <- nrow(kept)
  returned <- lapply(names(frame), function(name) kept[[name]])
  names <- attr(kept, "row.names")
  if (!is.character(names)) {
    names <- NULL
  }
  at <- match(names, row.names(frame))
  isNamed <- length(at) == count && !anyNA(at) && !anyDuplicated(at)
  if (!isNamed) {
    isFilled <- function(before, after) {
      before <- as.character(before)
      after <- as.character(after)
      length(before) == length(after) &&
        isTRUE(all(is.na(before) | before == after))
    }
    inPlace <- count == n && all(mapply(isFilled, columns, returned))
    at <- if (inPlace) seq_len(n)
  }
  record <- attr(kept, "na.action")
  ## na.exclude's, by which nothing can be padded once other rows went too
  isStale <- inherits(record, "exclude") &&
    any(record > count + length(record))
  if (isNamed && count < n && (is.null(record) || isStale)) {
    record <- structure(
      seq_len(n)[!seq_len(n) %in% at],
      names = row.names(frame)[!seq_len(n) %in% at],
      class = if (isStale) "exclude" else "omit"
    )
  } else if (isStale) {
    class(record) <- "omit"
  }
  before <- lapply(columns, rowsOfColumn, if (is.null(at)) 0L else at)
  list(
    columns = returned,
    names = names,
    at = at,
    omitted = record,
    isChanged = is.null(at) | !mapply(sameColumn, before, returned)
  )
}

## Warns where an 'na.action' gave a value to a row that was missing its
## treatment: 'before' and 'after' are the treatment on the rows it returned.
warnTreatmentFilledIn <- function(before, after, treatment) {
  filled <- sum(is.na(before) & !is.na(after))
  if (filled > 0L) {
    warning(
      "'na.action' filled in ",
      variableLabel(treatment, "treatment"),
      ", the treatment, for ",
      filled,
      if (filled == 1L) " row" else " rows",
      "; the effects are estimated as if those treatments had been observed",
      call. = FALSE
    )
  }
}

## Stops where an 'na.action' left no row of the 'columns' it was given, which go
## by 'labels', or rows of one treatment alone: 'z' is the treatment as given
## and 'after' as returned.
refuseRowsLeft <- function(columns, labels, z, after, treatment) {
  values <- unique(as.character(z[!is.na(z)]))
  left <- unique(as.character(after))
  oneGroup <- length(after) < length(z) &&
    length(values) > 1L &&
    length(left) == 1L &&
    !is.na(left)
  if (length(after) > 0L && !oneGroup) {
    return(invisible(NULL))
  }
  isMissing <- lapply(columns, function(column) {
    rowSums(is.na(as.matrix(column))) > 0
  })
  missing <- vapply(
    split(isMissing, factor(labels, unique(labels))),
    function(columns) sum(Reduce(`|`, columns)),
    0L
  )
  missing <- missing[missing > 0L]
  stop(
    "'na.action' leaves ",
    if (length(after) == 0L) {
      "out every row"
    } else {
      paste0(
        "only rows where ",
        variableLabel(treatment, "treatment"),
        " is ",
        left,
        ", and an effect needs both treatment groups"
      )
    },
    if (length(missing) > 0L) paste0(": ", missingCountsText(missing)),
    call. = FALSE
  )
}

## The rows 'at' of 'value', of its elements where it is a list, where it has
## one for each of 'n' rows; anything else as it is
rowsOfValue <- function(value, n, at) {
  if (is.data.frame(value) && anyNA(at)) {
    ## a sparse column has no row that is unknown
    value <- mapObjects(value, function(x) rep_len(NA_real_, NROW(x)))
  }
  if (is.data.frame(value) || !is.list(value) || is.object(value)) {
    if (is.function(value) || is.language(value) || NROW(value) != n) {
      return(value)
    }
    if (is.null(dim(value))) {
      return(value[at])
    }
    rows <- value[at, , drop = FALSE]
    if (is.atomic(value)) {
      ## as poly(x, 2) has one, by which it is one variable
      oldClass(rows) <- oldClass(value)
    }
    return(rows)
  }
  value[] <- lapply(value, rowsOfValue, n, at)
  value
}

## Whether 'value' is, or has, an object that is no vector, as a sparse one is
isOpaque <- function(value) {
  if (is.list(value)) {
    return(any(vapply(value, isOpaque, NA)))
  }
  isS4(value) && !is.function(value)
}

## Whether a 'variable' of the analysis is written with the 'treatment', so that
## it is needed at both, as an offset is, the treatment itself too, and what is
## observed is not
isOfTreatment <- function(variable, treatment) {
  !isTRUE(variable$isObserved) &&
    (!is.null(variable$path) || !identical(variable$expr, treatment)) &&
    readsTerm(variable$expr, treatment)
}

## Whether 'expr' takes a part out of an object, as d$x does
isPart <- function(expr) {
  is.call(expr) &&
    is.symbol(expr[[1L]]) &&
    as.character(expr[[1L]]) %in% c("$", "@", "[[", "[")
}

## The variables that the 'arguments' (argumentColumns) and the confounders
## written with the 'treatment' read beside it, for their value at the treatment
## a row did not get: d$x is one, and log(x) reads x.
variablesOfOffsets <- function(arguments, treatment) {
  read <- function(expr) {
    if (identical(expr, treatment)) {
      return(NULL)
    }
    if (is.symbol(expr) || isPart(expr) && !readsTerm(expr, treatment)) {
      return(list(expr))
    }
    if (is.call(expr) && !identical(expr[[1L]], quote(`function`))) {
      do.call(c, lapply(givenArguments(expr), read))
    }
  }
  isWith <- vapply(arguments, isOfTreatment, NA, treatment)
  exprs <- lapply(arguments[isWith], `[[`, "expr")
  exprs <- as.list(do.call(c, lapply(exprs, read)))
  modelColumns(structure(
    exprs,
    names = vapply(exprs, variableLabel, "", "offset")
  ))
}

## Stops where something an 'na.action' was not given has to be put on the rows
## it returned, and nothing tells them.
stopRowsUnknown <- function() {
  stop(
    "cannot tell which rows 'na.action' returned; it should keep the row ",
    "names and not repeat rows",
    call. = FALSE
  )
}

## The 'call' and the 'env' to read it in, with the 'variables' of an analysis
## (modelColumns and argumentColumns, the outcome first) put through 'action' on
## the rows that 'subset' keeps. 'subset' is then the positions of the rows it
## returned, in their order, and a variable it changed has its new values there
## (withChangedVariables), so that what it did not change is read as na.omit has
## it, on every row of the data. A function of the user's is not shown a variable
## written with the treatment, which is needed at both, but what that reads, and
## it is computed from what is returned. Where nothing tells the rows, or one so
## written reads a variable that changed, the analysis is of the rows returned
## alone, without 'subset'. 'scores', where given, has one value or row for each
## row that 'subset' keeps.
##
## Also 'omitted', the record of the rows left out that base R's model frames
## keep, 'excluded', their treatment, and 'count', the number of rows returned,
## with 'at', their positions among those that 'subset' keeps, NULL where nothing
## tells; each NULL where no variable could be read.
callAfterNaAction <- function(
  action,
  call,
  env,
  variables,
  rowNames = NULL,
  scores = NULL
) {
  result <- list(call = call, env = env)
  data <- if (!is.null(call[["data"]])) {
    tryCatch(eval(call[["data"]], env), error = function(e) NULL)
  }
  read <- evalAhead(quote(treatmentAndRows(call, env)), NULL, environment())
  n <- read$n
  rows <- read$rows
  ## what the fits find wrong with these is theirs to report
  if (is.null(read) || length(read$z) != n || length(rows) == 0L) {
    return(result)
  }
  treatment <- call[["treatment"]]
  if (is.data.frame(data)) {
    rowNames <- rownames(data)
  }
  if (is.null(rowNames)) {
    rowNames <- as.character(seq_len(n))
  }

  isOwn <- !any(vapply(
    list(stats::na.omit, stats::na.exclude, dbarts::na.keepPredictors),
    identical,
    NA,
    action
  ))
  computed <- list()
  if (isOwn) {
    ofTreatment <- vapply(variables, isOfTreatment, NA, treatment)
    computed <- variables[ofTreatment]
    variables <- c(
      variables[!ofTreatment],
      variablesOfOffsets(computed, treatment)
    )
    ## each once, beside an argument that is the same variable
    isArgument <- !vapply(lapply(variables, `[[`, "path"), is.null, NA)
    exprs <- lapply(variables, `[[`, "expr")
    isFirst <- isArgument
    isFirst[!isArgument] <- !duplicated(exprs[!isArgument])
    variables <- variables[isFirst]
  }
  values <- lapply(variables, function(variable) {
    tryCatch(evalAhead(variable$expr, data, env), error = function(e) NULL)
  })
  if (!is.null(scores)) {
    values <- c(values, list(rowsOfColumn(scores, match(seq_len(n), rows))))
    variables <- c(
      variables,
      list(list(label = "'method.trt'", name = "(method.trt)"))
    )
  }
  shown <- lapply(
    values,
    mapObjects,
    if (isOwn) ordinaryValue else whereMissing
  )
  ofVariables <- Map(
    function(value, variable) {
      columnsOf(value, n, variable$name, !is.data.frame(data))
    },
    shown,
    variables
  )
  if (length(ofVariables[[1L]]) == 0L) {
    return(result)
  }
  given <- lapply(
    unlist(unname(ofVariables), recursive = FALSE),
    rowsOfColumn,
    rows
  )
  answer <- applyNaAction(action, given, rowNames[rows])
  at <- answer$at
  of <- rep.int(seq_along(variables), lengths(ofVariables))

  isTreatment <- vapply(
    variables,
    function(variable) identical(variable$expr, treatment),
    NA
  )
  z <- read$z[rows]
  newZ <- answer$columns[[match(which(isTreatment)[1L], of)]]
  warnTreatmentFilledIn(z[at], newZ, treatment)
  refuseRowsLeft(
    given,
    vapply(variables, `[[`, "", "label")[of],
    z,
    newZ,
    treatment
  )
  result$at <- at
  result$count <- length(newZ)
  if (!is.null(answer$omitted)) {
    result$omitted <- answer$omitted
    result$excluded <- z[answer$omitted]
  }

  exprs <- lapply(variables, `[[`, "expr")
  isChanged <- seq_along(variables) %in% of[answer$isChanged]
  readsChanged <- vapply(
    computed,
    function(variable) {
      any(vapply(exprs[isChanged], readsTerm, NA, expr = variable$expr))
    },
    NA
  )
  left <- rows[at]
  ## copies of a row that 'subset' made can have been told apart
  isApart <- anyDuplicated(left) > 0L &&
    !all(vapply(
      answer$columns,
      function(x) {
        sameColumn(rowsOfColumn(x, match(left, left)), x)
      },
      NA
    ))
  if (is.null(at) || any(readsChanged) || isApart) {
    if (is.null(at) && any(vapply(shown, isOpaque, NA))) {
      stopRowsUnknown()
    }
    result$call$subset <- NULL
    from <- if (is.null(at)) rep_len(NA_integer_, result$count) else rows[at]
    left <- seq_along(from)
    names <- answer$names
  } else {
    from <- seq_len(n)
    names <- rowNames
    if (
      !identical(at, seq_along(rows)) ||
        any(isChanged) && !is.null(call[["subset"]])
    ) {
      name <- uniqueName("completeRows", call, env)
      result$env <- new.env(parent = env)
      result$env[[name]] <- left
      result$call[["subset"]] <- as.symbol(name)
    }
    if (!any(isChanged)) {
      return(result)
    }
  }
  newValues <- lapply(seq_along(values), function(i) {
    if (!isChanged[i]) {
      return(rowsOfValue(values[[i]], n, from))
    }
    ## the other rows of the data are read by no fit
    columns <- lapply(
      answer$columns[of == i],
      rowsOfColumn,
      match(seq_along(from), left)
    )
    value <- rowsOfValue(shown[[i]], n, from)
    value <- withColumns(value, columns, variables[[i]]$label)
    if (is.null(at) && is.matrix(value) && !is.null(rownames(value))) {
      rownames(value) <- names
    }
    if (isOpaque(values[[i]])) sparseAgain(value, values[[i]], left) else value
  })
  if (!is.null(scores)) {
    result$scores <- rowsOfColumn(newValues[[length(values)]], left)
  }
  isVariable <- seq_len(length(values) - !is.null(scores))
  withChangedVariables(
    result,
    data,
    variables[isVariable],
    values[isVariable],
    newValues[isVariable],
    n,
    from,
    names,
    computed
  )
}

## The 'result' of callAfterNaAction with the data and what the call names cut to
## the rows 'from' of their 'n', NA where nothing tells, which are named 'names',
## and with each of 'variables' that then has another value than its element of
## 'newValues' given that one: under its own name, in the data or a child of the
## environment, where it is a variable, while an expression or an argument is
## made a variable, which the call names instead; 'columns' are those that are the
## data's, for which a '.' does not stand. 'read' has the expression that reads
## each of those on new rows. 'values' are those before. 'computed' are the
## variables written with the treatment, each read as its expression.
withChangedVariables <- function(
  result,
  data,
  variables,
  values,
  newValues,
  n,
  from,
  names,
  computed
) {
  call <- result$call
  treatment <- call[["treatment"]]
  exprs <- lapply(variables, `[[`, "expr")
  isArgument <- !vapply(lapply(variables, `[[`, "path"), is.null, NA)
  isTreatment <- !isArgument & vapply(exprs, isSameTerm, NA, treatment)

  env <- new.env(parent = result$env)
  ofComputed <- lapply(computed, `[[`, "expr")
  read <- unlist(lapply(c(list(call), exprs, ofComputed), all.vars))
  tables <- if (is.data.frame(data)) {
    roles <- lapply(c(exprs, ofComputed), variableRoles, data, result$env)
    setdiff(
      unlist(lapply(roles, `[[`, "tables")),
      unlist(lapply(roles, `[[`, "beside"))
    )
  }
  ## also what an 'na.action' was not shown, as a variable that only a function
  ## written out in an offset reads
  for (name in if (!anyNA(from)) setdiff(read, names(data))) {
    value <- get0(name, result$env)
    if (!is.null(value)) {
      ## a table that the data index has no rows of the data's
      env[[name]] <- if (name %in% tables) {
        value
      } else {
        rowsOfValue(value, n, from)
      }
    }
  }
  newData <- rowsOfValue(data, n, from)
  if (is.data.frame(data)) {
    attr(newData, "row.names") <- if (is.null(names)) {
      .set_row_names(length(from))
    } else {
      names
    }
  }
  taken <- c(names(data), read)
  bind <- function(name, value, inData = FALSE) {
    if (isDotsElement(as.symbol(name))) {
      name <- ".variable"
    }
    while (name %in% taken) {
      name <- paste0(name, "_")
    }
    taken <<- c(taken, name)
    if (inData) {
      newData[[name]] <<- value
    } else {
      env[[name]] <- value
    }
    name
  }
  swaps <- read <- list()
  ## the variables go first, then the treatment and last the arguments, since
  ## what reads any of them names it as it then is
  isSymbol <- vapply(exprs, is.symbol, NA) & !isArgument
  for (i in order(!isSymbol, !isTreatment, isArgument)) {
    expr <- exprs[[i]]
    value <- newValues[[i]]
    now <- swapTerms(expr, swaps)
    is <- tryCatch(evalAhead(now, newData, env), error = function(e) NULL)
    if (isArgument[i]) {
      call[[variables[[i]]$path]] <- now
    }
    ## one number for every row is that of the data as they then are
    if (NROW(value) != length(from) || identical(is, value)) {
      next
    }
    if (isSymbol[i] && !isDotsElement(expr)) {
      name <- as.character(expr)
      if (name %in% names(data)) {
        newData[[name]] <- value
      } else {
        env[[name]] <- value
      }
      next
    }
    name <- variables[[i]]$name
    if (isTreatment[i] && is.call(expr)) {
      ## the fits without a data frame name a treatment for its expression
      attr(value, "written") <- expr
      name <- make.names(paste0(deparse(expr), collapse = ""))
    }
    ## predict reads a variable of a fit on new rows where it is a column
    inData <- is.data.frame(data) && !isArgument[i] && !isTreatment[i]
    name <- bind(name, value, inData)
    if (inData) {
      result$columns <- c(result$columns, name)
    }
    to <- as.symbol(name)
    if (
      !isTreatment[i] &&
        is.language(expr) &&
        !(is.data.frame(data) &&
          holdsRows(expr, newData, env, length(from)))
    ) {
      read[[name]] <- stats::makepredictcall(values[[i]], expr)
    }
    if (isArgument[i]) {
      call[[variables[[i]]$path]] <- to
    } else {
      swaps[[length(swaps) + 1L]] <- list(from = expr, to = to)
    }
  }
  ## what is written with the treatment is computed from the variables returned:
  ## its log(x) is that of the new x, though a model has a column log(x) too
  isRead <- vapply(
    swaps,
    function(swap) {
      identical(swap$from, treatment) ||
        isPart(swap$from) ||
        is.symbol(swap$from)
    },
    NA
  )
  ofParts <- swaps[isRead]
  for (variable in computed) {
    now <- swapTerms(variable$expr, ofParts)
    if (!identical(from, seq_len(n))) {
      refuseRowsBeside(now, variable$label, newData, env, n, anyNA(from))
    }
    if (!is.null(variable$path)) {
      call[[variable$path]] <- now
    } else if (!identical(now, swapTerms(variable$expr, swaps))) {
      swaps <- c(list(list(from = variable$expr, to = now)), swaps)
    }
  }
  if (!is.null(data)) {
    call[["data"]] <- as.symbol(bind("data", newData))
  }

  swapIn <- function(given) {
    equations <- c("formula", "confounders", "parametric")
    columns <- c("response", "treatment", "group.by")
    for (name in intersect(names(given), c(equations, columns))) {
      expr <- given[[name]]
      if (name %in% equations) {
        expr <- equationAhead(expr, newData, env)
      }
      given[name] <- list(swapTerms(expr, swaps))
    }
    given
  }
  call <- swapIn(call)
  for (argName in c("args.rsp", "args.trt")) {
    if (isListCall(call[[argName]])) {
      call[[argName]] <- swapIn(call[[argName]])
    }
  }
  result$call <- call
  result$env <- env
  if (length(read) > 0L) {
    result$read <- structure(read, .Environment = result$env)
  }
  result$isChanged <- TRUE
  result
}

## Stops where 'expr', called 'label', which is computed on the rows an 'na.action'
## returned, reads a variable of the caller's with a value for each of the 'n'
## rows of the data that could not be put on them: neither in 'data' nor in 'env'
## itself, as one that only a function called in it reads, or, where the rows are
## 'unknown', any that the 'na.action' was not shown.
refuseRowsBeside <- function(expr, label, data, env, n, unknown) {
  hasRows <- function(value) {
    if (is.list(value) && !is.data.frame(value)) {
      any(vapply(value, hasRows, NA))
    } else {
      (is.data.frame(value) || is.atomic(value) || isOpaque(value)) &&
        NROW(value) == n
    }
  }
  look <- function(expr, env, known) {
    mapTerms(
      expr,
      function(e, hidden, mode) {
        name <- if (is.symbol(e)) as.character(e) else ""
        if (name %in% c("", known, hidden)) {
          return(NULL)
        }
        value <- get0(name, env, mode = mode)
        if (is.function(value)) {
          of <- environment(value)
          isOfPackage <- is.primitive(value) ||
            isNamespace(of) ||
            !identical(of, emptyenv()) && isNamespace(parent.env(of))
          if (!isOfPackage) {
            look(body(value), of, c(known, name, names(formals(value))))
          }
        } else if (hasRows(value)) {
          if (unknown) {
            stopRowsUnknown()
          }
          stop(
            label,
            " uses '",
            name,
            "', which cannot be put on the rows that 'na.action' returned; ",
            "write ",
            label,
            " with columns of the data alone",
            call. = FALSE
          )
        }
        NULL
      },
      namesOf = function(e) names(withSeedKept(eval(e, as.list(data), env)))
    )
  }
  look(expr, env, c(names(data), ls(env, all.names = TRUE)))
  invisible(NULL)
}

## 'e' with each expression in it that 'swaps' has, a list of an expression
## ('from') and what is read in its place ('to') each, replaced.
swapTerms <- function(e, swaps) {
  mapTerms(e, function(e, hidden, mode) {
    if (!is.language(e)) {
      return(NULL)
    }
    for (swap in swaps) {
      if (
        mode == "any" &&
          isSameTerm(e, swap$from) &&
          !any(all.vars(e) %in% hidden)
      ) {
        return(swap$to)
      }
    }
  })
}

## 'e' with each expression in it, from the outside in, replaced by what 'swap'
## gives for it, NULL for none. That is also given the arguments of a function
## written out around it, which are 'hidden', and "function" as the mode of the
## name of a function called. What is right of $ or @ is no variable, and stays.
## With 'namesOf', which gives the names in what an expression evaluates to,
## those that with(x, ) and its like read in 'x' are hidden there too.
mapTerms <- function(e, swap, hidden = character(), namesOf = NULL) {
  value <- swap(e, hidden, "any")
  if (!is.null(value)) {
    return(value)
  }
  if (!is.call(e)) {
    return(e)
  }
  head <- e[[1L]]
  if (is.symbol(head) && as.character(head) %in% c("::", ":::")) {
    return(e)
  }
  parts <- if (is.call(head)) seq_along(e) else seq_along(e)[-1L]
  if (is.symbol(head) && !is.null(value <- swap(head, hidden, "function"))) {
    e[[1L]] <- value
  }
  if (identical(head, quote(`function`))) {
    own <- as.list(e[[2L]])
    ## what it assigns is its own as well
    made <- setdiff(namesAssigned(e[[3L]]), namesReadFirst(e))
    hidden <- c(hidden, names(own), made)
    hasDefault <- !vapply(own, identical, NA, quote(expr = ))
    own[hasDefault] <- lapply(
      own[hasDefault],
      mapTerms,
      swap,
      hidden,
      namesOf
    )
    e[2L] <- list(as.pairlist(own))
    parts <- 3L
  } else if (is.symbol(head) && as.character(head) %in% c("$", "@")) {
    parts <- 2L
  }
  scope <- if (!is.null(namesOf)) scopeOf(e, namesOf)
  for (i in parts) {
    if (!identical(e[[i]], quote(expr = ))) {
      within <- c(hidden, if (i %in% scope$at) scope$names)
      e[i] <- list(mapTerms(e[[i]], swap, within, namesOf))
    }
  }
  e
}

## The functions that read an expression in a list or a data frame that they are
## given, its elements before any variable
elementReaders <- list(
  with = function(data, expr, ...) NULL,
  within = function(data, expr, ...) NULL,
  transform = function(data, ...) NULL,
  subset = function(x, subset, select, ...) NULL,
  eval = function(expr, envir, enclos) NULL,
  evalq = function(expr, envir, enclos) NULL
)

## Which arguments of the call 'e' are read in another first, as with(x, expr)
## reads 'expr' in 'x', by their positions 'at', and the 'names' that are found
## there; NULL for any other call.
scopeOf <- function(e, namesOf) {
  head <- if (is.symbol(e[[1L]])) as.character(e[[1L]]) else ""
  if (head %not_in% names(elementReaders) || length(e) < 3L) {
    return(NULL)
  }
  ## where each argument is
  places <- as.call(c(
    e[[1L]],
    structure(seq_along(e)[-1L], names = names(e)[-1L])
  ))
  reader <- elementReaders[[head]]
  places <- tryCatch(match.call(reader, places), error = function(e) NULL)
  of <- if (startsWith(head, "eval")) "envir" else names(formals(reader))[1L]
  if (is.null(places[[of]])) {
    return(NULL)
  }
  names <- tryCatch(namesOf(e[[places[[of]]]]), error = function(e) NULL)
  at <- setdiff(seq_along(e)[-1L], places[[of]])
  ## within(x, u <- o)$u has made its u
  made <- if (head == "within") lapply(as.list(e)[at], namesAssigned)
  list(at = at, names = c(names, unlist(made)))
}

## The variables that 'e' reads before it assigns them, if it does: their values
## are those from outside
namesReadFirst <- function(e) {
  read <- character()
  look <- function(e, assigned) {
    if (is.symbol(e)) {
      read <<- union(read, setdiff(as.character(e), assigned))
    }
    if (!is.call(e)) {
      return(assigned)
    }
    head <- if (is.symbol(e[[1L]])) as.character(e[[1L]]) else ""
    if (head == "function") {
      look(e[[3L]], c(assigned, names(e[[2L]])))
      return(assigned)
    }
    if (head %in% c("<-", "=") && length(e) == 3L) {
      now <- look(e[[3L]], assigned)
      if (is.call(e[[2L]])) {
        look(e[[2L]], now)
      }
      return(c(now, namesAssigned(e)))
    }
    parts <- givenArguments(e)
    if (head == "for") {
      look(
        parts[[3L]],
        c(look(parts[[2L]], assigned), as.character(parts[[1L]]))
      )
      return(assigned)
    }
    now <- assigned
    for (part in parts) {
      after <- look(part, now)
      ## elsewhere it is not known to be evaluated, or not first
      if (head %in% c("{", "(")) {
        now <- after
      }
    }
    now
  }
  look(e, character())
  read
}

## The variables that 'e' assigns. Those that a function written out in it does
## are the function's own, but for one that starts from the value outside.
namesAssigned <- function(e) {
  if (!is.call(e)) {
    return(NULL)
  }
  if (identical(e[[1L]], quote(`function`))) {
    own <- setdiff(namesAssigned(e[[3L]]), names(e[[2L]]))
    return(intersect(own, namesReadFirst(e)))
  }
  name <- if (
    is.symbol(e[[1L]]) && as.character(e[[1L]]) %in% c("<-", "=", "for")
  ) {
    e[[2L]]
  }
  ## names(o)[1] <- 'a' assigns to o
  while (is.call(name) && length(name) > 1L) {
    name <- name[[2L]]
  }
  c(
    if (is.symbol(name) || is.character(name)) as.character(name),
    unlist(lapply(givenArguments(e), namesAssigned))
  )
}

## newdata given the columns that a fit read in place of expressions whose values
## an 'na.action' returned, each the value there of the expression 'read' has,
## which finds what is no column where the fit did, as that of a formula does.
withReadColumns <- function(x, read) {
  for (name in setdiff(names(read), names(x))) {
    expr <- read[[name]]
    env <- attr(read, ".Environment")
    if (!is.null(environment(expr))) {
      env <- environment(expr)
      expr <- expr[[2L]]
    }
    value <- tryCatch(eval(expr, x, env), error = function(e) NULL)
    if (NROW(value) == nrow(x) && !is.function(value)) {
      x[[name]] <- value
    } else if (length(value) == 1L && is.atomic(value)) {
      x[[name]] <- rep_len(value, nrow(x))
    }
  }
  x
}

## The call to bartc put through its 'na.action' (callAfterNaAction), NULL where
## it has none to apply. 'args.rsp', 'args.trt', 'method.trt' and 'useScores',
## whether the response model or its average reads propensity scores that are
## given, say which variables the analysis uses. 'scores' of the result are the
## given ones on the rows left.
withNaActionApplied <- function(
  matchedCall,
  env,
  args.rsp,
  args.trt,
  method.trt,
  useScores
) {
  if ("na.action" %not_in% names(matchedCall)) {
    return(NULL)
  }
  action <- naActionToApply(matchedCall[["na.action"]], env)
  if (is.null(action)) {
    return(NULL)
  }
  matchedCall[["na.action"]] <- NULL
  ## the lists are written out, for their elements to be read by name
  call <- matchedCall
  for (argName in c("args.rsp", "args.trt")) {
    if (!isListCall(call[[argName]])) {
      args <- if (argName == "args.rsp") args.rsp else args.trt
      if (length(args) > 0L) {
        call[[argName]] <- addArgsList(quote(list()), NULL, args, argName)
      }
    }
  }
  ## what a model reads, its own list of arguments governing
  callOf <- function(argName) {
    if (hasArgsList(call[[argName]], NULL)) {
      addArgsList(call, call[[argName]], NULL, argName)
    } else {
      call
    }
  }
  inList <- function(argName, name) {
    if (isListCall(call[[argName]])) call[[argName]][[name]]
  }
  isObserved <- function(columns) lapply(columns, c, isObserved = TRUE)

  ofResponse <- callOf("args.rsp")
  outcome <- list(call[["response"]])
  names(outcome) <- variableLabel(outcome[[1L]], "response")
  columns <- modelColumns(
    c(outcome, modelVariables(ofResponse, env, TRUE))
  )
  columns[1L] <- isObserved(columns[1L])
  arguments <- c(
    isObserved(argumentColumns(call[["weights"]], "weights")),
    isObserved(argumentColumns(call[["weights.rsp"]], "weights.rsp")),
    argumentColumns(call[["offset.rsp"]], "offset.rsp"),
    argumentColumns(
      inList("args.rsp", "offset"),
      "offset.rsp",
      c("args.rsp", "offset")
    )
  )
  scores <- if (is.numeric(method.trt)) method.trt
  if (is.null(scores) && !identical(method.trt[1L], "none")) {
    ofTreatment <- callOf("args.trt")
    columns <- c(
      columns,
      modelColumns(modelVariables(ofTreatment, env, FALSE))
    )
    ofList <- argumentColumns(
      inList("args.trt", "offset"),
      "offset.trt",
      c("args.trt", "offset")
    )
    ## a glm alone is fit with weights
    if (identical(method.trt[1L], "glm")) {
      ofWeights <- argumentColumns(
        inList("args.trt", "weights"),
        "weights.trt",
        c("args.trt", "weights")
      )
      ofList <- c(ofList, ofWeights)
    }
    arguments <- c(
      arguments,
      isObserved(argumentColumns(call[["offset.trt"]], "offset.trt")),
      isObserved(ofList)
    )
  }
  columns <- columns[!duplicated(lapply(columns, `[[`, "expr"))]

  ## scores can also be those of a fit that left out the same rows
  onRows <- tryCatch(
    givenScoresOnRowsKept(scores, call, env),
    error = function(e) NULL
  )
  result <- callAfterNaAction(
    action,
    call,
    env,
    c(columns, arguments),
    scores = if (useScores) onRows
  )
  if (!is.null(scores) && !is.null(result$count) && is.null(result$scores)) {
    result$scores <- if (!is.null(onRows)) {
      if (is.null(result$at)) {
        stopRowsUnknown()
      }
      rowsOfColumn(onRows, result$at)
    } else if (NROW(scores) == result$count) {
      scores
    } else {
      givenScoresOnRowsKept(scores, call, env)
    }
  }
  result
}

## 'z', the treatment of the rows an 'na.action' left out, as 0 and 1, NA where
## it is missing or no level in use, 'levels' being those of a factor in use.
treatmentOfRowsLeftOut <- function(z, levels = NULL) {
  as.vector(as.numeric(if (is.null(levels)) z else treatmentCoded(z, levels)))
}

## 'x', one value for each row that 'inSample' marks among the rows modeled,
## with NA in the places of the rows that na.exclude left out, as dbarts and
## lm put them back for fitted and residuals. 'leftOutInSample' says which of
## those rows would be in the sample. Any other fit's is as it is.
padRowsLeftOut <- function(
  x,
  omitted,
  inSample = rep_len(TRUE, length(x)),
  leftOutInSample = rep_len(TRUE, length(omitted))
) {
  if (!inherits(omitted, "exclude")) {
    return(x)
  }
  at <- rep_len(NA_integer_, length(inSample))
  at[inSample] <- seq_along(x)
  at <- stats::naresid(omitted, at)
  inFull <- !is.na(at)
  inFull[omitted] <- leftOutInSample
  full <- x[at]
  if (!is.null(names(x))) {
    names(full)[omitted] <- names(omitted)
  }
  full[inFull]
}

## The rows modeled that 'sample' asks of a bartc fit: under "inferential",
## those of the group its estimand averages over. 'trt' is the treatment.
rowsInSample <- function(trt, estimand, sample) {
  if (sample == "inferential" && estimand == "att") {
    trt > 0
  } else if (sample == "inferential" && estimand == "atc") {
    trt <= 0
  } else {
    rep_len(TRUE, length(trt))
  }
}

## padRowsLeftOut for 'x', one value for each row of 'sample' of a bartc fit. A
## row left out with no treatment is in neither group.
padFitRows <- function(x, object, sample) {
  omitted <- object[["na.action"]]
  if (!inherits(omitted, "exclude")) {
    return(x)
  }
  leftOut <- rowsInSample(object[["trt.excluded"]], object$estimand, sample)
  padRowsLeftOut(
    x,
    omitted,
    rowsInSample(object$trt, object$estimand, sample),
    leftOut & !is.na(leftOut)
  )
}

## What a print method says of the rows an 'na.action' left out, in base R's
## words, or nothing.
printRowsLeftOut <- function(omitted) {
  if (length(omitted) > 0L) {
    cat("  (", stats::naprint(omitted), ")\n", sep = "")
  }
}

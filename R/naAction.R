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
## or by their own names alone where 'bare'. A class that is no vector, as a
## sparse matrix, shows where it is missing.
columnsOf <- function(value, n, name, bare) {
  if (is.function(value) || NROW(value) != n && !is.list(value)) {
    return(list())
  }
  if (!holdsColumns(value)) {
    if (!is.atomic(value)) {
      value <- ifelse(rowSums(is.na(as.matrix(value))) > 0, NA_real_, 0)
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

## Whether 'is' has the values of 'value', of the same kind but for the class of
## a matrix, which an 'na.action' is not shown
isSameValue <- function(is, value) {
  if (is.list(is) && is.list(value)) {
    return(length(is) == length(value) && all(mapply(isSameValue, is, value)))
  }
  if (isOpaque(value)) {
    return(identical(is, value))
  }
  if (is.null(dim(value))) {
    return(sameColumn(is, value))
  }
  identical(dim(is), dim(value)) && identical(as.vector(is), as.vector(value))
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
## out, or one made from the names; and 'isSubset', whether they are rows of
## those given, in their order, and no value has changed.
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
  before <- if (!is.null(at)) lapply(columns, rowsOfColumn, at)
  list(
    columns = returned,
    names = names,
    at = at,
    omitted = record,
    isSubset = !is.null(at) &&
      !is.unsorted(at, strictly = TRUE) &&
      all(mapply(sameColumn, before, returned))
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

## Whether 'value' is, or has, a column whose values an 'na.action' is not shown
isOpaque <- function(value) {
  if (is.list(value)) {
    return(any(vapply(value, isOpaque, NA)))
  }
  isS4(value) && !is.function(value)
}

## The variables that the 'arguments' (argumentColumns) written with the
## 'treatment' read beside it, for their value at the treatment a row did not
## get: d$x is one, and log(x) reads x.
variablesOfOffsets <- function(arguments, treatment) {
  read <- function(expr) {
    if (identical(expr, treatment)) {
      return(NULL)
    }
    isPart <- is.call(expr) &&
      is.symbol(expr[[1L]]) &&
      as.character(expr[[1L]]) %in% c("$", "@", "[[", "[")
    if (is.symbol(expr) || isPart && !readsTerm(expr, treatment)) {
      return(list(expr))
    }
    if (is.call(expr) && !identical(expr[[1L]], quote(`function`))) {
      do.call(c, lapply(givenArguments(expr), read))
    }
  }
  exprs <- lapply(arguments, `[[`, "expr")
  isWith <- vapply(arguments, function(x) !isTRUE(x$isObserved), NA) &
    vapply(exprs, readsTerm, NA, treatment)
  exprs <- as.list(do.call(c, lapply(exprs[isWith], read)))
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
## the rows that 'subset' keeps. Where it only leaves rows out, 'subset' is the
## positions of those left. Otherwise the analysis is of the rows it returned
## alone, without 'subset' (withRowsReturned). 'scores', where given, has one
## value or row for each row that 'subset' keeps.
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
  if (isOwn) {
    ## a function may sort the rows, and what an offset reads goes with them
    variables <- c(variables, variablesOfOffsets(variables, treatment))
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
  ofVariables <- Map(
    function(value, variable) {
      columnsOf(value, n, variable$name, !is.data.frame(data))
    },
    values,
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
  if (!is.null(at)) {
    warnTreatmentFilledIn(z[at], newZ, treatment)
  }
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
  if (answer$isSubset) {
    if (length(at) < length(rows)) {
      name <- uniqueName("completeRows", call, env)
      result$env <- new.env(parent = env)
      result$env[[name]] <- rows[at]
      result$call[["subset"]] <- as.symbol(name)
    }
    return(result)
  }

  if (is.null(at) && any(vapply(values, isOpaque, NA))) {
    stopRowsUnknown()
  }
  from <- if (is.null(at)) rep_len(NA_integer_, result$count) else rows[at]
  newValues <- lapply(seq_along(values), function(i) {
    value <- rowsOfValue(values[[i]], n, from)
    columns <- answer$columns[of == i]
    if (length(columns) == 0L) {
      return(value)
    }
    ## one that is no vector stays as it is where the same rows are missing
    if (
      !isOpaque(value) ||
        !identical(
          columnsOf(value, length(from), "", FALSE)[[1L]],
          columns[[1L]]
        )
    ) {
      value <- withColumns(value, columns, variables[[i]]$label)
    }
    if (is.matrix(value) && !is.null(rownames(value))) {
      rownames(value) <- answer$names
    }
    value
  })
  if (!is.null(scores)) {
    result$scores <- newValues[[length(values)]]
  }
  isVariable <- seq_len(length(values) - !is.null(scores))
  withRowsReturned(
    result,
    data,
    variables[isVariable],
    values[isVariable],
    newValues[isVariable],
    n,
    from,
    answer$names
  )
}

## The 'result' of callAfterNaAction with the analysis put on the rows returned
## alone, 'from' among the 'n' of the data, NA where nothing tells, and named
## 'names'. The data and what the call names are cut to them, and each of
## 'variables' that then has another value than its element of 'newValues' has
## that one: under its own name, in the data or a child of the environment, where
## it is a variable, while an expression or an argument is made a variable, which
## the call names instead; 'columns' are those that are the data's, for which a
## '.' does not stand. 'read' has the expression that reads each of those on
## new rows. 'values' are those before.
withRowsReturned <- function(
  result,
  data,
  variables,
  values,
  newValues,
  n,
  from,
  names
) {
  call <- result$call
  call$subset <- NULL
  treatment <- newTreatment <- call[["treatment"]]
  exprs <- lapply(variables, `[[`, "expr")
  isArgument <- !vapply(lapply(variables, `[[`, "path"), is.null, NA)
  isTreatment <- !isArgument & vapply(exprs, identical, NA, treatment)
  z <- newValues[[which(isTreatment)[1L]]]

  env <- new.env(parent = result$env)
  read <- unlist(lapply(c(list(call), exprs), all.vars))
  ## also those that an 'na.action' was not shown, as one that a function written
  ## out in an offset reads
  isLost <- FALSE
  for (name in setdiff(read, names(data))) {
    value <- get0(name, result$env)
    if (!is.null(value) && !identical(rowsOfValue(value, n, from), value)) {
      env[[name]] <- rowsOfValue(value, n, from)
      isLost <- isLost ||
        anyNA(from) && !any(vapply(exprs, readsTerm, NA, as.name(name)))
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
  swaps <- offsets <- read <- list()
  ## the variables go first, then the treatment and last the arguments, since
  ## what reads any of them names it as it then is
  isSymbol <- vapply(exprs, is.symbol, NA) & !isArgument
  for (i in order(!isSymbol, !isTreatment, isArgument)) {
    expr <- exprs[[i]]
    isBoth <- !isTreatment[i] &&
      !isTRUE(variables[[i]]$isObserved) &&
      readsTerm(expr, treatment)
    value <- newValues[[i]]
    now <- swapTerms(expr, swaps)
    is <- tryCatch(evalAhead(now, newData, env), error = function(e) NULL)
    if (isArgument[i]) {
      call[[variables[[i]]$path]] <- now
    }
    ## one number for every row is that of the data as they then are
    if (NROW(value) != length(from) || isSameValue(is, value)) {
      next
    }
    if (isBoth) {
      offsets[[length(offsets) + 1L]] <- list(
        variable = variables[[i]],
        expr = now,
        is = is,
        value = value,
        was = rowsOfValue(values[[i]], n, from)
      )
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
    if (isTreatment[i]) {
      newTreatment <- to
    } else if (
      is.language(expr) &&
        !(is.data.frame(data) &&
          holdsTrainingRows(expr, names(data), length(from), env))
    ) {
      read[[name]] <- stats::makepredictcall(values[[i]], expr)
    }
    if (isArgument[i]) {
      call[[variables[[i]]$path]] <- to
    } else {
      swaps[[length(swaps) + 1L]] <- list(from = expr, to = to)
    }
  }
  ofTreatment <- offsetTreatment(newTreatment, z, seq_along(from))
  for (offset in offsets) {
    refuseOffsetReturned(offset, ofTreatment, newData, env, from, isLost)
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
        expr <- equationAhead(expr, env)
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

## Stops where the 'value' that an 'na.action' returned of a variable written with
## the treatment, as an offset is, cannot be computed from the variables that it
## returned. It is needed at both 'treatment's (offsetTreatment), so it is 'expr'
## that is read, which gives 'is', and the two must agree wherever the row was
## not missing it: 'was' is the value there before, of the rows 'from'. 'isLost'
## says that 'expr' reads something that nothing tells the rows of.
refuseOffsetReturned <- function(offset, treatment, data, env, from, isLost) {
  is <- offset$is
  value <- offset$value
  isMissing <- function(x) rowSums(is.na(as.matrix(x))) > 0
  listed <- function(rows) {
    listRows(if (anyNA(from)) which(rows) else from[rows])
  }
  computed <- paste0(
    offset$variable$label,
    " uses the treatment, so it is computed at both treatments from the ",
    "variables that 'na.action' returned. "
  )
  isComputed <- NROW(is) == length(from) && identical(dim(is), dim(value))
  if (isComputed) {
    missing <- isMissing(is) & !isMissing(value)
    if (!is.null(offset$variable$path)) {
      other <- evalOffsetAtOther(offset$expr, treatment, data, env)
      missing <- missing | isMissing(other) & !is.na(treatment$z)
    }
    if (any(missing) && isLost) {
      stopRowsUnknown()
    }
    if (any(missing)) {
      stop(
        computed,
        "It is missing at ",
        listed(missing),
        "; fill in the variables it uses, or leave the ",
        if (sum(missing) == 1L) "row" else "rows",
        " out",
        call. = FALSE
      )
    }
  }
  differs <- if (!isComputed) {
    rep_len(TRUE, length(from))
  } else if (is.numeric(value) && is.numeric(is)) {
    apart <- abs(value - is)
    largest <- max(abs(value), abs(is), na.rm = TRUE)
    rowSums(as.matrix(apart > sqrt(.Machine$double.eps) * largest)) > 0
  } else {
    rowSums(as.matrix(as.character(value) != as.character(is))) > 0
  }
  ## a missing value among them is one that was not returned
  differs <- (is.na(differs) | differs) &
    !isMissing(if (anyNA(from)) value else offset$was)
  if (any(differs)) {
    stop(
      computed,
      "At ",
      listed(differs),
      " that is not the value it returned for ",
      offset$variable$label,
      "; change the data before the call instead, or write ",
      offset$variable$label,
      " with columns of the data",
      call. = FALSE
    )
  }
}

## 'e' with each expression in it that 'swaps' has, a list of an expression
## ('from') and what is read in its place ('to') each, replaced. The name of a
## function called, that right of $ or @, and an argument of a function written
## out in 'e' are no variables, and stay.
swapTerms <- function(e, swaps) {
  for (swap in swaps) {
    if (identical(e, swap$from)) {
      return(swap$to)
    }
  }
  if (!is.call(e)) {
    return(e)
  }
  parts <- if (is.call(e[[1L]])) seq_along(e) else seq_along(e)[-1L]
  if (identical(e[[1L]], quote(`function`))) {
    own <- e[[2L]]
    isOwn <- function(swap) any(all.vars(swap$from) %in% names(own))
    swaps <- Filter(Negate(isOwn), swaps)
    ## the defaults, as the arguments of a call
    defaults <- swapTerms(as.call(c(quote(list), as.list(own))), swaps)
    e[2L] <- list(as.pairlist(as.list(defaults)[-1L]))
    parts <- 3L
  } else if (is.symbol(e[[1L]]) && as.character(e[[1L]]) %in% c("$", "@")) {
    parts <- 2L
  }
  for (i in parts) {
    if (!identical(e[[i]], quote(expr = ))) {
      e[i] <- list(swapTerms(e[[i]], swaps))
    }
  }
  e
}

## newdata given the columns that a fit read in place of expressions whose values
## an 'na.action' returned, each the value there of the expression 'read' has,
## which finds what is no column where the fit did, as that of a formula does.
withReadColumns <- function(x, read) {
  env <- attr(read, ".Environment")
  for (name in setdiff(names(read), names(x))) {
    value <- tryCatch(eval(read[[name]], x, env), error = function(e) NULL)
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

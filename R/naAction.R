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

## Which row of 'frame' each row of 'kept' is, the answer of an 'na.action' to
## it: by the names or the place of the rows, where they hold what those rows
## did; by a column that numbers the rows, in what 'again', the same function,
## returns for a frame with one; by names that are no new numbering; or as the
## rows that na.omit leaves. Repeated where a row is, NULL where none of these
## says.
rowsReturned <- function(frame, kept, again) {
  n <- nrow(frame)
  count <- nrow(kept)
  names <- attr(kept, "row.names")
  isColumns <- function(of, columns) {
    identical(
      lapply(names(frame), function(name) of[[name]]),
      lapply(names(frame), function(name) columns[[name]])
    )
  }
  onlyFilled <- function(before, after) {
    before <- as.character(before)
    after <- as.character(after)
    length(before) == length(after) &&
      isTRUE(all(is.na(before) | before == after))
  }
  holds <- function(at) {
    rows <- lapply(frame, rowsOfColumn, at)
    all(mapply(onlyFilled, rows, as.list(kept)))
  }
  named <- if (is.character(names)) match(names, row.names(frame))
  isNamed <- !is.null(named) && !anyNA(named)
  at <- if (isNamed) {
    named
  } else if (count == n) {
    seq_len(n)
  }
  if (!is.null(at) && holds(at)) {
    return(at)
  }
  ## last but one, as a function can read the last by its place. Spaced so that
  ## ranks of these numbers, or all of them shifted or mirrored, are not among
  ## them
  numbers <- n + seq_len(n)^2
  columns <- as.list(frame)
  numbered <- append(
    columns,
    list(.bartcRow = numbers),
    length(columns) - 1L
  )
  attributes(numbered) <- c(
    list(names = names(numbered)),
    attributes(frame)[names(attributes(frame)) != "names"]
  )
  other <- tryCatch(as.list(again(numbered)), error = function(e) NULL)
  ## as text first, as a function can have made a matrix of text of the frame
  number <- as.character(other[[".bartcRow"]])
  number <- match(suppressWarnings(as.numeric(number)), numbers)
  isNumbered <- length(number) == count && !anyNA(number)
  isRepeated <- anyDuplicated(number) > 0L
  if (isNumbered && !isRepeated && holds(number)) {
    return(number)
  }
  ## the numbers can change what a function fills in from every column, so the
  ## two calls have to agree only where the rows do not hold what came back
  isNumbered <- isNumbered && isColumns(other, kept)
  if (isNumbered && !isRepeated) {
    if (!isNamed || identical(named, number)) {
      return(number)
    }
    ## numbers that moved with the values, unless the names are new ones
    return(if (!all(grepl("^[0-9]+$", names))) named)
  }
  ## a function that numbers its rows anew leaves 1 to k, which are to be trusted
  ## only as the names of every row, unchanged
  isRenumbered <- identical(names, as.character(seq_len(count))) &&
    !identical(names, row.names(frame))
  if (isNamed && !isRenumbered) {
    return(named)
  }
  whole <- stats::na.omit(frame)
  if (count < n && isColumns(whole, kept)) {
    match(row.names(whole), row.names(frame))
  } else if (isNumbered) {
    number
  }
}

## What 'action' returns for 'columns', a named list with the outcome first, of
## the rows 'rowNames': those columns, 'at', the positions of its rows, and
## 'exclude', whether it records those it left out as na.exclude does. They are
## rows of the data it is given, put in their order, and it stops where they are
## not.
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
  seed <- .GlobalEnv[[".Random.seed"]]
  kept <- action(frame)
  refuse <- function(...) stop("'na.action' must return ", ..., call. = FALSE)
  if (!is.data.frame(kept)) {
    refuse(
      "a data frame, but it returned an object of class \"",
      class(kept)[1L],
      "\""
    )
  }
  if (!identical(names(kept), names(frame))) {
    listed <- function(what, names) {
      if (length(names) > 0L) {
        paste0(what, " '", paste0(names, collapse = "', '"), "'")
      }
    }
    did <- c(
      listed("left out", setdiff(names(frame), names(kept))),
      listed("added", setdiff(names(kept), names(frame))),
      if (setequal(names(kept), names(frame))) "changed their order"
    )
    refuse(
      "the columns it is given, in the same order, but it ",
      paste(did, collapse = " and ")
    )
  }

  returned <- lapply(seq_along(frame), function(j) kept[[j]])
  at <- rowsReturned(frame, kept, function(frame) {
    withSeedKept({
      restoreSeed(seed)
      suppressMessages(suppressWarnings(action(frame)))
    })
  })
  if (nrow(kept) > n || anyDuplicated(at) > 0L) {
    refuse("each row of the data at most once, but it added or repeated rows")
  }
  if (is.null(at)) {
    stop(
      "cannot tell which rows 'na.action' returned; it should keep the row names",
      call. = FALSE
    )
  }
  ## in the order of the data, which all that follows has them in
  list(
    columns = lapply(returned, rowsOfColumn, order(at)),
    at = sort(at),
    exclude = inherits(attr(kept, "na.action"), "exclude")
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

## The 'call' and the 'env' to read it in, with the 'variables' of an analysis
## (modelColumns and argumentColumns, the outcome first) put through 'action' on
## the rows that 'subset' keeps. Where it leaves rows out, 'subset' is the
## positions of those left. A variable whose value it changed has the new one
## under its own name, in a copy of the data or a child of 'env'; an expression
## or an argument is a variable of its own there, which the call names instead.
## 'read' has the expression that reads each of those on new rows. A change of
## x is none of log(x), whose value is what 'action' returned for it. 'scores',
## where given, has one value or row for each row that 'subset' keeps.
##
## Also 'omitted', the record of the rows left out that base R's model frames
## keep, 'excluded', their treatment, and 'at', the positions of the rows left
## among those that 'subset' keeps; each NULL where no variable could be read.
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
  before <- unlist(unname(ofVariables), recursive = FALSE)
  given <- lapply(before, rowsOfColumn, rows)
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
  places <- rows[at]
  if (length(at) < length(rows)) {
    result$omitted <- structure(
      seq_along(rows)[-at],
      names = rowNames[rows[-at]],
      class = if (answer$exclude) "exclude" else "omit"
    )
    result$excluded <- z[-at]
    name <- uniqueName("completeRows", call, env)
    result$env <- new.env(parent = env)
    result$env[[name]] <- places
    result$call[["subset"]] <- as.symbol(name)
  }

  isSame <- mapply(sameColumn, lapply(given, rowsOfColumn, at), answer$columns)
  isChanged <- seq_along(variables) %in% of[!isSame]
  if (!any(isChanged)) {
    return(result)
  }
  newValues <- values
  for (i in which(isChanged)) {
    newValues[[i]] <- withColumns(
      values[[i]],
      ## the other rows of the data are read by no fit
      lapply(answer$columns[of == i], rowsOfColumn, match(seq_len(n), places)),
      variables[[i]]$label
    )
  }
  if (!is.null(scores)) {
    result$scores <- rowsOfColumn(newValues[[length(values)]], rows)
  }
  isVariable <- seq_len(length(values) - !is.null(scores))
  withChangedVariables(
    result,
    data,
    variables[isVariable],
    values[isVariable],
    newValues[isVariable],
    isChanged[isVariable],
    places
  )
}

## The 'result' of callAfterNaAction with each of 'variables' that 'isChanged'
## says has changed, or that reads one that has, given its element of
## 'newValues' in the call and its environment. 'values' are those before, and
## 'places' the rows of the data modeled.
withChangedVariables <- function(
  result,
  data,
  variables,
  values,
  newValues,
  isChanged,
  places
) {
  call <- result$call
  treatment <- newTreatment <- call[["treatment"]]
  exprs <- lapply(variables, `[[`, "expr")
  isArgument <- !vapply(lapply(variables, `[[`, "path"), is.null, NA)
  isTreatment <- !isArgument & vapply(exprs, identical, NA, treatment)
  z <- newValues[[which(isTreatment)[1L]]]
  readsAny <- function(expr, terms) {
    any(vapply(terms, function(term) readsTerm(expr, term), NA))
  }
  isRead <- isChanged |
    vapply(exprs, readsAny, NA, exprs[isChanged & !isArgument])
  ## one number for every row is that of the data as they then are
  isRead <- isRead & vapply(values, function(x) is.list(x) || NROW(x) > 1L, NA)

  env <- new.env(parent = result$env)
  taken <- c(names(data), unlist(lapply(c(list(call), exprs), all.vars)))
  bind <- function(name, value) {
    if (isDotsElement(as.symbol(name))) {
      name <- ".variable"
    }
    while (name %in% taken) {
      name <- paste0(name, "_")
    }
    taken <<- c(taken, name)
    env[[name]] <- value
    name
  }
  newData <- data
  observed <- NULL
  swaps <- offsets <- read <- list()
  ## the treatment goes first, since what reads it names it as it then is
  for (i in order(!isTreatment)[isRead[order(!isTreatment)]]) {
    expr <- exprs[[i]]
    value <- newValues[[i]]
    name <- variables[[i]]$name
    if (is.symbol(expr) && !isDotsElement(expr) && !isArgument[i]) {
      name <- as.character(expr)
      if (name %in% names(data)) {
        newData[[name]] <- value
      } else {
        env[[name]] <- value
      }
      next
    }
    if (isTreatment[i] && is.call(expr)) {
      ## the fits without a data frame name a treatment for its expression
      attr(value, "written") <- expr
      name <- make.names(paste0(deparse(expr), collapse = ""))
    }
    name <- bind(name, value)
    to <- as.symbol(name)
    if (isTreatment[i]) {
      newTreatment <- to
    } else if (
      !isTRUE(variables[[i]]$isObserved) && readsTerm(expr, treatment)
    ) {
      ## its value at the treatment a row did not get is read again
      if (!is.numeric(value) && !is.logical(value) || !is.null(dim(value))) {
        stop(
          "'na.action' changes ",
          variables[[i]]$label,
          ", which uses the treatment, so its value is needed at both ",
          "treatments; change the data before the call instead",
          call. = FALSE
        )
      }
      if (is.null(observed)) {
        observed <- as.symbol(bind(".treatment", z))
      }
      expr <- swapTerms(expr, list(list(from = treatment, to = newTreatment)))
      to <- bquote(ifelse(.(newTreatment) == .(observed), .(to), .(expr)))
      if (isArgument[i]) {
        offsets[[variables[[i]]$label]] <- to
      }
      ## no new row has a value that was returned
      read[c(name, as.character(observed))] <- c(NA_real_, -1)
    } else if (
      is.language(expr) &&
        !(is.data.frame(data) &&
          holdsTrainingRows(expr, names(data), nrow(data), env))
    ) {
      read[[name]] <- stats::makepredictcall(values[[i]], expr)
    }
    if (isArgument[i]) {
      call[[variables[[i]]$path]] <- to
    } else {
      swaps[[length(swaps) + 1L]] <- list(from = expr, to = to)
    }
  }
  if (!identical(newData, data)) {
    call[["data"]] <- as.symbol(bind("data", newData))
  }

  ofOffsets <- offsetTreatment(newTreatment, z, places)
  for (label in names(offsets)) {
    other <- evalOffsetAtOther(offsets[[label]], ofOffsets, newData, env)
    other <- is.na(other) & !is.na(z)
    if (any(other[places])) {
      stop(
        label,
        " uses the treatment, so its value is needed at both treatments, and ",
        "'na.action' fills it in at only one. It is still missing at ",
        listRows(places[other[places]]),
        "; fill in the variables it uses in the data, or leave the ",
        if (sum(other[places]) == 1L) "row" else "rows",
        " out",
        call. = FALSE
      )
    }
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
  if (!is.null(scores) && !is.null(result$at)) {
    if (!is.null(result$scores)) {
      onRows <- result$scores
    }
    result$scores <- if (!is.null(onRows)) {
      rowsOfColumn(onRows, result$at)
    } else if (NROW(scores) == length(result$at)) {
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

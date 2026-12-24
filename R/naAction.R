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

## A variable of an analysis: its expression, what a message calls it ('label')
## and the 'name' of its column in the frame an 'na.action' reads.
analysisVariable <- function(expr, label, name) {
  list(expr = expr, label = label, name = name)
}

## The variables in 'exprs', expressions named by their labels, as
## analysisVariable gives them, with the names that a model frame gives its
## columns. A value, which has no name, and an element of a function's '...' go
## by the name of the argument of 'call' they were given as; 'written' has what
## was written for the latter.
asAnalysisVariables <- function(exprs, call, written = list()) {
  unname(Map(
    function(expr, label) {
      if (isDotsElement(expr) || !is.language(expr)) {
        isGiven <- vapply(as.list(call)[-1L], identical, NA, expr)
        name <- names(call)[-1L][isGiven][1L]
        if (is.symbol(written[[name]])) {
          name <- as.character(written[[name]])
        }
      } else if (is.symbol(expr)) {
        name <- as.character(expr)
      } else {
        name <- paste(deparse(expr, width.cutoff = 500L), collapse = " ")
      }
      analysisVariable(expr, label, name)
    },
    exprs,
    names(exprs)
  ))
}

## The parts of 'expr' that do not read 'treatment', each as large as can be:
## an expression that reads it is evaluated at both of its values, so it is
## these that an 'na.action' reads and not its value at the one a row got.
partsWithout <- function(expr, treatment) {
  if (!is.language(expr) || identical(expr, treatment)) {
    return(list())
  }
  if (!containsTerm(expr, treatment)) {
    return(list(expr))
  }
  unlist(lapply(givenArguments(expr), partsWithout, treatment))
}

## 'variables' with each that reads 'treatment' in place of its value there as
## the parts of it that do not, and none twice.
withTreatmentApart <- function(variables, treatment) {
  apart <- lapply(variables, function(variable) {
    expr <- variable$expr
    if (identical(expr, treatment) || !containsTerm(expr, treatment)) {
      return(list(variable))
    }
    parts <- partsWithout(expr, treatment)
    names(parts) <- vapply(parts, variableLabel, "", "")
    lapply(asAnalysisVariables(parts, quote(f())), c, isPart = TRUE)
  })
  apart <- unlist(apart, recursive = FALSE)
  apart[!duplicated(lapply(apart, `[[`, "expr"))]
}

## The columns of 'value' that have one value for each of the 'n' rows of the
## data, cut to 'rows' and named for 'name': those of a data frame, a list or a
## matrix one by one, by their own names alone where 'bare'. A value of any
## other length has none, and is left to the fits. 'join' puts the columns that
## an 'na.action' returned in their place, 'at' being the positions in 'rows' of
## the rows it returned.
columnsOfVariable <- function(value, n, rows, name, bare = FALSE) {
  labels <- function(names, count) {
    if (is.null(names)) {
      paste0(name, seq_len(count))
    } else if (bare) {
      names
    } else {
      paste(name, names, sep = ".")
    }
  }
  if (is.data.frame(value) || (is.list(value) && !is.object(value))) {
    parts <- unname(Map(
      function(one, label) columnsOfVariable(one, n, rows, label),
      as.list(value),
      labels(names(value), length(value))
    ))
    counts <- vapply(parts, function(part) length(part$columns), 0L)
    of <- rep.int(seq_along(parts), counts)
    join <- function(columns, at) {
      joined <- lapply(seq_along(parts), function(i) {
        parts[[i]]$join(columns[of == i], at)
      })
      names(joined) <- names(value)
      if (is.data.frame(value)) {
        attr(joined, "row.names") <- .set_row_names(length(at))
        class(joined) <- "data.frame"
      }
      joined
    }
    columns <- unlist(lapply(parts, `[[`, "columns"), recursive = FALSE)
    return(list(columns = as.list(columns), join = join))
  }
  if (is.null(value) || is.function(value) || NROW(value) != n) {
    return(list(columns = list(), join = function(columns, at) value))
  }
  named <- function(column) structure(list(column), names = name)
  if (!is.atomic(value)) {
    ## a class with rows of its own, such as a sparse matrix, shows which are
    ## missing, and keeps its values
    byRow <- length(dim(value)) == 2L
    kept <- if (byRow) value[rows, , drop = FALSE] else value[rows]
    missing <- rowSums(is.na(as.matrix(kept))) > 0
    return(list(
      columns = named(ifelse(missing, NA_real_, 0)),
      join = function(columns, at) {
        if (byRow) kept[at, , drop = FALSE] else kept[at]
      }
    ))
  }
  if (length(dim(value)) != 2L) {
    return(list(
      columns = named(value[rows]),
      join = function(columns, at) columns[[1L]]
    ))
  }
  if (is.object(value)) {
    ## one variable, as the matrix of poly(x, 2) is; its class can read missing
    ## values of its own by row, as that of Surv does
    held <- attributes(value)
    held <- held[setdiff(names(held), c("dim", "dimnames"))]
    return(list(
      columns = named(unclass(value)[rows, , drop = FALSE]),
      join = function(columns, at) {
        attributes(columns[[1L]]) <- c(attributes(columns[[1L]]), held)
        columns[[1L]]
      }
    ))
  }
  columns <- lapply(seq_len(ncol(value)), function(j) as.vector(value[rows, j]))
  names(columns) <- labels(colnames(value), ncol(value))
  list(
    columns = columns,
    join = function(columns, at) {
      if (length(columns) == 0L) {
        return(value)
      }
      if (any(vapply(columns, is.object, NA))) {
        names(columns) <- colnames(value)
        attr(columns, "row.names") <- .set_row_names(length(at))
        class(columns) <- "data.frame"
        return(columns)
      }
      matrix(
        unlist(columns, use.names = FALSE),
        ncol = ncol(value),
        dimnames = list(rownames(value)[rows][at], colnames(value))
      )
    }
  )
}

## What 'action' makes of 'columns', a named list with the outcome first, whose
## rows are called 'rowNames': the 'columns' it returns, the positions 'at' of
## its rows among those given, NA where that cannot be told, and the record
## 'omitted' of the rows left out that base R's model frames keep, of class
## "omit" or "exclude", or NULL. Stops where what it returns is no such frame.
applyNaAction <- function(action, columns, rowNames) {
  n <- length(rowNames)
  ids <- make.unique(rowNames)
  frame <- structure(
    columns,
    names = make.unique(names(columns)),
    row.names = ids,
    class = "data.frame"
  )
  ## an action can read which column is the outcome, as na.keepPredictors does
  attr(frame, "terms") <- stats::terms(outcome ~ 1)
  kept <- action(frame)
  if (!is.data.frame(kept)) {
    stop(
      "'na.action' must return a data frame, but it returned an object of class \"",
      class(kept)[1L],
      "\"",
      call. = FALSE
    )
  }
  if (!identical(names(kept), names(frame))) {
    quoted <- function(names) {
      shown <- paste0("'", head(names, 5L), "'", collapse = ", ")
      if (length(names) > 5L) {
        shown <- paste(shown, "and", length(names) - 5L, "more")
      }
      shown
    }
    lost <- setdiff(names(frame), names(kept))
    new <- setdiff(names(kept), names(frame))
    stop(
      "'na.action' must return the columns it is given, in the same order, but it ",
      if (length(lost) > 0L) {
        paste("left out", quoted(lost))
      },
      if (length(lost) > 0L && length(new) > 0L) " and ",
      if (length(new) > 0L) {
        paste("added", quoted(new))
      },
      if (length(lost) == 0L && length(new) == 0L) "changed their order",
      call. = FALSE
    )
  }
  returned <- lapply(seq_along(frame), function(j) kept[[j]])
  m <- nrow(kept)
  record <- attr(kept, "na.action")
  at <- match(row.names(kept), ids)
  ## a function can number the rows it returns anew
  renumbered <- identical(row.names(kept), as.character(seq_len(m)))
  if (renumbered && m == n) {
    at <- seq_len(n)
  } else if (
    renumbered && (all(is.na(at)) || !onlyMissingChanged(frame, returned, at))
  ) {
    isRecord <- inherits(record, c("omit", "exclude")) &&
      is.numeric(record) &&
      all(record %in% seq_len(n)) &&
      !anyDuplicated(as.vector(record)) &&
      length(record) + m == n
    at <- if (isRecord) {
      seq_len(n)[-record]
    } else {
      rowsRecognized(frame, returned)
    }
  }
  omitted <- NULL
  if (m < n && !anyNA(at) && !anyDuplicated(at)) {
    omitted <- setdiff(seq_len(n), at)
    names(omitted) <- rowNames[omitted]
    class(omitted) <- if (inherits(record, "exclude")) "exclude" else "omit"
  }
  names(returned) <- names(columns)
  list(columns = returned, at = at, omitted = omitted)
}

## Whether two columns have the same values, in the same class and levels
sameColumn <- function(x, y) {
  identical(as.vector(x), as.vector(y)) &&
    identical(class(x), class(y)) &&
    identical(levels(x), levels(y))
}

## The rows 'at' of a column or of a matrix that is one
rowsOfColumn <- function(x, at) {
  if (is.null(dim(x))) x[at] else x[at, , drop = FALSE]
}

## Whether the columns 'returned' are those of 'frame' at the rows 'at', where
## those are known, in every value that was not missing there
onlyMissingChanged <- function(frame, returned, at) {
  same <- function(before, after) {
    before <- as.character(rowsOfColumn(before, at[!is.na(at)]))
    after <- as.character(rowsOfColumn(after, !is.na(at)))
    length(before) == length(after) &&
      identical(before[!is.na(before)], after[!is.na(before)])
  }
  all(mapply(same, unclass(frame), returned))
}

## The positions in 'frame' of the rows of the columns 'returned', which have no
## names to tell them by: each that has the values of a row that was missing none
## is that row, the first of those alike the first, and any other is NA.
rowsRecognized <- function(frame, returned) {
  textOf <- function(columns) {
    text <- lapply(columns, function(column) {
      if (is.null(dim(column))) {
        as.character(column)
      } else {
        apply(column, 1L, paste, collapse = "\r")
      }
    })
    make.unique(do.call(paste, c(unname(text), sep = "\r")))
  }
  whole <- which(stats::complete.cases(frame))
  columns <- lapply(unclass(frame), rowsOfColumn, whole)
  whole[match(textOf(returned), textOf(columns))]
}

## Warns where an 'na.action' gave a value to a row that was missing its
## treatment: 'before' is the treatment on the rows it was given, 'after' on
## those it returned, 'at' their positions among the former, NA where not known.
warnTreatmentFilledIn <- function(before, after, at, treatment) {
  known <- sum(is.na(before[at]) & !is.na(at) & !is.na(after))
  ## a row that is not known can be any of the others that were missing theirs
  unknown <- min(
    sum(is.na(at) & !is.na(after)),
    sum(is.na(before[setdiff(seq_along(before), at)]))
  )
  filled <- known + unknown
  if (filled == 0L) {
    return(invisible(NULL))
  }
  warning(
    "'na.action' filled in ",
    variableLabel(treatment, "treatment"),
    ", the treatment, for ",
    if (unknown > 0L) "up to ",
    filled,
    if (filled == 1L) " row" else " rows",
    "; the effects are estimated as if those treatments had been observed",
    call. = FALSE
  )
}

## What 'action' makes of 'variables', as analysisVariable gives them with the
## outcome's first, read within data first on 'rows', positions in the 'n' rows
## of the data, and of 'scores', given scores on 'rows' already or NULL: the
## record 'omitted' and the positions 'at' of applyNaAction and, where it did
## more than leave rows out, the 'values' of each variable and the 'scores' on
## the rows it returned, NULL else. 'rowNames' are the names of 'rows'. NULL
## where it changed nothing. Stops where no row is left, or only rows of one
## treatment, 'z' being the treatment on 'rows' and 'treatment' its expression.
naActionAnswer <- function(
  action,
  variables,
  data,
  env,
  n,
  rows,
  rowNames,
  z,
  treatment,
  scores = NULL
) {
  if (length(rows) == 0L) {
    return(NULL)
  }
  bare <- !is.data.frame(data)
  read <- lapply(variables, function(variable) {
    ## one that cannot be read is the fits' to report
    value <- tryCatch(
      evalAhead(variable$expr, data, env),
      error = function(e) NULL
    )
    ## a part of an expression can be all of a data frame it takes one column of
    if (isTRUE(variable$isPart) && !is.atomic(value)) {
      value <- NULL
    }
    found <- columnsOfVariable(value, n, rows, variable$name, bare)
    c(found, list(value = value))
  })
  if (!is.null(scores)) {
    variables <- c(
      variables,
      list(analysisVariable(NULL, "'method.trt'", "(method.trt)"))
    )
    found <- columnsOfVariable(
      scores,
      length(rows),
      seq_along(rows),
      "(method.trt)"
    )
    read <- c(read, list(found))
  }
  ofVariables <- lapply(read, `[[`, "columns")
  if (length(ofVariables[[1L]]) == 0L) {
    return(NULL)
  }
  columns <- unlist(ofVariables, recursive = FALSE)
  answer <- applyNaAction(action, columns, rowNames)
  at <- answer$at

  missing <- vapply(
    ofVariables,
    function(columns) {
      sum(Reduce(
        `|`,
        lapply(columns, function(column) {
          if (is.null(dim(column))) {
            is.na(column)
          } else {
            rowSums(is.na(column)) > 0
          }
        }),
        logical(length(rows))
      ))
    },
    0L
  )
  names(missing) <- vapply(variables, `[[`, "", "label")
  missing <- missing[missing > 0L]
  why <- if (length(missing) > 0L) paste0(": ", missingCountsText(missing))
  if (length(at) == 0L) {
    stop("'na.action' leaves out every row", why, call. = FALSE)
  }
  of <- rep.int(seq_along(read), lengths(ofVariables))
  isTreatment <- vapply(
    variables,
    function(variable) identical(variable$expr, treatment),
    NA
  )
  after <- answer$columns[of == which(isTreatment)[1L]][[1L]]
  warnTreatmentFilledIn(z, after, at, treatment)
  values <- unique(as.character(z[!is.na(z)]))
  left <- unique(as.character(after))
  if (
    length(at) < length(rows) &&
      length(values) > 1L &&
      length(left) == 1L &&
      !is.na(left)
  ) {
    stop(
      "'na.action' leaves only rows where ",
      variableLabel(treatment, "treatment"),
      " is ",
      left,
      ", and an effect needs both treatment groups",
      why,
      call. = FALSE
    )
  }

  isCut <- !anyNA(at) &&
    !is.unsorted(at, strictly = TRUE) &&
    all(mapply(
      function(before, after) sameColumn(rowsOfColumn(before, at), after),
      columns,
      answer$columns
    ))
  if (isCut) {
    return(
      if (!is.null(answer$omitted)) list(omitted = answer$omitted, at = at)
    )
  }
  joined <- lapply(seq_along(read), function(i) {
    read[[i]]$join(answer$columns[of == i], at)
  })
  result <- list(omitted = answer$omitted, at = at)
  if (!is.null(scores)) {
    result$scores <- joined[[length(joined)]]
  }
  result$values <- Map(
    function(value, one) {
      list(
        value = value,
        before = one$value,
        byRow = length(one$columns) > 0L
      )
    },
    joined[seq_along(joined) <= length(joined) - !is.null(scores)],
    read[seq_along(read) <= length(read) - !is.null(scores)]
  )
  result
}

## 'e' with each expression in it that 'swaps' has, a list of an expression
## ('from') and what is read in its place ('to') each, replaced.
swapTerms <- function(e, swaps) {
  for (swap in swaps) {
    if (identical(e, swap$from)) {
      return(swap$to)
    }
  }
  if (is.call(e) && !identical(e[[1L]], quote(`function`))) {
    for (i in seq_along(e)[-1L]) {
      if (identical(e[[i]], quote(expr = ))) {
        next
      }
      swapped <- swapTerms(e[[i]], swaps)
      if (!identical(swapped, e[[i]])) {
        e[[i]] <- swapped
      }
    }
  }
  e
}

## The 'call' and the 'env' to read it in, once each variable of 'variables' has
## the value 'answer' (naActionAnswer) gives it: a variable under its own name, in
## the copy of 'data' that the call then names, or in a child of 'env' where there
## is no data, and an expression as a column of its own, which 'swap', a function
## of an expression, writes in its place. The data have the rows returned, 'rows'
## being the positions in them of those given, and the call no 'subset'. 'taken'
## are names that no column made can have, 'added' those of the columns that are
## not among the data's, and 'read' has, for each made of a predictor or an
## offset, the expression that reads it on new rows.
withValuesReturned <- function(
  call,
  env,
  data,
  variables,
  answer,
  rows,
  rowNames,
  treatment,
  taken
) {
  env <- new.env(parent = env)
  taken <- c(taken, names(data), all.vars(call))
  freeName <- function(name) {
    while (name %in% taken) {
      name <- paste0(name, "_")
    }
    taken <<- c(taken, name)
    name
  }
  given <- data
  if (is.data.frame(data)) {
    data <- as.data.frame(data)[rows[answer$at], , drop = FALSE]
    row.names(data) <- if (anyNA(answer$at)) {
      NULL
    } else {
      make.unique(rowNames[answer$at])
    }
    names(data) <- names(given)
  }
  swaps <- list()
  read <- list()
  columns <- names(data)
  for (i in seq_along(variables)) {
    expr <- variables[[i]]$expr
    value <- answer$values[[i]]$value
    isTreatment <- identical(expr, treatment)
    if (!answer$values[[i]]$byRow) {
      ## one number for every row is that of the data as they were given
      if (is.language(expr) && is.atomic(value) && length(value) == 1L) {
        swaps[[length(swaps) + 1L]] <- list(from = expr, to = value)
      }
      next
    }
    if (is.symbol(expr) && !isDotsElement(expr)) {
      name <- as.character(expr)
    } else {
      isCall <- is.call(expr)
      name <- freeName(
        if (!isCall || (!isTreatment && nchar(variables[[i]]$name) > 500L)) {
          ".bartc.variable"
        } else if (isTreatment) {
          make.names(paste0(deparse(expr), collapse = ""))
        } else {
          variables[[i]]$name
        }
      )
      swaps[[length(swaps) + 1L]] <- list(from = expr, to = as.symbol(name))
      if (
        isCall && !isTreatment && i > 1L && !holdsTrainingRows(expr, given, env)
      ) {
        read[[name]] <- stats::makepredictcall(answer$values[[i]]$before, expr)
      }
    }
    if (isTreatment && is.call(expr) && !is.data.frame(data)) {
      ## the fits without a data frame name a treatment for its expression
      attr(value, "written") <- expr
    }
    ## the offsets of a hurdle fit's parts, held in a list, are no column
    if (is.list(data) && !(is.list(value) && !is.object(value))) {
      data[[name]] <- value
    } else {
      env[[name]] <- value
    }
  }
  if (is.list(data)) {
    name <- freeName("data")
    env[[name]] <- data
    call[["data"]] <- as.symbol(name)
  }
  if (!is.null(call[["subset"]])) {
    call[["subset"]] <- NULL
  }
  list(
    call = call,
    env = env,
    swap = function(e) swapTerms(e, swaps),
    added = setdiff(names(data), columns),
    read = read
  )
}

## newdata given the columns that a fit read in place of expressions whose values
## an 'na.action' returned, each the value there of the expression 'read' has,
## which finds what is no column where the fit did, as that of a formula does.
withReadColumns <- function(x, read) {
  env <- attr(read, ".Environment")
  for (name in setdiff(names(read), names(x))) {
    value <- tryCatch(eval(read[[name]], x, env), error = function(e) NULL)
    if (is.null(value) || is.function(value)) {
      next
    }
    if (NROW(value) == nrow(x)) {
      x[[name]] <- value
    } else if (length(value) == 1L) {
      x[[name]] <- rep_len(value, nrow(x))
    }
  }
  x
}

## The call to bartc with its 'na.action' answered: 'subset' is the positions of
## the rows left, bound in a child of 'env', where that only leaves rows out, and
## its variables are read from a copy of the data else, both of which every
## model and average then reads. 'args.rsp', 'args.trt', 'method.trt' and
## 'useScores', whether the response model or its average reads propensity
## scores that are given, say which variables the analysis uses, and 'written'
## what was written for those that came through a function's '...'. Returns the
## call, its environment, the record of the rows left out ('omitted'), their
## treatment ('excluded') and given scores on the rows left ('scores'), each
## NULL where nothing changed, and 'added' and 'read' of withValuesReturned; or
## NULL where the call has no 'na.action' to apply.
withNaActionApplied <- function(
  matchedCall,
  env,
  args.rsp,
  args.trt,
  method.trt,
  useScores,
  written = list()
) {
  if ("na.action" %not_in% names(matchedCall)) {
    return(NULL)
  }
  action <- naActionToApply(matchedCall[["na.action"]], env)
  if (is.null(action)) {
    return(NULL)
  }
  given <- matchedCall
  matchedCall[["na.action"]] <- NULL
  result <- list(call = matchedCall, env = env)
  ## what the fits find wrong with these is theirs to report
  read <- tryCatch(
    {
      data <- if (!is.null(matchedCall[["data"]])) {
        eval(matchedCall[["data"]], env)
      }
      y <- evalAhead(matchedCall[["response"]], data, env)
      n <- if (is.data.frame(data)) nrow(data) else NROW(y)
      rowNames <- if (is.data.frame(data)) rownames(data)
      rows <- if (is.null(matchedCall[["subset"]])) {
        seq_len(n)
      } else {
        normalizeBCFSubset(
          evalAhead(matchedCall[["subset"]], data, env),
          n,
          rowNames
        )
      }
      z <- oneColumn(evalAhead(matchedCall[["treatment"]], data, env))
      if (NROW(z) != n || !is.null(dim(z))) NULL else list(z = z[rows])
    },
    error = function(e) NULL
  )
  if (is.null(read)) {
    return(result)
  }

  ## what each model reads, its own list of arguments governing
  callOf <- function(argName, args, offset) {
    call <- matchedCall
    call["offset"] <- list(matchedCall[[offset]])
    if (hasArgsList(matchedCall[[argName]], args)) {
      call <- addArgsList(call, matchedCall[[argName]], args, argName)
    }
    call
  }
  ofArguments <- function(...) {
    exprs <- Filter(Negate(is.null), list(...))
    ## a hurdle fit's list( ) of offsets has one for each part
    exprs <- unlist(
      lapply(exprs, function(expr) {
        if (isListCall(expr)) as.list(expr)[-1L] else list(expr)
      }),
      recursive = FALSE
    )
    unname(Map(
      analysisVariable,
      exprs,
      paste0("'", names(exprs), "'"),
      paste0("(", names(exprs), ")")
    ))
  }
  ofResponse <- callOf("args.rsp", args.rsp, "offset.rsp")
  outcome <- list(matchedCall[["response"]])
  names(outcome) <- variableLabel(outcome[[1L]], "response")
  variables <- c(
    asAnalysisVariables(
      c(outcome, modelVariables(ofResponse, env, TRUE)),
      ofResponse,
      written
    ),
    ofArguments(
      weights = matchedCall[["weights"]],
      weights.rsp = matchedCall[["weights.rsp"]],
      offset.rsp = ofResponse[["offset"]]
    )
  )
  scores <- if (is.numeric(method.trt)) method.trt
  if (is.null(scores) && !identical(method.trt[1L], "none")) {
    ofTreatment <- callOf("args.trt", args.trt, "offset.trt")
    variables <- c(
      variables,
      asAnalysisVariables(
        modelVariables(ofTreatment, env, FALSE),
        ofTreatment,
        written
      ),
      ofArguments(
        offset.trt = ofTreatment[["offset"]],
        ## a glm alone is fit with weights
        weights = if (identical(method.trt[1L], "glm")) ofTreatment[["weights"]]
      )
    )
  }
  treatment <- matchedCall[["treatment"]]
  variables <- withTreatmentApart(variables, treatment)

  onSubset <- NROW(scores) %in% c(n, length(rows))
  if (!is.null(scores) && onSubset) {
    scores <- givenScoresOnRowsKept(scores, given, env)
  }
  if (is.null(rowNames)) {
    rowNames <- as.character(seq_len(n))
  }
  answer <- naActionAnswer(
    action,
    variables,
    data,
    env,
    n,
    rows,
    rowNames[rows],
    read$z,
    treatment,
    if (onSubset && useScores) scores
  )
  if (is.null(answer)) {
    return(result)
  }

  at <- answer$at
  if (!is.null(answer$scores)) {
    scores <- answer$scores
  } else if (!is.null(scores)) {
    ## scores can also be those of a fit that left out the same rows
    if (onSubset) {
      scores <- rowsOfColumn(scores, at)
    } else if (NROW(scores) != length(at)) {
      givenScoresOnRowsKept(scores, given, env)
    }
  }
  result$omitted <- answer$omitted
  result$excluded <- read$z[answer$omitted]
  result$scores <- scores
  if (is.null(answer$values)) {
    name <- uniqueName("completeRows", matchedCall, env)
    result$env <- new.env(parent = env)
    result$env[[name]] <- rows[at]
    result$call[["subset"]] <- as.symbol(name)
    return(result)
  }

  changed <- withValuesReturned(
    matchedCall,
    env,
    data,
    variables,
    answer,
    rows,
    rowNames[rows],
    treatment,
    unlist(lapply(variables, function(variable) all.vars(variable$expr)))
  )
  call <- changed$call
  equations <- c("confounders", "parametric")
  swapIn <- function(argument, expr) {
    if (argument %in% equations) {
      expr <- equationAhead(expr, env, argument)
    }
    changed$swap(expr)
  }
  readByName <- c(
    equations,
    "response",
    "treatment",
    "group.by",
    "weights",
    "weights.rsp",
    "offset.rsp",
    "offset.trt"
  )
  for (argument in intersect(names(call), readByName)) {
    call[argument] <- list(swapIn(argument, call[[argument]]))
  }
  for (argName in c("args.rsp", "args.trt")) {
    ## a list( ) call written out is not evaluated
    args <- if (!isListCall(call[[argName]])) {
      if (argName == "args.rsp") args.rsp else args.trt
    }
    if (!hasArgsList(call[[argName]], args)) {
      next
    }
    elements <- as.list(addArgsList(quote(f()), call[[argName]], args, argName))
    elements <- elements[-1L]
    for (argument in intersect(names(elements), c(readByName, "offset"))) {
      elements[argument] <- list(swapIn(argument, elements[[argument]]))
    }
    call[[argName]] <- as.call(c(quote(list), elements))
  }
  result$call <- call
  result$env <- changed$env
  result$added <- changed$added
  if (is.data.frame(data)) {
    result$read <- structure(changed$read, .Environment = env)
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

## An 'na.action' given to bartc or bcf that leaves rows out does so once,
## before anything is fit: a row of 'subset' that is missing a value of any
## variable the analysis uses is in no model and in no average. Only one written
## in the call counts, never R's option of that name.

## The function that 'expr', an 'na.action' as written, gives, or NULL where it
## leaves no row out: for NULL, na.pass and na.fail, which withoutNaAction reads.
naActionLeavingOut <- function(expr, env) {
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

## The columns of 'value' that have one value for each of the 'n' rows of the
## data, cut to 'rows': those of a data frame or a list one by one, a matrix as
## it is. A value of any other length is left to the fits.
columnsOnRows <- function(value, n, rows) {
  if (is.data.frame(value) || (is.list(value) && !is.object(value))) {
    found <- lapply(unname(as.list(value)), columnsOnRows, n, rows)
    return(unlist(found, recursive = FALSE))
  }
  if (is.null(value) || is.function(value) || NROW(value) != n) {
    return(list())
  }
  column <- if (length(dim(value)) == 2L) {
    ## a class can read missing values of its own by row, as that of Surv does
    if (is.atomic(value)) {
      value <- unclass(value)
    }
    value[rows, , drop = FALSE]
  } else {
    value[rows]
  }
  ## na.omit looks for missing values in vectors and matrices alone
  if (!is.atomic(column)) {
    column <- ifelse(rowSums(is.na(as.matrix(column))) > 0, NA_real_, 0)
  }
  list(column)
}

## The rows that 'action' leaves out of 'columns', a list with the outcome
## first, as positions in them named by 'rowNames': the record that base R's
## model frames keep, of class "omit" or "exclude". NULL where it leaves out
## none.
rowsLeftOut <- function(action, columns, rowNames) {
  n <- length(rowNames)
  ids <- paste0("row", seq_len(n))
  frame <- structure(
    columns,
    names = paste0("variable", seq_along(columns)),
    row.names = ids,
    class = "data.frame"
  )
  ## an action can read which column is the outcome, as na.keepPredictors does
  attr(frame, "terms") <- stats::terms(outcome ~ 1)
  kept <- action(frame)
  at <- if (is.data.frame(kept)) match(row.names(kept), ids) else NA
  if (
    anyNA(at) ||
      is.unsorted(at, strictly = TRUE) ||
      !identical(names(kept), names(frame)) ||
      !isTRUE(all.equal(
        as.list(frame[at, , drop = FALSE]),
        as.list(kept),
        check.attributes = FALSE
      ))
  ) {
    stop(
      "'na.action' must return the data it is given with rows left out and nothing else changed; ",
      "to fill in missing values, do so before the call",
      call. = FALSE
    )
  }
  if (length(at) == n) {
    return(NULL)
  }
  omitted <- setdiff(seq_len(n), at)
  names(omitted) <- rowNames[omitted]
  class(omitted) <- if (inherits(attr(kept, "na.action"), "exclude")) {
    "exclude"
  } else {
    "omit"
  }
  omitted
}

## The rows of 'rows', positions in the 'n' rows of the data, that 'action'
## leaves out for the values of 'exprs', a list of expressions with the
## outcome's first, read within data first, and of 'given', a list of values on
## 'rows' already; the record of rowsLeftOut. The names of both are for
## messages alone, and two variables can share one. Stops where no row is
## left, or only rows of one treatment, 'z' being the treatment on 'rows' and
## 'treatment' its expression.
rowsWithMissingLeftOut <- function(
  action,
  exprs,
  data,
  env,
  n,
  rows,
  rowNames,
  z,
  treatment,
  given = list()
) {
  if (length(rows) == 0L) {
    return(NULL)
  }
  read <- lapply(exprs, function(expr) {
    ## one that cannot be read is the fits' to report
    value <- tryCatch(evalAhead(expr, data, env), error = function(e) NULL)
    columnsOnRows(value, n, rows)
  })
  read <- c(read, lapply(given, list))
  columns <- unlist(unname(read), recursive = FALSE)
  if (length(columns) == 0L) {
    return(NULL)
  }
  omitted <- rowsLeftOut(action, columns, rowNames)
  if (is.null(omitted)) {
    return(NULL)
  }

  missing <- vapply(
    read,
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
  missing <- missing[missing > 0L]
  why <- if (length(missing) > 0L) paste0(": ", missingCountsText(missing))
  if (length(omitted) == length(rows)) {
    stop("'na.action' leaves out every row", why, call. = FALSE)
  }
  values <- unique(as.character(z[!is.na(z)]))
  left <- unique(as.character(z[-omitted]))
  if (length(values) > 1L && length(left) == 1L && !is.na(left)) {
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
  omitted
}

## The call to bartc with its 'na.action' answered: where that leaves rows out,
## 'subset' is the positions of the rows left, bound in a child of 'env', which
## every model and average then reads. 'args.rsp', 'args.trt', 'method.trt' and
## 'useScores', whether the response model or its average reads propensity
## scores that are given, say which variables the analysis uses. Returns the
## call, its environment, the record of the rows left out ('omitted'), their
## positions in the data ('rows'), and given scores on the rows left
## ('scores'), each NULL where no row is left out; or NULL where the call has
## no 'na.action' that leaves rows out.
withRowsLeftOut <- function(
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
  action <- naActionLeavingOut(matchedCall[["na.action"]], env)
  if (is.null(action)) {
    return(NULL)
  }
  written <- matchedCall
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
  ofResponse <- callOf("args.rsp", args.rsp, "offset.rsp")
  outcome <- list(matchedCall[["response"]])
  names(outcome) <- variableLabel(outcome[[1L]], "response")
  exprs <- c(
    outcome,
    modelVariables(ofResponse, env, TRUE),
    list(
      "'weights'" = matchedCall[["weights"]],
      "'weights.rsp'" = matchedCall[["weights.rsp"]],
      "'offset.rsp'" = ofResponse[["offset"]]
    )
  )
  scores <- if (is.numeric(method.trt)) method.trt
  if (is.null(scores) && !identical(method.trt[1L], "none")) {
    ofTreatment <- callOf("args.trt", args.trt, "offset.trt")
    exprs <- c(
      exprs,
      modelVariables(ofTreatment, env, FALSE),
      list("'offset.trt'" = ofTreatment[["offset"]]),
      ## a glm alone is fit with weights
      if (identical(method.trt[1L], "glm")) {
        list("'weights'" = ofTreatment[["weights"]])
      }
    )
  }
  exprs <- exprs[!vapply(exprs, is.null, NA)]
  exprs <- exprs[!duplicated(exprs)]

  onSubset <- NROW(scores) %in% c(n, length(rows))
  if (!is.null(scores) && onSubset) {
    scores <- givenScoresOnRowsKept(scores, written, env)
  }
  omitted <- rowsWithMissingLeftOut(
    action,
    exprs,
    data,
    env,
    n,
    rows,
    if (is.null(rowNames)) as.character(rows) else rowNames[rows],
    read$z,
    matchedCall[["treatment"]],
    if (!is.null(scores) && onSubset && useScores) {
      list("'method.trt'" = scores)
    }
  )
  if (is.null(omitted)) {
    return(result)
  }

  if (!is.null(scores)) {
    ## scores can also be those of a fit that left out the same rows
    if (onSubset) {
      scores <- if (is.null(dim(scores))) {
        scores[-omitted]
      } else {
        scores[-omitted, , drop = FALSE]
      }
    } else if (NROW(scores) != length(rows) - length(omitted)) {
      givenScoresOnRowsKept(scores, written, env)
    }
  }
  name <- uniqueName("completeRows", matchedCall, env)
  result$env <- new.env(parent = env)
  result$env[[name]] <- rows[-omitted]
  result$call[["subset"]] <- as.symbol(name)
  result$omitted <- omitted
  result$rows <- rows[omitted]
  result$scores <- scores
  result
}

## The treatment of the rows an 'na.action' left out, at 'rows' of the data, as
## 0 and 1, NA where it is missing or no level in use: 'call' has the treatment
## as the fits read it.
treatmentOfRowsLeftOut <- function(call, env, rows) {
  z <- treatmentAndRows(call, env)$z
  as.numeric(treatmentCoded(z)[rows])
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

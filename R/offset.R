## The offset of a bartc fit is the outcome's: it goes to the response model
## and to no propensity model, which reads only one given in args.trt. It
## travels as the response fit's weights do, as the expression written, so that
## predict can read it on new rows, or as values where the arguments are bare
## vectors.

## Checks the response model's offset before anything is fit: args.rsp's, which
## governs there, or the call's. It is one number or one per row of data, read
## within data first, and none is missing on the rows modeled, whose outcomes
## are all predicted. 'treatment' is the treatment as the caller wrote it and
## 'recoded' whether the fits read it coded from a factor. Returns whether there
## is an offset; one that is NULL is none.
outcomeHasOffset <- function(matchedCall, args.rsp, env, treatment, recoded) {
  argsExpr <- matchedCall[["args.rsp"]]
  inArgs <- hasArgsList(argsExpr, args.rsp) &&
    "offset" %in% argsListNames(argsExpr, args.rsp)
  written <- is.call(argsExpr) && identical(argsExpr[[1L]], quote(list))
  expr <- if (!inArgs) {
    matchedCall[["offset"]]
  } else if (written) {
    argsExpr[["offset"]]
  } else {
    args.rsp[["offset"]]
  }
  if (is.null(expr)) {
    return(FALSE)
  }

  data <- if (!is.null(matchedCall[["data"]])) {
    eval(matchedCall[["data"]], env)
  }
  value <- eval(expr, data, env)
  if (is.null(value)) {
    return(FALSE)
  }
  if (!is.numeric(value) || !is.null(dim(value))) {
    stop(
      "'offset' must be one number or a numeric vector with one value for each row",
      call. = FALSE
    )
  }
  n <- if (is.data.frame(data)) {
    nrow(data)
  } else {
    NROW(eval(matchedCall[["response"]], data, env))
  }
  if (length(value) %not_in% c(1L, n)) {
    stop(
      "'offset' must be one number or have one value for each row (",
      n,
      "), but its length is ",
      length(value),
      call. = FALSE
    )
  }
  rows <- seq_len(n)
  if (!is.null(matchedCall[["subset"]])) {
    rows <- normalizeBCFSubset(
      eval(matchedCall[["subset"]], data, env),
      n,
      if (is.data.frame(data)) rownames(data) else NULL
    )
  }
  value <- rep_len(value, n)[rows]
  if (anyNA(value)) {
    stop(
      "'offset' is missing at ",
      listRows(rows[is.na(value)]),
      "; give every row a value, or leave the rows out with subset",
      call. = FALSE
    )
  }
  if (!all(is.finite(value))) {
    bad <- rows[!is.finite(value)]
    stop(
      "'offset' must be finite, which ",
      listRows(bad),
      if (length(bad) > 1L) " are not" else " is not",
      call. = FALSE
    )
  }

  ## an offset that reads the treatment differs between a row's two outcomes,
  ## and is read at each by setting the treatment's column
  columns <- intersect(all.vars(treatment), names(data))
  readsTreatment <- containsTerm(expr, treatment) ||
    any(columns %in% all.vars(expr))
  if (
    readsTreatment &&
      (recoded || !is.symbol(treatment) || !is.data.frame(data))
  ) {
    stop(
      "'offset' reads the treatment, so it is read again at the treatment a row did not get, which ",
      "needs the treatment to be a 0/1 or logical column of a data frame given as 'data'",
      call. = FALSE
    )
  }
  TRUE
}

## Whether 'term' is written anywhere in the expression 'expr'
containsTerm <- function(expr, term) {
  identical(expr, term) ||
    (is.call(expr) &&
      any(vapply(as.list(expr), function(e) containsTerm(e, term), NA)))
}

## The treatment a row did not get, for a logical, 0/1 or two-level factor one
otherTreatment <- function(z) {
  if (is.logical(z)) {
    !z
  } else if (is.factor(z)) {
    factor(levels(z)[3L - as.integer(z)], levels = levels(z))
  } else {
    1 - z
  }
}

## The offset of the test rows of a response fit, for the data call 'dataCall':
## those of the rows modeled ('rows', positions in 'data') at the treatment
## they did not get, then those of the rows with a missing response at the one
## they got. They are the same rows as the fit's, so each has its own offset, a
## vector's value as it is and an expression read on data with the treatment
## set. NULL without an offset.
offsetOfTestRows <- function(
  dataCall,
  data,
  treatmentName,
  rows,
  missingRows
) {
  expr <- dataCall[["offset"]]
  if (is.null(expr)) {
    return(NULL)
  }
  env <- environment(dataCall[[2L]])
  read <- function(data) {
    rep_len(as.double(eval(expr, data, env)), nrow(data))[rows]
  }
  flipped <- data
  flipped[[treatmentName]] <- otherTreatment(data[[treatmentName]])
  c(read(flipped), if (any(missingRows)) read(data)[missingRows])
}

## How much an offset expression of the columns of 'data' adds under treatment
## over control, one value for each of the 'n' rows; NULL where it does not
## read the treatment, whose effect it then has no part in.
offsetTreatmentEffect <- function(expr, data, treatmentName, n, env) {
  if (!is.list(data) || treatmentName %not_in% all.vars(expr)) {
    return(NULL)
  }
  at <- function(value) {
    if (is.logical(data[[treatmentName]])) {
      value <- as.logical(value)
    }
    data[[treatmentName]] <- rep_len(value, n)
    rep_len(as.double(eval(expr, data, env)), n)
  }
  at(1) - at(0)
}

## The offset predict is given for the 'n' rows of newdata, checked.
checkNewRowsOffset <- function(offset, n) {
  if (!is.numeric(offset) || length(offset) %not_in% c(1L, n)) {
    stop(
      "'offset' must be one number or have one value for each row of 'newdata' (",
      n,
      ")",
      call. = FALSE
    )
  }
  offset <- as.vector(offset)
  if (anyNA(offset)) {
    stop(
      "'offset' is missing at ",
      listRows(which(is.na(offset))),
      " of 'newdata'; give every row a value, or leave the rows out",
      call. = FALSE
    )
  }
  offset
}

## A prediction on new rows by one of bartc's two fits, whose refusal of an
## offset that has no value there is said in bartc's terms: what predict is
## given is the response model's.
withBartcOffsetMessage <- function(expr, model = c("response", "propensity")) {
  model <- match.arg(model)
  say <- function(e) {
    message <- sub(
      "; give predict an 'offset' for them.*$",
      "",
      conditionMessage(e)
    )
    ofTraining <- grepl(
      "one value for each training row",
      message,
      fixed = TRUE
    )
    message <- if (model == "response") {
      paste0(
        message,
        "; give predict an 'offset' for them",
        if (ofTraining) {
          ", or use fitted or extract if they are the training rows"
        }
      )
    } else {
      paste0(
        sub("the fit's", "the propensity model's", message, fixed = TRUE),
        "; refit with it as a column of 'data' that 'newdata' has as well"
      )
    }
    stop(message, call. = FALSE)
  }
  ## a hurdle fit raises its part's refusal again without the class
  asked <- "; give predict an 'offset' for them"
  withCallingHandlers(expr, error = function(e) {
    if (
      inherits(e, c("dbartsOffsetRowsError", "stan4bartOffsetRowsError")) ||
        grepl(asked, conditionMessage(e), fixed = TRUE)
    ) {
      say(e)
    }
  })
}

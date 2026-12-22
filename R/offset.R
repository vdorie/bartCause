## The offset of a bartc fit is the outcome's: it goes to the response model
## and to no propensity model, which reads only one given in args.trt. It
## travels as the response fit's weights do, as the expression written, so that
## predict can read it on new rows, or as values where the arguments are bare
## vectors.

## The names of a call or an args list, with a prefix of 'offset' written out:
## it is the fits' argument of that name, which partial matching would find past
## what is checked and reported by the full name
offsetNameInFull <- function(names) {
  if (is.null(names)) {
    return(NULL)
  }
  short <- nzchar(names) & startsWith(rep_len("offset", length(names)), names)
  names[short] <- "offset"
  if (sum(short) > 1L) {
    stop(
      "formal argument 'offset' matched by multiple actual arguments",
      call. = FALSE
    )
  }
  names
}

## Whether a name is one the fits would read as the offset of their test rows,
## in dbarts' or stan4bart's spelling, in full or abbreviated
namesTestOffset <- function(names) {
  nchar(names) > nchar("offset.") &
    (startsWith(rep_len("offset.test", length(names)), names) |
      startsWith(rep_len("offset_test", length(names)), names))
}

## Checks the response model's offset before anything is fit: args.rsp's, which
## governs there, or the call's. It is one number or one per row of data, read
## within data first, and none is missing on the rows modeled, whose outcomes
## are all predicted. 'treatment' is the treatment as the caller wrote it and
## 'recoded' whether the fits read it coded from a factor. 'forwarded' has the
## arguments that came through a caller's '...', and args.rsp, as they were
## written. Returns whether there is an offset; one that is NULL is none.
outcomeHasOffset <- function(
  matchedCall,
  args.rsp,
  env,
  treatment,
  recoded,
  forwarded = NULL
) {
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
  ## a forwarded one can be read as a value, the same at both treatments, where
  ## it was written with the treatment
  given <- list(offset = expr, treatment = treatment)
  if (inArgs) {
    argsGiven <- forwarded[["args.rsp"]]
    forwarded[["offset"]] <- if (is.call(argsGiven)) {
      names(argsGiven) <- offsetNameInFull(names(argsGiven))
      argsGiven[["offset"]]
    }
  }
  known <- intersect(names(given), names(forwarded))
  given[known] <- forwarded[known]
  hidden <- !readsTreatment && containsTerm(given$offset, given$treatment)
  if (hidden && inArgs) {
    stop(
      "'offset' in 'args.rsp' uses the treatment, so its value is needed at both treatments; ",
      "give it as the 'offset' argument of 'bartc' instead",
      call. = FALSE
    )
  }
  if (
    hidden ||
      (readsTreatment &&
        (recoded || !is.symbol(treatment) || !is.data.frame(data)))
  ) {
    refuseOffsetOfTreatment(
      "a 0/1 or logical column of the data frame given as 'data'"
    )
  }
  TRUE
}

## Stops where an offset uses a treatment that cannot be set to its other value
## for the offset to be read there. 'form' is the treatment it can be read at.
refuseOffsetOfTreatment <- function(form) {
  stop(
    "'offset' uses the treatment, so its value is needed at both treatments; the treatment must then be ",
    form,
    call. = FALSE
  )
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

## How much an offset expression adds under treatment over control, one value
## for each of the 'n' rows; NULL where it does not read the treatment, whose
## effect it then has no part in. It is read in the columns of 'data', NULL for
## none, then in 'env'.
offsetTreatmentEffect <- function(expr, data, treatmentName, n, env) {
  if (treatmentName %not_in% all.vars(expr)) {
    return(NULL)
  }
  data <- as.list(data)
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
## given is the response model's. 'written' is that model's offset as the call
## to bartc wrote it, where the fit keeps its call.
withBartcOffsetMessage <- function(
  expr,
  model = c("response", "propensity"),
  written = NULL
) {
  model <- match.arg(model)
  asked <- "; give predict an 'offset' for them"
  say <- function(e) {
    message <- sub(paste0(asked, ".*$"), "", conditionMessage(e))
    ofTraining <- grepl(
      "one value for each training row",
      message,
      fixed = TRUE
    )
    message <- if (model == "response") {
      paste0(
        withWrittenOffset(message, written),
        asked,
        if (ofTraining) {
          ", or use fitted or extract if they are the training rows"
        }
      )
    } else {
      paste0(
        sub("the fit's", "the propensity model's", message, fixed = TRUE),
        propensityOffsetRemedy
      )
    }
    stop(message, call. = FALSE)
  }
  ## a hurdle fit raises its part's refusal again without the class
  withCallingHandlers(expr, error = function(e) {
    if (
      inherits(e, c("dbartsOffsetRowsError", "stan4bartOffsetRowsError")) ||
        grepl(asked, conditionMessage(e), fixed = TRUE)
    ) {
      say(e)
    }
  })
}

propensityOffsetRemedy <-
  "; refit with it as a column of 'data' that 'newdata' has as well"

## A message that quotes the offset of a call forwarded through '...' by the
## names resolveForwardedDots made for it, with the offset as 'written' in
## their place, or without that the names they were made from
withWrittenOffset <- function(message, written) {
  quoted <- regmatches(message, regexpr("given as '.*', which", message))
  if (length(quoted) == 0L || !grepl("\\.offset\\b", quoted)) {
    return(message)
  }
  shown <- if (!is.null(written)) {
    describeOffset(written)
  } else if (grepl("'.offset'", quoted, fixed = TRUE)) {
    "a numeric vector"
  } else {
    sub(
      "^given as (.*), which$",
      "\\1",
      gsub(".offset.", "", quoted, fixed = TRUE)
    )
  }
  sub(quoted, paste0("given as ", shown, ", which"), message, fixed = TRUE)
}

## An offset as written, for a message, as dbarts describes it
describeOffset <- function(expr) {
  if (!is.language(expr)) {
    return("a numeric vector")
  }
  shown <- paste0(deparse(expr, width.cutoff = 500L), collapse = "")
  if (nchar(shown) > 60L) {
    shown <- paste0(substr(shown, 1L, 57L), "...")
  }
  paste0("'", shown, "'")
}

## Which of 'columns' an expression reads. The name of a function called is not
## one, nor is the name after $ or @, a member's.
columnsRead <- function(expr, columns) {
  if (is.symbol(expr)) {
    return(intersect(as.character(expr), columns))
  }
  if (!is.call(expr)) {
    return(character())
  }
  head <- if (is.symbol(expr[[1L]])) as.character(expr[[1L]]) else ""
  if (head %in% c("::", ":::", "function")) {
    return(character())
  }
  parts <- if (head %in% c("$", "@")) {
    as.list(expr)[2L]
  } else {
    as.list(expr)[-1L]
  }
  unique(unlist(lapply(parts, columnsRead, columns)))
}

## Whether an offset expression holds one value for each training row that was
## not read from the columns of 'data': a plain vector, or one beside a column
## in o + x. Its values are then those rows' own, however many rows it meets.
## One number belongs to every row, as does what reads only columns; a vector
## that a column indexes is a table, unless it is as long as the training data.
## The rule is dbarts' and stan4bart's for their own fits, for a glm to follow.
holdsTrainingRows <- function(expr, data, env) {
  columns <- names(data)
  n <- nrow(data)
  ## a part that draws random numbers leaves the stream as it was
  seed <- .GlobalEnv[[".Random.seed"]]
  on.exit(
    if (!is.null(seed)) {
      .GlobalEnv[[".Random.seed"]] <- seed
    } else {
      suppressWarnings(rm(list = ".Random.seed", envir = .GlobalEnv))
    }
  )
  ## the count of values of a part that reads no column, 0 where it has none
  count <- function(e) {
    tryCatch(
      suppressWarnings(NROW(eval(e, NULL, env))),
      error = function(e) 0L
    )
  }
  readsColumn <- function(e) length(columnsRead(e, columns)) > 0L
  if (!readsColumn(expr)) {
    return(count(expr) != 1L)
  }
  holds <- function(e) {
    if (!readsColumn(e)) {
      return(count(e) == n)
    }
    if (is.symbol(e)) {
      return(FALSE)
    }
    parts <- as.list(e)[-1L]
    indexes <- is.symbol(e[[1L]]) && as.character(e[[1L]]) %in% c("[", "[[")
    if (indexes && !readsColumn(parts[[1L]])) {
      return(count(parts[[1L]]) == n || any(vapply(parts[-1L], holds, NA)))
    }
    any(vapply(parts, holds, NA))
  }
  n > 1L && holds(expr)
}

## What predict needs of a glm propensity model's own offset: the expression,
## whether its values are the training rows' own, and the columns of 'data' it
## reads. NULL without one.
glmOffsetRecord <- function(expr, data, env) {
  if (is.null(expr)) {
    return(NULL)
  }
  list(
    expr = expr,
    trainingRows = holdsTrainingRows(expr, data, env),
    columns = columnsRead(expr, names(data))
  )
}

## A glm or glmer propensity model's scores on new rows. Its own offset is read
## on them, and refused where it has no value there, as a BART propensity
## model's is: predict.glm would reuse a vector's values, and predict.merMod
## reads no offset given as an argument, which is added here to the link.
predictGLMScores <- function(fit, newdata, offset, ...) {
  if (is.null(offset)) {
    return(predict(fit, newdata, type = "response", ...))
  }
  env <- environment(formula(fit))
  value <- if (
    !offset$trainingRows && all(offset$columns %in% names(newdata))
  ) {
    tryCatch(
      as.double(eval(offset$expr, newdata, env)),
      error = function(e) NULL
    )
  }
  if (length(value) %not_in% c(1L, nrow(newdata)) || is.null(value)) {
    stop(
      "the propensity model's 'offset' was given as ",
      describeOffset(offset$expr),
      if (offset$trainingRows) {
        ", which has one value for each training row and none for the rows of 'newdata'"
      } else {
        ", which cannot be evaluated on the rows of 'newdata'"
      },
      propensityOffsetRemedy,
      call. = FALSE
    )
  }
  if (!isS4(fit)) {
    return(predict(fit, newdata, type = "response", ...))
  }
  family(fit)$linkinv(predict(fit, newdata, type = "link", ...) + value)
}

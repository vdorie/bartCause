## bartc fits two models, and each has its own offset: 'offset.rsp' is the
## outcome's and 'offset.trt' the treatment's, each of which the model's own
## argument list, args.rsp or args.trt, can give as 'offset' instead. An offset
## travels as the response fit's weights do, as the expression written, so that
## predict can read it on new rows, or as values where the arguments are bare
## vectors.
offsetArguments <- list(
  rsp = list(argument = "offset.rsp", list = "args.rsp", whose = "outcome's"),
  trt = list(
    argument = "offset.trt",
    list = "args.trt",
    whose = "treatment model's"
  )
)
offsetAdvice <- "give the outcome's offset as 'offset.rsp', or the treatment model's as 'offset.trt'"

## Stops where an argument is 'offset', which does not say whose it is, or is
## cut short: the two follow '...', so that neither is matched by a part of its
## name. 'names' are those of the call as matched.
refuseUnnamedOffset <- function(names) {
  arguments <- vapply(offsetArguments, `[[`, "", "argument")
  unnamed <- Filter(
    function(name) {
      nzchar(name) &&
        name %not_in% arguments &&
        any(startsWith(arguments, name))
    },
    names
  )
  if (length(unnamed) > 0L) {
    stop(
      "'",
      unnamed[1L],
      "' is not an argument of 'bartc': ",
      offsetAdvice,
      call. = FALSE
    )
  }
}

## Whether an equation, one side of a formula, has an offset() term
hasOffsetTerm <- function(expr) {
  if (!is.call(expr)) {
    return(FALSE)
  }
  head <- expr[[1L]]
  if (identical(head, quote(offset)) || identical(head, quote(stats::offset))) {
    return(TRUE)
  }
  operators <- c("~", "+", "-", "*", "/", ":", "^", "%in%", "(", "|", "||")
  is.symbol(head) &&
    as.character(head) %in% operators &&
    any(vapply(as.list(expr)[-1L], hasOffsetTerm, NA))
}

## Stops where 'confounders' or 'parametric' has an offset() term: both models
## would read it, on different scales. The equation is looked for as the fits
## read it, written in the call, held in a variable or a string, or forwarded by
## a function, through its '...' or an argument of its own; and in the column
## names of a matrix or data frame, which are the terms of a fit without
## 'data'. 'writtenEnv' is where bartc was called, and 'env' where the call is
## read.
refuseOffsetTerm <- function(matchedCall, env, writtenEnv) {
  data <- if (!is.null(matchedCall[["data"]])) {
    eval(matchedCall[["data"]], env)
  }
  for (argName in c("confounders", "parametric")) {
    expr <- matchedCall[[argName]]
    if (is.null(expr)) {
      next
    }
    found <- hasOffsetTerm(expressionGiven(expr, writtenEnv)) ||
      withSeedKept({
        equation <- parametricEquation(expr, env)
        hasOffsetTerm(equation) ||
          (!is.data.frame(data) &&
            any(startsWith(columnNamesOf(expr, env), "offset(")))
      })
    if (found) {
      stop(
        "'",
        argName,
        "' has an offset() term, which does not say which model it is for: ",
        offsetAdvice,
        call. = FALSE
      )
    }
  }
}

## The column names of what an expression evaluates to, none where it cannot be
columnNamesOf <- function(expr, env) {
  value <- tryCatch(
    eval(expr, env),
    error = function(e) NULL,
    warning = function(w) NULL
  )
  as.character(colnames(value))
}

## The expression a user gave for an argument that functions handed on, by their
## '...' or as an argument of their own; a value where it was one
expressionGiven <- function(expr, env) {
  frames <- sys.frames()
  while (is.symbol(expr)) {
    given <- forwardedExpression(expr, env)
    if (identical(given, expr)) {
      given <- list(eval(call("substitute", expr), env))
      ## an argument of the function that was not given
      if (identical(given, list(quote(expr = )))) {
        return(expr)
      }
      given <- given[[1L]]
    }
    at <- which(vapply(frames, identical, NA, env))[1L]
    if (identical(given, expr) || is.na(at)) {
      return(given)
    }
    expr <- given
    parent <- sys.parents()[at]
    env <- if (parent == 0L) globalenv() else frames[[parent]]
  }
  expr
}

## Evaluates 'expr' with R's random numbers left as they were
withSeedKept <- function(expr) {
  seed <- .GlobalEnv[[".Random.seed"]]
  on.exit(
    if (!is.null(seed)) {
      .GlobalEnv[[".Random.seed"]] <- seed
    } else {
      suppressWarnings(rm(list = ".Random.seed", envir = .GlobalEnv))
    }
  )
  expr
}

## The names of an args list, with a prefix of 'offset' written out: it is the
## fits' argument of that name, which partial matching would find past what is
## checked and reported by the full name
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

## The offset of one of bartc's models ('model', "rsp" or "trt"), given by its
## argument or in its args list ('args'), checked before anything is fit. It is
## read within data first and is one number or one per row, and none is missing
## on the rows modeled, whose outcomes are all predicted; a hurdle fit's list can
## give one for each part. 'treatment' is the treatment as the caller wrote it
## and 'recoded' whether the fits read it coded from a factor. 'forwarded' has
## the arguments that came through a caller's '...', and args.rsp, as they were
## written. Where the model is not 'fit' nothing reads the offset, and it is not
## checked. Returns NULL without one, which an offset of NULL is, else the
## expression ('expr') and whether the argument gave it ('byArgument').
resolveOffset <- function(
  model,
  matchedCall,
  args,
  env,
  treatment = NULL,
  recoded = FALSE,
  forwarded = NULL,
  hurdle = FALSE,
  fit = TRUE
) {
  source <- offsetArguments[[model]]
  data <- if (!is.null(matchedCall[["data"]])) {
    eval(matchedCall[["data"]], env)
  }
  given <- list(argument = matchedCall[[source$argument]])
  argsExpr <- matchedCall[[source$list]]
  if (hasArgsList(argsExpr, args)) {
    written <- is.call(argsExpr) && identical(argsExpr[[1L]], quote(list))
    ## one that is no list is refused where it is read into the fit's call
    given$list <- if (written) {
      argsExpr[["offset"]]
    } else {
      as.list(args)[["offset"]]
    }
  }
  given <- Filter(function(expr) !is.null(eval(expr, data, env)), given)
  if (length(given) == 0L) {
    return(NULL)
  }
  if (length(given) > 1L) {
    stop(
      "the ",
      source$whose,
      " offset is given twice, as '",
      source$argument,
      "' and as 'offset' in '",
      source$list,
      "'; give one of them",
      call. = FALSE
    )
  }
  byArgument <- names(given) == "argument"
  result <- list(expr = given[[1L]], byArgument = byArgument)
  if (!fit) {
    return(result)
  }

  label <- if (byArgument) {
    paste0("'", source$argument, "'")
  } else {
    paste0("'offset' in '", source$list, "'")
  }
  exprs <- structure(list(result$expr), names = label)
  parts <- hurdleOffsetParts(result$expr, data, env)
  if (!is.null(parts)) {
    if (model != "rsp" || byArgument || !hurdle) {
      stop(
        label,
        " must be one number or a numeric vector with one value for each row",
        if (model == "rsp") {
          paste0(
            "; an offset for each part of a family = \"hurdle.lognormal\" fit is given as ",
            "args.rsp = list(offset = list(zero = , positive = ))"
          )
        },
        call. = FALSE
      )
    }
    if (length(parts) == 0L) {
      return(NULL)
    }
    exprs <- structure(
      parts,
      names = paste0("the ", names(parts), " part's ", label)
    )
  }
  n <- if (is.data.frame(data)) {
    nrow(data)
  } else {
    NROW(eval(matchedCall[["response"]], data, env))
  }
  rows <- seq_len(n)
  if (!is.null(matchedCall[["subset"]])) {
    rows <- normalizeBCFSubset(
      eval(matchedCall[["subset"]], data, env),
      n,
      if (is.data.frame(data)) rownames(data) else NULL
    )
  }
  for (label in names(exprs)) {
    checkOffset(eval(exprs[[label]], data, env), label, n, rows)
  }
  if (model == "trt") {
    return(result)
  }

  ## what was written for what a function forwarded
  if (!byArgument) {
    argsGiven <- forwarded[["args.rsp"]]
    exprsWritten <- list(NULL)
    if (is.call(argsGiven)) {
      names(argsGiven) <- offsetNameInFull(names(argsGiven))
      exprsWritten <- list(argsGiven[["offset"]])
    }
    if (!is.null(parts)) {
      exprsWritten <- as.list(exprsWritten[[1L]])[names(parts)]
    }
  } else {
    exprsWritten <- forwarded[source$argument]
  }
  for (i in seq_along(exprs)) {
    checkOffsetOfTreatment(
      exprs[[i]],
      if (is.null(exprsWritten[[i]])) exprs[[i]] else exprsWritten[[i]],
      names(exprs)[i],
      treatment,
      if (is.null(forwarded[["treatment"]])) {
        treatment
      } else {
        forwarded[["treatment"]]
      },
      data,
      recoded,
      if (byArgument) {
        NULL
      } else if (is.null(parts)) {
        "give it as 'offset.rsp' instead"
      } else {
        "write 'args.rsp' in the call to 'bartc' itself"
      }
    )
  }
  result
}

## A fit's call with the offset resolveOffset returned, or none
withOffset <- function(call, offset) {
  if (!is.null(offset)) {
    call[["offset"]] <- offset$expr
  } else if ("offset" %in% names(call)) {
    call[["offset"]] <- NULL
  }
  call
}

## The offsets of a hurdle fit's parts, list(zero = , positive = ), either left
## out, as dbarts takes them: expressions where the list is written out, and
## values where an expression evaluates to one. A part that is NULL has none.
## NULL where the offset is not a list.
hurdleOffsetParts <- function(expr, data, env) {
  parts <- if (is.call(expr) && identical(expr[[1L]], quote(list))) {
    as.list(expr)[-1L]
  } else {
    eval(expr, data, env)
  }
  if (!is.list(parts) || is.data.frame(parts)) {
    return(NULL)
  }
  if (
    length(parts) > 0L &&
      (is.null(names(parts)) ||
        any(names(parts) %not_in% c("zero", "positive")) ||
        anyDuplicated(names(parts)))
  ) {
    stop(
      "an 'offset' that is a list has elements named 'zero' and 'positive', either of which may be left out",
      call. = FALSE
    )
  }
  Filter(function(part) !is.null(eval(part, data, env)), parts)
}

## An offset's value over the 'n' rows of data, of which 'rows' are modeled
checkOffset <- function(value, label, n, rows) {
  if (!is.numeric(value) || !is.null(dim(value))) {
    stop(
      label,
      " must be one number or a numeric vector with one value for each row",
      call. = FALSE
    )
  }
  if (length(value) %not_in% c(1L, n)) {
    stop(
      label,
      " must be one number or have one value for each row (",
      n,
      "), but its length is ",
      length(value),
      call. = FALSE
    )
  }
  value <- rep_len(value, n)[rows]
  if (anyNA(value)) {
    stop(
      label,
      " is missing at ",
      listRows(rows[is.na(value)]),
      "; give every row a value, or leave the rows out with subset",
      call. = FALSE
    )
  }
  if (!all(is.finite(value))) {
    bad <- rows[!is.finite(value)]
    stop(
      label,
      " must be finite, which ",
      listRows(bad),
      if (length(bad) > 1L) " are not" else " is not",
      call. = FALSE
    )
  }
}

## An offset that reads the treatment differs between a row's two outcomes, and
## is read at each by setting the treatment's column: stops where it cannot be.
## 'exprWritten' and 'treatmentWritten' are the two as they were written, where
## a function forwarded them: an offset forwarded as a value is the same at both
## treatments, though it was written with the treatment. 'instead' says what to
## do about one in a forwarded list.
checkOffsetOfTreatment <- function(
  expr,
  exprWritten,
  label,
  treatment,
  treatmentWritten,
  data,
  recoded,
  instead
) {
  columns <- intersect(all.vars(treatment), names(data))
  readsTreatment <- containsTerm(expr, treatment) ||
    any(columns %in% all.vars(expr))
  hidden <- !readsTreatment && containsTerm(exprWritten, treatmentWritten)
  if (hidden && !is.null(instead)) {
    stop(
      label,
      " uses the treatment, so its value is needed at both treatments; ",
      instead,
      call. = FALSE
    )
  }
  if (
    hidden ||
      (readsTreatment &&
        (recoded || !is.symbol(treatment) || !is.data.frame(data)))
  ) {
    refuseOffsetOfTreatment(
      "a 0/1 or logical column of the data frame given as 'data'",
      label
    )
  }
}

## Stops where an offset uses a treatment that cannot be set to its other value
## for the offset to be read there. 'form' is the treatment it can be read at.
refuseOffsetOfTreatment <- function(form, label = "'offset'") {
  stop(
    label,
    " uses the treatment, so its value is needed at both treatments; the treatment must then be ",
    form,
    call. = FALSE
  )
}

## The call of a propensity fit by glm, glmer or stan4bart with an offset of one
## number written out for each row, which those need and dbarts does not. The
## rows are counted by a column the model reads, so that predict can read the
## offset on new ones.
withOffsetForEachRow <- function(call, env) {
  expr <- call[["offset"]]
  formula <- call[[2L]]
  data <- eval(call[["data"]], env)
  if (is.null(expr) || length(eval(expr, data, environment(formula))) != 1L) {
    return(call)
  }
  read <- setdiff(names(data), all.vars(formula[[2L]]))
  named <- intersect(all.vars(formula[[3L]]), read)
  column <- c(named, read)[1L]
  call[["offset"]] <- call("rep_len", expr, call("length", as.symbol(column)))
  call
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

## The offset of the test rows of a response fit, for its offset 'expr', read in
## data and then 'env': those of the rows modeled ('rows', positions in 'data') at the treatment
## they did not get, then those of the rows with a missing response at the one
## they got. They are the same rows as the fit's, so each has its own offset, a
## vector's value as it is and an expression read on data with the treatment
## set. NULL without an offset.
offsetOfTestRows <- function(
  expr,
  env,
  data,
  treatmentName,
  rows,
  missingRows
) {
  if (is.null(expr)) {
    return(NULL)
  }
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

## The offset predict is given for the 'n' rows of newdata, checked. A fit with
## a zero and a positive part ('hurdle') also takes a list of one for each.
checkNewRowsOffset <- function(
  offset,
  n,
  hurdle = FALSE,
  label = "'offset'"
) {
  if (hurdle) {
    parts <- hurdleOffsetParts(offset, NULL, baseenv())
    if (!is.null(parts)) {
      labels <- paste0("the ", names(parts), " part's 'offset'")
      return(
        if (length(parts) > 0L) {
          Map(checkNewRowsOffset, parts, n, label = labels)
        }
      )
    }
  }
  if (!is.numeric(offset) || length(offset) %not_in% c(1L, n)) {
    stop(
      label,
      " must be one number or have one value for each row of 'newdata' (",
      n,
      ")",
      call. = FALSE
    )
  }
  offset <- as.vector(offset)
  if (anyNA(offset)) {
    stop(
      label,
      " is missing at ",
      listRows(which(is.na(offset))),
      " of 'newdata'; give every row a value, or leave the rows out",
      call. = FALSE
    )
  }
  offset
}

## A prediction on new rows by one of bartc's two fits, whose refusal of an
## offset that has no value there is said in bartc's terms: what predict is
## given is the response model's. 'written' is the model's offset as the call to
## bartc wrote it, where the fit keeps its call.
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
    message <- withWrittenOffset(message, written)
    ## a number or vector given to predict is the positive part's
    ofZeroPart <- startsWith(message, "the zero part's")
    message <- if (model == "response") {
      paste0(
        message,
        if (ofZeroPart) {
          "; give predict offset = list(zero = , positive = ) for them"
        } else {
          asked
        },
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
  generated <- "\\.offset\\.(rsp|trt)"
  if (length(quoted) == 0L || !grepl(paste0(generated, "\\b"), quoted)) {
    return(message)
  }
  shown <- if (!is.null(written)) {
    describeOffset(written)
  } else if (grepl(paste0("'", generated, "'"), quoted)) {
    "a numeric vector"
  } else {
    sub(
      "^given as (.*), which$",
      "\\1",
      gsub(paste0(generated, "\\."), "", quoted)
    )
  }
  sub(quoted, paste0("given as ", shown, ", which"), message, fixed = TRUE)
}

## The offset checkNewRowsOffset returns for rows that are repeated 'times' times
repeatNewRowsOffset <- function(offset, times) {
  if (is.list(offset)) {
    lapply(offset, repeatNewRowsOffset, times)
  } else if (length(offset) > 1L) {
    rep(offset, times)
  } else {
    offset
  }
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
  ## the count of values of a part that reads no column, 0 where it has none
  count <- function(e) {
    withSeedKept(tryCatch(
      suppressWarnings(NROW(eval(e, NULL, env))),
      error = function(e) 0L
    ))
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
## 'written' is as for withBartcOffsetMessage.
predictGLMScores <- function(fit, newdata, offset, written, ...) {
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
    message <- paste0(
      "the propensity model's 'offset' was given as ",
      describeOffset(offset$expr),
      if (offset$trainingRows) {
        ", which has one value for each training row and none for the rows of 'newdata'"
      } else {
        ", which cannot be evaluated on the rows of 'newdata'"
      }
    )
    stop(
      withWrittenOffset(message, written),
      propensityOffsetRemedy,
      call. = FALSE
    )
  }
  if (!isS4(fit)) {
    ## predict.glm evaluates the offset of the fit's call, where a name bartc
    ## made for a forwarded one has been put back as it was written
    fit$call[["offset"]] <- value
    return(predict(fit, newdata, type = "response", ...))
  }
  family(fit)$linkinv(predict(fit, newdata, type = "link", ...) + value)
}

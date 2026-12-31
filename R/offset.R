## bartc fits two models, and each has its own offset: 'offset.rsp' is the
## outcome's and 'offset.trt' the treatment's, which can also be 'offset' in
## args.rsp or args.trt. bcf fits one, whose offset is 'offset'. An offset is
## evaluated here alone, and the fits are given its values: at the treatment
## each row got and, for an outcome's, at the other one.

offsetAdvice <- "give the outcome's offset as 'offset.rsp', or the treatment model's as 'offset.trt'"

## Stops where one of 'names' is 'offset' or a part of it, which does not say
## whose offset it is, or begins with it and is no argument. 'listName' is the
## args list the names are of, and 'taken' the others that a fit takes.
refuseOffsetNames <- function(names, listName = NULL, taken = "offset_type") {
  names <- names[nzchar(names)]
  isOffset <- vapply(names, startsWith, NA, "offset") |
    vapply(names, startsWith, NA, x = "offset")
  taken <- c(
    taken,
    if (is.null(listName)) c("offset.rsp", "offset.trt") else "offset"
  )
  refused <- setdiff(names[isOffset], taken)
  if (length(refused) > 0L) {
    stop(
      "'",
      refused[1L],
      if (is.null(listName)) {
        paste0("' is not an argument of 'bartc': ", offsetAdvice)
      } else {
        paste0("' is not an argument in '", listName, "': write 'offset'")
      },
      call. = FALSE
    )
  }
}

## The call to bartc without an 'offset' or 'offset.test' that is NULL, which
## is none for either model. One that cannot be read stays, to be refused.
withoutNullOffsets <- function(call, env, data) {
  for (name in intersect(c("offset", "offset.test"), names(call))) {
    value <- tryCatch(
      eval(call[[name]], data, env),
      error = identity
    )
    if (is.null(value)) {
      call[[name]] <- NULL
    }
  }
  call
}

## Whether an equation has an offset() term
hasOffsetTerm <- function(expr) {
  is.call(expr) &&
    (deparse1(expr[[1L]]) %in%
      c("offset", "stats::offset") ||
      any(vapply(givenArguments(expr), hasOffsetTerm, NA)))
}

refuseOffsetTerm <- function(argument) {
  model <- sub("^[^.]*[.]?", "", argument)
  stop(
    "'",
    sub("[.].*", "", argument),
    "' has an offset() term, which ",
    if (nzchar(model)) {
      paste0("bartc does not read: give it as 'offset.", model, "'")
    } else {
      paste0("does not say which model it is for: ", offsetAdvice)
    },
    call. = FALSE
  )
}

## Whether two expressions are the same term, whatever place the parser kept for
## the source of a function written out in one: stats::terms leaves that out
isSameTerm <- function(a, b) {
  identical(a, b) ||
    is.call(a) &&
      is.call(b) &&
      any(c("function", "{") %in% all.names(b)) &&
      identical(withoutSource(a), withoutSource(b))
}

withoutSource <- function(e) {
  if (is.call(e)) {
    if (identical(e[[1L]], quote(`function`))) {
      e <- e[1:3]
    }
    for (name in c("srcref", "srcfile", "wholeSrcref")) {
      attr(e, name) <- NULL
    }
  }
  if (is.call(e) || is.pairlist(e)) {
    for (i in seq_along(e)) {
      if (is.call(e[[i]]) || is.pairlist(e[[i]]) && !is.null(e[[i]])) {
        e[[i]] <- withoutSource(e[[i]])
      }
    }
  }
  e
}

## The value of 'expr' without its warnings and the random numbers that it draws,
## NULL where it is an error
valueIfAny <- function(expr) {
  withSeedKept(tryCatch(suppressWarnings(expr), error = function(e) NULL))
}

## 'value' as the vector that it is where it is an array of one value for each of
## 'n' rows, as scale(x) is
rowValues <- function(value, n) {
  dbartsInternal("rowValues")(ordinaryValue(value), n)
}

## An offset's value with one number for each of the 'n' rows, or that of each
## part of a hurdle fit, list(zero = , positive = ), either of which can be left
## out. Stops where it is no such thing or has no number on one of 'rows'.
## 'ofNew' says so in a message where they are rows of newdata, on which an
## offset can be infinite, as the log of no exposure is.
checkedOffset <- function(
  value,
  label,
  n,
  rows = seq_len(n),
  hurdle = FALSE,
  ofNew = NULL
) {
  isList <- is.list(value) && !is.data.frame(value)
  if (hurdle && isList) {
    parts <- hurdleOffsetParts(value)
    labels <- sprintf("the %s part's %s", names(parts), label)
    return(
      if (length(parts) > 0L) {
        Map(checkedOffset, parts, labels, n, list(rows), FALSE, list(ofNew))
      }
    )
  }
  value <- rowValues(value, n)
  if (!is.numeric(value) || !is.null(dim(value))) {
    stop(
      label,
      " must be one number or a numeric vector with one value for each row",
      ofNew,
      if (is.matrix(value) && ncol(value) > 1L) {
        paste0(", not a matrix of ", ncol(value), " columns")
      },
      if (isList && grepl(".rsp'", label, fixed = TRUE)) {
        paste0(
          "; an offset for each part of a family = \"hurdle.lognormal\" fit is ",
          "given as args.rsp = list(offset = list(zero = , positive = ))"
        )
      },
      call. = FALSE
    )
  }
  if (length(value) %not_in% c(1L, n)) {
    stop(
      label,
      " must be one number or have one value for each row",
      ofNew,
      " (",
      n,
      "), but its length is ",
      length(value),
      call. = FALSE
    )
  }
  value <- rep_len(as.double(value), n)
  isBad <- if (is.null(ofNew)) Negate(is.finite) else is.na
  bad <- rows[isBad(value[rows])]
  if (length(bad) > 0L) {
    stop(
      label,
      if (anyNA(value[bad])) " is missing at " else " is infinite at ",
      listRows(bad),
      ofNew,
      "; give every row a value, or leave the rows out",
      if (is.null(ofNew)) " with subset",
      call. = FALSE
    )
  }
  value
}

## The offsets of a hurdle fit's parts, without those that are NULL
hurdleOffsetParts <- function(parts) {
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
  Filter(Negate(is.null), parts)
}

## The offset of a response fit's test rows: those modeled, 'rows', at the
## treatment they did not get, then those of them with a missing response at the
## one they got. Of each part, where a hurdle fit's has parts.
offsetOfTestRows <- function(is, other, rows, missingRows) {
  if (is.list(is)) {
    return(Map(offsetOfTestRows, is, other, list(rows), list(missingRows)))
  }
  c(other[rows], is[rows][missingRows])
}

## What an offset adds under treatment over control, NULL where that is nothing
offsetEffect <- function(is, other, z) {
  if (!identical(is, other)) (other - is) * (1 - 2 * z)
}

## An offset as a list of its parts: one that is no list is the positive part's,
## the only one that a fit without a zero part has
asParts <- function(offset) {
  if (is.null(offset) || is.list(offset)) offset else list(positive = offset)
}

## The offset of a fit's 'record' on the rows of newdata, NULL where it has no value
## there or what predict was 'given' stands in its place
ownOffset <- function(record, newdata, given = NULL) {
  isReplaced <- isTRUE(record$isBeside) && !is.null(given)
  isRead <- !isReplaced &&
    isFALSE(record$isHeld) &&
    all(record$columns %in% names(newdata))
  own <- if (isRead) {
    tryCatch(eval(record$expr, newdata, record$place), error = function(e) NULL)
  }
  n <- nrow(newdata)
  parts <- lapply(Filter(Negate(is.null), asParts(own)), rowValues, n)
  isValue <- function(x) is.numeric(x) && length(x) %in% c(1L, n)
  if (length(parts) > 0L && all(vapply(parts, isValue, NA))) {
    if (is.list(own)) parts else parts[[1L]]
  }
}

## A model's offset on the rows of newdata: that of its 'record', NULL for a fit
## without one, evaluated there, 'newdata' having the treatment as the caller has it,
## and what predict was 'given' added to it. What was given is used alone where the
## fit's has no value there, and it stops where nothing was given.
offsetOnNewRows <- function(record, newdata, given = NULL) {
  if (is.null(record) && is.null(given)) {
    return(NULL)
  }
  n <- nrow(newdata)
  own <- ownOffset(record, newdata, given)
  isParts <- is.list(own) || is.list(given)
  given <- asParts(given)
  if (is.null(own) && !all(record$parts %in% names(given))) {
    refuseNewRows(record, newdata)
  }
  own <- asParts(own)
  parts <- union(names(own), names(given))
  total <- lapply(structure(parts, names = parts), function(part) {
    shares <- Filter(Negate(is.null), list(own[[part]], given[[part]]))
    rep_len(Reduce(`+`, shares), n)
  })
  if (isParts) total else unlist(total, use.names = FALSE)
}

## Stops where a model's offset has no value on the rows of 'newdata'
refuseNewRows <- function(record, newdata) {
  lacking <- setdiff(record$columns, names(newdata))
  stop(
    "the fit's '",
    record$argument,
    "' has no value for the rows of 'newdata'",
    if (length(lacking) > 0L) {
      paste0(", which lacks '", paste(lacking, collapse = "', '"), "'")
    },
    if (record$argument == "offset.trt" && length(lacking) > 0L) {
      "; add it to 'newdata'"
    } else if (record$argument == "offset.trt") {
      "; refit with it as a column of 'data' that 'newdata' has as well"
    } else {
      paste0(
        "; give predict ",
        if ("zero" %in% record$parts) {
          "offset = list(zero = , positive = )"
        } else {
          "an 'offset'"
        },
        " to use in its place, or use fitted or extract if they are the training rows"
      )
    },
    call. = FALSE
  )
}

## Stops for new rows that are missing one of their 'groups', which glmer's random
## intercepts have no prediction for
refuseGroupsForGLM <- function(groups) {
  count <- sum(!stats::complete.cases(groups))
  if (count > 0L) {
    stop(
      "method.trt = \"glm\" cannot use a row with a missing group, and group.by is missing in ",
      count,
      if (count == 1L) " row" else " rows",
      " of newdata; leave such rows out, or fit with method.trt = \"bart\"",
      call. = FALSE
    )
  }
}

## The scores of a glm or glmer propensity model on new rows, with its 'offset'
## there added to the link: predict.glm evaluates that of the fit's call, on every
## row, and predict.merMod reads none given as an argument.
predictGLMScores <- function(fit, newdata, offset, na.action, ...) {
  if (!is.null(offset) && !isS4(fit)) {
    fit$call["offset"] <- NULL
  }
  ## lme4 has no prediction for a row that is missing its group, nor where no row
  ## is left; the response is not read. It would call 'na.action' for each part of
  ## the model, and is given what it returns.
  at <- newdata
  if (
    isS4(fit) &&
      !isOneOf(
        na.action,
        NULL,
        stats::na.pass,
        stats::na.fail,
        dbarts::na.keepPredictors
      )
  ) {
    read <- intersect(all.vars(formula(fit)[-2L]), names(at))
    kept <- na.action(at[read])
    refuseGroupsForGLM(kept[names(kept) %in% names(lme4::getME(fit, "flist"))])
    at <- at[match(row.names(kept), row.names(at)), , drop = FALSE]
    at[read] <- as.list(kept)
  }
  link <- if (nrow(at) > 0L) {
    predict(fit, at, type = "link", na.action = na.action, ...)
  } else {
    numeric()
  }
  ## in the places of the rows: glm returns none for a row that an 'na.action'
  ## leaves out
  if (length(link) != nrow(newdata)) {
    link <- link[match(rownames(newdata), names(link))]
    names(link) <- rownames(newdata)
  }
  family(fit)$linkinv(if (is.null(offset)) link else link + offset)
}

## The offset of a 'model' at the treatment that each row got, 'is', and at the
## 'other' one, each a number for each row or, for the parts of a hurdle fit, a list
## of these. An outcome's alone can read the treatment. 'record' is what predict
## needs of it. NULL without one.
readOffset <- function(rows, model) {
  ## as the call has it, or as its list does
  arguments <- paste0(c("offset.", "own.offset."), model)
  labels <- c(
    paste0("'offset.", model, "'"),
    paste0("'offset' in 'args.", model, "'")
  )
  isGiven <- !vapply(rows$values[arguments], is.null, NA)
  if (!any(isGiven)) {
    return(NULL)
  }
  if (all(isGiven)) {
    stop(
      paste(labels, collapse = " and "),
      " are the same offset; give one of them",
      call. = FALSE
    )
  }
  argument <- arguments[isGiven]
  label <- labels[isGiven]
  written <- rows$written[[argument]]
  if (!is.null(written$label)) {
    label <- paste0("'", written$label, "'")
  }
  isHurdle <- startsWith(argument, "own")
  check <- function(value, when = "") {
    label <- paste0(label, when)
    checkedOffset(value, label, rows$n, rows$kept, isHurdle)
  }
  written$value <- rows$values[[argument]]
  is <- check(written$value)
  if (is.null(is)) {
    return(NULL)
  }
  expr <- written$expr
  record <- list(
    argument = if (is.null(written$label)) {
      paste0("offset.", model)
    } else {
      written$label
    },
    parts = names(asParts(is)),
    isHeld = TRUE
  )
  other <- is
  if (is.numeric(expr) && length(expr) == 1L) {
    record$isHeld <- FALSE
    record$expr <- expr
  } else if (is.language(expr)) {
    given <- tableAsGiven(rows, written$env)
    now <- inColumns(expr, rows)
    parts <- if (isListCall(now)) as.list(now)[-1L] else list(offset = now)
    needs <- newdataVars(parts, given, written$env)
    if (model == "rsp") {
      if (readsTreatment(now, rows)) {
        refuseHeldAlone(rows, needs)
      }
      onEachRow <- function(value) {
        parts <- lapply(asParts(value), rowValues, rows$n)
        do.call(cbind, lapply(parts, rep_len, rows$n))
      }
      at <- atBoth(
        now,
        written$value,
        rows,
        given,
        written$env,
        written$restore,
        label,
        asRows = onEachRow
      )
      if (at$changes) {
        other <- check(at$other, " at the treatment a row did not get")
      }
    }
    record$isHeld <- length(needs$held) > 0L ||
      hasOtherOfName(expr, rows, written$env)
    record$expr <- now
    record$place <- alone(needs$env)
    columns <- needs$columns[setdiff(names(needs$columns), needs$held)]
    record$columns <- setdiff(unlist(columns), names(rows$sets))
    record$isBeside <- length(needs$outside) > 0L
  }
  list(is = is, other = other, record = record)
}

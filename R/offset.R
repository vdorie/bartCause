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

## Whether 'expr' is a name that stands for an argument that came through '...':
## substitute would evaluate it, and 'written' has what it stands for
isForwardedName <- function(expr, env) {
  name <- as.character(expr)
  exists(name, env, inherits = FALSE) && bindingIsActive(name, env)
}

## Stops where 'confounders' or 'parametric', as written or as the equation a
## variable holds, has an offset() term: both models would read it, on
## different scales. 'written' has the arguments that came through '...'.
refuseOffsetTerms <- function(call, env, written) {
  for (name in intersect(c("confounders", "parametric"), names(call))) {
    expr <- call[[name]]
    if (!is.null(call[["data"]])) {
      expr <- equationAhead(expr, eval(call[["data"]], env), env)
    } else if (is.symbol(expr) && !isForwardedName(expr, env)) {
      ## without data the fits evaluate it, once: that of a function's argument
      ## is as it was written
      expr <- eval(call("substitute", expr), env)
    }
    if (hasOffsetTerm(expr) || hasOffsetTerm(written[[name]])) {
      refuseOffsetTerm(name)
    }
  }
}

refuseOffsetTerm <- function(name) {
  stop(
    "'",
    name,
    "' has an offset() term, which does not say which model it is for: ",
    offsetAdvice,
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

## Whether 'expr' has 'term' in it, a variable or an expression: not as the z
## of d$z, the name of a function called, or an argument of a function written
## out in it.
readsTerm <- function(expr, term) {
  if (isSameTerm(expr, term)) {
    return(TRUE)
  }
  if (!is.call(expr)) {
    return(FALSE)
  }
  head <- expr[[1L]]
  if (
    identical(head, quote(`function`)) &&
      any(all.vars(term) %in% names(expr[[2L]]))
  ) {
    return(FALSE)
  }
  parts <- givenArguments(expr)
  if (is.call(head)) {
    parts <- c(head, parts)
  } else if (is.symbol(head) && as.character(head) %in% c("$", "@")) {
    parts <- parts[1L]
  }
  any(vapply(parts, readsTerm, NA, term))
}

## The treatment of a call, 'expr', as what is written with it reads it, NULL
## where that is a value or has not two of them. 'z' is what each row has,
## 'values' what the untreated and the treated of 'rows', those modeled, have, and
## 'arm' is 0 or 1 for each row, NA for one with neither. 'variables' are the
## values, untreated and treated, of each variable that the treatment sets:
## itself, or those it is written with that have one value in each arm, as the z
## of z == 1 has. Each is the caller's own, with its class and its levels. 'madeOf'
## are the names of all that it is written with.
treatmentToSet <- function(expr, z, rows, data, env) {
  if (!is.language(expr)) {
    return(NULL)
  }
  values <- if (is.factor(z)) {
    z[match(levels(droplevels(z[rows])), z)]
  } else if (is.logical(z)) {
    c(FALSE, TRUE)
  } else {
    c(0, 1)
  }
  if (length(values) != 2L) {
    return(NULL)
  }
  arm <- match(z, values) - 1L
  madeOf <- union(all.vars(expr), columnsMadeOf(expr, data, env))
  variables <- if (is.symbol(expr)) {
    structure(list(values), names = as.character(expr))
  } else {
    lapply(structure(madeOf, names = madeOf), function(name) {
      x <- valueOnRows(as.name(name), data, env, length(z))
      if (is.atomic(x) && is.null(dim(x)) && length(x) == length(z)) {
        both <- x[rows][match(0:1, arm[rows])]
        isSet <- !anyNA(both) &&
          identical(match(x[rows], both) - 1L, arm[rows])
        if (isSet) both
      }
    })
  }
  list(
    expr = expr,
    z = z,
    values = values,
    arm = arm,
    rows = rows,
    madeOf = madeOf,
    variables = Filter(Negate(is.null), variables)
  )
}

## 'expr' evaluated in 'data' and then 'env' with each row at the treatment that
## 'arm' has for it, 0 or 1; one with neither keeps what it has. So does every row
## for the variables and the parts of the 'treatment' that are named in 'own'.
evalAtTreatment <- function(expr, treatment, arm, data, env, own = NULL) {
  given <- data <- as.list(data)
  values <- treatment$variables
  if (is.call(treatment$expr)) {
    name <- ".treatment"
    swap <- list(from = treatment$expr, to = as.name(name))
    expr <- swapTerms(expr, list(swap))
    values[[name]] <- treatment$values
    data[[name]] <- treatment$z
  }
  for (name in names(treatment$parts)) {
    part <- treatment$parts[[name]]
    values[[name]] <- part$values
    if (anyNA(arm) || name %in% own) {
      data[[name]] <- eval(part$expr, given, env)
    }
  }
  for (name in setdiff(names(values), own)) {
    x <- values[[name]][arm + 1]
    was <- data[[name]]
    if (anyNA(arm) && length(was) == length(arm)) {
      x[is.na(arm)] <- was[is.na(arm)]
    }
    data[[name]] <- x
  }
  eval(expr, data, env)
}

## The parts of 'expr' that say the 'treatment' in other words, as arm != "t" does
## of arm == "t": each reads what the treatment is made of and no more than
## constants beside it, and has one value in each arm of the rows modeled. 'expr' is
## returned with a name for each, and the 'treatment' with their expressions, the
## 'columns' that they read, and their values, untreated and treated, as its
## 'parts'. A call without a value for each row, as mean(x[arm == "c"]) is, is a
## number of the data and is left as it is.
withPartsSet <- function(expr, treatment, data, env) {
  arm <- treatment$arm
  rows <- treatment$rows
  parts <- list()
  ## a list, so that what 'e' assigns is not the caller's
  valueOf <- function(e) valueIfAny(eval(e, as.list(data), env))
  isConstant <- function(x) is.atomic(x) && !is.null(x)
  isColumn <- function(name) {
    name %in% names(data) || isColumnOf(get0(name, env), length(arm))
  }
  swap <- function(e, hidden, mode) {
    read <- intersect(all.vars(e), treatment$madeOf)
    if (length(read) == 0L) {
      return(e)
    }
    if (mode != "any" || !is.call(e)) {
      return(NULL)
    }
    if (isSameTerm(e, treatment$expr) && !any(read %in% hidden)) {
      return(as.name(".treatment"))
    }
    columns <- Filter(isColumn, all.vars(e))
    ## not d$z, which is a number taken from elsewhere
    constants <- setdiff(all.vars(e), treatment$madeOf)
    isMade <- !any(all.vars(e) %in% hidden) &&
      !any(constants %in% columns) &&
      all(vapply(
        mget(constants, env, inherits = TRUE, ifnotfound = list(NULL)),
        isConstant,
        NA
      ))
    if (!isMade && identical(e, expr)) {
      return(NULL)
    }
    value <- valueOf(e)
    if (is.atomic(value) && !is.null(value) && NROW(value) != length(arm)) {
      return(e)
    }
    if (!isMade || !is.atomic(value) || !is.null(dim(value))) {
      return(NULL)
    }
    both <- value[rows][match(0:1, arm[rows])]
    isPart <- !anyNA(both) &&
      identical(match(value[rows], both) - 1L, arm[rows]) &&
      !readsOtherRows(treatment, function(arm) {
        valueIfAny(evalAtTreatment(e, treatment, arm, data, env))
      })
    if (!isPart) {
      return(NULL)
    }
    known <- Filter(function(part) identical(part$expr, e), parts)
    name <- c(names(known), paste0(".part", length(parts) + 1L))[1L]
    names(both) <- NULL
    parts[[name]] <<- list(expr = e, columns = columns, values = both)
    as.name(name)
  }
  ## a name that a function was handed can draw random numbers where it is read
  named <- withSeedKept(mapTerms(expr, swap))
  set <- list(expr = named, treatment = treatment)
  set$treatment$parts <- parts
  ## with(x, arm != "t") can read another arm
  isSame <- length(parts) > 0L &&
    sameOnRows(
      as.vector(valueOf(expr)),
      as.vector(valueIfAny(evalAtTreatment(
        named,
        set$treatment,
        arm,
        data,
        env
      )))
    )
  if (isSame) set else list(expr = expr, treatment = treatment)
}

## The value of 'expr' without its warnings and the random numbers that it draws,
## NULL where it is an error
valueIfAny <- function(expr) {
  withSeedKept(tryCatch(suppressWarnings(expr), error = function(e) NULL))
}

## 'e', a term or an offset written as 'text', as it is evaluated at either
## treatment: its 'expr' and 'treatment' with the parts set (withPartsSet), and
## its value at the one that a row did not get, 'other', as 'checked' returns it,
## which stops for one that is no value. A part that leaves a row without one is
## of what each arm has by itself, as in ifelse(arm != "t", x.c, x.t), where x.t
## was measured in the treated alone: then it is what the row has.
atBothTreatments <- function(e, text, treatment, data, env, checked) {
  refuse <- function(e) {
    stop(
      "'",
      text,
      "' has no value at the treatment that a row did not get: ",
      conditionMessage(e),
      call. = FALSE
    )
  }
  evaluate <- function(set) {
    valueAt <- function(arm) {
      evalAtTreatment(set$expr, set$treatment, arm, data, env)
    }
    set$other <- tryCatch(
      checked(withSeedKept(suppressWarnings(
        tryCatch(valueAt(1L - treatment$arm), error = refuse)
      ))),
      error = identity
    )
    set
  }
  result <- evaluate(withPartsSet(e, treatment, data, env))
  if (!inherits(result$other, "error")) {
    return(result)
  }
  if (length(result$treatment$parts) > 0L) {
    asGiven <- evaluate(list(expr = e, treatment = treatment))
    if (!inherits(asGiven$other, "error")) {
      warning(
        "'",
        text,
        "' keeps the value that each row has: some rows have none at the ",
        "treatment that they did not get",
        call. = FALSE
      )
      return(asGiven)
    }
  }
  stop(conditionMessage(result$other), call. = FALSE)
}

## The variables and the parts of a 'treatment' that rows 'x' at their own
## treatment have by themselves: a variable with a value that it was not fit
## with, and a part that reads such a one, or one with several values in an arm.
## A factor that is the treatment itself is in 'x' as 0 and 1.
ownOnNewRows <- function(treatment, x) {
  known <- if (is.call(treatment$expr)) {
    treatment$variables
  } else {
    Filter(Negate(is.factor), treatment$variables)
  }
  unseen <- Filter(
    function(name) !all(x[[name]] %in% c(known[[name]], NA)),
    intersect(names(known), names(x))
  )
  several <- setdiff(names(x), names(treatment$variables))
  parts <- Filter(
    function(name) {
      read <- treatment$parts[[name]]$columns
      all(read %in% names(x)) && any(read %in% c(unseen, several))
    },
    names(treatment$parts)
  )
  c(unseen, parts)
}

## Whether a value read of the treatment of the rows, 'valueAt' of the 'arm' of
## each, needs both of them among the rows, as z - min(z) does: with every row at
## one treatment it is another than it 'is'
needsBothArms <- function(valueAt, arm, is) {
  any(vapply(
    0:1,
    function(one) {
      at <- which(arm %in% one)
      every <- withSeedKept(tryCatch(
        suppressWarnings(valueAt(replace(arm, !is.na(arm), one))),
        error = function(e) NULL
      ))
      rows <- lapply(list(is, every), rowsOfValue, length(arm), at)
      !sameOnRows(as.vector(rows[[1L]]), as.vector(rows[[2L]]))
    },
    NA
  ))
}

## The value on each row of 'newdata' at the treatment 'arm', 0 or 1, of 'valueAt', a
## function of the treatments of rows and of the rows. One that needs both
## treatments among the rows is evaluated with every other row at the other one,
## and then the other way around, so that what it reads of all the rows it reads
## of the new ones once. NULL for one row, which does not say what it is.
onNewRows <- function(valueAt, arm, newdata, needsBoth) {
  if (!isTRUE(needsBoth) || anyNA(arm)) {
    return(valueAt(arm, newdata))
  }
  n <- nrow(newdata)
  if (n == 1L) {
    return(NULL)
  }
  first <- rep_len(0:1, n)
  parts <- lapply(list(first, 1L - first), valueAt, newdata)
  if (is.null(parts[[1L]]) || is.null(parts[[2L]])) {
    return(NULL)
  }
  pick <- function(a, b) {
    if (is.list(a) && !is.data.frame(a)) {
      return(Map(pick, a, b))
    }
    if (NROW(a) != n || NROW(b) != n) {
      return(a)
    }
    both <- lapply(list(a, b), function(x) {
      structure(
        list(x = x),
        row.names = .set_row_names(n),
        class = "data.frame"
      )
    })
    rows <- seq_len(n) + ifelse(first == arm, 0L, n)
    rowsOfColumn(do.call(rbind, both)$x, rows)
  }
  pick(parts[[1L]], parts[[2L]])
}

## An offset at the treatment each of the 'n' rows got, 'is', and at the 'other'
## one, checked on the rows modeled, 'rows'. 'treatment' is kept where it is
## written with the treatment or has another value there, as get("z") does, and
## 'expr' is what is evaluated at it (atBothTreatments). NULL where it is NULL.
offsetAtBoth <- function(
  expr,
  label,
  treatment,
  data,
  env,
  n,
  rows,
  hurdle = FALSE
) {
  check <- function(value, when = "") {
    checkedOffset(value, paste0(label, when), n, rows, hurdle)
  }
  if (!is.null(treatment)) {
    text <- gsub("^'|'$", "", label)
    refuseFactorAsNumber(expr, text, treatment, data, env, rows)
  }
  seed <- .GlobalEnv[[".Random.seed"]]
  is <- eval(expr, data, env)
  is <- if (!is.null(is)) check(is)
  if (is.null(is)) {
    return(NULL)
  }
  if (is.null(treatment)) {
    return(list(is = is, other = is, expr = expr))
  }
  ## what it draws is the row's at both treatments, and what it says is said once
  after <- .GlobalEnv[[".Random.seed"]]
  restoreSeed(seed)
  capture.output(suppressMessages(
    set <- atBothTreatments(expr, text, treatment, data, env, function(other) {
      check(other, " at the treatment a row did not get")
    })
  ))
  restoreSeed(after)
  other <- set$other
  isRead <- length(set$treatment$parts) > 0L ||
    readsTerm(expr, treatment$expr) ||
    !identical(is, other)
  expr <- set$expr
  treatment <- set$treatment
  valueAt <- function(arm) evalAtTreatment(expr, treatment, arm, data, env)
  if (isRead) {
    onEach <- function(arm) {
      parts <- asParts(withSeedKept(valueAt(arm)))
      do.call(cbind, lapply(parts, function(x) rep_len(rowValues(x, n), n)))
    }
    capture.output(suppressMessages(suppressWarnings({
      isOfOthers <- readsOtherRows(treatment, onEach)
      treatment$needsBoth <- needsBothArms(
        onEach,
        treatment$arm,
        onEach(treatment$arm)
      )
    })))
    if (isOfOthers) {
      refuseOtherRows(text, treatmentAsNumber(treatment))
    }
  }
  list(
    is = is,
    other = other,
    expr = expr,
    treatment = if (isRead) treatment
  )
}

## A value for each of 'n' rows given as an array: a matrix of one column, which
## scale(x) is, or of one row of 'n' values, which t(b) %*% t(x) is, as its
## vector, and one of the Matrix package as the ordinary one; anything else as it
## is.
rowValues <- function(value, n) {
  if (isS4(value)) {
    value <- ordinaryValue(value)
  }
  isRow <- length(dim(value)) == 2L && nrow(value) == 1L && ncol(value) == n
  if (is.numeric(value) && (NCOL(value) == 1L || isRow)) {
    as.vector(value)
  } else {
    value
  }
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

## The offset of one of bartc's models ('model', "rsp" or "trt"), given as its
## argument or in its args list, 'args': its values as offsetAtBoth has them,
## and 'record', what predict needs to evaluate it on new rows. NULL without
## one. 'hurdle' is whether it can be a list, and 'columns' the names that
## predict finds in new rows beside those of the data.
resolveOffset <- function(
  model,
  call,
  args,
  env,
  hurdle = FALSE,
  columns = NULL
) {
  argument <- paste0("offset.", model)
  listName <- paste0("args.", model)
  given <- list(
    call[[argument]],
    if (isListCall(call[[listName]])) {
      call[[listName]][["offset"]]
    } else {
      as.list(args)[["offset"]]
    }
  )
  names(given) <- c(
    paste0("'", argument, "'"),
    paste0("'offset' in '", listName, "'")
  )
  given <- Filter(Negate(is.null), given)
  if (length(given) == 0L) {
    return(NULL)
  }
  ## what the fits find wrong with the treatment is theirs to report
  read <- evalAhead(quote(treatmentAndRows(call, env)), NULL, environment())
  if (is.null(read)) {
    return(NULL)
  }
  data <- if (!is.null(call[["data"]])) eval(call[["data"]], env)
  treatment <- if (model == "rsp") {
    treatmentToSet(call[["treatment"]], read$z, read$rows, data, env)
  }
  found <- Map(
    function(expr, label) {
      offsetAtBoth(
        expr,
        label,
        treatment,
        data,
        env,
        read$n,
        read$rows,
        hurdle && label != paste0("'", argument, "'")
      )
    },
    given,
    names(given)
  )
  isGiven <- !vapply(found, is.null, NA)
  if (sum(isGiven) > 1L) {
    stop(
      paste(names(given), collapse = " and "),
      " are the same offset; give one of them",
      call. = FALSE
    )
  }
  if (!any(isGiven)) {
    return(NULL)
  }
  result <- found[[which(isGiven)]]
  result$record <- withSeedKept(offsetRecord(
    result$expr,
    result$treatment,
    c(names(data), columns),
    env,
    read$n,
    data
  ))
  result$record$argument <- argument
  result$record$parts <- names(asParts(result$is))
  result
}

## What predict needs of an offset: its expression, the treatment it is written
## with, the columns it reads and where it was written; none of them where its
## values are the training rows' own. A variable of the caller's with a value for
## each of those is a column that new rows can have as well, and 'isBeside' then
## says that an offset given to predict is used in its place.
offsetRecord <- function(expr, treatment, columns, env, n, data) {
  if (!is.data.frame(data)) {
    data <- as.data.frame(matrix(0, n, 0L))
  }
  if (!is.null(treatment)) {
    name <- as.name(".treatment")
    expr <- swapTerms(expr, list(list(from = treatment$expr, to = name)))
    data[[as.character(name)]] <- treatment$z
    for (part in names(treatment$parts)) {
      data[[part]] <- treatment$parts[[part]]$values[treatment$arm + 1L]
    }
  }
  read <- readOnNewRows(expr, data, env)
  if (is.null(read)) {
    return(list())
  }
  beside <- read$beside
  columns <- c(columnsRead(read$expr, columns), beside)
  if (!is.null(treatment)) {
    swap <- list(from = name, to = treatment$expr)
    read$expr <- swapTerms(read$expr, list(swap))
    columns <- setdiff(columns, names(treatment$variables))
  }
  list(
    expr = read$expr,
    treatment = treatment[
      c("expr", "values", "variables", "parts", "needsBoth")
    ],
    columns = columns,
    isBeside = length(beside) > 0L,
    env = read$env
  )
}

## An argument of the call, 'expr', as it is evaluated on new rows, which have a
## variable by the name it was written with, and not a value made of it: 'expr'
## and the 'env' for it, with the 'columns' that they need and those of these that
## were 'beside' the 'data'.
## NULL where its values belong to the rows of 'data'.
readOnNewRows <- function(expr, data, env) {
  n <- nrow(data)
  ## a part handed on by a call has the variables that it was written with
  generated <- get0("generated names", env)
  isWhole <- vapply(generated, function(of) is.call(of$expr), NA)
  env <- new.env(parent = env)
  env[["generated names"]] <- generated[!isWhole]
  for (name in intersect(all.vars(expr), names(generated)[isWhole])) {
    of <- generated[[name]]
    call <- call("offset", expr)
    bound <- tryCatch(
      boundFrom(of$expr, of$from, names(data), call, env),
      error = function(e) NULL
    )
    ## what finds an element by a variable's name keeps its value
    value <- valueOnRows(as.name(name), data, env, n)
    isSame <- is.function(value) ||
      sameOnRows(value, valueOnRows(bound$expr, data, bound$env, n))
    if (is.null(bound) || !isSame) {
      env[["generated names"]][[name]] <- of
      next
    }
    env <- bound$env
    expr <- withNames(expr, structure(list(bound$expr), names = name))
  }
  roles <- variableRoles(expr, data, env)
  generated <- get0("generated names", env)
  generated <- generated[intersect(all.vars(expr), names(generated))]
  asGiven <- list()
  within <- new.env(parent = env)
  for (name in if (!roles$isHeld) names(generated)) {
    of <- generated[[name]]$expr
    value <- get(name, env)
    ## what the argument assigns starts from the variable of that name
    others <- setdiff(all.vars(expr), c(name, namesAssigned(expr)))
    taken <- c(names(data), ls(within, all.names = TRUE), others)
    isNamed <- is.symbol(of) &&
      !isDotsElement(of) &&
      as.character(of) %not_in% taken
    if (name %in% roles$beside && !isNamed) {
      return(NULL)
    }
    if (isNamed && !is.function(value)) {
      within[[as.character(of)]] <- value
      asGiven[[name]] <- of
    }
  }
  if (length(asGiven) > 0L) {
    expr <- do.call(substitute, list(expr, asGiven))
    roles <- variableRoles(expr, data, within)
  }
  if (!roles$isHeld) {
    c(list(expr = expr), roles[c("beside", "columns", "env")])
  }
}

## The treatment and the groups of a 'call' to bartc on 'data' as predict reads
## them on new rows, each as readOnNewRows has it. A treatment that is a variable
## is a column of the new rows.
argumentsOnNewRows <- function(call, env, data) {
  if (!is.data.frame(data)) {
    z <- tryCatch(evalAhead(call[["treatment"]], data, env), error = identity)
    data <- as.data.frame(matrix(0, NROW(z), 0L))
  }
  given <- as.list(call)[c("treatment", "group.by")]
  isRead <- c(is.call(given[[1L]]), is.language(given[[2L]]))
  lapply(given[isRead], function(expr) {
    tryCatch(readOnNewRows(expr, data, env), error = function(e) NULL)
  })
}

## An argument that argumentsOnNewRows 'read' evaluated on 'rows', NULL where it
## has no value there
valueOnNewRows <- function(read, rows) {
  if (!is.null(read) && all(read$columns %in% names(rows))) {
    evalOnNewRows(read$expr, rows, read$env)
  }
}

## 'expr' evaluated in 'rows' and then the 'env' of a record for new rows, NULL
## for an error. Stops where these are the first to read a variable with a value
## for each row that was fit, naming it, and for any error where it 'isNeeded'.
evalOnNewRows <- function(expr, rows, env, isNeeded = FALSE) {
  value <- tryCatch(eval(expr, rows, env), error = identity)
  isStop <- inherits(value, "dbartsNoValueError")
  if (isStop || isNeeded && inherits(value, "error")) {
    stop(conditionMessage(value), call. = FALSE)
  }
  if (!inherits(value, "error")) value
}

## Those of 'columns', names, that 'expr' reads
columnsRead <- function(expr, columns) {
  Filter(
    function(name) readsTerm(expr, as.name(name)),
    intersect(all.vars(expr), columns)
  )
}

## A fit's call given the values of an offset that resolveOffset returned, or
## none, by names bound in 'env'. An outcome's fit takes both.
withOffset <- function(call, offset, env, isOutcome = FALSE) {
  if ("offset" %in% names(call)) {
    call[["offset"]] <- NULL
  }
  if (!is.null(offset)) {
    env$.bartc.offset <- offset$is
    call[["offset"]] <- quote(.bartc.offset)
    if (isOutcome) {
      env$.bartc.offset.other <- offset$other
      call[["offset.other"]] <- quote(.bartc.offset.other)
    }
  }
  call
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

## A model's offset on the rows of newdata: that of its 'record', NULL for a fit
## without one, evaluated there at the treatment 'z', 0 or 1, and what predict
## was 'given' added to it. With 'isOwn' that is the treatment that a row has.
## What was given is used alone where the fit's has no value there, and it stops
## where nothing was given.
offsetOnNewRows <- function(
  record,
  newdata,
  z = NULL,
  given = NULL,
  isOwn = FALSE
) {
  if (is.null(record) && is.null(given)) {
    return(NULL)
  }
  n <- nrow(newdata)
  isReplaced <- isTRUE(record$isBeside) && !is.null(given)
  unread <- NULL
  own <- if (!isReplaced && all(record$columns %in% names(newdata))) {
    treatment <- record$treatment
    tryCatch(
      if (is.null(treatment)) {
        eval(record$expr, newdata, record$env)
      } else {
        own <- if (isOwn) ownOnNewRows(treatment, newdata)
        valueAt <- function(arm, rows) {
          evalAtTreatment(record$expr, treatment, arm, rows, record$env, own)
        }
        onNewRows(valueAt, rep_len(z, n), newdata, treatment$needsBoth)
      },
      dbartsNoValueError = function(e) {
        unread <<- conditionMessage(e)
        NULL
      },
      error = function(e) NULL
    )
  }
  isParts <- is.list(own) || is.list(given)
  own <- lapply(Filter(Negate(is.null), asParts(own)), rowValues, n)
  given <- asParts(given)
  isValue <- function(x) is.numeric(x) && length(x) %in% c(1L, n)
  if (length(own) == 0L || !all(vapply(own, isValue, NA))) {
    own <- NULL
    if (!all(record$parts %in% names(given))) {
      refuseNewRows(record, names(newdata), unread)
    }
  }
  parts <- union(names(own), names(given))
  total <- lapply(structure(parts, names = parts), function(part) {
    shares <- Filter(Negate(is.null), list(own[[part]], given[[part]]))
    rep_len(Reduce(`+`, shares), n)
  })
  if (isParts) total else unlist(total, use.names = FALSE)
}

## Stops where a model's offset has no value on new rows, whose columns are
## 'names'; 'unread' says which variable these rows are the first to read, where
## one has a value for each row that was fit
refuseNewRows <- function(record, names, unread = NULL) {
  lacking <- setdiff(record$columns, names)
  stop(
    "the fit's '",
    record$argument,
    "' has no value for the rows of 'newdata'",
    if (length(lacking) > 0L) {
      paste0(", which lacks '", paste(lacking, collapse = "', '"), "'")
    },
    if (!is.null(unread)) {
      paste0(": ", unread)
    },
    if (record$argument == "offset.trt" && !is.null(unread)) {
      NULL
    } else if (record$argument == "offset.trt" && length(lacking) > 0L) {
      "; add it to 'newdata'"
    } else if (record$argument == "offset.trt") {
      "; refit with it as a column of 'data' that 'newdata' has as well"
    } else {
      paste0(
        if (is.null(unread)) "; give predict " else ", or give predict ",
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

## The scores of a glm or glmer propensity model on new rows, with its 'offset'
## there. predict.glm evaluates that of the fit's call, and predict.merMod reads
## none given as an argument, which is added here to the link.
predictGLMScores <- function(fit, newdata, offset, ...) {
  if (isS4(fit) && !is.null(offset)) {
    link <- predict(fit, newdata, type = "link", ...)
    return(family(fit)$linkinv(link + offset))
  }
  if (!is.null(offset)) {
    fit$call[["offset"]] <- offset
  }
  predict(fit, newdata, type = "response", ...)
}

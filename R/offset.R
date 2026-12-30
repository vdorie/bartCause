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
## 'values' what the untreated and the treated of the 'rows' modeled have, and
## 'arm' is 0 or 1 for each row, NA for one with neither. 'variables' are the
## values, untreated and treated, of each variable that the treatment sets:
## itself, or those it is written with that have one value in each arm, as the z
## of z == 1 has. Each is the caller's own, with its class and its levels.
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
  variables <- if (is.symbol(expr)) {
    structure(list(values), names = as.character(expr))
  } else {
    names <- union(all.vars(expr), columnsMadeOf(expr, data, env))
    lapply(structure(names, names = names), function(name) {
      x <- valueOnRows(as.name(name), data, env, length(z))
      if (is.atomic(x) && is.null(dim(x)) && length(x) == length(z)) {
        both <- x[rows][match(0:1, arm[rows])]
        if (!anyNA(both) && identical(match(x[rows], both) - 1L, arm[rows])) {
          both
        }
      }
    })
  }
  list(
    expr = expr,
    z = z,
    values = values,
    arm = arm,
    rows = rows,
    variables = Filter(Negate(is.null), variables)
  )
}

## 'expr' evaluated in 'data' and then 'env' with each row at the treatment that
## 'arm' has for it, 0 or 1; one with neither keeps what it has
evalAtTreatment <- function(expr, treatment, arm, data, env) {
  data <- as.list(data)
  values <- treatment$variables
  if (is.call(treatment$expr)) {
    name <- ".treatment"
    swap <- list(from = treatment$expr, to = as.name(name))
    expr <- swapTerms(expr, list(swap))
    values[[name]] <- treatment$values
    data[[name]] <- treatment$z
  }
  for (name in names(values)) {
    x <- values[[name]][arm + 1]
    was <- data[[name]]
    if (anyNA(arm) && length(was) == length(arm)) {
      x[is.na(arm)] <- was[is.na(arm)]
    }
    data[[name]] <- x
  }
  eval(expr, data, env)
}

## The value of 'expr' without its warnings and the random numbers that it draws,
## NULL where it is an error
valueIfAny <- function(expr) {
  withSeedKept(tryCatch(suppressWarnings(expr), error = function(e) NULL))
}

## 'of', the record of an offset or of terms that read the treatment, for rows 'x' at
## the treatment that they got: a variable with a value there that the fit had for
## neither treatment, a dose of 7 beside 0 and 10, is not set and is the row's own
asRowsHaveIt <- function(of, x) {
  variables <- of$treatment$variables
  if (is.call(of$treatment$expr)) {
    isSet <- vapply(
      names(variables),
      function(name) all(is.na(x[[name]]) | x[[name]] %in% variables[[name]]),
      NA
    )
    of$treatment$variables <- variables[isSet]
  }
  of
}

## Whether a value read of the treatment of the rows, 'valueAt' of the 'arm' of
## each, needs both of them among the rows, as z - min(z) does: with every row at
## one treatment it is another
needsBothArms <- function(valueAt, arm) {
  is <- valueIfAny(valueAt(arm))
  any(vapply(
    0:1,
    function(one) {
      every <- valueIfAny(valueAt(replace(arm, !is.na(arm), one)))
      at <- which(arm %in% one)
      ofRows <- function(x) as.vector(rowsOfValue(x, length(arm), at))
      !sameOnRows(ofRows(is), ofRows(every))
    },
    NA
  ))
}

needsMoreRows <- "it reads all of the rows, and there is one; give newdata more rows, or the row twice if it reads only the treatment of the others"

## The value on each row of 'newdata' at the treatment 'arm', 0 or 1, of 'valueAt', a
## function of the treatments of rows and of the rows. One that needs both
## treatments among the rows is evaluated with every other row at the other one,
## and then the other way around, so that what it reads of all the rows it reads
## of the new ones once. NULL for one row, which does not say what it is.
onNewRows <- function(valueAt, arm, newdata, needsBoth) {
  if (!isTRUE(needsBoth)) {
    return(valueAt(arm, newdata))
  }
  n <- nrow(newdata)
  if (n == 1L) {
    return(NULL)
  }
  first <- rep_len(0:1, n)
  rows <- seq_len(n) + ifelse(first == arm, 0L, n)
  pick <- function(a, b) {
    if (is.list(a)) {
      return(Map(pick, a, b))
    }
    both <- if (is.matrix(a)) rbind(a, b) else unlist(list(a, b))
    if (NROW(both) == 2L * n) rowsOfColumn(both, rows) else a
  }
  pick(valueAt(first, newdata), valueAt(1L - first, newdata))
}

## An offset at the treatment each of the 'n' rows got, 'is', and at the 'other'
## one, checked on the rows modeled, 'rows'. 'treatment' is kept where it is
## written with the treatment or has another value there, as get("z") does. NULL
## where it is NULL.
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
    refuseFactorAsNumber(expr, text, treatment, data, env)
  }
  seed <- .GlobalEnv[[".Random.seed"]]
  is <- eval(expr, data, env)
  is <- if (!is.null(is)) check(is)
  if (is.null(is)) {
    return(NULL)
  }
  if (is.null(treatment)) {
    return(list(is = is, other = is))
  }
  valueAt <- function(arm) evalAtTreatment(expr, treatment, arm, data, env)
  ## what it draws is the row's at both treatments, and what it says is said once
  after <- .GlobalEnv[[".Random.seed"]]
  restoreSeed(seed)
  capture.output(suppressMessages(suppressWarnings(
    other <- valueAt(1L - treatment$arm)
  )))
  restoreSeed(after)
  other <- check(other, " at the treatment a row did not get")
  isRead <- readsTerm(expr, treatment$expr) || !identical(is, other)
  if (isRead) {
    onEach <- function(arm) {
      parts <- asParts(withSeedKept(valueAt(arm)))
      do.call(cbind, lapply(parts, function(x) rep_len(rowValues(x, n), n)))
    }
    capture.output(suppressMessages(suppressWarnings({
      isOfOthers <- dbartsInternal("readsOtherRows")(treatment$arm, onEach)
      treatment$needsBoth <- needsBothArms(onEach, treatment$arm)
    })))
    if (isOfOthers) {
      refuseOtherRows(text, treatment)
    }
  }
  list(is = is, other = other, treatment = if (isRead) treatment)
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
  result$record <- offsetRecordOf(
    given[[which(isGiven)]],
    argument,
    result,
    columns,
    env,
    read$n,
    data
  )
  result
}

## The record (offsetRecord) of the offset 'expr' of 'argument', whose values are
## 'offset', what offsetAtBoth has of it
offsetRecordOf <- function(expr, argument, offset, columns, env, n, data) {
  record <- withSeedKept(offsetRecord(
    expr,
    offset$treatment,
    c(names(data), columns),
    env,
    n,
    data
  ))
  record$argument <- argument
  record$parts <- names(asParts(offset$is))
  record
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
  }
  ## one that needs both treatments among the rows is checked with them, below
  isArgument <- !isTRUE(treatment$needsBoth)
  read <- readOnNewRows(expr, data, env, isArgument)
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
  record <- list(
    expr = read$expr,
    treatment = treatment[c("expr", "values", "variables", "needsBoth")],
    columns = columns,
    isBeside = length(beside) > 0L,
    env = read$env
  )
  if (!isArgument) {
    valueOn <- function(rows, at) {
      value <- offsetOnNewRows(record, rows, treatment$arm[at])
      do.call(cbind, asParts(value))
    }
    rows <- columnsOfTerm(read$expr, data, read$env)
    rows <- rows[names(rows) %not_in% names(treatment$variables)]
    rows[beside] <- mget(beside, read$env, inherits = TRUE)
    value <- valueIfAny(valueOn(rows, seq_len(n)))
    if (!is.null(value) && dependsOnOtherRows(value, valueOn, rows)) {
      return(list())
    }
  }
  record
}

## An argument of the call, 'expr', as it is evaluated on new rows, which have a
## variable by the name it was written with, and not a value made of it: 'expr'
## and the 'env' for it, with the 'columns' that they need and those of these that
## were 'beside' the 'data'. NULL where its values belong to the rows of 'data', by
## 'isArgument' (variableRoles).
readOnNewRows <- function(expr, data, env, isArgument = TRUE) {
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
  roles <- variableRoles(expr, data, env, isArgument)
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
    roles <- variableRoles(expr, data, within, isArgument)
  }
  if (!roles$isHeld) {
    c(list(expr = expr), roles[c("beside", "columns", "env")])
  }
}

## The treatment and the groups of a 'call' to bartc on 'data' as predict reads
## them on new rows, each as readOnNewRows has it, and the groups that a model has
## of its own from its list of arguments, written out in the call or one of 'args',
## with the expression as given in 'own', NULL for values. A treatment that is a
## variable is a column of the new rows.
argumentsOnNewRows <- function(call, env, data, args) {
  if (!is.data.frame(data)) {
    z <- tryCatch(evalAhead(call[["treatment"]], data, env), error = identity)
    data <- as.data.frame(matrix(0, NROW(z), 0L))
  }
  given <- as.list(call)[c("treatment", "group.by")]
  isRead <- c(is.call(given[[1L]]), is.language(given[[2L]]))
  onNewRows <- function(expr) {
    tryCatch(readOnNewRows(expr, data, env), error = function(e) NULL)
  }
  ownGroups <- lapply(
    c(group.by.rsp = "args.rsp", group.by.trt = "args.trt"),
    function(argument) {
      isWritten <- isListCall(call[[argument]])
      own <- as.list(if (isWritten) call[[argument]] else args[[argument]])
      own <- own[["group.by"]]
      ## one that cannot be read there is not taken for the call's
      if (is.language(own)) {
        c(onNewRows(own), list(own = own))
      } else if (!is.null(own)) {
        list(own = NULL)
      }
    }
  )
  c(lapply(given[isRead], onNewRows), Filter(length, ownGroups))
}

## An argument that argumentsOnNewRows 'read' evaluated on 'rows', NULL where it
## has no value there
valueOnNewRows <- function(read, rows) {
  if (!is.null(read) && all(read$columns %in% names(rows))) {
    evalOnNewRows(read$expr, rows, read$env)
  }
}

## 'expr' evaluated in 'rows' and then the 'env' of a record for new rows, NULL
## for an error, which stops where it 'isNeeded'
evalOnNewRows <- function(expr, rows, env, isNeeded = FALSE) {
  value <- tryCatch(eval(expr, rows, env), error = identity)
  if (isNeeded && inherits(value, "error")) {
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
## was 'given' added to it. What was given is used alone where the fit's has no
## value there, and it stops where nothing was given.
offsetOnNewRows <- function(record, newdata, z = NULL, given = NULL) {
  if (is.null(record) && is.null(given)) {
    return(NULL)
  }
  n <- nrow(newdata)
  isReplaced <- isTRUE(record$isBeside) && !is.null(given)
  own <- if (!isReplaced && all(record$columns %in% names(newdata))) {
    treatment <- record$treatment
    tryCatch(
      if (is.null(treatment)) {
        eval(record$expr, newdata, record$env)
      } else {
        valueAt <- function(arm, rows) {
          evalAtTreatment(record$expr, treatment, arm, rows, record$env)
        }
        onNewRows(valueAt, rep_len(z, n), newdata, treatment$needsBoth)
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
      refuseNewRows(record, newdata)
    }
  }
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
  needsMore <- nrow(newdata) == 1L && isTRUE(record$treatment$needsBoth)
  stop(
    "the fit's '",
    record$argument,
    "' has no value for the rows of 'newdata'",
    if (length(lacking) > 0L) {
      paste0(", which lacks '", paste(lacking, collapse = "', '"), "'")
    },
    if (needsMore) {
      paste0(": ", needsMoreRows)
    },
    if (record$argument == "offset.trt" && length(lacking) > 0L) {
      "; add it to 'newdata'"
    } else if (record$argument == "offset.trt") {
      "; refit with it as a column of 'data' that 'newdata' has as well"
    } else {
      paste0(
        if (needsMore) ", or give predict " else "; give predict ",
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
## there added to the link: predict.glm evaluates that of the fit's call, on every
## row, and predict.merMod reads none given as an argument.
predictGLMScores <- function(fit, newdata, offset, ...) {
  if (!is.null(offset) && !isS4(fit)) {
    fit$call["offset"] <- NULL
  }
  link <- predict(fit, newdata, type = "link", ...)
  ## in the places of the rows: glm returns none for a row that an 'na.action'
  ## leaves out
  if (length(link) != nrow(newdata)) {
    link <- link[match(rownames(newdata), names(link))]
    names(link) <- rownames(newdata)
  }
  family(fit)$linkinv(if (is.null(offset)) link else link + offset)
}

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

## stan4bart's arguments that begin with 'offset', other than its offsets
stan4bartOffsetArguments <- "offset_type"

## Stops where an argument is 'offset', which does not say whose it is, is cut
## short, or is a name like theirs that no fit takes: the two follow '...', so
## that neither is matched by a part of its name. 'names' are those of the call
## as matched, and 'taken' arguments of the outcome's fit that begin so.
refuseUnnamedOffset <- function(names, taken = character()) {
  arguments <- vapply(offsetArguments, `[[`, "", "argument")
  unnamed <- Filter(
    function(name) {
      nzchar(name) &&
        name %not_in% c(arguments, taken) &&
        (any(startsWith(arguments, name)) ||
          (startsWith(name, "offset") && !namesTestOffset(name)))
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

## The call to bartc without an 'offset' or 'offset.test' that is NULL: neither
## is an argument of its own, but none is none for both models. The value is
## read as an offset is, within data first; one that cannot be read stays, to be
## refused by its name.
withoutNullOffsets <- function(call, env) {
  for (name in intersect(c("offset", "offset.test"), names(call))) {
    expr <- call[[name]]
    if (is.language(expr)) {
      data <- tryCatch(eval(call[["data"]], env), error = function(e) NULL)
      expr <- tryCatch(
        eval(expr, if (is.list(data)) data, env),
        error = identity
      )
    }
    if (is.null(expr)) {
      call[[name]] <- NULL
    }
  }
  call
}

## Stops where an args list has a name like 'offset' that its fit does not take,
## which the fit would leave out with a warning
refuseOffsetNameInList <- function(names, listName) {
  model <- offsetArguments[[sub("args.", "", listName, fixed = TRUE)]]
  other <- Filter(
    function(name) {
      startsWith(name, "offset") &&
        name %not_in% c("offset", stan4bartOffsetArguments) &&
        !namesTestOffset(name)
    },
    names
  )
  if (length(other) > 0L) {
    stop(
      "'",
      other[1L],
      "' is not an argument in '",
      listName,
      "': give the ",
      model$whose,
      " offset as '",
      model$argument,
      "', or as 'offset' in '",
      listName,
      "'",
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

refuseOffsetTerm <- function(argName) {
  stop(
    "'",
    argName,
    "' has an offset() term, which does not say which model it is for: ",
    offsetAdvice,
    call. = FALSE
  )
}

## Stops where 'confounders' or 'parametric' is written with an offset() term:
## both models would read it, on different scales. The equation is that of the
## call, or what a user gave a function that handed it on. Nothing is evaluated
## here: a function's argument is evaluated once, and a value read ahead of the
## fits would take its random numbers and its warnings from them.
refuseOffsetTermWritten <- function(call, env) {
  for (argName in c("confounders", "parametric")) {
    if (hasOffsetTerm(equationWritten(expressionGiven(call[[argName]], env)))) {
      refuseOffsetTerm(argName)
    }
  }
}

## An equation written as a string is the expression in it
equationWritten <- function(equation) {
  if (is.character(equation) && length(equation) == 1L) {
    equation <- tryCatch(str2lang(equation), error = function(e) equation)
  }
  equation
}

## The arguments of bartc's own that a fit is reading: one that args.rsp or
## args.trt gives instead is that model's alone, and says so
offsetTerms <- new.env(parent = emptyenv())
offsetTerms$refused <- character()

## Evaluates 'expr', which reads the call's 'confounders' and 'parametric',
## with an offset() term refused in those that 'given', the names in the
## model's args list, leaves to bartc's own arguments
withOffsetTermsRefused <- function(expr, given = character()) {
  previous <- offsetTerms$refused
  on.exit(offsetTerms$refused <- previous)
  offsetTerms$refused <- setdiff(c("confounders", "parametric"), given)
  expr
}

## Stops where the value of 'confounders' or 'parametric', read here for the
## first time and before the fit, has an offset() term: an equation, or the
## columns of a model frame or its matrix
refuseOffsetTermRead <- function(argName, value) {
  if (
    argName %in%
      offsetTerms$refused &&
      (hasOffsetTerm(equationWritten(value)) ||
        any(grepl("^(stats::)?offset\\(", colnames(value))))
  ) {
    refuseOffsetTerm(argName)
  }
}

## What a function was given for its argument 'name' (or for ..1, ..2 and so on
## of its '...'), as a list of the expression and the frame it was written in.
## NULL where 'env' is not the frame of a function with that argument. Nothing
## is evaluated.
argumentGiven <- function(name, env) {
  if (isDotsElement(as.name(name))) {
    given <- forwardedExpression(as.name(name), env)
    ## a frame within the function's has no '...' of its own
    if (is.symbol(given) && as.character(given) %in% c(name, "...")) {
      return(NULL)
    }
    return(list(expr = given, env = forwardingWriter(env, given)))
  }
  frames <- sys.frames()
  at <- which(vapply(frames, identical, NA, env))[1L]
  if (is.na(at)) {
    return(NULL)
  }
  arguments <- formals(sys.function(at))
  if (name %not_in% names(arguments)) {
    return(NULL)
  }
  given <- list(expr = eval(call("substitute", as.name(name)), env))
  if (identical(given$expr, quote(expr = ))) {
    return(NULL)
  }
  byDefault <- identical(given$expr, arguments[[name]]) &&
    eval(call("missing", as.name(name)), env)
  parent <- sys.parents()[at]
  given$env <- if (byDefault) {
    env
  } else if (parent == 0L) {
    globalenv()
  } else {
    frames[[parent]]
  }
  given
}

## The expression a user gave for an argument that functions handed on, by their
## '...' or as an argument of their own, a value where it was one, as a list with
## the frame it was written in
givenAt <- function(expr, env) {
  while (is.symbol(expr)) {
    given <- argumentGiven(as.character(expr), env)
    if (is.null(given) || identical(given, list(expr = expr, env = env))) {
      break
    }
    expr <- given$expr
    env <- given$env
  }
  list(expr = expr, env = env)
}

expressionGiven <- function(expr, env) givenAt(expr, env)$expr

## Evaluates 'expr' within data first. An element of a function's '...' is read
## as what was written for it, which can name columns of the data.
evalGiven <- function(expr, data, env) {
  given <- if (isDotsElement(expr) && !is.null(data)) {
    argumentGiven(as.character(expr), env)
  }
  if (is.null(given)) {
    eval(expr, data, env)
  } else {
    evalGiven(given$expr, data, given$env)
  }
}

## An expression that a fit evaluates itself, evaluated ahead of it: the fit's
## own evaluation gives the random numbers and the warnings it would have
## given. Where the expression is an argument that a function was given, which
## is evaluated once, those of this evaluation are what the fit would have had.
evalAhead <- function(expr, data, env) {
  warnings <- list()
  read <- function() {
    warnings <<- list()
    withCallingHandlers(evalGiven(expr, data, env), warning = function(w) {
      warnings[[length(warnings) + 1L]] <<- w
      invokeRestart("muffleWarning")
    })
  }
  seed <- .GlobalEnv[[".Random.seed"]]
  value <- read()
  seedAfter <- .GlobalEnv[[".Random.seed"]]
  if (length(warnings) == 0L && identical(seed, seedAfter)) {
    return(value)
  }
  given <- warnings
  read()
  if (
    length(warnings) == 0L &&
      identical(seedAfter, .GlobalEnv[[".Random.seed"]])
  ) {
    for (w in given) {
      warning(w)
    }
  } else {
    restoreSeed(seed)
  }
  value
}

## Sets the state of R's random numbers to 'seed', NULL where there was none
restoreSeed <- function(seed) {
  if (!is.null(seed)) {
    .GlobalEnv[[".Random.seed"]] <- seed
  } else {
    suppressWarnings(rm(list = ".Random.seed", envir = .GlobalEnv))
  }
}

## Evaluates 'expr' with R's random numbers left as they were
withSeedKept <- function(expr) {
  seed <- .GlobalEnv[[".Random.seed"]]
  on.exit(restoreSeed(seed))
  expr
}

## Whether each of 'names' is 'full' or a prefix of it
beginsName <- function(names, full) {
  nzchar(names) & startsWith(rep_len(full, length(names)), names)
}

## The names of an args list, with a prefix of 'offset' written out: it is the
## fits' argument of that name, which partial matching would find past what is
## checked and reported by the full name
offsetNameInFull <- function(names) {
  if (is.null(names)) {
    return(NULL)
  }
  short <- beginsName(names, "offset")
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
    (beginsName(names, "offset.test") | beginsName(names, "offset_test"))
}

## The offset of one of bartc's models ('model', "rsp" or "trt"), given by its
## argument or in its args list ('args'), checked before the model is fit. It is
## read within data first and is one number or one per row, and none is missing
## on the rows modeled, whose outcomes are all predicted; a hurdle fit's list can
## give one for each part. 'written' is the call as matched and its frame, and
## 'uncoded' the call and environment before a factor treatment was coded, NULL
## where none was. Where the model is not 'fit' nothing reads the offset, and it
## is neither evaluated nor checked. Returns NULL without one, which an offset of
## NULL is, else what the fit reads ('expr'), a list( ) call where each part has
## its own, and whether the argument gave it ('byArgument').
##
## The outcome's is worked out here at both treatments (offsetAtBoth). The fit
## reads the expression where setting the treatment's column gives the same, so
## that predict can read it on new rows, else the values, which are known only
## for the rows of the fit ('isOfRows'). 'route' is the package that fits it:
## "dbarts" takes no function of the user's own in an expression, and "bcf" only
## values. 'warn' then warns of an offset that is the same at both treatments and
## may not have been meant so.
resolveOffset <- function(
  model,
  matchedCall,
  args,
  env,
  written = NULL,
  uncoded = NULL,
  hurdle = FALSE,
  route = "dbarts",
  fit = TRUE
) {
  source <- offsetArguments[[model]]
  given <- list(argument = matchedCall[[source$argument]])
  argsExpr <- matchedCall[[source$list]]
  if (hasArgsList(argsExpr, args)) {
    ## one that is no list is refused where it is read into the fit's call
    given$list <- if (isListCall(argsExpr)) {
      argsExpr[["offset"]]
    } else {
      as.list(args)[["offset"]]
    }
  }
  given <- Filter(Negate(is.null), given)
  if (fit && length(given) > 0L) {
    asGiven <- if (is.null(uncoded)) {
      list(call = matchedCall, env = env)
    } else {
      uncoded
    }
    data <- if (!is.null(asGiven$call[["data"]])) {
      eval(asGiven$call[["data"]], asGiven$env)
    }
    read <- if (model == "rsp") eval else evalAhead
    seed <- .GlobalEnv[[".Random.seed"]]
    values <- withCallingHandlers(
      lapply(given, read, data, asGiven$env),
      error = function(e) {
        if ("list" %in% names(given)) {
          explainColumnInList(e, source$list, written)
        }
      }
    )
    isRandom <- !identical(seed, .GlobalEnv[[".Random.seed"]])
    given <- given[!vapply(values, is.null, NA)]
  }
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
  values <- values[names(given)]
  exprs <- list(result$expr)
  names(values) <- names(exprs) <- label
  isParts <- is.list(values[[1L]]) && !is.data.frame(values[[1L]])
  if (isParts) {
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
    values <- hurdleOffsetParts(values[[1L]])
    if (length(values) == 0L) {
      return(NULL)
    }
    exprs <- if (isListCall(result$expr)) {
      as.list(result$expr)[names(values)]
    } else {
      values
    }
    parts <- names(values)
    names(values) <- names(exprs) <- paste0("the ", parts, " part's ", label)
  }
  n <- if (is.data.frame(data)) {
    nrow(data)
  } else {
    NROW(read(matchedCall[["response"]], data, env))
  }
  rows <- seq_len(n)
  if (!is.null(matchedCall[["subset"]])) {
    rows <- normalizeBCFSubset(
      read(matchedCall[["subset"]], data, env),
      n,
      if (is.data.frame(data)) rownames(data) else NULL
    )
  }
  for (label in names(values)) {
    checkOffset(values[[label]], label, n, rows)
  }
  if (model != "rsp") {
    return(result)
  }

  treatment <- asGiven$call[["treatment"]]
  z <- tryCatch(eval(treatment, data, asGiven$env), error = function(e) NULL)
  from <- offsetWritten(
    written,
    if (byArgument) "offset.rsp" else c("args.rsp", "offset"),
    list(expr = result$expr, env = env),
    data
  )
  if (isParts) {
    from$parts <- parts
  }
  both <- offsetAtBoth(values, from, z, n, rows, seed)
  isReadByFit <- function(expr, value, other) {
    if (!is.language(expr) || isRandom || route == "bcf") {
      return(FALSE)
    }
    isSame <- if (!any(all.vars(treatment) %in% variablesRead(expr))) {
      identical(value, other)
    } else if (
      is.null(uncoded) && is.symbol(treatment) && is.data.frame(data)
    ) {
      flipped <- data
      flipped[[as.character(treatment)]] <- otherTreatment(oneColumn(z))
      set <- withSeedKept(suppressWarnings(tryCatch(
        as.double(eval(expr, flipped, env)),
        error = function(e) NA_real_
      )))
      allNear(rep_len(set, n)[rows], other[rows])
    } else {
      FALSE
    }
    isSame && (route != "dbarts" || !namesOwnFunction(expr, names(data), env))
  }
  for (label in names(values)) {
    value <- both$value[[label]]
    other <- both$other[[label]]
    if (!isReadByFit(exprs[[label]], value, other)) {
      isOfRows <- !identical(value, other)
      exprs[[label]] <- if (isOfRows) {
        structure(value, other = other)
      } else {
        as.vector(values[[label]])
      }
      result$isOfRows <- isTRUE(result$isOfRows) || isOfRows
    }
  }
  result$expr <- if (isParts) {
    as.call(c(quote(list), structure(exprs, names = parts)))
  } else {
    exprs[[1L]]
  }
  result$warn <- function() {
    warnOffsetHeld(both, z[rows], function(labels, by) {
      if (!isParts) {
        return(paste("offset.rsp =", by))
      }
      by <- paste(parts[names(values) %in% labels], "=", by, collapse = ", ")
      paste0("args.rsp = list(offset = list(", by, "))")
    })
  }
  result
}

## Warns where an outcome's offset that is the same at both treatments has one
## value for the treated and another for the untreated, as 2 * z held in a
## variable has: the effect is then without what it adds, which is right for a
## follow-up time set by the treatment and not for a known part of the effect,
## and the values do not say which. Warns too of one that uses the treatment of
## many rows, which has no value for a row whose own is changed. The warning has
## a class of its own so that it can be muted where it is right. 'both' is what
## offsetAtBoth returned, 'z' the treatment on the rows modeled, and 'example' a
## function that writes the offsets of the names of those that warn as given by an
## expression.
warnOffsetHeld <- function(both, z, example) {
  warnOf <- function(labels, what, missed, otherwise) {
    if (length(labels) > 0L) {
      message <- paste0(
        paste(labels, collapse = " and "),
        what,
        ". Each row keeps its own number under both treatments, so the effect ",
        "does not include ",
        missed,
        ". If that is intended, ignore this warning. Otherwise ",
        otherwise,
        "."
      )
      class <- c("bartCauseHeldOffsetWarning", "bartCauseWarning")
      warning(warningCondition(message, class = class))
    }
  }
  byTreatment <- function(offset) {
    values <- lapply(split(offset, as.vector(z)), unique)
    length(values) == 2L && all(lengths(values) == 1L) && !anyDuplicated(values)
  }
  held <- names(both$held)[vapply(both$held, byTreatment, NA)]
  warnOf(
    held,
    paste0(
      if (length(held) > 1L) " are each " else " is ",
      "one number for all treated rows and another for all untreated rows"
    ),
    "the difference",
    paste0(
      "write the offset with the treatment, as in treatment = z, ",
      example(held, "2 * z")
    )
  )
  warnOf(
    both$shared,
    paste0(
      if (length(both$shared) > 1L) " each use" else " uses",
      " the treatment of many rows at once, as a mean or a model fit does"
    ),
    "what the treatment adds to the offset",
    paste0(
      "compute the mean or fit the model before the call, and use it in the ",
      "offset, as in ",
      example(both$shared, "predict(m, d)")
    )
  )
}

## The outcome's offset at both treatments. An offset can depend on the treatment
## however it is written: by its column, by d$z, by a copy or a factor of it, or
## through a function's arguments. So the treatment is found by its values where
## the offset is read, and the offset is read again with it changed.

## 'values', the offsets as they were read, named for a message, for the 'n' rows
## of the data ('value') and at the treatment that each of 'rows', those modeled, did
## not get ('other'), the same where the treatment has no part in them. Also those
## that are the same ('held'), on 'rows', and the names of those that use the
## treatment of many rows ('shared'), whose value for one row's other treatment
## there is not. One already worked out at both has the other as its attribute
## "other". 'written' is as for offsetsAtOther, and 'z' the treatment.
offsetAtBoth <- function(values, written, z, n, rows, seed) {
  z <- oneColumn(z)
  value <- other <- lapply(values, function(x) rep_len(as.double(x), n))
  known <- lapply(values, attr, "other")
  shared <- character()
  if (!all(vapply(known, is.null, NA))) {
    other <- Map(function(x, y) if (is.null(y)) x else y, other, known)
  } else if (is.atomic(z) && length(z) == n && is.null(dim(z))) {
    answer <- offsetsAtOther(value, written, as.vector(z), rows, seed)
    if (!is.null(answer)) {
      shared <- names(values)[answer$shared]
      other[!answer$shared] <- answer$other[!answer$shared]
    }
  }
  for (label in names(values)) {
    checkOffset(
      other[[label]],
      paste(label, "at the treatment not given"),
      n,
      rows
    )
    if (allNear(other[[label]][rows], value[[label]][rows])) {
      other[[label]] <- value[[label]]
    }
  }
  isHeld <- mapply(identical, value, other) & names(values) %not_in% shared
  list(
    value = value,
    other = other,
    shared = shared,
    held = lapply(value[isHeld], function(x) x[rows])
  )
}

## What offsetsAtOther reads of an outcome's offset that the call 'written' has at
## 'path', the name of its argument or args.rsp's with the element of it. 'read'
## is what the fit reads, with the frame it is read in.
offsetWritten <- function(written, path, read, data) {
  from <- list(
    expr = written$call[[path[1L]]],
    treatment = written$call[["treatment"]],
    env = written$env,
    data = data
  )
  if (path[1L] != "args.rsp") {
    return(from)
  }
  if (length(path) > 2L) {
    from$parts <- path[3L]
  }
  if (isListCall(from$expr)) {
    names(from$expr) <- offsetNameInFull(names(from$expr))
    from$expr <- from$expr[["offset"]]
  } else if (is.language(read$expr)) {
    ## an element that is itself an expression
    from[c("expr", "env")] <- read
  } else {
    from$element <- "offset"
    from["data"] <- list(NULL)
  }
  from
}

## 'values' at the treatment that each of 'rows' did not get ('other'), and
## whether each uses the treatment of other rows than its own ('shared'). NULL
## where nothing they read holds the treatment 'z', or it has not two values.
## 'written' has the expression they came from ('expr'), whose 'element' they are
## and which has the 'parts' of a hurdle fit, the 'treatment' and the frame both
## were written in ('env'), and the 'data' they are read in first. 'seed' is the
## state of the random numbers that they were read at.
##
## Half of each group is changed at a time. If a row that was left alone moves,
## the offset uses other rows' treatments, or reads something random that a
## function was given, which reading it once more with nothing changed tells
## apart. Changing as many treated as untreated rows leaves a mean of the
## treatment as it was, so that 100 * (z - mean(z)) uses only a row's own: groups
## of unequal size are then changed in sets that have as many of each.
offsetsAtOther <- function(values, written, z, rows, seed) {
  data <- written$data
  rows <- scattered(unique(rows[!is.na(z[rows])]))
  groups <- unname(split(rows, z[rows]))
  sources <- treatmentSources(written$treatment, written$env, data)
  changer <- function(on = integer(), donors = integer()) {
    treatmentChanger(sources, data, z, rows, on, donors)
  }
  if (
    length(groups) != 2L ||
      !mayHoldTreatment(written$expr, written$env, data, changer())
  ) {
    return(NULL)
  }

  unclear <- NULL
  shift <- 0L
  read <- function(on) {
    ## the row of the other group whose treatment each row is given
    donors <- integer(length(z))
    for (i in 1:2) {
      from <- groups[[3L - i]]
      from <- from[(seq_along(from) - 1L + shift) %% length(from) + 1L]
      donors[groups[[i]]] <- rep_len(from, length(groups[[i]]))
    }
    change <- changer(on, donors[on])
    now <- withSeedKept({
      restoreSeed(seed)
      suppressMessages(suppressWarnings(tryCatch(
        readChanged(written$expr, written$env, data, change),
        error = function(e) list(isFound = TRUE)
      )))
    })
    if (!now$isFound) {
      return(NULL)
    }
    unclear <<- c(unclear, change$unclear())
    now <- now$value
    if (!is.null(written$element)) {
      names(now) <- offsetNameInFull(names(now))
      now <- now[[written$element]]
    }
    now <- if (is.null(written$parts)) list(now) else now[written$parts]
    lapply(structure(now, names = names(values)), function(x) {
      isOffset <- is.numeric(x) && length(x) %in% c(1L, length(z))
      rep_len(if (isOffset) as.double(x) else NaN, length(z))
    })
  }
  unchanged <- NULL
  readSets <- function(sets) {
    other <- values
    shared <- logical(length(values))
    for (on in sets) {
      now <- read(on)
      if (is.null(now)) {
        return(NULL)
      }
      alone <- setdiff(rows, on)
      for (i in which(!shared)) {
        from <- values[[i]]
        if (!allNear(now[[i]][alone], from[alone])) {
          if (is.null(unchanged)) {
            unchanged <<- read(integer())
          }
          from <- unchanged[[i]]
          shared[i] <- !allNear(now[[i]][alone], from[alone])
        }
        changed <- now[[i]]
        moved <- !(from == values[[i]]) %in% TRUE
        changed[moved] <- (values[[i]] + (changed - from))[moved]
        other[[i]][on] <- changed[on]
      }
      if (all(shared)) {
        break
      }
    }
    list(other = other, shared = shared)
  }
  readAll <- function() {
    half <- function(group, isFirst) {
      group[(seq_along(group) <= ceiling(length(group) / 2)) == isFirst]
    }
    halves <- lapply(c(TRUE, FALSE), function(isFirst) {
      unlist(lapply(groups, half, isFirst))
    })
    answer <- readSets(halves)
    if (any(answer$shared) && length(groups[[1L]]) != length(groups[[2L]])) {
      answer <- readSets(evenSets(groups))
    }
    answer
  }

  answer <- readAll()
  if (length(unclear) > 0L && !all(answer$shared)) {
    ## a variable with several values in a group: the offset is known only where
    ## it does not matter which of them a row is given
    shift <- 1L
    again <- readAll()
    for (i in which(!answer$shared)) {
      if (!allNear(again$other[[i]][rows], answer$other[[i]][rows])) {
        stop(
          names(values)[i],
          " uses '",
          unclear[1L],
          "', which the treatment is made from, and the other treatment does ",
          "not say what '",
          unclear[1L],
          "' would be; make the treatment a 0/1 column of 'data' and write the ",
          "offset with that column",
          call. = FALSE
        )
      }
    }
  }
  answer
}

## 'rows' in an order that follows no pattern of the data, the same each time and
## with none of the user's random numbers: by a cubic of the row's number modulo
## a prime, whose products are exact in double precision
scattered <- function(rows) {
  prime <- 67108859
  x <- (rows * 40503) %% prime
  rows[order((((x * x) %% prime) * x) %% prime, rows)]
}

## Sets of rows that have as many of one of the two 'groups' as of the other and
## leave at least half of each out, where it has two, the smaller group's rows
## taken again until each of the larger's is in a set
evenSets <- function(groups) {
  groups <- groups[order(lengths(groups))]
  count <- length(groups[[1L]])
  size <- max(1L, count %/% 2L)
  at <- seq_along(groups[[2L]])
  lapply(unname(split(at, (at - 1L) %/% size)), function(at) {
    c(groups[[2L]][at], groups[[1L]][(at - 1L) %% count + 1L])
  })
}

## Whether two vectors are the same but for rounding
allNear <- function(x, y) {
  size <- abs(c(x, y))
  near <- x == y | abs(x - y) <= 1e-8 * max(size[is.finite(size)], 0)
  all(ifelse(is.na(near), is.na(x) & is.na(y), near))
}

## 'change', a function that gives a copy of a value with the treatment of the
## rows 'on' changed to that of the rows 'donors', or NULL where the value does
## not hold it. It holds it as a vector, or as a column of a data frame, a matrix
## or a list of these, that is a factor, strings, or a logical or 0/1 vector one
## to one with 'z' on 'rows', or that is one of 'sources', the variables that the
## treatment is made from; 'unclear' names one of those changed that is not one
## to one with it. The rows of a value that has others than the data are found by
## their names. 'isRead' says whether the data or the treatment is read from a
## value, which is then changed itself and not made again.
treatmentChanger <- function(sources, data, z, rows, on, donors) {
  unclear <- NULL
  first <- z[rows] == z[rows[1L]]
  isTreatment <- function(x) {
    if (is.numeric(x) && !all(x %in% c(0, 1))) {
      return(FALSE)
    }
    if (!is.numeric(x) && !is.logical(x) && !is.character(x) && !is.factor(x)) {
      return(FALSE)
    }
    is <- as.vector(x) == as.vector(x)[1L]
    !anyNA(is) &&
      all(is == first) &&
      length(unique(x[!first])) == 1L
  }
  plain <- function(x) if (is.numeric(x)) as.double(x) else as.vector(x)
  ## the variable the treatment is made from that 'x' is, if any
  sourceOf <- function(x) {
    is <- function(source) {
      is.atomic(source) &&
        is.null(dim(source)) &&
        length(source) == length(z) &&
        identical(plain(x), plain(source[rows]))
    }
    names(Filter(is, sources))
  }
  changeVector <- function(x, at) {
    given <- x[at[rows]]
    if (!isTreatment(given)) {
      source <- sourceOf(given)
      if (length(source) == 0L) {
        return(NULL)
      }
      unclear <<- source[1L]
    }
    x[at[on]] <- x[at[donors]]
    x
  }
  ## where the rows of the data are in a value with 'count' rows
  places <- function(count, names) {
    at <- list()
    if (count == length(z)) {
      at <- list(seq_along(z))
    }
    if (is.data.frame(data) && count >= length(rows)) {
      byName <- match(rownames(data), names)
      if (!anyNA(byName[rows])) {
        at <- c(at, list(byName))
      }
    }
    unique(at)
  }
  change <- function(x) {
    if (is.data.frame(x) || (is.atomic(x) && length(dim(x)) == 2L)) {
      names <- rownames(x)
      for (at in places(
        nrow(x),
        if (is.null(names)) seq_len(nrow(x)) else names
      )) {
        isFound <- FALSE
        for (j in seq_len(ncol(x))) {
          column <- if (is.data.frame(x)) x[[j]] else x[, j]
          new <- if (!is.null(dim(column))) {
            change(column)
          } else if (is.atomic(column)) {
            changeVector(column, at)
          }
          if (!is.null(new)) {
            isFound <- TRUE
            if (is.data.frame(x)) x[[j]] <- new else x[, j] <- new
          }
        }
        if (isFound) {
          return(x)
        }
      }
    } else if (is.list(x) && is.null(oldClass(x))) {
      new <- lapply(x, change)
      isFound <- !vapply(new, is.null, NA)
      if (any(isFound)) {
        x[isFound] <- new[isFound]
        return(x)
      }
    } else if (is.atomic(x) && is.null(dim(x))) {
      names <- names(x)
      for (at in places(
        length(x),
        if (is.null(names)) seq_along(x) else names
      )) {
        new <- changeVector(x, at)
        if (!is.null(new)) {
          return(new)
        }
      }
    }
    NULL
  }
  list(
    change = change,
    ## what the treatment is read from is changed itself, not made again
    isRead = function(x) {
      !is.null(x) && any(vapply(c(list(data), sources), identical, NA, x))
    },
    unclear = function() unclear
  )
}

## The values the treatment is read from: the variables in 'expr', the elements it
## takes of them, and, through the arguments of functions, what those were given,
## named as they are written
treatmentSources <- function(expr, env, data) {
  sources <- list()
  for (part in partsRead(expr)) {
    repeat {
      value <- tryCatch(eval(part, data, env), error = function(e) NULL)
      sources <- c(sources, structure(list(value), names = deparse1(part)))
      if (is.symbol(part)) {
        break
      }
      part <- part[[2L]]
    }
    name <- as.character(part)
    given <- if (name %not_in% names(data)) argumentGiven(name, env)
    if (!is.null(given) && !identical(given, list(expr = part, env = env))) {
      columns <- if (isDotsElement(part)) data
      sources <- c(sources, treatmentSources(given$expr, given$env, columns))
    }
  }
  sources
}

## Evaluates 'expr', written in the frame 'env' and read in 'data' first, with the
## treatment changed by 'changer' in what it reads: its value and whether
## anything it read held the treatment ('isFound'). Each variable is bound for it
## in a frame of its own and changed only once it is read, so what the user's
## functions do not need is not evaluated, and nothing of the user's is written
## to. An argument of a function is read again from the expression given for it
## where that holds the treatment, and a function of the user's own is called
## with what its body reads changed too.
readChanged <- function(expr, env, data, changer) {
  isFound <- FALSE
  found <- function(new) {
    isFound <<- TRUE
    new
  }
  if (!is.language(expr)) {
    new <- changer$change(expr)
    return(list(
      value = if (is.null(new)) expr else new,
      isFound = !is.null(new)
    ))
  }
  ## 'expr' with ..1 and the like named as a frame can bind them, and that frame
  bindChanged <- function(expr, env, data) {
    readVariable <- function(name) {
      value <- evalGiven(as.name(name), data, env)
      isGiven <- name %not_in% names(data) && !changer$isRead(value)
      given <- if (isGiven) argumentGiven(name, env)
      columns <- if (isDotsElement(as.name(name))) data
      if (
        is.language(given$expr) &&
          mayHoldTreatment(given$expr, given$env, columns, changer)
      ) {
        again <- readChanged(given$expr, given$env, columns, changer)
        if (again$isFound) {
          return(found(again$value))
        }
      }
      if (isOwnFunction(value)) {
        return(changeFunction(value))
      }
      new <- changer$change(value)
      if (is.null(new)) value else found(new)
    }
    changeFunction <- function(fn) {
      if (mayHoldTreatment(asWritten(fn), environment(fn), NULL, changer)) {
        inner <- bindChanged(asWritten(fn), environment(fn), NULL)
        environment(fn) <- inner$frame
      }
      fn
    }
    frame <- new.env(parent = env)
    for (name in variablesRead(expr)) {
      to <- name
      if (isDotsElement(as.name(name))) {
        to <- paste0("dots", name)
        expr <- swapSymbols(expr, name, list(as.name(to)))
      } else if (name %not_in% names(data) && !exists(name, envir = env)) {
        next
      }
      bindLazily(to, readVariable, name, frame)
    }
    readFunction <- function(name) {
      changeFunction(get(name, envir = env, mode = "function"))
    }
    for (name in setdiff(ownFunctions(expr, env), names(frame))) {
      bindLazily(name, readFunction, name, frame)
    }
    list(expr = expr, frame = frame)
  }
  bound <- bindChanged(expr, env, data)
  columns <- as.list(data)[setdiff(names(data), names(bound$frame))]
  list(value = eval(bound$expr, columns, bound$frame), isFound = isFound)
}

## Whether 'expr', as for readChanged, may hold the treatment, told without
## evaluating it or an argument of a function that it names. 'seen' has the
## expressions this was asked of on the way.
mayHoldTreatment <- function(expr, env, data, changer, seen = list()) {
  asked <- list(expr, env)
  if (any(vapply(seen, identical, NA, asked))) {
    return(FALSE)
  }
  mayHold <- function(expr, env, data = NULL) {
    mayHoldTreatment(expr, env, data, changer, c(seen, list(asked)))
  }
  holds <- function(value) {
    if (isOwnFunction(value)) {
      mayHold(asWritten(value), environment(value))
    } else {
      !is.null(changer$change(value))
    }
  }
  if (!is.language(expr)) {
    return(holds(expr))
  }
  for (part in partsRead(expr)) {
    base <- baseOf(part)
    name <- as.character(base)
    given <- if (name %not_in% names(data)) argumentGiven(name, env)
    isHeld <- if (is.null(given)) {
      holds(tryCatch(eval(part, data, env), error = function(e) NULL))
    } else {
      columns <- if (isDotsElement(base)) data
      if (is.symbol(given$expr)) {
        given$expr <- swapSymbols(part, name, list(given$expr))
      }
      (is.call(given$expr) && length(partsRead(given$expr)) == 0L) ||
        mayHold(given$expr, given$env, columns)
    }
    if (isHeld) {
      return(TRUE)
    }
  }
  for (name in ownFunctions(expr, env)) {
    if (holds(get(name, envir = env, mode = "function"))) {
      return(TRUE)
    }
  }
  FALSE
}

## Whether 'fn' is a function that is in no package
isOwnFunction <- function(fn) {
  is.function(fn) &&
    !is.primitive(fn) &&
    !isNamespace(environment(fn)) &&
    !identical(environment(fn), baseenv())
}

## The names of the functions 'expr' calls that are in no package, as they are
## found from 'env'
ownFunctions <- function(expr, env) {
  called <- function(expr) {
    if (!is.call(expr) || identical(expr[[1L]], quote(`::`))) {
      return(character())
    }
    head <- expr[[1L]]
    parts <- as.list(expr)
    c(if (is.symbol(head)) as.character(head), unlist(lapply(parts, called)))
  }
  isOwn <- function(name) {
    isOwnFunction(get0(name, envir = env, mode = "function"))
  }
  Filter(isOwn, unique(called(expr)))
}

## Whether 'expr' calls or names a function that is in no package, or names an
## argument that cannot be evaluated, which dbarts does not take in an offset.
## 'columns' are the names it reads from the data.
namesOwnFunction <- function(expr, columns, env) {
  isRefused <- function(name) {
    tryCatch(isOwnFunction(get0(name, envir = env)), error = function(e) TRUE)
  }
  length(ownFunctions(expr, env)) > 0L ||
    any(vapply(setdiff(variablesRead(expr), columns), isRefused, NA))
}

## A function as the expression that makes it
asWritten <- function(fn) call("function", formals(fn), body(fn))

isListCall <- function(expr) {
  is.call(expr) && identical(expr[[1L]], quote(list))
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
## out, as dbarts takes them. A part that is NULL has none. NULL where the
## offset is not a list.
hurdleOffsetParts <- function(parts) {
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
  Filter(Negate(is.null), parts)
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

## What an expression reads of its variables: each as its name, or as the element
## of it that is taken, the d$z of 2 * d$z. Neither the name of a function called
## nor the arguments of a function written out in it is read.
partsRead <- function(expr) {
  if (is.symbol(expr)) {
    name <- as.character(expr)
    return(if (name %in% c("", "...")) list() else list(expr))
  }
  if (!is.call(expr)) {
    return(list())
  }
  head <- if (is.symbol(expr[[1L]])) as.character(expr[[1L]]) else ""
  isConstant <- length(expr) == 3L && !is.language(expr[[3L]])
  if (
    (head == "$" || (head == "[[" && isConstant)) && is.symbol(baseOf(expr))
  ) {
    return(list(expr))
  }
  parts <- switch(
    head,
    "::" = ,
    ":::" = list(),
    "$" = ,
    "@" = list(expr[[2L]]),
    "function" = c(as.list(expr[[2L]]), expr[[3L]]),
    as.list(expr)[if (nzchar(head)) -1L else TRUE]
  )
  read <- do.call(c, lapply(unname(parts), partsRead))
  if (head == "function") {
    arguments <- lapply(names(expr[[2L]]), as.symbol)
    read <- Filter(function(part) !list(baseOf(part)) %in% arguments, read)
  }
  unique(read)
}

## What an element is taken of, the d of d$a[["b"]]; any other expression itself
baseOf <- function(expr) {
  while (is.call(expr) && as.character(expr[[1L]])[1L] %in% c("$", "[[")) {
    expr <- expr[[2L]]
  }
  expr
}

## The names of the variables an expression reads
variablesRead <- function(expr) {
  as.character(unique(lapply(partsRead(expr), baseOf)))
}

## The expressions given for the element 'offset' of the list that 'expr', written
## in the frame 'env', evaluates to
offsetsInList <- function(expr, env) {
  given <- givenAt(expr, env)
  lapply(argumentsNamed(given$expr, "offset"), expressionGiven, given$env)
}

## The arguments named 'name' of the calls in 'expr', the outermost of each. A
## prefix of 'offset' is that name in an args list.
argumentsNamed <- function(expr, name) {
  if (!is.call(expr)) {
    return(list())
  }
  expr <- as.list(expr)
  given <- names(expr)
  if (is.null(given)) {
    given <- character(length(expr))
  }
  if (name == "offset") {
    given[beginsName(given, name)] <- name
  }
  nested <- lapply(unname(expr[given != name]), argumentsNamed, name)
  c(unname(expr[given == name]), unlist(nested, recursive = FALSE))
}

## Called with the 'error' that evaluating an args list, or the offset in it,
## gave. Its elements are read as columns of 'data' only where its list( ) call,
## or that of a hurdle fit's parts, is written in the call to bartc: says so
## where its offset names a column that was not found. 'written' is the call as
## matched and its frame.
explainColumnInList <- function(error, listName, written) {
  env <- written$env
  columns <- names(tryCatch(
    eval(written$call[["data"]], env),
    error = function(e) NULL
  ))
  exprs <- offsetsInList(written$call[[listName]], env)
  missing <- Filter(
    function(name) {
      grepl(paste0("'", name, "'"), conditionMessage(error), fixed = TRUE)
    },
    intersect(unlist(lapply(exprs, all.vars)), columns)
  )
  if (length(missing) == 0L) {
    return(invisible(NULL))
  }
  inParts <- any(vapply(
    exprs,
    function(expr) {
      length(argumentsNamed(expr, "zero")) > 0L ||
        length(argumentsNamed(expr, "positive")) > 0L
    },
    NA
  ))
  if (!inParts && isListCall(written$call[[listName]])) {
    return(invisible(NULL))
  }
  model <- offsetArguments[[sub("args.", "", listName, fixed = TRUE)]]
  stop(
    "'",
    listName,
    "' can use '",
    missing[1L],
    "', a column of 'data', only where its list() is written in the call to 'bartc' itself; ",
    if (inParts) {
      "give each part's offset as a vector"
    } else {
      paste0("give the offset as '", model$argument, "'")
    },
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
  if (is.null(expr)) {
    return(call)
  }
  data <- eval(call[["data"]], env)
  if (length(evalAhead(expr, data, environment(formula))) != 1L) {
    return(call)
  }
  read <- setdiff(names(data), all.vars(formula[[2L]]))
  named <- intersect(all.vars(formula[[3L]]), read)
  column <- c(named, read)[1L]
  call[["offset"]] <- call("rep_len", expr, call("length", as.symbol(column)))
  call
}

## Whether 'term' is written anywhere in the expression 'expr', leaving out a
## function written there whose own argument has the name of a variable in 'term'
containsTerm <- function(expr, term) {
  identical(expr, term) ||
    (is.call(expr) &&
      !(identical(expr[[1L]], quote(`function`)) &&
        any(all.vars(term) %in% names(expr[[2L]]))) &&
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
## data and then 'env': those of the rows modeled ('rows', positions in 'data')
## at the treatment they did not get, then those of the rows with a missing
## response at the one they got. An offset already worked out at both treatments
## (offsetAtBoth) has a value for each, and an expression is read on data with the
## treatment set. NULL without an offset.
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
  if (!is.null(attr(expr, "other"))) {
    return(c(attr(expr, "other")[rows], expr[rows][missingRows]))
  }
  read <- function(data) {
    rep_len(as.double(eval(expr, data, env)), nrow(data))[rows]
  }
  flipped <- data
  flipped[[treatmentName]] <- otherTreatment(data[[treatmentName]])
  c(read(flipped), if (any(missingRows)) read(data)[missingRows])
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
    parts <- hurdleOffsetParts(offset)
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
  readsColumn <- function(e) any(columns %in% variablesRead(e))
  if (!readsColumn(expr)) {
    return(count(expr) != 1L)
  }
  holds <- function(e) {
    if (!readsColumn(e)) {
      return(count(e) == n)
    }
    if (is.symbol(e) || identical(e[[1L]], quote(`function`))) {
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
    columns = intersect(variablesRead(expr), names(data))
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

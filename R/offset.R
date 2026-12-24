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
    if (identical(given, as.name(name))) {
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
## '...' or as an argument of their own; a value where it was one
expressionGiven <- function(expr, env) {
  while (is.symbol(expr)) {
    given <- argumentGiven(as.character(expr), env)
    if (is.null(given) || identical(given, list(expr = expr, env = env))) {
      break
    }
    expr <- given$expr
    env <- given$env
  }
  expr
}

## An expression that a fit evaluates itself, evaluated ahead of it: the fit's
## own evaluation gives the random numbers and the warnings it would have
## given. Where the expression is an argument that a function was given, which
## is evaluated once, those of this evaluation are what the fit would have had.
evalAhead <- function(expr, data, env) {
  warnings <- list()
  read <- function() {
    warnings <<- list()
    withCallingHandlers(eval(expr, data, env), warning = function(w) {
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
## give one for each part. 'treatment' is the treatment as the fits read it,
## 'recoded' whether they read it coded from a factor, and 'written' the call as
## matched and its frame. Where the model is not 'fit' nothing reads the offset,
## and it is neither evaluated nor checked. 'added' are the columns of data that
## are not the caller's, which hold what else the call reads. Returns NULL without one, which an
## offset of NULL is, else the expression ('expr'), a list( ) call where each
## part has its own, whether the argument gave it ('byArgument') and, for the
## outcome's, the values on the rows modeled of those that do not read the
## treatment, named for a message ('held'), the names of those taken from
## something made with it ('made'), and how to write one that does ('write').
resolveOffset <- function(
  model,
  matchedCall,
  args,
  env,
  treatment = NULL,
  recoded = FALSE,
  written = NULL,
  hurdle = FALSE,
  fit = TRUE,
  added = character()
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
    data <- if (!is.null(matchedCall[["data"]])) {
      eval(matchedCall[["data"]], env)
    }
    ## what the response model's reads is evaluated here and then by the fit
    read <- if (model == "rsp") eval else evalAhead
    recorded <- recordingReads(given, env, written$env)
    values <- withCallingHandlers(
      lapply(given, read, data, recorded$env),
      error = function(e) {
        if ("list" %in% names(given)) {
          explainColumnInList(e, source$list, written)
        }
      }
    )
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
    result$expr <- as.call(c(list(quote(list)), exprs))
    names(values) <- paste0("the ", names(exprs), " part's ", label)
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
  if (model == "rsp") {
    made <- logical(length(exprs))
    for (i in seq_along(exprs)) {
      made[i] <- checkOffsetOfTreatment(
        exprs[[i]],
        names(values)[i],
        treatment,
        data,
        recoded,
        written,
        byArgument,
        if (isParts) names(exprs)[i],
        setdiff(recorded$unread(), added),
        added
      )
    }
    held <- !vapply(exprs, readsName, NA, treatment)
    result$held <- lapply(values[held], function(value) {
      rep_len(value, n)[rows]
    })
    result$made <- names(values)[made]
    result$write <- function(labels) {
      paste0(
        "in the call to 'bartc' itself, as in treatment = z, ",
        if (isParts) {
          paste0(
            "args.rsp = list(offset = list(",
            paste(
              names(exprs)[names(values) %in% labels],
              "= 2 * z",
              collapse = ", "
            ),
            "))"
          )
        } else {
          "offset.rsp = 2 * z"
        },
        ", where z is a 0/1 column of 'data'"
      )
    }
  }
  result
}

## Whether an expression reads the variable that 'name' is the symbol of; the
## fits read an offset that does at both treatments, by setting that variable
readsName <- function(expr, name) {
  is.symbol(name) && as.character(name) %in% variablesRead(expr)
}

## Warns where an outcome's offset that is the same at both treatments has one
## value for the treated and another for the untreated, as 2 * z held in a
## variable has: the effect is then without what it adds, which is right for a
## follow-up time set by the treatment and not for a known part of the effect,
## and the values do not say which. Warns too of those in 'made', the names of
## offsets taken from something made with the treatment, whose part in them their
## values do not show. The warning has a class of its own so that it can be muted
## where it is right. 'offsets' are the values on the rows modeled, named for the
## message, 'z' the treatment there, and 'write' a function that says, for the
## names of those that warn, where and how to write them instead.
warnOffsetHeld <- function(offsets, z, write, made = character()) {
  byTreatment <- function(offset) {
    if (length(offset) != length(z)) {
      return(FALSE)
    }
    values <- lapply(split(as.vector(offset), as.vector(z)), unique)
    length(values) == 2L && all(lengths(values) == 1L) && !anyDuplicated(values)
  }
  warnOf <- function(labels, what, missed) {
    if (length(labels) > 0L) {
      message <- paste0(
        paste(labels, collapse = " and "),
        if (length(labels) == 1L) " is " else " are each ",
        what,
        ". Each row keeps its own number under both treatments, so the effect ",
        "does not include ",
        missed,
        ". If that is intended, ignore this warning. ",
        "Otherwise write the offset with the treatment ",
        write(labels),
        "."
      )
      class <- c("bartCauseHeldOffsetWarning", "bartCauseWarning")
      warning(warningCondition(message, class = class))
    }
  }
  held <- names(offsets)[vapply(offsets, byTreatment, NA)]
  warnOf(
    held,
    "one number for all treated rows and another for all untreated rows",
    "the difference"
  )
  warnOf(
    setdiff(made, held),
    "taken from something made with the treatment, such as a data frame or a fitted model",
    "what the treatment adds to the offset"
  )
}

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

## An offset that reads the treatment differs between a row's two outcomes, and
## is read at each by setting the treatment's column: stops where it cannot be.
## One that a user wrote with the treatment, but that reaches the fit as values,
## would be the same at both, and the effect off by all it adds. 'expr' is what
## the fit reads and 'written' the call as matched and its frame; 'part' is the
## part of a hurdle fit it is for, and 'unread' the names its evaluation did not
## read, 'added' the columns that are not the caller's. Returns whether it is taken from something made with the treatment.
checkOffsetOfTreatment <- function(
  expr,
  label,
  treatment,
  data,
  recoded,
  written,
  byArgument,
  part = NULL,
  unread = character(),
  added = character()
) {
  columns <- intersect(all.vars(treatment), names(data))
  readsTreatment <- containsTerm(expr, treatment) ||
    any(columns %in% variablesRead(expr))
  canBeRead <- !recoded && is.symbol(treatment) && is.data.frame(data)
  values <- offsetInValues(
    written,
    setdiff(names(data), added),
    byArgument,
    part,
    is.language(expr),
    readsTreatment,
    unread
  )
  ## a treatment coded from a factor is not the values its name has elsewhere
  inValues <- nameTheTreatment(
    values,
    written$call[["treatment"]],
    written$env,
    data,
    known = !recoded
  )
  isGiven <- inValues == "given"
  if (isGiven && (!byArgument || (canBeRead && length(columns) > 0L))) {
    stop(
      label,
      " uses the treatment, so its value is needed at both treatments; ",
      if (byArgument) {
        "write it in the call to 'bartc' itself"
      } else if (is.null(part)) {
        "give it as 'offset.rsp' instead"
      } else {
        "write args.rsp = list(offset = list( )) in the call to 'bartc' itself"
      },
      call. = FALSE
    )
  }
  if (isGiven || (readsTreatment && !canBeRead)) {
    refuseOffsetOfTreatment(
      "a 0/1 or logical column of the data frame given as 'data'",
      label
    )
  }
  inValues == "made"
}

## The expressions given for bartc's outcome offset that reach the fit as values:
## written in what a function was given for its argument or its '...', or in an
## args list that is not a list( ) call. A variable holding values is a plain
## vector, whatever they were made from. 'columns' are those of 'data',
## 'language' whether the fit reads an expression, and 'readsTreatment' whether
## it finds the treatment in that, whose own name is read at both of its values.
## 'unread' are the names that evaluating the offset did not read.
offsetInValues <- function(
  written,
  columns,
  byArgument,
  part,
  language,
  readsTreatment,
  unread
) {
  env <- written$env
  if (byArgument) {
    expr <- written$call[["offset.rsp"]]
    inCall <- TRUE
  } else {
    expr <- written$call[["args.rsp"]]
    path <- c("offset", part)
    inCall <- isListCall(expr)
    while (inCall && length(path) > 0L) {
      expr <- expr[[path[1L]]]
      path <- path[-1L]
      inCall <- length(path) == 0L || isListCall(expr)
    }
  }
  if (inCall) {
    ## the first is the expression the fit reads, which '...' names by ..1
    read <- if (!readsTreatment) {
      0L
    } else if (byArgument && isDotsElement(expr)) {
      2L
    } else {
      1L
    }
    given <- expressionsGiven(
      expr,
      env,
      c(columns, if (readsTreatment) all.vars(written$call[["treatment"]])),
      unread = unread
    )
    given[seq_along(given) > read]
  } else if (language) {
    list()
  } else {
    valuesGiven(expr, env, path)
  }
}

## How 'given', expressions as expressionsGiven lists them, have the treatment in
## them, which the call to bartc or bcf writes as 'treatment' and a function may
## have been given in turn: "given" where one is written with it, "made" where
## only what made a data frame or a fitted model is, and "none". A name is the
## treatment only where it has the treatment's values or codes them otherwise,
## since another function's z may be anything; one whose value cannot be read is
## taken for it.
##
## What a data frame or a model was made from is not always what the offset takes
## from it, and the values do not say. It is "none" where a column of the data
## frame is the treatment, which the offset can have left there, or where the
## model's formula and data are without it. R does not say whether an argument has been
## evaluated, so one that the offset did not need is evaluated here to see what
## it is: only where the answer hangs on it, once, with the random numbers left
## as they were, and an error says that the offset did not read it.
##
## The fit has evaluated the treatment, and 'known' says that 'data' holds it as
## it was given.
nameTheTreatment <- function(given, treatment, env, data, known = TRUE) {
  columns <- names(data)
  column <- function(name) if (known) list(data[[name]])
  ## the treatment as each function handed it on, the user's own last
  treatments <- list(list(expr = treatment, env = env))
  repeat {
    last <- treatments[[length(treatments)]]
    onward <- if (is.symbol(last$expr)) {
      argumentGiven(as.character(last$expr), last$env)
    }
    if (is.null(onward) || identical(onward, last)) {
      break
    }
    treatments[[length(treatments) + 1L]] <- onward
  }
  ## a name's value; an element of '...' is read as what it was given
  valueOf <- function(name, env, columns) {
    while (isDotsElement(as.name(name))) {
      onward <- argumentGiven(name, env)
      if (is.null(onward) || !is.symbol(onward$expr)) {
        return(NULL)
      }
      name <- as.character(onward$expr)
      env <- onward$env
    }
    if (name %in% columns) column(name) else valueAt(name, env)
  }
  value <- if (is.symbol(treatment)) {
    valueOf(as.character(treatment), env, columns)
  }
  hasTreatment <- function(given) {
    if (!is.language(given$expr)) {
      return(FALSE)
    }
    names <- setdiff(variablesRead(given$expr), given$unread)
    here <- function(name) {
      valueOf(name, given$env, intersect(columns, given$columns))
    }
    isColumn <- function(name) sameValues(here(name), column(name))
    isTreatment <- function(treatment) {
      ## a function's own name for the treatment means it there alone
      if (!identical(treatment, last) && !identical(treatment$env, given$env)) {
        return(FALSE)
      }
      if (is.symbol(treatment$expr)) {
        name <- as.character(treatment$expr)
        return(name %in% names && sameValues(here(name), value))
      }
      isVariable <- function(name) {
        sameValues(here(name), valueOf(name, treatment$env, columns))
      }
      is.call(treatment$expr) &&
        containsTerm(given$expr, treatment$expr) &&
        all(vapply(variablesRead(treatment$expr), isVariable, NA))
    }
    used <- intersect(names, intersect(all.vars(last$expr), columns))
    any(vapply(used, isColumn, NA)) || any(vapply(treatments, isTreatment, NA))
  }
  ## what an argument is that the treatment was found on the way through
  looked <- list()
  look <- function(argument) {
    for (one in looked) {
      if (identical(one$argument, argument)) {
        return(one$has)
      }
    }
    has <- withSeedKept({
      read <- tryCatch(
        list(eval(as.name(argument$name), argument$env)),
        error = function(e) NULL
      )
      if (is.null(read)) "none" else howMade(read[[1L]])
    })
    looked[[length(looked) + 1L]] <<- list(argument = argument, has = has)
    has
  }
  howMade <- function(value) {
    if (!is.object(value) || is.atomic(value)) {
      return("given")
    }
    itself <- list(eval(treatment, data, env))
    names <- all.vars(last$expr)
    variables <- c(list(itself), lapply(names, valueOf, last$env, columns))
    ## a column of the treatment's name can have other rows; one of another name
    ## that is numbers and codes the treatment otherwise can be an offset of it
    isTreatment <- function(column, name) {
      any(vapply(variables, identicalValues, NA, list(column))) ||
        if (name %in% names) {
          length(unique(column)) <= 2L
        } else {
          !is.numeric(column) && recodes(list(column), itself)
        }
    }
    frame <- if (is.data.frame(value)) {
      value
    } else {
      tryCatch(
        suppressWarnings(stats::model.frame(value)),
        error = function(e) NULL
      )
    }
    holdsTreatment <- any(unlist(Map(isTreatment, frame, names(frame))))
    apart <- if (is.data.frame(value)) {
      holdsTreatment
    } else {
      ## one without a formula does not say what it was made from
      equation <- tryCatch(stats::formula(value), error = function(e) NULL)
      written <- unlist(lapply(treatments, function(one) all.vars(one$expr)))
      is.language(equation) &&
        !holdsTreatment &&
        !any(c(written, ".") %in% all.vars(equation))
    }
    if (apart) "none" else "made"
  }
  result <- "none"
  for (one in given) {
    if (!hasTreatment(one)) {
      next
    }
    has <- "given"
    for (argument in one$through) {
      has <- c(has, look(argument))
      if ("none" %in% has) {
        break
      }
    }
    if (all(has == "given")) {
      return("given")
    }
    if ("none" %not_in% has) {
      result <- "made"
    }
  }
  result
}

## Whether two values, each in a list, or NULL where it is not known, may be the
## same variable's, or one's of two values be the other's coded otherwise
sameValues <- function(x, y) {
  is.null(x) || is.null(y) || identicalValues(x, y) || recodes(x, y)
}

## Whether 'x' has one value wherever 'y' has the first of its two, and another
## wherever it has the second, each in a list
recodes <- function(x, y) {
  x <- x[[1L]]
  y <- y[[1L]]
  if (!is.atomic(x) || !is.atomic(y) || length(x) != length(y)) {
    return(FALSE)
  }
  pairs <- unique(data.frame(x = as.vector(x), y = as.vector(y))[!is.na(y), ])
  nrow(pairs) == 2L && !anyDuplicated(pairs$x) && !anyDuplicated(pairs$y)
}

## Whether two values, each in a list, are the same: 0/1 can be integer, double
## or logical. One that is not known, NULL, is no other's.
identicalValues <- function(x, y) {
  plain <- function(value) {
    value <- value[[1L]]
    if (is.numeric(value) || is.logical(value)) {
      as.double(value)
    } else {
      as.vector(value)
    }
  }
  !is.null(x) && !is.null(y) && identical(plain(x), plain(y))
}

## The variables an expression reads: neither the z of d$z, nor the name of a
## function called, nor the arguments of a function written out in it
variablesRead <- function(expr) {
  if (is.symbol(expr)) {
    return(all.vars(expr))
  }
  if (!is.call(expr)) {
    return(character())
  }
  head <- if (is.symbol(expr[[1L]])) as.character(expr[[1L]]) else ""
  if (head %in% c("::", ":::")) {
    return(character())
  }
  parts <- switch(
    head,
    "$" = ,
    "@" = list(expr[[2L]]),
    "function" = c(as.list(expr[[2L]]), expr[[3L]]),
    as.list(expr)[if (nzchar(head)) -1L else TRUE]
  )
  read <- unique(as.character(unlist(lapply(parts, variablesRead))))
  if (head == "function") setdiff(read, names(expr[[2L]])) else read
}

## 'expr', written in the frame 'env', and the expressions given for the
## arguments of functions that it names, and those that they name, each with its
## frame. The names in 'columns' are read from 'data'. One of 'unread', the names
## in 'expr' that its evaluation left unread, is not followed. 'through' are the
## arguments that calls on the way to an expression name, each with its frame; one
## that an argument alone hands on has the value of what it is given to.
expressionsGiven <- function(
  expr,
  env,
  columns = character(),
  unread = character(),
  through = list(),
  depth = 0L
) {
  found <- list(list(
    expr = expr,
    env = env,
    columns = columns,
    unread = unread,
    through = through
  ))
  ## a default that names itself would be followed without end
  if (!is.language(expr) || depth > 10L) {
    return(found)
  }
  for (name in setdiff(variablesRead(expr), c(columns, unread))) {
    given <- argumentGiven(name, env)
    if (is.null(given)) {
      next
    }
    ## a function's '...' is read as if written in its call to bartc
    given <- expressionsGiven(
      given$expr,
      given$env,
      if (isDotsElement(as.name(name))) columns else character(),
      through = c(
        through,
        if (!is.symbol(expr)) list(list(name = name, env = env))
      ),
      depth = depth + 1L
    )
    found <- c(found, given)
  }
  found
}

## The value of 'name' as read from the frame 'env', in a list, or NULL where it
## cannot be read; R's random numbers are left as they were
valueAt <- function(name, env) {
  withSeedKept(tryCatch(
    list(get(name, envir = env)),
    error = function(e) NULL
  ))
}

## Records which arguments of the function with the frame 'frame' are read as
## 'exprs' are evaluated in 'env', by names bound in 'into', a frame whose
## parent leads to 'env'. Returns that frame and functions that give the names
## left unread, once the expressions are evaluated, and that remove the bindings.
recordingReads <- function(
  exprs,
  env,
  frame,
  into = new.env(parent = env)
) {
  seen <- character()
  read <- function(name) {
    seen <<- c(seen, name)
    get(name, envir = env)
  }
  recorded <- Filter(
    function(name) {
      !isDotsElement(as.name(name)) &&
        !exists(name, envir = into, inherits = FALSE) &&
        !is.null(argumentGiven(name, frame))
    },
    unique(unlist(lapply(exprs, all.vars)))
  )
  for (name in recorded) {
    bindLazily(name, read, name, into)
  }
  list(
    env = into,
    unread = function() setdiff(recorded, seen),
    unbind = function() rm(list = recorded, envir = into)
  )
}

## The expressions that made the element 'path' of the list that 'expr'
## evaluates to, where they are written with its names, each a step further in;
## else all of 'expr', or none without 'others'. None where it is a variable.
valuesGiven <- function(expr, env, path, others = TRUE) {
  if (length(path) == 0L) {
    return(expressionsGiven(expr, env))
  }
  if (is.symbol(expr)) {
    given <- argumentGiven(as.character(expr), env)
    if (is.null(given) || identical(given, list(expr = expr, env = env))) {
      return(list())
    }
    return(valuesGiven(given$expr, given$env, path, others))
  }
  elements <- argumentsNamed(expr, path[1L])
  if (length(elements) == 0L) {
    return(if (others) expressionsGiven(expr, env) else list())
  }
  found <- lapply(elements, valuesGiven, env, path[-1L], others)
  unlist(found, recursive = FALSE)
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
  exprs <- lapply(
    valuesGiven(written$call[[listName]], env, "offset", others = FALSE),
    `[[`,
    "expr"
  )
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
## response at the one they got. They are the same rows as the fit's, so each has its own offset, a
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

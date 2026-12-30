coerceOrError <- function(x, type) {
  mc <- match.call()

  if (is.null(x)) {
    stop("'", mc[[2L]], "' cannot be NULL")
  }

  func <- switch(
    type,
    logical = as.logical,
    integer = as.integer,
    numeric = as.numeric
  )
  result <- tryCatch(func(x), warning = function(e) e)
  if (inherits(result, "warning")) {
    stop("'", mc[[2L]], "' must be coercible to type: ", type)
  }

  result
}

"%not_in%" <- function(x, table) match(x, table, nomatch = 0L) <= 0L

evalx.recurse <- function(x, e) {
  if (length(e) == 0L || typeof(e) == "symbol") {
    return(e)
  }

  for (i in seq_along(e)) {
    if (!is.language(e[[i]])) {
      next
    }

    e[[i]] <- if (e[[i]] == "x") {
      # prematurely evaluate recursive calls to evalx
      if (
        is.language(x) &&
          !is.symbol(x) &&
          length(x) > 0L &&
          x[[1L]] == quote(evalx)
      ) {
        eval(x, parent.frame())
      } else {
        x
      }
    } else {
      evalx.recurse(x, e[[i]])
    }
  }

  e
}

# evaluates the expression 'e' by after first replacing all instances of 'x' with the expression x
# if force is TRUE, x will be evaluated and not passed on as an expression. This is useful when
# x itself evaluates to the expession desired
#
# for example:
# complicated_x <- quote(big_variable_name[big_variable_name > 0])
# evalx(complicated_x, x <- x + 5, forceX = TRUE)

# resolves to:
# big_variable_name[big_variable_name > 0] <-
#    big_variable_name[big_variable_name > 0] + 5
#
# in contrast to:
evalx <- function(x, e, forceX = FALSE) {
  mc <- match.call()
  callingEnv <- parent.frame()

  if (!forceX) {
    e <- evalx.recurse(mc$x, mc$e)
    eval(e, callingEnv)
  } else {
    x <- force(x)
    e <- evalx.recurse(x, mc$e)
    eval(e, callingEnv)
  }
}

"%as_x_in%" <- function(a, expr) {
  mc <- match.call()
  calling_env <- parent.frame()

  expr <- evalx.recurse(mc$a, mc$expr)
  eval(expr, calling_env)
}


ifelse_3 <- function(a, b, c, d, e) {
  mc <- match.call()
  env <- parent.frame()
  if (eval(mc[["a"]], env)) {
    c
  } else if (eval(mc[["b"]], env)) {
    d
  } else {
    e
  }
}

ifelse_n <- function(n, ...) {
  mc <- match.call()
  env <- parent.frame()

  for (i in seq_len(n - 1L)) {
    if (eval(mc[[i + 2L]], env)) return(eval(mc[[n + 1L + i]], env))
  }
  eval(mc[[2L * n - 1L]], env)
}

## Whether an expression is ..1, ..2 and so on, an element of a function's '...'
isDotsElement <- function(expr) {
  is.symbol(expr) && grepl("^\\.\\.[1-9][0-9]*$", as.character(expr))
}

## A call matched inside a function that forwards its '...' names those
## arguments ..1, ..2, and so on, which read only through that function's dots:
## the columns of 'data' are not found by them, nor the treatment that an offset
## is written with. Each becomes the expression it was written as, in which
## these stay and all else is a generated name, bound to be read where it was
## written when it is needed: the largest parts that read no column, but one name
## at a time in an equation, whose terms the fits read, and in an entry of a
## list( ) that is not read with the data, which can be in the fits' own words.
## Where a 'formula' is given, all that the function wrote itself is treated so
## too, and what is of the same function as the formula is read in the
## environment of that, as in lm.
## Returns the call and the environment to read it in, the expressions as
## 'written', which the stored call keeps, and those that the 'generated' names
## stand for.
resolveForwardedDots <- function(
  call,
  env,
  data = eval(call[["data"]], env),
  formula = NULL
) {
  equations <- c("confounders", "parametric")
  readWithData <- c(
    equations,
    "response",
    "treatment",
    "group.by",
    "subset",
    "weights",
    "weights.rsp",
    "offset.rsp",
    "offset.trt",
    "offset",
    "p.score"
  )
  ## one left empty is not given
  given <- lapply(as.list(call), forwardedExpression, env)
  isGiven <- !vapply(given, identical, NA, quote(expr = ))
  call <- call[isGiven]
  given <- given[isGiven]
  isDots <- vapply(as.list(call), isDotsElement, NA)
  written <- given[nzchar(names(call))]
  ## without data an argument is evaluated in 'env', and more than once
  isAssigning <- names(call) %in%
    readWithData &
    vapply(given, function(expr) length(namesAssigned(expr)) > 0L, NA)
  if (!is.list(data)) {
    call[isAssigning & !isDots] <- lapply(
      given[isAssigning & !isDots],
      function(expr) call("with", quote(list()), expr)
    )
  }
  isRead <- isDots &
    names(call) %in% c("data", "formula", "args.rsp", "args.trt") |
    (isDots | !is.null(formula) | isBaseFrame(env)) &
      names(call) %in% readWithData
  if (!any(isRead)) {
    return(list(call = call, env = env, written = written))
  }

  columns <- if (is.list(data)) names(data)
  named <- call
  named[isAssigning] <- given[isAssigning]
  taken <- c(columns, namesRead(named, env))
  writers <- Map(forwardingWriter, as.list(call), list(env), given)
  bound <- new.env(parent = env)
  if (!is.null(formula)) {
    parent.env(bound) <- environment(formula)
    isBeside <- names(call) %in%
      readWithData &
      vapply(writers, identical, NA, writers$formula) &
      !vapply(writers, identical, NA, unknownWriter())
    writers[isBeside] <- list(environment(formula))
    isDots <- isDots & !isBeside
  }
  ## a name for 'expr' as written in 'from', or, where it is a whole argument,
  ## for its 'promise'; what it stands for is kept beside it (columnsMadeOf)
  bind <- function(expr, argument, mode, from, promise = NULL) {
    isLost <- identical(from, unknownWriter()) && length(all.vars(expr)) > 0L
    if (is.null(promise) && isLost) {
      text <- "the variables of '%s' in '%s' cannot be found through this call; put them in 'data'"
      stop(sprintf(text, deparse1(expr), argument), call. = FALSE)
    }
    isName <- is.symbol(expr) && !isDotsElement(expr)
    name <- if (isName) as.character(expr) else paste0(".", argument)
    ## another variable or function of its name, around the call, is not hidden
    around <- parent.env(bound)
    isHiding <- function(name) {
      exists(name, around) &&
        !identical(holderOf(name, around), holderOf(name, from))
    }
    while (name %in% c(taken, ls(bound, all.names = TRUE)) || isHiding(name)) {
      name <- paste0(name, ".")
    }
    value <- function() {
      if (!is.null(promise)) {
        eval(promise, env)
      } else if (mode == "any") {
        eval(expr, from)
      } else {
        get(expr, from, mode = mode)
      }
    }
    makeActiveBinding(name, value, bound)
    bound[["generated names"]][[name]] <- list(expr = expr, from = from)
    as.symbol(name)
  }
  ## 'expr' as the 'argument' it is of, or is the entry for in the list
  ## 'label'; 'promise' is that of the whole, which is evaluated once
  readFrom <- function(expr, writer, argument, label, promise = NULL) {
    isEquation <- argument %in% equations && is.list(data)
    byName <- isEquation || argument %not_in% c(readWithData, "data", "formula")
    own <- c(if (argument %in% readWithData) columns, if (isEquation) ".")
    treatment <- if (
      argument != "treatment" && identical(writer, writers$treatment)
    ) {
      given$treatment
    }
    whole <- expr
    if (isBaseFrame(writer)) {
      ## the X[[i]] of lapply is what lapply was given, and reads no column; an
      ## equation among those was written where lapply was called
      equation <- if (isEquation) equationAhead(expr, NULL, writer) else expr
      if (identical(equation, expr)) {
        own <- character()
      } else {
        expr <- equation
        while (isBaseFrame(writer)) {
          writer <- callerOf(writer)
        }
      }
    } else if (isEquation) {
      expr <- equationAhead(expr, data, writer)
    }
    ## the terms of an equation are read where it was written (readEquation)
    isValue <- length(own) == 0L || identical(writer, unknownWriter())
    if (isEquation && is.language(expr) && !isValue) {
      if (is.null(environment(expr))) {
        isFormula <- is.call(expr) && identical(expr[[1L]], quote(`~`))
        expr <- stats::as.formula(if (isFormula) expr else call("~", expr))
        environment(expr) <- writer
      }
      return(expr)
    }
    ## what with(rates, o) names is an element of 'rates' before it is a variable
    namesOf <- function(e) {
      names(withSeedKept(evalAhead(e, as.list(data), writer)))
    }
    ## what assigns stays whole, and has the values that its names had there
    assigned <- if (argument %in% readWithData && !isEquation) {
      unique(namesAssigned(expr))
    }
    if (length(assigned) > 0L) {
      promise <- NULL
      ## one that is assigned first starts from no value, and an argument that was
      ## not given is there and has none
      first <- namesReadFirst(expr)
      isThere <- vapply(
        assigned,
        function(name) {
          name %in%
            first &&
            !is.null(tryCatch(get0(name, writer), error = function(e) NULL))
        },
        NA
      )
      own <- c(own, assigned)
    }
    names <- list()
    expr <- mapTerms(
      expr,
      function(e, hidden, mode) {
        if (!is.language(e) || is.call(e) && byName && !readsDots(e)) {
          return(NULL)
        }
        if (mode == "any") {
          reads <- all.vars(e)
          if (
            is.language(treatment) &&
              isSameTerm(e, treatment) &&
              !any(reads %in% hidden)
          ) {
            return(call[["treatment"]])
          }
          if (any(reads %in% c(own, hidden)) || readsTerm(e, treatment)) {
            return(NULL)
          }
        }
        if (
          is.symbol(e) &&
            (byName || mode == "function") &&
            isShared(e, writer, env, mode)
        ) {
          return(NULL)
        }
        if (!is.null(promise) && identical(e, whole)) {
          return(bind(e, label, mode, writer, promise))
        }
        key <- paste(mode, deparse1(e))
        if (is.null(names[[key]])) {
          names[[key]] <<- bind(e, label, mode, writer)
        }
        names[[key]]
      },
      namesOf = namesOf
    )
    if (length(assigned) > 0L) {
      start <- setdiff(assigned[isThere], columns)
      start <- lapply(structure(start, names = start), function(name) {
        bind(as.name(name), label, "any", writer)
      })
      expr <- call("with", as.call(c(quote(list), start)), expr)
    }
    if (argument %not_in% readWithData || !is.list(data)) {
      return(expr)
    }
    valueFrom(whole, expr, writer, label, treatment)
  }
  ## 'read', that a function's argument 'expr' became, or, where its values are
  ## not those of 'expr' evaluated where it was written, a name for those: a
  ## function as rates %$% v finds an element by a name that is a variable's too
  valueFrom <- function(expr, read, writer, label, treatment) {
    if (!is.call(expr) || !is.call(read) || identical(expr, read)) {
      return(read)
    }
    at <- function(e, env) {
      withSeedKept(tryCatch(
        suppressWarnings(eval(e, data, env)),
        error = function(e) NULL
      ))
    }
    value <- at(expr, writer)
    if (!is.atomic(value) || is.null(value)) {
      return(read)
    }
    if (haveSameValues(value, at(read, bound))) {
      return(read)
    }
    if (is.language(treatment) && readsTerm(expr, treatment)) {
      refuseTreatmentWithElements(deparse1(expr))
    }
    bind(expr, label, "any", writer, value)
  }

  words <- c(columns, names(dbarts::dbartsPriors), names(dbarts::dbartsForests))
  ## the treatment goes first, which an offset can be written with
  positions <- which(isRead)
  for (i in positions[order(names(call)[positions] != "treatment")]) {
    argument <- names(call)[i]
    expr <- given[[i]]
    if (argument %not_in% c("args.rsp", "args.trt")) {
      promise <- if (isDots[i]) call[[i]]
      expr <- readFrom(expr, writers[[i]], argument, argument, promise)
      call[i] <- list(expr)
    } else if (
      isListCall(expr) &&
        (any(all.names(expr) %in% words) ||
          length(namesAssigned(expr)) > 0L ||
          is.list(data) && any(names(expr) %in% equations) ||
          readsTerm(expr, given$treatment))
    ) {
      ## any other is its value, wherever it is read
      for (j in seq_along(expr)[-1L]) {
        entry <- c(names(expr)[j], "")[1L]
        expr[j] <- list(readFrom(expr[[j]], writers[[i]], entry, argument))
      }
      call[[i]] <- expr
    }
  }
  generated <- lapply(bound[["generated names"]], `[[`, "expr")
  list(call = call, env = bound, written = written, generated = generated)
}

## The environment that 'name' is found in from 'env'
holderOf <- function(name, env) {
  while (!identical(env, emptyenv()) && !exists(name, env, inherits = FALSE)) {
    env <- parent.env(env)
  }
  env
}

## Whether a call reads the dots of the function it was written in, by itself
readsDots <- function(call) {
  any(vapply(as.list(call), identical, NA, quote(...))) ||
    is.symbol(call[[1L]]) &&
      as.character(call[[1L]]) %in% c("...elt", "...length", "...names")
}

## Whether 'name' is one function as read from either environment, or is found
## from neither, as a word of the fits' own is
isShared <- function(name, env, other, mode) {
  absent <- function() NULL
  read <- function(from) {
    get0(as.character(name), from, mode = mode, ifnotfound = absent)
  }
  tryCatch(
    {
      value <- read(env)
      is.function(value) && identical(value, read(other))
    },
    error = function(e) FALSE
  )
}

## a fit's own stored call, with the names generated for reading it put back
restoreGeneratedNames <- function(fit, generated) {
  if (length(generated) == 0L || is.null(fit)) {
    return(fit)
  }
  if (isS4(fit) && .hasSlot(fit, "call") && is.call(fit@call)) {
    fit@call <- do.call(substitute, list(fit@call, generated))
  } else if (is.list(fit) && is.call(fit[["call"]])) {
    fit[["call"]] <- do.call(substitute, list(fit[["call"]], generated))
  }
  fit
}

## The environment that 'expr' was written in, an argument of a call made in
## 'env': that, or, for an element of the '...' of the function there, the one
## that the call of this function was made in, and so on outward. It is unknown
## where one of the functions has returned, and where the call on record is not
## the one that was made, as for Recall, which 'given', the true expression, tells.
forwardingWriter <- function(expr, env, given) {
  if (!isDotsElement(expr)) {
    ## 'given' has not the source references that a session keeps with a { }. What
    ## NextMethod records is no call, and has another writer.
    if (is.call(expr)) {
      expr <- do.call(substitute, list(expr, list()))
    }
    isMade <- identical(expr, given) || isDotsElement(given)
    return(if (isMade) env else unknownWriter())
  }
  while (!exists("...", env, inherits = FALSE)) {
    env <- parent.env(env)
  }
  frames <- sys.frames()
  at <- match(TRUE, vapply(frames, identical, NA, env))
  if (is.na(at)) {
    return(unknownWriter())
  }
  ## Recall calls the function by a call that does not have its arguments, which
  ## are in the call of Recall itself
  isRecalled <- at > 1L && identical(sys.function(at - 1L), Recall)
  made <- if (isRecalled) at - 1L else at
  from <- callerOf(frames[[made]])
  call <- match.call(sys.function(at), sys.call(made), FALSE, from)
  index <- as.integer(substring(as.character(expr), 3L))
  forwardingWriter(call[["..."]][[index]], from, given)
}

## The environment that the running function whose frame is 'env' was called from
callerOf <- function(env) {
  frames <- sys.frames()
  at <- match(TRUE, vapply(frames, identical, NA, env))
  parent <- sys.parents()[at]
  if (parent %in% seq_len(at - 1L)) {
    return(frames[[parent]])
  }
  ## the workspace, or an environment that is no running function's
  outward <- lapply(seq_along(frames), function(n) {
    do.call(parent.frame, list(n), envir = env)
  })
  isRunning <- function(e) any(vapply(frames, identical, NA, e))
  c(Filter(Negate(isRunning), outward), globalenv())[[1L]]
}

## Whether 'env' is the frame of a function of base R that is running, as lapply,
## whose variables no user wrote
isBaseFrame <- function(env) {
  isEnclosed <- !identical(env, emptyenv()) &&
    identical(parent.env(env), .BaseNamespaceEnv)
  isEnclosed && any(vapply(sys.frames(), identical, NA, env))
}

## In place of an environment that is not known: the packages' functions alone
unknownWriter <- function() parent.env(globalenv())

redirectCall <- function(call, fn, ...) {
  matchedCall <- match.call()
  extraArgs <- if (length(matchedCall) > 3L) {
    as.character(matchedCall[-c(1L, 2L, 3L)])
  } else {
    character()
  }

  originalFn <- eval(call[[1L]])
  call[[1L]] <- if (is.function(fn)) matchedCall[[3L]] else fn
  if (length(extraArgs) == 0L) {
    fn <- if (is.function(fn)) fn else eval(fn)

    argsToKeep <- names(call)[-1L] %in% names(formals(fn))
    if (
      any(names(formals(originalFn)) == "...") &&
        any(names(formals(fn)) == "...")
    ) {
      argsToKeep <- argsToKeep |
        names(call)[-1L] %not_in% names(formals(originalFn))
    }

    call <- call[c(TRUE, argsToKeep)]
  } else {
    matchIndices <- match(extraArgs, names(call), nomatch = 0L)

    call <- call[c(1L, matchIndices)]
  }

  call
}

addCallDefaults <- function(call, fn) {
  possibleArgs <- names(formals(eval(call[[1L]])))
  evalx(possibleArgs, if (any(x == "...")) x <- x[x != "..."])

  currentArgs <- names(call)[-1L]
  fnFormals <- formals(fn)

  ## prune down to just those with defaults
  fnFormals <- fnFormals[sapply(fnFormals, function(x) !is.symbol(x))]

  formalsToAdd <- names(fnFormals) %in%
    possibleArgs &
    names(fnFormals) %not_in% currentArgs
  if (any(formalsToAdd)) {
    fnFormals <- fnFormals[formalsToAdd]
    for (i in seq_along(fnFormals)) {
      if (!is.null(fnFormals[[i]])) {
        call[[names(fnFormals)[i]]] <- fnFormals[[i]]
      }
    }
  }

  call
}

addCallArgument <- function(call, position, argument) {
  if (is.character(position)) {
    name <- position
    position <- length(call) + 1L
  } else {
    position <- as.integer(position) + 1L
    if (position <= length(call)) {
      for (i in seq.int(length(call), position)) {
        call[[i + 1L]] <- call[[i]]
        names(call)[i + 1L] <- names(call)[i]
      }
    }
    name <- ""
  }
  call[[position]] <- argument
  names(call)[position] <- name
  call
}

addCallArguments <- function(call, args, replace = TRUE) {
  fnFormals <- formals(eval(call[[1L]]))

  oldArgs <- names(args) != "" & names(args) %in% names(call)
  if (replace == TRUE && any(oldArgs)) {
    call[names(call) != "" & names(call) %in% names(args)] <- args[oldArgs]
  }
  args <- args[!oldArgs]

  if (inherits(args, "call")) {
    args <- args[-1L]
  }

  for (i in seq_along(args)) {
    if (
      !is.null(names(args)) &&
        names(args)[i] != "" &&
        names(args)[i] %not_in% names(fnFormals)
    ) {
      next
    }

    ## a written NULL is an argument: [[<- with NULL would delete, and the name
    ## below would land on the argument before it
    call[length(call) + 1L] <- list(args[[i]])
    if (!is.null(names(args)) && names(args)[i] != "") {
      names(call)[length(call)] <- names(args)[i]
    }
  }
  call
}

pruneCallArguments <- function(call, ignoreDots = FALSE) {
  fnFormals <- formals(eval(call[[1L]]))
  if (!ignoreDots && any(names(fnFormals) == "...")) {
    return(call)
  }

  for (i in seq.int(length(call), 2L)) {
    if (names(call)[i] == "") {
      next
    }
    if (names(call)[i] %not_in% names(fnFormals)) {
      if (i < length(call)) {
        for (j in seq.int(i, length(call))) {
          call[[j]] <- call[[j + 1]]
          names(call)[j] <- names(call)[j + 1]
        }
      }
      names(call)[length(call)] <- ""
      call[[length(call)]] <- NULL
    }
  }

  call
}

subTermInLanguage <- function(lang, oldTerm, newTerm) {
  if (length(lang) == 1L && is.symbol(lang)) {
    return(if (lang == oldTerm) newTerm else lang)
  }

  for (i in seq_along(lang)) {
    if (is.symbol(lang[[i]])) {
      if (lang[[i]] == oldTerm) lang[[i]] <- newTerm
    } else if (is.language(lang[[i]])) {
      lang[[i]] <- subTermInLanguage(lang[[i]], oldTerm, newTerm)
    }
  }
  lang
}

setDefaultsFromFormals <- function(call, formals, ...) {
  argsToReplace <- list(...)
  matchIndices <- match(argsToReplace, names(call), nomatch = 0L)
  missingFormals <- match(argsToReplace[matchIndices == 0L], names(formals))

  if (length(missingFormals) == 0L) {
    return(call)
  }

  call[seq.int(length(missingFormals)) + length(call)] <- formals[
    missingFormals
  ]
  call
}

is.formula <- function(x) is.language(x) && x[[1L]] == "~"

## from lme4
namedList <- function(...) {
  result <- list(...)
  substituteNames <- sapply(substitute(list(...)), deparse)[-1L]
  if (is.null(resultNames <- names(result))) {
    resultNames <- substituteNames
  }
  if (any(noNames <- resultNames == "")) {
    resultNames[noNames] <- substituteNames[noNames]
  }
  setNames(result, resultNames)
}

## A function that dbarts keeps for its own packages and does not export. It is
## looked up at each call, so that no copy of it is kept in this package.
dbartsInternal <- function(name) {
  get(name, envir = asNamespace("dbarts"), mode = "function")
}

## use this to produce calls of the form
##  dbarts:::functionName
## so that we can evaluate non-exported functions in
## the user's environment
quoteInNamespace <- function(name, character.only = FALSE) {
  result <- quote(a + b)
  result[[1L]] <- as.symbol(":::")
  result[[2L]] <- as.symbol("bartCause")

  result[[3L]] <- if (character.only) name else match.call()[[2]]
  result
}

## silly function to handle subsetting when there are (possibly) multiple
## chains - goes through the parse tree and adds the correct number of commas
addDimsToSubset <- function(e) {
  subDims <- function(e, env) {
    if (is.call(e) && e[[1L]] == "[") {
      temp <- quote(dim(a))
      temp[[2L]] <- e[[2L]]

      dims <- eval(temp, env)
      if (is.null(dims)) {
        return(e)
      }

      temp <- if (length(dims) > 2L) quote(a[b, , ]) else quote(a[b, ])

      temp[[2L]] <- e[[2L]]
      temp[[3L]] <- e[[3L]]
      if (any(names(e) %in% "drop")) {
        temp[["drop"]] <- e[["drop"]]
      }
      return(temp)
    }

    if (!is.symbol(e)) {
      for (i in seq_along(e)) {
        e[[i]] <- subDims(e[[i]], env)
      }
    }

    e
  }

  e <- match.call()$e
  env <- parent.frame()

  tryResult <- tryCatch(
    result <- eval(subDims(e, env), env),
    error = function(e) e
  )
  if (inherits(tryResult, "error")) {
    stop(tryResult)
  }
  result
}

## The draws 'x' at 'rows', which are the last margin of draws, and the only one
## of a vector
onRows <- function(x, rows) {
  if (is.null(dim(x))) {
    x[rows]
  } else if (length(dim(x)) > 2L) {
    x[,, rows, drop = FALSE]
  } else {
    x[, rows, drop = FALSE]
  }
}

## dbarts >= 1.0-0 keeps a leading n.chains margin from extract()/predict()
## even when n.chains == 1 (chain x samples for a scalar draw, chain x
## samples x obs for a per-observation one); older dbarts dropped that
## margin, so a one-chain result had one fewer dimension. n.chains and the
## rank a one-chain result had before 1.0-0 (oldRank; 0 for a plain vector)
## are both known at the call site, so the now-present margin is detected
## from rank alone and dropped, leaving bartCause's stored fields at their
## pre-1.0-0 shape. The readers add the margin back on the way out
## (addSingleChainDim).
dropSingleChainDim <- function(x, n.chains, oldRank) {
  if (n.chains != 1L || length(dim(x)) != oldRank + 1L) {
    return(x)
  }

  dn <- dimnames(x)
  d <- dim(x)[-1L]

  if (oldRank == 0L) {
    x <- as.vector(x)
    if (!is.null(dn) && !is.null(dn[[2L]])) {
      names(x) <- dn[[2L]]
    }
    return(x)
  }

  dim(x) <- d
  if (!is.null(dn)) {
    dimnames(x) <- dn[-1L]
  }
  x
}

## The inverse of dropSingleChainDim for a reader's output: give a one-chain
## result the leading chain margin of length 1. oldRank is the rank the
## result has without it (1 for a plain vector of scalar draws); a result
## that already has more dimensions is left alone.
addSingleChainDim <- function(x, oldRank) {
  if (is.null(x)) {
    return(x)
  }
  if (oldRank == 1L) {
    if (!is.null(dim(x))) {
      return(x)
    }
    return(matrix(x, 1L, length(x)))
  }
  if (length(dim(x)) != oldRank) {
    return(x)
  }
  dn <- dimnames(x)
  d <- dim(x)
  dim(x) <- c(1L, d)
  if (!is.null(dn)) {
    dimnames(x) <- c(list(NULL), dn)
  }
  x
}

getArrayIndicesForOffset <- function(i, d) {
  res <- rep(NA, length(d))
  stride <- prod(d[-length(d)])
  if (length(d) > 1L) {
    for (j in seq.int(length(d), 2L)) {
      res[j] <- (i - 1L) %/% stride + 1L
      i <- (i - 1L) %% stride + 1L
      stride <- stride %/% d[j - 1L]
    }
  }
  res[1L] <- i
  res
}

issueWarningForUnknownArguments <- function() {
  matchedCall <- match.call(
    sys.function(sys.parent(1L)),
    sys.call(sys.parent(1L))
  )
  matchedFunction <- sys.function(sys.parent(1L))

  x <- NULL # for R CMD check
  if (
    length(
      unknownArgs <-
        names(matchedCall)[-1L] %as_x_in%
        x[x %not_in% names(formals(matchedFunction))]
    ) >
      0L
  ) {
    warning(
      "In ",
      deparse(matchedCall),
      " :\n  ",
      'called with unknown argument(s): "',
      paste0(unknownArgs, collapse = '", "'),
      '"',
      call. = FALSE
    )
  }
}

## One argument of a fitter's '...', evaluated where the caller wrote it and
## without the others, which can be prior expressions such as k = chi(1.25, Inf)
## that only the BART fits know how to evaluate; list(...) would force them all.
getDotsArgument <- function(matchedCall, name, env, default) {
  if (is.null(matchedCall[[name]])) default else eval(matchedCall[[name]], env)
}

## The call a fit stores: NULL for one made with keepCall = FALSE, which stores
## none, as base R fits without a call have none; a fit saved by an earlier
## version holds the placeholder NULL() instead, which reads the same.
storedFitCall <- function(x) {
  if (is.call(x) && identical(x[[1L]], as.name("NULL"))) NULL else x
}

## getCall for a bartc fit, so update() refuses one without a call as base R
## refuses a fit without one
getCallOfFit <- function(x, ...) {
  storedFitCall(x[["call"]])
}

## Earlier versions took seed = NA for no seed. NA is a missing value, so the
## fitters read it as NULL for one release after saying so, once per session
## and fitter.
seedNAWarned <- new.env(parent = emptyenv())
resolveSeedNA <- function(seed, caller) {
  if (is.numeric(seed) && length(seed) == 1L && is.nan(seed)) {
    stop(
      "'seed' must be a number or NULL on '",
      caller,
      "'; NaN is neither",
      call. = FALSE
    )
  }
  if (length(seed) != 1L || !is.na(seed)) {
    return(seed)
  }
  if (!isTRUE(seedNAWarned[[caller]])) {
    seedNAWarned[[caller]] <- TRUE
    warning(
      "'seed = NA' is now 'seed = NULL' on '",
      caller,
      "'; the NA was read as NULL. ",
      "NA is a missing value, and reading it as absent is removed in bartCause 1.2-0.",
      call. = FALSE
    )
  }
  NULL
}

## Evaluates 'expr', giving the error dbarts raises for a sweep that left a
## value not finite 'call', the call the user made of bartc, in place of the
## call of the fit inside it. A calling handler, so traceback() and recover()
## still reach the frames that raised it.
withBartcCall <- function(expr, call) {
  withCallingHandlers(
    expr,
    dbartsNonFiniteSweepError = function(e) {
      e$call <- call
      stop(e)
    }
  )
}

isListCall <- function(expr) {
  is.call(expr) && identical(expr[[1L]], quote(list))
}

## An expression that a fit evaluates itself, evaluated ahead of it: the fit's
## own evaluation gives the random numbers and the warnings it would have
## given. Where the expression is an argument that a function was given, which
## is evaluated once, those of this evaluation are what the fit would have had.
evalAhead <- function(expr, data, env) {
  if (is.null(data) && length(namesAssigned(expr)) > 0L) {
    ## what it assigns is not the caller's
    data <- list()
  }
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

## The treatment a row did not get, for a logical or 0/1 one
otherTreatment <- function(z) if (is.logical(z)) !z else 1 - z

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

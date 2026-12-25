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
## arguments ..1, ..2, and so on, which read only through the forwarding
## function's dots: the columns of 'data' are not found by them. Where 'data'
## is given, 'data' and the arguments read with it are read where they were
## written. An argument that names no column of 'data' (data itself, a local
## subset, weights or offset.rsp) is bound to the forwarded promise under the name it was
## written with; one that names columns stays an expression, read with 'data',
## and the other variables in it are bound from the function that wrote it.
## Returns the call and the environment to read it in, and the expressions
## as written: the stored call keeps the written form of every forwarded
## argument, and the names generated here are only for reading it. A list( )
## written out for 'args.rsp' or 'args.trt' is read as in a call of its own: its
## elements are expressions, each read as the argument of its name is. The other
## arguments, and every other one of a call without 'data', stay as they are and
## are read as promises in the frame they were written in.
resolveForwardedDots <- function(call, env) {
  readWithData <- c(
    "data",
    "response",
    "treatment",
    "confounders",
    "parametric",
    "subset",
    "weights",
    "weights.rsp",
    "offset.rsp",
    "offset.trt",
    "group.by",
    ## of bcf
    "formula",
    "p.score",
    "offset"
  )
  argsLists <- c("args.rsp", "args.trt")
  isDots <- vapply(
    as.list(call)[-1L],
    isDotsElement,
    NA
  ) &
    names(call)[-1L] != ""
  if (!any(isDots)) {
    return(list(call = call, env = env))
  }
  given <- tryCatch(
    as.list(eval(quote(substitute(list(...))), env))[-1L],
    error = function(e) NULL
  )
  if (is.null(given)) {
    return(list(call = call, env = env))
  }

  ## without 'data' the arguments are read as they are, as promises in the
  ## frame they were written in; only the stored call is given the expressions
  hasData <- "data" %in% names(call)
  bound <- new.env(parent = env)
  columns <- if (hasData) names(eval(call[["data"]], env))
  ## the names in the arguments the function wrote itself are the function's, as
  ## those of the forwarded ones are
  taken <- c(columns, unlist(lapply(given, all.vars)), all.vars(call))
  written <- generated <- holders <- list()
  ## an offset written with the treatment names it as the call then does
  readsTreatment <- function(expr, argument) {
    argument %in%
      c("offset.rsp", "offset") &&
      is.language(written$treatment) &&
      readsTerm(expr, written$treatment)
  }
  ## 'expr' of 'argument' as it reads from here: what is no column, or no
  ## variable of an offset's treatment, is bound from the function that wrote it
  asWritten <- function(expr, argument, columns, prefix = argument) {
    writer <- forwardingWriter(env, given[[index]])
    ownNames <- columns
    if (readsTreatment(expr, argument)) {
      swap <- list(from = written$treatment, to = call[["treatment"]])
      expr <- swapTerms(expr, list(swap))
      ownNames <- c(columns, all.vars(swap$to))
    }
    ## each argument's variables get names of their own, as two writers can use one name
    ## and are kept out of the way of the columns and of every name written
    renamed <- list()
    variables <- all.vars(expr)
    functions <- setdiff(all.names(expr, unique = TRUE), variables)
    for (v in c(setdiff(variables, ownNames), functions)) {
      isFunction <- v %in% functions
      mode <- if (isFunction) "function" else "any"
      holder <- holderOf(v, writer, mode)
      here <- if (!isFunction && v %in% names(holders)) {
        holders[[v]]
      } else {
        holderOf(v, env, mode)
      }
      ## a function that is the same here keeps its name, and so does a variable
      ## in a list, as nothing is bound after the lists
      isSame <- (isFunction || prefix %in% argsLists) && identical(holder, here)
      if (is.null(holder) || isSame) {
        next
      }
      name <- paste0(".", prefix, ".", v)
      while (name %in% c(taken, ls(bound, all.names = TRUE))) {
        name <- paste0(name, ".")
      }
      bindLazily(name, get, v, bound, holder)
      renamed[[v]] <- list(
        from = as.name(v),
        to = as.name(name),
        isFunction = isFunction
      )
      generated[[name]] <<- as.name(v)
    }
    swapTerms(expr, renamed)
  }
  ## the treatment goes first, which an offset can be written with, and the lists
  ## last, which can read what the others bind
  positions <- which(isDots) + 1L
  goes <- match(names(call)[positions], c("treatment", argsLists), 4L)
  positions <- positions[order(c(1L, 3L, 3L, 2L)[goes])]
  for (i in positions) {
    index <- as.integer(substring(as.character(call[[i]]), 3L))
    if (index > length(given)) {
      next
    }
    argument <- names(call)[i]
    expr <- given[[index]]
    written[argument] <- list(expr)
    if (argument %not_in% c(readWithData, argsLists)) {
      next
    }
    if (argument %in% argsLists) {
      ## any but a list( ) written out is its value, wherever it is read
      if (isListCall(expr)) {
        for (j in seq_along(expr)[-1L]) {
          name <- c(names(expr)[j], "")[1L]
          ownNames <- if (name %in% readWithData) columns
          expr[j] <- list(asWritten(expr[[j]], name, ownNames, argument))
        }
        call[[i]] <- expr
      }
    } else if (
      argument != "data" &&
        (any(all.vars(expr) %in% columns) || readsTreatment(expr, argument))
    ) {
      call[i] <- list(asWritten(expr, argument, columns))
    } else if (hasData) {
      name <- if (is.name(expr)) {
        as.character(expr)
      } else {
        paste0(".", argument)
      }
      bindLazily(name, eval, call[[i]], bound, env)
      holders[name] <- list(holderOf(name, forwardingWriter(env, expr)))
      call[[i]] <- as.name(name)
    }
  }
  if (hasData || length(generated) > 0L) {
    env <- bound
  }
  list(call = call, env = env, written = written, generated = generated)
}

## the environment that holds the variable 'name', or the function where 'mode'
## is "function", as read from 'env', NULL for none
holderOf <- function(name, env, mode = "any") {
  while (!identical(env, emptyenv())) {
    if (exists(name, env, mode = mode, inherits = FALSE)) {
      return(env)
    }
    env <- parent.env(env)
  }
  NULL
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

bindLazily <- function(name, fn, arg, into, ...) {
  force(arg)
  list(...)
  delayedAssign(name, fn(arg, ...), assign.env = into)
}

## the frame 'expr' was written in: that of the caller of the nearest function
## whose call spells it out, going outward through the functions that forward
## their '...'
forwardingWriter <- function(env, expr) {
  frames <- sys.frames()
  at <- which(vapply(frames, identical, NA, env))[1L]
  while (!is.na(at) && at > 0L) {
    written <- as.list(sys.call(at))
    if (
      any(vapply(written[-1L], identical, NA, expr)) ||
        !any(vapply(written, identical, NA, quote(...)))
    ) {
      break
    }
    at <- sys.parents()[at]
  }
  at <- if (is.na(at) || at == 0L) 0L else sys.parents()[at]
  if (at == 0L) globalenv() else frames[[at]]
}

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

anyBars <- function(expr) {
  any(c("|", "||") %in% all.names(expr))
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

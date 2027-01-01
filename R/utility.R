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

## Whether an expression is ..1, ..2 and so on, an element of a function's '...'
isDotsElement <- function(expr) {
  is.symbol(expr) && grepl("^\\.\\.[1-9][0-9]*$", as.character(expr))
}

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

## The threads taken where none are given: dbarts' default for 'n.tasks' chains,
## and one where the cores cannot be counted
defaultThreads <- function(n.tasks = Inf) {
  n.threads <- dbartsInternal("defaultNumThreads")(n.tasks)
  if (is.na(n.threads)) 1L else n.threads
}

## A stated 'n.threads' checked by dbarts' own rule, as the integer that dbarts
## reads, or NULL where none is stated. stan4bart is handed it as 'cores' and tmle
## as a number of workers, so that dbarts does not see it there.
checkedThreads <- function(n.threads) {
  if (!is.null(n.threads)) {
    dbarts::dbartsControl(n.threads = n.threads)@n.threads
  }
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

## The draws 'x' at 'rows' with the rows first and then the draws, a chain after the
## other; one value for each row stays that
drawsByRow <- function(x, rows) {
  x <- onRows(x, rows)
  if (length(dim(x)) > 2L) {
    matrix(aperm(x, c(3L, 2L, 1L)), dim(x)[3L])
  } else if (!is.null(dim(x))) {
    t(x)
  } else {
    x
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

issueWarningForUnknownArguments <- function() {
  matchedCall <- match.call(
    sys.function(sys.parent(1L)),
    sys.call(sys.parent(1L))
  )
  matchedFunction <- sys.function(sys.parent(1L))

  unknownArgs <- setdiff(
    names(matchedCall)[-1L],
    names(formals(matchedFunction))
  )
  if (length(unknownArgs) > 0L) {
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

## A function that puts R's random numbers back as they are now; dbarts', which
## keeps a session's lack of a seed, and the kinds of generator then
seedRestorer <- function() dbartsInternal("protectRandomSeed")()

## Evaluates 'expr' with R's random numbers left as they were
withSeedKept <- function(expr) dbartsInternal("withPreservedSeed")(expr)

## R's seed, after one draw in a session that has none yet
seedInUse <- function() {
  if (!exists(".Random.seed", .GlobalEnv)) {
    runif(1L)
  }
  .GlobalEnv$.Random.seed
}

## 'expr' with what it draws governed by 'seed', where that is not NULL, and the
## caller's draws then as they were
withSeedGiven <- function(seed, expr) {
  if (is.null(seed)) {
    return(expr)
  }
  withSeedKept({
    set.seed(seed)
    expr
  })
}

## A list of columns as the data frame it is, the elements with a value for each
## of 'n' rows, or one value for all of them, its columns, each as it is given. The
## 'others' are what is no column, as a function.
listAsDataFrame <- function(data, n) {
  isValue <- vapply(
    data,
    function(x) is.atomic(x) && !is.null(x) || isOpaque(x) || is.data.frame(x),
    NA
  )
  rows <- vapply(data, NROW, 0L)
  isOne <- isValue & rows == 1L & vapply(lapply(data, dim), is.null, NA)
  isColumn <- nzchar(names(data)) & isValue & (rows == n | isOne)
  data[isColumn & isOne] <- lapply(
    data[isColumn & isOne],
    function(x) x[rep_len(1L, n)]
  )
  columns <- data[isColumn]
  names(columns) <- make.unique(names(columns))
  attr(columns, "row.names") <- .set_row_names(n)
  class(columns) <- "data.frame"
  list(data = columns, others = data[!isColumn & nzchar(names(data))])
}

## Rows as a data frame, given as one, as a matrix, as a list of columns or, for
## one row, as a vector. Columns of one name are named as columnLabels names a fit's.
rowsAsFrame <- function(rows) {
  if (isListOfColumns(rows)) {
    rows <- listAsDataFrame(rows, max(vapply(rows, NROW, 0L)))$data
  }
  rows <- as.data.frame(
    if (is.null(dim(rows)) && length(rows) > 0L) {
      matrix(rows, ncol = length(rows))
    } else {
      rows
    }
  )
  names(rows) <- make.unique(names(rows))
  rows
}

isListOfColumns <- function(data) {
  is.list(data) && !is.data.frame(data) && !is.null(names(data))
}

## A group's term is a bar where terms are added or crossed, or in one of lme4's
## covariance structures, as us(x | g). One inside any other function, as in
## as.numeric(u | v), is a logical "or" and is left as it is. Everything that
## reads or rewrites a group's term goes by isBar and isFormulaOperator.
isBar <- function(e) {
  is.call(e) &&
    (identical(e[[1L]], quote(`|`)) || identical(e[[1L]], quote(`||`)))
}

## us, diag, cs and ar1 are lme4's only around a bar; a user's own function of
## one of those names is a term like any other. stan4bart reads them with a
## package in front too, and inside I(), which has no effect there.
isFormulaOperator <- function(e) {
  isOperator <- is.call(e) &&
    is.symbol(e[[1L]]) &&
    as.character(e[[1L]]) %in%
      c("~", "(", "+", "-", "*", ":", "/", "^", "%in%")
  isOperator || !is.null(barWithin(e))
}

## The bar that 'e', a covariance structure, is written around, NULL for another
barWithin <- function(e) {
  if (is.call(e) && identical(e[[1L]], quote(I)) && length(e) == 2L) {
    e <- unparen(e[[2L]])
  }
  if (!is.call(e) || length(e) < 2L || !isBar(unparen(e[[2L]]))) {
    return(NULL)
  }
  name <- e[[1L]]
  if (is.call(name) && identical(name[[1L]], quote(`::`))) {
    name <- name[[3L]]
  }
  isCovariance <- is.symbol(name) &&
    as.character(name) %in% c("us", "diag", "cs", "ar1")
  if (isCovariance) unparen(e[[2L]])
}

## 'e' without the parentheses around it
unparen <- function(e) {
  while (is.call(e) && identical(e[[1L]], quote(`(`))) {
    e <- e[[2L]]
  }
  e
}

## Whether 'e', an equation, has a group's term
hasBarTerm <- function(e) {
  isBar(e) ||
    isFormulaOperator(e) && any(vapply(as.list(e)[-1L], hasBarTerm, NA))
}

## The sum of 'terms', a list of expressions, in their order. A long one is
## halved at each level, so that a sum of thousands of columns is not that many
## calls deep: R and the fits read a formula by recursion, and run out of stack
## in a deep one.
sumOf <- function(terms) {
  n <- length(terms)
  if (n <= 50L) {
    return(Reduce(function(a, b) call("+", a, b), terms))
  }
  half <- seq_len((n + 1L) %/% 2L)
  call("+", sumOf(terms[half]), sumOf(terms[-half]))
}

## The arguments of the call 'e' but those left empty, as in d[, "z"]
givenArguments <- function(e) {
  e <- as.list(e)[-1L]
  empty <- vapply(
    seq_along(e),
    function(i) {
      identical(e[[i]], quote(expr = ))
    },
    NA
  )
  e[!empty]
}

## A grouping factor has a value for each of the 'n' rows. A single string is
## almost always the name of a column of 'data' given where the column itself
## was wanted, which would otherwise be recycled to one group.
checkGroupByLength <- function(group.by, n, data = NULL) {
  if (length(group.by) == n) {
    return(invisible(NULL))
  }

  if (
    is.character(group.by) &&
      length(group.by) == 1L &&
      is.data.frame(data) &&
      group.by %in% names(data)
  ) {
    stop(
      "'group.by' is the string \"",
      group.by,
      "\", which names a column of data; pass the column itself, ",
      "group.by = ",
      deparse(as.name(group.by), backtick = TRUE),
      ", not its name",
      call. = FALSE
    )
  }

  stop(
    "'group.by' must have one value for each row (",
    n,
    "), but its length is ",
    length(group.by),
    call. = FALSE
  )
}

## The names of the columns of 'x', a vector or a matrix given without data: V1, V2
## and so on for those without one, as as.data.frame has them. cbind(x1, x1^2) names
## only the first of its two. The model's formula has them by these names, so no two
## are the same: cbind(X, X^2) has a, b, a.1 and b.1.
columnLabels <- function(x, suffix = "") {
  labels <- colnames(x)
  if (is.null(labels)) {
    labels <- character(NCOL(x))
  }
  for (i in which(is.na(labels) | !nzchar(labels))) {
    labels[i] <- freeName(paste0("V", i, suffix), labels, "_")
  }
  make.unique(labels)
}

## dbarts and stan4bart name their sampling controls differently, and stan4bart
## takes no '...', so an argument left untranslated here is dropped by the call
## builders and the fit quietly runs stan4bart's own defaults - on the bartCause
## defaults, about five times the work that was asked for. 'args' is the
## fitter's matched call, read for the dbarts spellings; anything already
## written in stan4bart's own vocabulary came from the caller and wins.
addStan4BartSamplingArguments <- function(
  call,
  args,
  env,
  residualScale = TRUE
) {
  argNames <- names(args)

  ## the arguments that go on to be translated below or read by the caller are
  ## accounted for; any other name stan4bart has no formal for is dropped by the
  ## call builders, which this says.
  ## sigdf and sigquant are dbarts' prior on the residual scale, which the
  ## parametric component draws here, so they have nowhere to go.
  accountedFor <- c(
    "n.samples",
    "n.burn",
    "n.chains",
    "n.thin",
    "n.threads",
    treeSettings(),
    "combineChains",
    names(formals(stan4bart::stan4bart)),
    responseMethodArguments()
  )
  givenNames <- argNames[argNames != ""]
  notUsed <- character()
  resid <- intersect(c("sigdf", "sigquant"), givenNames)
  ## a propensity model is binary, so only the response fit reports them
  if (residualScale) {
    notUsed[
      resid
    ] <- "the parametric component draws the residual standard deviation, so it has no prior to set"
  }
  dropped <- setdiff(givenNames, c(accountedFor, resid))
  notUsed[dropped] <- "not an argument of stan4bart"
  inBartArgs <- intersect(dropped, stan4bartSettings())
  notUsed[inBartArgs] <- "for a model fit by stan4bart, put it in bart_args"
  warnArgumentsNotUsed(notUsed)
  getArg <- function(name) {
    if (name %in% argNames) eval(args[[name]], env) else NULL
  }

  n.samples <- getArg("n.samples")
  n.burn <- getArg("n.burn")
  n.chains <- getArg("n.chains")

  if (is.null(call[["chains"]])) {
    call[["chains"]] <- if (!is.null(n.chains)) {
      as.integer(n.chains)
    } else {
      10L
    }
  }

  ## stan4bart's 'iter' counts the warmup draws that dbarts' 'n.samples' excludes
  if (is.null(call[["iter"]])) {
    if (is.null(n.samples)) {
      n.samples <- eval(formals(dbarts::bart)$n.samples)
    }
    if (is.null(n.burn)) {
      n.burn <- eval(formals(dbarts::bart)$n.burn)
    }

    ## dbarts' n.samples is a sweep budget of which n.samples %/% n.thin draws
    ## are kept, whereas every one of stan4bart's post-warmup iterations is
    ## kept, so the budget is divided here
    n.thin <- getArg("n.thin")
    n.kept <- as.integer(n.samples)
    ## an unusable n.thin is left for stan4bart's check of 'skip' to refuse
    if (
      is.null(call[["skip"]]) &&
        is.numeric(n.thin) &&
        length(n.thin) == 1L &&
        !is.na(n.thin) &&
        n.thin >= 1
    ) {
      n.kept <- n.kept %/% as.integer(n.thin)
    }

    call[["iter"]] <- n.kept + as.integer(n.burn)
    if (is.null(call[["warmup"]])) call[["warmup"]] <- as.integer(n.burn)
  } else if (is.null(call[["warmup"]]) && !is.null(n.burn)) {
    call[["warmup"]] <- as.integer(n.burn)
  }

  ## 'skip' is dbarts' 'n.thin' for both blocks - that many transitions per kept
  ## draw
  n.thin <- getArg("n.thin")
  if (is.null(call[["skip"]]) && !is.null(n.thin)) {
    call[["skip"]] <- as.integer(n.thin)
  }

  ## stan4bart runs its chains on threads of one process, as dbarts does, so
  ## n.threads gives its cores; its draws depend on the seed and the chain
  ## count, not on how many cores ran them. Without a seed it draws one from
  ## R's generator, so the fit is reproducible under set.seed.
  if (is.null(call[["cores"]])) {
    n.threads <- getArg("n.threads")
    if (is.null(n.threads)) {
      n.threads <- dbarts::guessNumCores()
    }
    n.threads <- as.integer(n.threads)
    ## where the cores cannot be counted one thread runs, as in stan4bart
    if (is.na(n.threads)) {
      n.threads <- 1L
    }
    call[["cores"]] <- min(n.threads, as.integer(eval(call[["chains"]], env)))
  }

  call
}

## A call to a function of dbarts' prior vocabulary, chi(1.25, Inf) or fixed(2)
## as written in the call, which only the fits know how to evaluate
isPriorCall <- function(expr) {
  is.call(expr) &&
    is.symbol(expr[[1L]]) &&
    as.character(expr[[1L]]) %in% names(dbarts::dbartsPriors)
}

hasPriorCall <- function(expr) {
  isPriorCall(expr) ||
    is.call(expr) && any(vapply(givenArguments(expr), hasPriorCall, NA))
}

## bartCause 1.0-10 passed these names to dbarts, whose 0.9-x bart2 took them as
## arguments; dbarts 1.0-0 retired sigdf, sigquant and rngSeed, so a call that
## still names one is rewritten into the form that carries it: sigdf and
## sigquant ride family = gaussian(sigma = chisq(df, quant)), rngSeed is seed.
## power, base and split.probs are dbarts' own arguments and pass through. A
## name that has no 1.0-0 form, or that cannot apply, is returned in 'notUsed' (name -> reason) rather than dropped
## unseen. 'call' is a call or anything as.list() takes apart whose first
## element is the function. 'binary' is a response with no residual scale to
## give a prior to. Writing the successor as well as the retired name is
## refused, since the two would have to agree and nothing says which wins.
translateRetiredBartArguments <- function(call, binary) {
  elements <- as.list(call)
  argNames <- names(elements)
  if (is.null(argNames)) {
    argNames <- rep.int("", length(elements))
  }
  notUsed <- character()

  refuseBoth <- function(retired, successor) {
    stop(
      paste0("'", retired, "'", collapse = ", "),
      " and '",
      successor,
      "' cannot both be given; ",
      "dbarts 1.0-0 takes the one in '",
      successor,
      "'",
      call. = FALSE
    )
  }

  residNames <- intersect(c("sigdf", "sigquant"), argNames)
  if (length(residNames) > 0L) {
    if (binary) {
      notUsed[
        residNames
      ] <- "a binary response has no residual scale to give a prior"
    } else {
      if ("family" %in% argNames) {
        refuseBoth(residNames, "family")
      }
      ## the defaults of 0.9-x's bart2
      sigdf <- if ("sigdf" %in% residNames) {
        elements[[match("sigdf", argNames)]]
      } else {
        3
      }
      sigquant <- if ("sigquant" %in% residNames) {
        elements[[match("sigquant", argNames)]]
      } else {
        0.9
      }
      elements[match(residNames, argNames)] <- NULL
      elements[["family"]] <- call(
        "gaussian",
        sigma = call("chisq", sigdf, sigquant)
      )
    }
    if (binary) {
      elements[match(residNames, argNames)] <- NULL
    }
    argNames <- names(elements)
  }

  if ("rngSeed" %in% argNames) {
    if ("seed" %in% argNames) {
      refuseBoth("rngSeed", "seed")
    }
    names(elements)[match("rngSeed", argNames)] <- "seed"
    argNames <- names(elements)
  }

  noForm <- intersect(c("rngKind", "rngNormalKind"), argNames)
  if (length(noForm) > 0L) {
    notUsed[noForm] <- "dbarts 1.0-0 has no choice of random number generator"
    elements[match(noForm, argNames)] <- NULL
  }

  list(call = as.call(elements), notUsed = notUsed)
}

## Where bartc gathers what its fits report as unused, so that a call gives one
## warning: NULL outside bartc, else a character vector named by argument.
argumentReports <- list2env(
  list(gathered = NULL, used = NULL),
  parent = emptyenv()
)

## Reports 'governed', settings of the trees that a stan4bart fit's call has
## beside a 'bart_args' that has them too, and notes the ones 'used': bartc leaves
## out the report of one that its other fit used.
reportGoverned <- function(governed, used) {
  argumentReports$used <- union(argumentReports$used, used)
  warnArgumentsNotUsed(vapply(
    governed,
    function(name) paste0("bart_args gives '", name, "', which governs"),
    ""
  ))
}

## The reports gathered, each argument once for each reason. An argument no fit
## takes is said so by each fit in words of its own, and is named once; where
## one fit gives a reason of its own, that is the one kept.
mergeArgumentReports <- function(notUsed) {
  notTaken <- startsWith(notUsed, "not an argument of")
  ## a reason of its own says more than that no fit takes the argument
  specific <- names(notUsed)[!notTaken]
  notUsed <- notUsed[!(notTaken & names(notUsed) %in% specific)]
  notTaken <- startsWith(notUsed, "not an argument of")
  ## the response fit reports after the propensity fit, and its wording is kept
  keep <- !duplicated(
    paste(names(notUsed), ifelse(notTaken, "", notUsed)),
    fromLast = TRUE
  )
  notUsed[keep]
}

## One warning for a call, naming each argument that did not reach the sampler
## and why, in the order given. 'notUsed' is a character vector of reasons
## named by argument.
warnArgumentsNotUsed <- function(notUsed) {
  if (length(notUsed) == 0L) {
    return(invisible(NULL))
  }

  ## inside bartc the reports of its fits are gathered and given as one warning
  if (!is.null(argumentReports$gathered)) {
    argumentReports$gathered <- c(argumentReports$gathered, notUsed)
    return(invisible(NULL))
  }

  reasons <- unique(notUsed)
  parts <- vapply(
    reasons,
    function(reason) {
      paste0(
        paste0("'", names(notUsed)[notUsed == reason], "'", collapse = ", "),
        " (",
        reason,
        ")"
      )
    },
    ""
  )
  warning("arguments not used: ", paste0(parts, collapse = "; "), call. = FALSE)
}

## Why the response model does not use dbarts' 'test'
testUnused <- "the response model's test rows are the data's own; use 'predict' for new rows"

## An equation with each random-effect term, right of a '|', a sum with the rest
withoutBars <- function(e) {
  bar <- barWithin(e)
  if (!is.null(bar)) {
    e <- bar
  }
  if (isBar(e)) {
    e[[1L]] <- as.name("+")
  } else if (!isFormulaOperator(e)) {
    return(e)
  }
  for (i in seq_along(e)[-1L]) {
    e[[i]] <- withoutBars(e[[i]])
  }
  e
}

## What a message calls the variable that 'expr' reads: a variable's name in
## full, any other expression as written, cut where it is long, and a value,
## which has no name, by the 'argument' it was given as.
variableLabel <- function(expr, argument) {
  if (is.symbol(expr)) {
    paste0("'", as.character(expr), "'")
  } else if (is.language(expr)) {
    shown <- paste0(deparse(expr, width.cutoff = 500L), collapse = "")
    if (nchar(shown) > 60L) {
      shown <- paste0(substr(shown, 1L, 57L), "...")
    }
    paste0("'", shown, "'")
  } else {
    paste0("'", argument, "'")
  }
}

## The arguments of bartc's, beside those of the model, that an outcome's fit reads
outcomeArguments <- c(
  "commonSup.rule",
  "commonSup.cut",
  "crossvalidate",
  "treatment.split.prob"
)

## The arguments that args.rsp and args.trt do not give a fit, with where they belong
notOfLists <- c(
  estimand = "give it to bartc itself",
  p.score = "give propensity scores by method.trt"
)

## The arguments that a response method has of its own, which no BART fit reads
ownMethodArguments <- function(method) {
  byScore <- c("group.effects", "yBounds", "p.scoreBounds")
  switch(
    method,
    bcf = setdiff(
      names(formals(bcf)),
      c(
        modelArguments,
        outcomeArguments,
        names(notOfLists),
        names(formals(dbarts::bart)),
        names(formals(dbarts::dbartsControl))
      )
    ),
    p.weight = byScore,
    tmle = c(byScore, "posteriorOfTMLE", "depsilon", "maxIter")
  )
}

## What bartc's '...' carries for the response method it was asked for -
## maxIter and posteriorOfTMLE for "tmle", a forest's moderators for "bcf" -
## travels to the BART fits as well, which have no use for it and are not to
## report it as dropped.
responseMethodArguments <- function() {
  unique(c(
    modelArguments,
    outcomeArguments,
    names(notOfLists),
    names(formals(bcf)),
    ownMethodArguments("tmle"),
    "verbose"
  ))
}

## Why each of the arguments 'given' to the response model of 'method', or 'toTrt',
## in args.trt, that is another method's own is not used, named by argument
methodArgumentsUnused <- function(method, given, toTrt) {
  own <- lapply(
    c(bcf = "bcf", tmle = "tmle", p.weight = "p.weight"),
    ownMethodArguments
  )
  isOther <- unique(given) %in% setdiff(unlist(own), own[[method]])
  given <- unique(given)[isOther]
  ofOthers <- vapply(
    given,
    function(name) {
      readBy <- names(own)[vapply(own, function(names) name %in% names, NA)]
      paste0(
        "only method.rsp = ",
        paste0("\"", readBy, "\"", collapse = " or "),
        " reads it"
      )
    },
    ""
  )
  toTrt <- intersect(toTrt, unlist(own))
  c(
    ofOthers,
    structure(
      rep.int(
        "the propensity model does not read it; give it in the call or in args.rsp",
        length(toTrt)
      ),
      names = toTrt
    )
  )
}

## An args list governs over what the call gives its fit, and a retired name and
## its successor, which translateRetiredBartArguments refuses together, are one
## argument spelled two ways: where 'argName' has one of them among its names,
## 'listNames', the other is left out of the call's, 'names'. Returned are those,
## each with the reason, which says the fit that the list is of, since the other
## may still use the argument.
retiredSpellings <- list(family = c("sigdf", "sigquant"), seed = "rngSeed")
overriddenSpellings <- function(names, listNames, argName) {
  overridden <- character()
  for (successor in names(retiredSpellings)) {
    retired <- retiredSpellings[[successor]]
    if (successor %in% listNames) {
      governing <- successor
      dropped <- retired
    } else {
      governing <- intersect(retired, listNames)
      dropped <- if (length(governing) > 0L) successor
    }
    overridden[intersect(setdiff(dropped, listNames), names)] <- paste0(
      argName,
      " gives ",
      paste0("'", governing, "'", collapse = ", "),
      if (length(governing) > 1L) ", which govern" else ", which governs",
      switch(
        argName,
        args.trt = " in the propensity fit",
        args.rsp = " in the response fit"
      )
    )
  }
  overridden
}

## 'n.cuts' for a design with 'columns', of which 'added' are the treatment and
## the propensity score. A vector counts the caller's predictors, the last being
## the group where 'hasGroup', and not those two, which get the default of
## dbarts, as they do beside counts given by name. One value for every column is
## dbarts's to read.
cutsWithAddedColumns <- function(n.cuts, columns, added, hasGroup = FALSE) {
  default <- 100L
  isAdded <- columns %in% added
  if (!is.null(names(n.cuts))) {
    if (".default" %in% names(n.cuts)) {
      return(n.cuts)
    }
    left <- setdiff(columns[isAdded], names(n.cuts))
    return(c(n.cuts, structure(rep.int(default, length(left)), names = left)))
  }
  if (length(n.cuts) <= 1L) {
    return(n.cuts)
  }
  if (length(n.cuts) != sum(!isAdded)) {
    stop(
      "'n.cuts' has ",
      length(n.cuts),
      " values, but the number of predictors is ",
      sum(!isAdded),
      if (hasGroup) ", with 'group.by' the last",
      "; give one value, or one for each predictor",
      call. = FALSE
    )
  }
  counts <- rep.int(default, length(columns))
  counts[!isAdded] <- n.cuts
  counts
}

## Evaluates 'expr', a fit by stan4bart, with its refusal of a second intercept
## for the groups of 'group', group.by's column, said in the words of bartc's
## arguments: group.by's term (1 | group) gives the one, so the other is in
## 'parametric'. 'group' is NULL where group.by has no such term.
withSecondInterceptRefused <- function(expr, group) {
  tryCatch(expr, error = function(e) {
    said <- regmatches(
      conditionMessage(e),
      regexec(
        paste0(
          "duplicate group-specific terms\\.\\s+In this case (.*) is used as ",
          "a grouping factor multiple times and\\s+(.*) (is|are) included"
        ),
        conditionMessage(e)
      )
    )[[1L]]
    if (
      length(said) == 0L ||
        !identical(said[2L], group) ||
        "(Intercept)" %not_in% strsplit(said[3L], ", ", fixed = TRUE)[[1L]]
    ) {
      stop(e)
    }
    stop(
      "'group.by' and 'parametric' both give each group of '",
      group,
      "' its own intercept. Take the intercept for '",
      group,
      "' out of 'parametric': write (0 + x | ",
      deparse(as.name(group), backtick = TRUE),
      ") for a slope alone.",
      call. = FALSE
    )
  })
}

## Evaluates 'expr', the fit of a propensity model, whose columns are all the
## caller's predictors, with dbarts's refusal of a wrong count of 'n.cuts' in the
## words of cutsWithAddedColumns
withCutsRefused <- function(expr, hasGroup) {
  tryCatch(expr, error = function(e) {
    counted <- " but the model has ([0-9]+) predictor columns?;.*"
    if (
      !grepl(
        paste0("^'n.cuts' has [0-9]+ values", counted),
        conditionMessage(e)
      )
    ) {
      stop(e)
    }
    said <- paste0(
      ", but the number of predictors is \\1",
      if (hasGroup) ", with 'group.by' the last",
      "; give one value, or one for each predictor"
    )
    stop(sub(counted, said, conditionMessage(e)), call. = FALSE)
  })
}

## The prior probability that a split of the outcome's trees is on the treatment,
## bartc's 'treatment.split.prob', written as the split probabilities that dbarts
## reads.

## 'prob' as given: NULL, for the probability the fit has without it, or a number
treatmentSplitProbOf <- function(prob) {
  if (is.null(prob)) {
    return(NULL)
  }
  if (
    !is.numeric(prob) ||
      length(prob) != 1L ||
      is.na(prob) ||
      prob <= 0 ||
      prob >= 1
  ) {
    stop(
      "'treatment.split.prob' must be a single number in (0, 1)",
      call. = FALSE
    )
  }
  as.double(prob)
}

## The trees of a causal forest that hold the effect are its own, and none of its
## forests splits on the treatment
refuseSplitProbForBCF <- function() {
  stop(
    "'treatment.split.prob' cannot be used with a Bayesian causal forest: its trees do not split on ",
    "the treatment. The effect has trees of its own, set by 'n.trees.treatment', 'treatment.base', ",
    "'treatment.power' and 'sd.moderate'",
    call. = FALSE
  )
}

## What 'expr', a split.probs as written, gives in 'env' for a model of
## 'numColumns' predictors: a vector, NULL for equal probabilities, or the record
## of dart(). The reading is dbarts' own, which it does not export.
readSplitProbs <- function(expr, numColumns, env) {
  read <- get("splitProbsRecord", envir = asNamespace("dbarts"))
  record <- read(expr, numColumns, env)
  if (methods::is(record, "dbartsDartPrior")) {
    record
  } else {
    record@splitProbabilitiesSpec
  }
}

## The entries of 'bart_args', which stan4bart reads by a rule of its own that it
## does not export: a prior among them is the call that writes it. The variables of
## that call are replaced by their values, since a function's dots can have it from
## a place that the fit's call is not evaluated in.
readBartArgs <- function(expr, env) {
  if (is.null(expr)) {
    return(list())
  }
  read <- get("evaluate_bart_args", envir = asNamespace("stan4bart"))
  written <- read(expr, env)
  lapply(as.list(written$value), function(entry) {
    if (!is.call(entry)) {
      return(entry)
    }
    variables <- all.vars(entry)
    variables <- variables[vapply(variables, exists, NA, envir = written$env)]
    do.call(
      substitute,
      list(
        entry,
        mget(
          variables,
          envir = written$env,
          inherits = TRUE
        )
      )
    )
  })
}

## Stops where 'given', a split.probs as readSplitProbs has it, has a probability
## for the treatment already. 'isTreatment' says which names are the treatment's.
refuseTreatmentSplitTwice <- function(given, isTreatment) {
  if (methods::is(given, "dbartsDartPrior")) {
    stop(
      "'treatment.split.prob' cannot be used with split.probs = dart(), which learns the ",
      "probability of every column, the treatment's too. Leave out one of them",
      call. = FALSE
    )
  }
  if (is.null(names(given))) {
    if (length(given) > 1L) {
      stop(
        "with 'treatment.split.prob', the values of 'split.probs' need names, as in ",
        "c(x1 = 2, .default = 1)",
        call. = FALSE
      )
    }
    return(invisible(NULL))
  }
  twice <- names(given)[isTreatment(names(given))]
  if (length(twice) > 0L) {
    stop(
      "'split.probs' has a value for the treatment (",
      paste0("'", twice, "'", collapse = ", "),
      "), and so does 'treatment.split.prob'. Leave out one of them",
      call. = FALSE
    )
  }
  invisible(NULL)
}

## The split.probs, one value for each column of the model matrix 'x', under which
## a split is on 'treatment', the name of a column, with probability 'prob'. The
## others have the rest, in the proportions of 'given', a split.probs as
## readSplitProbs has it.
splitProbsWithTreatment <- function(prob, given, x, treatment) {
  columns <- colnames(x)
  isTreatment <- columns == treatment
  refuseTreatmentSplitTwice(given, function(names) names == treatment)

  values <- if (is.null(names(given))) {
    rep_len(if (length(given) > 0L) given else 1, length(columns))
  } else {
    read <- get("valuesByColumnName", envir = asNamespace("dbarts"))
    read(c(given, structure(0, names = treatment)), x, "split probabilities")
  }
  ## dbarts checks the values, but for what dividing by their sum would hide
  total <- sum(values[!isTreatment])
  if (!is.na(total) && total <= 0) {
    stop(
      "'split.probs' must give at least one column other than the treatment a positive probability",
      call. = FALSE
    )
  }
  values <- (1 - prob) * values / total
  values[isTreatment] <- prob
  structure(values, names = columns)
}

## The call of list() that gives 'entries', what is language among them quoted
listCallOf <- function(entries) {
  as.call(c(
    list(quote(list)),
    lapply(entries, function(entry) {
      if (is.language(entry)) call("quote", entry) else entry
    })
  ))
}

## 'call' with 'value' as the 'name' of its 'bart_args', whose other entries stay as
## written, or as 'entries' has them where they are not written out in the call
withBartArgsEntry <- function(call, entries, name, value) {
  bartArgs <- if (isListCall(call[["bart_args"]])) {
    call[["bart_args"]]
  } else {
    listCallOf(entries)
  }
  bartArgs[[name]] <- value
  call[["bart_args"]] <- bartArgs
  call
}

## The names in 'bart_args', an expression read in 'env', without evaluating a
## list( ) that is written out
bartArgsNames <- function(expr, env) {
  if (isListCall(expr)) names(expr)[-1L] else names(readBartArgs(expr, env))
}

## A stan4bart fit's 'call' whose trees have the 'split.probs' and the 'n.cuts' of
## 'args', the call of a fitter, evaluated in 'env', but for one that its
## 'bart_args' has. They are read as dbarts::bart reads them, which takes the
## predictors of the trees: stan4bart gives them once it has them, less the rows
## it leaves out. 'added' names the predictors that bartc adds to the caller's. A
## 'prob' is the prior probability of a split on 'treatment', one of them.
withPredictorSettings <- function(
  call,
  args,
  env,
  added = character(),
  prob = NULL,
  treatment = NULL
) {
  given <- intersect(c("split.probs", "n.cuts"), names(args))
  if (length(given) == 0L && is.null(prob)) {
    return(call)
  }
  entries <- readBartArgs(call[["bart_args"]], env)
  given <- setdiff(given, names(entries))
  if (length(given) == 0L && is.null(prob)) {
    return(call)
  }

  settings <- function(x) {
    if ("split.probs" %in% given) {
      entries[["split.probs"]] <- readSplitProbs(
        args[["split.probs"]],
        ncol(x),
        env
      )
    }
    if (!is.null(prob)) {
      own <- entries[["split.probs"]]
      entries[["split.probs"]] <- splitProbsWithTreatment(
        prob,
        readSplitProbs(own, ncol(x), env),
        x,
        treatment
      )
    }
    if ("n.cuts" %in% given) {
      n.cuts <- eval(args[["n.cuts"]], env)
      if (is.null(n.cuts)) {
        stop(
          "'n.cuts' cannot be NULL; leave it out for the default",
          call. = FALSE
        )
      }
      entries[["n.cuts"]] <- cutsWithAddedColumns(n.cuts, colnames(x), added)
    }
    entries
  }
  fromPredictors <- utils::getFromNamespace(
    "bart_args_from_predictors",
    "stan4bart"
  )
  call[["bart_args"]] <- fromPredictors(settings)
  call
}

## Stops, before anything is fit, for a split.probs of the outcome's trees that
## cannot be given with 'treatment.split.prob'. 'splitProbs' and 'bartArgs' are the
## expressions that the outcome model has, read in 'env', and 'isTreatment' as for
## refuseTreatmentSplitTwice. What cannot be read here is left for the fit, which
## knows the number of its predictors, to report.
refuseTreatmentSplitTwiceAhead <- function(
  splitProbs,
  bartArgs,
  env,
  isStan4bart,
  isTreatment
) {
  given <- withSeedKept(suppressWarnings(tryCatch(
    {
      entries <- if (isStan4bart) readBartArgs(bartArgs, env)
      readSplitProbs(
        if ("split.probs" %in% names(entries)) {
          entries[["split.probs"]]
        } else {
          splitProbs
        },
        1L,
        env
      )
    },
    error = function(e) NULL
  )))
  refuseTreatmentSplitTwice(given, isTreatment)
}

## A split.probs written for both models, as the propensity model has it: without
## the values of 'columns', which are predictors of the outcome alone. It is
## evaluated where dbarts evaluates a split.probs, which has the number of
## predictors as 'num.vars'.
splitProbsWithout <- function(split.probs, columns, num.vars) {
  env <- parent.frame()
  given <- readSplitProbs(substitute(split.probs), num.vars, env)
  given[names(given) %not_in% columns]
}

## The propensity model's 'call', read in 'env', whose arguments with values by the
## names of columns leave out the columns that the outcome model alone has: those
## that 'isTreatment' says, and the propensity score. 'shared' names the arguments
## that the outcome model reads from the same call, and so checks those names.
withoutOutcomeColumns <- function(call, env, data, isTreatment, shared) {
  read <- function(expr) {
    withSeedKept(suppressWarnings(tryCatch(expr, error = function(e) NULL)))
  }
  outcomeOwn <- function(given) {
    named <- if (is.numeric(given)) names(given)
    named <- unique(named[isTreatment(named) | grepl("^(ps)+$", named)])
    if (length(named) == 0L) {
      return(named)
    }
    confounders <- call[["confounders"]]
    own <- read(eval(confounders, data, env))
    setdiff(named, c(all.vars(confounders), colnames(own)))
  }
  if ("split.probs" %in% shared) {
    left <- outcomeOwn(read(readSplitProbs(call[["split.probs"]], 1L, env)))
    if (length(left) > 0L) {
      call[["split.probs"]] <- as.call(list(
        quoteInNamespace(splitProbsWithout),
        call[["split.probs"]],
        left,
        quote(num.vars)
      ))
    }
  }
  if ("n.cuts" %in% shared) {
    given <- read(eval(call[["n.cuts"]], env))
    left <- outcomeOwn(given)
    if (length(left) > 0L) {
      kept <- given[names(given) %not_in% left]
      call[["n.cuts"]] <- if (length(kept) > 0L) kept
    }
  }
  if ("bart_args" %in% shared) {
    entries <- read(readBartArgs(call[["bart_args"]], env))
    given <- list(
      split.probs = read(readSplitProbs(entries[["split.probs"]], 1L, env)),
      n.cuts = entries[["n.cuts"]]
    )
    for (name in names(given)) {
      value <- given[[name]]
      left <- outcomeOwn(value)
      if (length(left) > 0L) {
        kept <- value[names(value) %not_in% left]
        call <- withBartArgsEntry(
          call,
          entries,
          name,
          if (length(kept) > 0L) kept
        )
      }
    }
  }
  call
}

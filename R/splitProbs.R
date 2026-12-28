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
## does not export, for trees that split on the columns of 'x'. A prior is given
## there as the call that writes it, and is made here as dbarts makes it: in its
## vocabulary, where the call was written, which a function's dots can have it from.
readBartArgs <- function(expr, env, x = matrix(0, 1L, 1L)) {
  if (is.null(expr)) {
    return(list())
  }
  read <- utils::getFromNamespace("evaluate_bart_args", "stan4bart")
  written <- read(expr, env)
  if (inherits(written$value, "bart_args_from_predictors")) {
    return(written$value$settings(x))
  }
  lapply(as.list(written$value), function(entry) {
    if (is.call(entry)) readPrior(entry, written$env, x) else entry
  })
}

## The prior that the call 'expr' writes, read in 'env'
readPrior <- function(expr, env, x) {
  vocabulary <- c(
    dbarts::dbartsPriors,
    dbarts::dbartsForests["monotone"],
    num.vars = ncol(x),
    numvars = ncol(x)
  )
  eval(expr, vocabulary, env)
}

## A 'bart_args' that 'settings' makes from the predictors of the trees, which
## stan4bart gives it once it has them, less the rows it leaves out
bartArgsFrom <- function(settings) {
  utils::getFromNamespace("bart_args_from_predictors", "stan4bart")(settings)
}

## 'expr' read ahead of the fit that reads it and says what is wrong with it: NULL
## where it stops
readAhead <- function(expr) {
  withSeedKept(suppressWarnings(tryCatch(expr, error = function(e) NULL)))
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

## The settings of the trees that a call has and bartc puts in 'bart_args'
treeSettings <- c(
  "n.trees",
  "k",
  "power",
  "base",
  "keepTrees",
  "split.probs",
  "n.cuts"
)

## The value of 'name', one of treeSettings that 'args' has, read in 'env' for trees
## that split on the columns of 'x'
readTreeSetting <- function(name, args, env, x = matrix(0, 1L, 1L)) {
  expr <- args[[name]]
  if (name == "split.probs") {
    return(readSplitProbs(expr, ncol(x), env))
  }
  value <- if (name == "k" && isPriorCall(expr)) expr else eval(expr, env)
  if (is.null(value) && name %in% c("n.trees", "power", "base", "n.cuts")) {
    stop(
      "'",
      name,
      "' cannot be NULL; leave it out for the default",
      call. = FALSE
    )
  }
  if (name == "k" && is.symbol(value)) {
    stop(
      "'k' is a bare name, which is not taken as a prior; write k = chi(1.25, Inf) directly in the call, ",
      "or give dbartsPriors$chi(1.25, Inf) or the string \"chi(1.25, Inf)\" instead",
      call. = FALSE
    )
  }
  if (is.call(value)) readPrior(value, env, x) else value
}

## A stan4bart fit's 'call' with the treeSettings of 'args', the call of a fitter,
## read in 'env', in its 'bart_args', which governs where it has them too. 'added'
## names the predictors that bartc adds to the caller's. A 'prob' is the prior
## probability of a split on 'treatment', one of them.
withTreeSettings <- function(
  call,
  args,
  env,
  added = character(),
  prob = NULL,
  treatment = NULL
) {
  bartArgs <- call[["bart_args"]]
  ## a NULL for one of these leaves it out
  isLeftOut <- function(name) {
    name %in%
      c("split.probs", "k", "keepTrees") &&
      isTRUE(readAhead(is.null(eval(args[[name]], env))))
  }
  given <- Filter(Negate(isLeftOut), intersect(treeSettings, names(args)))
  own <- if (length(given) > 0L) readAhead(readBartArgs(bartArgs, env))
  ## one that both have alike is used as asked
  isUsed <- vapply(
    given,
    function(name) {
      name %not_in%
        names(own) ||
        identical(own[[name]], readAhead(readTreeSetting(name, args, env)))
    },
    NA
  )
  reportGoverned(given[!isUsed], given[isUsed])
  given <- setdiff(given, names(own))
  if (length(given) == 0L && is.null(prob)) {
    return(call)
  }

  call[["bart_args"]] <- bartArgsFrom(function(x) {
    entries <- readBartArgs(bartArgs, env, x)
    for (name in given) {
      entries[name] <- list(readTreeSetting(name, args, env, x))
    }
    if ("n.cuts" %in% given) {
      entries$n.cuts <- cutsWithAddedColumns(
        entries$n.cuts,
        colnames(x),
        added
      )
    }
    if (!is.null(prob)) {
      own <- readSplitProbs(entries$split.probs, ncol(x), env)
      entries$split.probs <- splitProbsWithTreatment(prob, own, x, treatment)
    }
    entries
  })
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
  given <- readAhead({
    entries <- if (isStan4bart) readBartArgs(bartArgs, env)
    if ("split.probs" %in% names(entries)) {
      splitProbs <- entries$split.probs
    }
    readSplitProbs(splitProbs, 1L, env)
  })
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
  outcomeOwn <- function(given) {
    named <- if (is.numeric(given)) names(given)
    named <- unique(named[isTreatment(named) | grepl("^(ps)+$", named)])
    if (length(named) == 0L) {
      return(named)
    }
    confounders <- call[["confounders"]]
    own <- readAhead(eval(confounders, data, env))
    setdiff(named, c(all.vars(confounders), colnames(own)))
  }
  if ("split.probs" %in% shared) {
    left <- outcomeOwn(readAhead(readSplitProbs(
      call[["split.probs"]],
      1L,
      env
    )))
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
    given <- readAhead(eval(call[["n.cuts"]], env))
    left <- outcomeOwn(given)
    if (length(left) > 0L) {
      kept <- given[names(given) %not_in% left]
      call[["n.cuts"]] <- if (length(kept) > 0L) kept
    }
  }
  if ("bart_args" %in% shared) {
    bartArgs <- call[["bart_args"]]
    entries <- readAhead(readBartArgs(bartArgs, env))
    left <- Filter(
      length,
      lapply(
        entries[names(entries) %in% c("split.probs", "n.cuts")],
        outcomeOwn
      )
    )
    if (length(left) > 0L) {
      call[["bart_args"]] <- bartArgsFrom(function(x) {
        entries <- readBartArgs(bartArgs, env, x)
        for (name in names(left)) {
          kept <- names(entries[[name]]) %not_in% left[[name]]
          entries[[name]] <- if (any(kept)) entries[[name]][kept]
        }
        entries
      })
    }
  }
  call
}

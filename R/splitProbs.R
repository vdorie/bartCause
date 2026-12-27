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
## does not export: a prior among them is the call that writes it
readBartArgs <- function(expr, env) {
  if (is.null(expr)) {
    return(list())
  }
  read <- get("evaluate_bart_args", envir = asNamespace("stan4bart"))
  as.list(read(expr, env)$value)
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
        "'treatment.split.prob' cannot be used with a 'split.probs' without names, which has a ",
        "value for the treatment too. Name the values, as in c(x1 = 2, .default = 1), or leave out ",
        "one of them",
        call. = FALSE
      )
    }
    return(invisible(NULL))
  }
  twice <- names(given)[isTreatment(names(given))]
  if (length(twice) > 0L) {
    stop(
      "'treatment.split.prob' and 'split.probs' both say how often trees split on the treatment, ",
      "'split.probs' by its value for ",
      paste0("'", twice, "'", collapse = ", "),
      ". Leave out one of them",
      call. = FALSE
    )
  }
  invisible(NULL)
}

## The split.probs, one value for each column of the model matrix 'x', under which
## a split is on the treatment with probability 'prob'. 'flipped' is 'x' with every
## row at the other treatment: the treatment's columns are those that differ, one
## made from it, as I(z * x1), included, and have equal parts of 'prob'. The others
## have the rest, in the proportions of 'given', a split.probs as readSplitProbs has
## it.
splitProbsWithTreatment <- function(prob, given, x, flipped) {
  columns <- colnames(x)
  isTreatment <- vapply(
    seq_along(columns),
    function(j) {
      is <- as.vector(x[, j])
      other <- as.vector(flipped[, j])
      !identical(is.na(is), is.na(other)) || any(is != other, na.rm = TRUE)
    },
    NA
  )
  ## a name is a column's, or a term's for each of its columns
  isOfTreatment <- function(name) {
    name %in%
      columns[isTreatment] |
      name %not_in%
        columns &
        vapply(
          name,
          function(term) {
            any(startsWith(columns[isTreatment], paste0(term, ".")))
          },
          NA,
          USE.NAMES = FALSE
        )
  }
  refuseTreatmentSplitTwice(given, isOfTreatment)

  if (is.null(names(given))) {
    if (length(given) == 0L) {
      given <- 1
    }
    values <- rep_len(given, length(columns))
  } else {
    read <- get("valuesByColumnName", envir = asNamespace("dbarts"))
    ofTreatment <- structure(
      numeric(sum(isTreatment)),
      names = columns[isTreatment]
    )
    values <- read(c(given, ofTreatment), x, "split probabilities")
  }
  others <- values[!isTreatment]
  get("refuseInvalidSplitProbabilities", envir = asNamespace("dbarts"))(others)

  values[!isTreatment] <- (1 - prob) * others / sum(others)
  values[isTreatment] <- prob / sum(isTreatment)
  structure(values, names = columns)
}

## What is inside the bart() term of 'e', the right side of a formula
insideBartTerm <- function(e) {
  if (!is.call(e)) {
    return(NULL)
  }
  if (identical(e[[1L]], quote(bart))) {
    return(e[[2L]])
  }
  for (part in as.list(e)[-1L]) {
    inside <- insideBartTerm(part)
    if (!is.null(inside)) {
      return(inside)
    }
  }
  NULL
}

## A stan4bart fit's 'call', read in 'env', whose trees split on 'treatment', the
## name of a column of its data, with probability 'prob'
withTreatmentSplitsInBartArgs <- function(call, env, prob, treatment) {
  ## the predictors of the trees, as stan4bart builds them from the bart() term
  formula <- stats::as.formula(
    call("~", insideBartTerm(call[[2L]][[3L]])),
    environment(call[[2L]])
  )
  data <- eval(call$data, envir = env)
  data <- data[callRows(call, data, env), , drop = FALSE]
  predictors <- function(data) {
    dbarts::dbartsData(
      formula,
      data = data,
      factors = "categorical",
      keep.data = FALSE
    )@x
  }
  x <- predictors(data)
  data[[treatment]] <- otherTreatment(data[[treatment]])
  flipped <- predictors(data)

  written <- call[["bart_args"]]
  entries <- readBartArgs(written, env)
  given <- readSplitProbs(entries[["split.probs"]], ncol(x), env)
  if (isListCall(written)) {
    entries <- as.list(written)[-1L]
  }
  entries[["split.probs"]] <- splitProbsWithTreatment(prob, given, x, flipped)
  call[["bart_args"]] <- as.call(c(list(quote(list)), entries))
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
    readSplitProbs(
      if (isStan4bart) {
        readBartArgs(bartArgs, env)[["split.probs"]]
      } else {
        splitProbs
      },
      1L,
      env
    ),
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

## The propensity model's 'call', read in 'env', whose split.probs, for the trees
## of dbarts or in 'bart_args' for those of stan4bart, leaves out what it names of
## the outcome model's own columns: those that 'isTreatment' says, and the
## propensity score.
withoutOutcomeSplitProbs <- function(call, env, data, isTreatment) {
  outcomeOwn <- function(given) {
    named <- if (is.numeric(given)) names(given)
    named <- unique(named[isTreatment(named) | grepl("^(ps)+$", named)])
    if (length(named) == 0L) {
      return(named)
    }
    confounders <- call[["confounders"]]
    own <- tryCatch(
      withSeedKept(suppressWarnings(eval(confounders, data, env))),
      error = function(e) NULL
    )
    setdiff(named, c(all.vars(confounders), colnames(own)))
  }
  read <- function(expr) {
    withSeedKept(suppressWarnings(tryCatch(expr, error = function(e) NULL)))
  }
  if (!is.null(call[["split.probs"]])) {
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
  written <- call[["bart_args"]]
  if (!is.null(written)) {
    entries <- read(readBartArgs(written, env))
    given <- read(readSplitProbs(entries[["split.probs"]], 1L, env))
    left <- outcomeOwn(given)
    if (length(left) > 0L) {
      if (isListCall(written)) {
        entries <- as.list(written)[-1L]
      }
      entries[["split.probs"]] <- given[names(given) %not_in% left]
      call[["bart_args"]] <- as.call(c(list(quote(list)), entries))
    }
  }
  call
}

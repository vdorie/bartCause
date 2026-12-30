## The arguments that say what the model of a fit is, and not how it is fit
modelArguments <- c(
  "response",
  "treatment",
  "confounders",
  "parametric",
  "data",
  "subset",
  "weights",
  "offset",
  "group.by",
  "use.ranef"
)

## The model of a fit, read once from 'call', which has bartc's arguments for it as
## expressions of 'env': the outcome's or, where not 'isOutcome', the propensity
## model's, whose response is the treatment. It has one data frame, 'data', the
## positions of its 'rows' that are modeled, and the terms of the formula: the
## 'trees' are those that trees split on, the 'linear' ones those of a parametric
## part, 'treesAfter' of which come before the trees, and 'group' is group.by's
## column. 'treatment' and 'p.score' name the
## columns that bartc adds to the caller's predictors, 'missingRows' the rows
## modeled that have no response, and 'arguments' are what a fit's call has beside
## its formula. 'offset' has the values at both treatments, as resolveOffset has
## them, and 'columns.other' those of the columns that depend on the treatment.
## 'rows.trt' are the rows of the propensity scores, one for each row modeled.
readModel <- function(
  call,
  env,
  isOutcome,
  offset = NULL,
  p.score = NULL,
  rows.trt = NULL,
  columns.other = NULL
) {
  for (argument in c(if (isOutcome) "response", "treatment", "confounders")) {
    if (is.null(call[[argument]])) {
      stop("'", argument, "' variable must be specified")
    }
  }
  given <- call
  call <- call[c(TRUE, names(call)[-1L] %in% modelArguments)]
  use.ranef <- eval(call[["use.ranef"]], env)
  isRandom <- is.null(use.ranef) || use.ranef
  data <- if (!is.null(call[["data"]])) eval(call[["data"]], env)
  isTable <- is.data.frame(data)
  read <- if (isTable) modelOfTable else modelOfValues
  model <- read(call, data, env, isRandom, isOutcome)
  env <- new.env(parent = env)

  rows <- normalizeBCFSubset(
    eval(model$subset, model$data, env),
    nrow(model$data),
    rownames(model$data)
  )
  if (!is.null(rows.trt) && !identical(rows, rows.trt)) {
    stop(
      "the propensity scores are for other rows (",
      length(rows.trt),
      ") than the response model (",
      length(rows),
      "); both need the same rows",
      call. = FALSE
    )
  }
  if (!is.null(p.score)) {
    name <- freeName("ps", c(names(model$data), model$read))
    model$data[[name]] <- replace(numeric(nrow(model$data)), rows, p.score)
    model$p.score <- name
  }
  model$treesAfter <- length(model$linear)
  if (isOutcome) {
    response <- eval(model$response, model$data, env)
    model$missingRows <- is.na(as.vector(response))[rows]
    added <- lapply(c(model$treatment, model$p.score), as.name)
    model$trees <- if (length(model$linear) > 0L) {
      c(model$trees, added)
    } else if (isTable) {
      c(model$trees, rev(added))
    } else {
      c(added[1L], model$trees, added[-1L])
    }
    if (length(model$linear) > 0L) {
      model$linear <- c(added, model$linear)
      model$treesAfter <- length(if (isTable) added else model$linear)
    }
  }

  if (!identical(model$data, data)) {
    name <- freeName("data", c(names(model$data), model$read, all.vars(given)))
    env[[name]] <- model$data
    call[["data"]] <- as.name(name)
  }
  if (!is.null(offset)) {
    env$.bartc.offset <- offset$is
  }
  model$arguments <- list(
    data = call[["data"]],
    subset = model$subset,
    weights = model$weights,
    offset = if (!is.null(offset)) quote(.bartc.offset)
  )
  model$arguments <- Filter(Negate(is.null), model$arguments)
  c(model, namedList(rows, env, isRandom, offset, columns.other))
}

## 'stem', or it repeated until it is none of the names 'taken'
freeName <- function(stem, taken) {
  name <- stem
  while (name %in% taken) {
    name <- paste0(name, stem)
  }
  name
}

## The model of a call whose variables are columns of the data frame 'data', or
## are found from 'env'. 'read' are the names of what it reads.
modelOfTable <- function(call, data, env, isRandom, isOutcome) {
  call <- withEquationsRead(call, data, env)
  if (!is.null(call[["group.by"]])) {
    withGroups <- if (isRandom) withRandomGroups else withFixedGroups
    grouped <- withGroups(call, data, env)
    call <- grouped$call
    data <- grouped$data
  }
  treatment <- call[["treatment"]]
  read <- namesRead(call, env, "data")
  equations <- call[c("confounders", "parametric")]
  if (isOutcome) {
    ## the fits set the treatment by its column of the data
    name <- if (is.symbol(treatment)) {
      as.character(treatment)
    } else {
      make.names(deparse1(treatment))
    }
    while (!is.symbol(treatment) && name %in% c(names(data), read)) {
      name <- paste0(name, "_")
    }
    if (name %not_in% names(data)) {
      data[[name]] <- oneColumn(eval(treatment, data, env))
    }
    swap <- list(from = treatment, to = as.name(name))
    equations <- lapply(as.list(equations), swapTerms, list(swap))
  }
  list(
    response = if (isOutcome) call[["response"]] else treatment,
    treatment = if (isOutcome) name,
    trees = list(equations[["confounders"]]),
    linear = if (!is.null(call[["parametric"]])) {
      list(equations[["parametric"]])
    },
    group = call[["group.by"]],
    data = data,
    subset = call[["subset"]],
    weights = call[["weights"]],
    read = read
  )
}

## The model of a call without a data frame, whose arguments are vectors and
## matrices, found in 'data', a list, or from 'env'
modelOfValues <- function(call, data, env, isRandom, isOutcome) {
  if (!is.null(data)) {
    env <- list2env(data, parent = env)
  }
  valueOf <- function(argument) eval(call[[argument]], env)
  treatment <- treatmentCoded(valueOf("treatment"))
  confounders <- valueOf("confounders")
  parametric <- valueOf("parametric")
  hasParametric <- !is.null(call[["parametric"]])

  linear <- if (hasParametric) columnLabels(parametric)
  trees <- columnLabels(confounders, if (hasParametric) "_bart" else "")
  isTwice <- trees %in% linear
  trees[isTwice] <- paste0(trees[isTwice], "_bart")
  predictors <- c(trees, linear)
  name <- if (isOutcome) {
    written <- attr(treatment, "written")
    literalTreatmentName(
      if (is.null(written)) call[["treatment"]] else written,
      predictors
    )
  } else {
    freeName("z", predictors)
  }
  data <- as.data.frame(
    if (hasParametric) {
      cbind(treatment, confounders, parametric)
    } else {
      cbind(treatment, confounders)
    }
  )
  names(data) <- c(name, predictors)
  if (isOutcome) {
    ## beside the others and not bound to them, which keeps the class of a factor
    response <- data.frame(valueOf("response"), stringsAsFactors = FALSE)
    names(response) <- freeName("y", predictors)
    data <- cbind(response, data)
  }

  group <- weights <- NULL
  if (!is.null(call[["group.by"]])) {
    groups <- valueOf("group.by")
    checkGroupByLength(groups, nrow(data))
    group <- freeName("g", names(data))
    data[[group]] <- if (isRandom) groups else asGroups(groups)
    group <- as.name(group)
  }
  if (!is.null(call[["weights"]])) {
    weights <- freeName("wts", names(data))
    data[[weights]] <- valueOf("weights")
    weights <- as.name(weights)
  }
  list(
    response = as.name(names(data)[1L]),
    treatment = if (isOutcome) name,
    trees = lapply(trees, as.name),
    linear = lapply(linear, as.name),
    group = group,
    data = data,
    subset = valueOf("subset"),
    weights = weights
  )
}

## The 'call' of a model with varying intercepts, its groups a column of the 'data'
## under a name that nothing in the call uses, as the mixed-model fitters look for
## them in the model frame. A column given as group.by stays what it is.
withRandomGroups <- function(call, data, env) {
  expr <- call[["group.by"]]
  groups <- getGroupBy(expr, data, env)
  if (!is.symbol(expr) || as.character(expr) %not_in% names(data)) {
    name <- freeName("g", c(names(data), namesRead(call, env)))
    data[[name]] <- groups
    call[["group.by"]] <- as.name(name)
  }
  list(call = call, data = data)
}

## The formula of a 'model', whose trees are of a bart() term where 'hasBartTerm'
modelFormula <- function(model, hasBartTerm = FALSE) {
  trees <- if (hasBartTerm) {
    list(call("bart", sumOf(model$trees)))
  } else {
    model$trees
  }
  right <- sumOf(append(model$linear, trees, model$treesAfter))
  if (!is.null(model$group)) {
    ## last, as groups are a predictor or have an intercept each
    right <- call(
      "+",
      right,
      if (model$isRandom) call("(", call("|", 1, model$group)) else model$group
    )
  }
  eval(call("~", model$response, right), model$env)
}

## The call of 'fn', a fitting function as an expression, for a 'model'
modelCall <- function(model, fn) {
  formula <- modelFormula(model, identical(fn, quote(stan4bart::stan4bart)))
  as.call(c(fn, formula, model$arguments))
}

## Whether only stan4bart fits a 'model': one with a parametric part or a varying
## intercept
isSemiparametric <- function(model) {
  length(model$linear) > 0L || (!is.null(model$group) && model$isRandom)
}

## 'fitCall', the call of a fit, with the arguments of 'call' that are for how a
## model is fit and that 'accepted' has
withSettings <- function(fitCall, call, accepted) {
  settings <- as.list(call)[-1L]
  accepted <- setdiff(accepted, modelArguments)
  settings <- settings[names(settings) %in% accepted]
  fitCall[names(settings)] <- settings
  fitCall
}

## 'fitCall', the call of a fit by dbarts::bart, with the arguments of 'call' that
## it takes, in the spellings of 1.0-0, and as 'notUsed' the others, with why
withBartSettings <- function(fitCall, call, binary, accepted) {
  translated <- translateRetiredBartArguments(call, binary)
  given <- setdiff(names(translated$call), "")
  known <- c(
    names(formals(dbarts::bart)),
    names(formals(dbarts::dbartsControl))
  )
  notUsed <- translated$notUsed
  dropped <- setdiff(given, c(known, responseMethodArguments()))
  notUsed[dropped] <- "not an argument of dbarts::bart or dbartsControl"
  fitCall <- withSettings(fitCall, translated$call, accepted)
  fitCall$verbose <- FALSE
  if (is.null(fitCall[["n.chains"]])) {
    fitCall[["n.chains"]] <- 10L
  }
  list(call = fitCall, notUsed = notUsed)
}

## The fit by stan4bart of a 'model' that stan4bartModel has made ready, with the
## settings of 'call', read in 'env', and the arguments 'rows' that say which others
## it predicts. A 'prob' is the prior probability of a split on the treatment.
fitStan4bart <- function(
  model,
  call,
  env,
  rows = list(),
  prob = NULL
) {
  fitCall <- model$call
  fitCall[names(rows)] <- rows
  fitCall$verbose <- -1L
  settings <- setdiff(names(formals(stan4bart::stan4bart)), names(rows))
  fitCall <- withSettings(fitCall, call, settings)
  isOutcome <- !is.null(model$treatment)
  fitCall <- addStan4BartSamplingArguments(
    fitCall,
    call,
    env,
    residualScale = isOutcome
  )
  fitCall <- withTreeSettings(
    fitCall,
    call,
    env,
    added = c(model$treatment, model$p.score),
    prob = prob,
    treatment = model$treatment
  )
  withSecondInterceptRefused(
    eval(fitCall, model$env),
    if (model$isRandom && !is.null(model$group)) as.character(model$group)
  )
}

## A 'model' as stan4bart is given it: 'call' is its call so far, with an outcome
## that is found in the data, and a row that is missing its group at a group of its
## own, which the added 'groupColumns' hold.
stan4bartModel <- function(model) {
  requireStan4bart()
  call <- modelCall(model, quote(stan4bart::stan4bart))
  asColumn <- withOutcomeAsColumn(call, model$env)
  own <- withOwnGroups(asColumn$call, asColumn$env)
  model$call <- own$call
  model$env <- own$env
  model$data <- eval(own$call$data, own$env)
  model$groupColumns <- own$columns
  if (!is.null(model$group)) {
    model$group <- as.name(groupName(own$call))
  }
  model
}

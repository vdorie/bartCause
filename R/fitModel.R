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

## The equations and the groups of the propensity model of 'rows': those that it
## was given, without the terms that read the treatment, that model's response.
## With every variable that the treatment is computed from among its predictors the
## model has its answer there, and is without these too. 'lost' and 'madeOf' name
## the variables that no equation has any longer, the latter those of the treatment.
propensityTerms <- function(rows) {
  arguments <- c(confounders = "confounders", parametric = "parametric")
  given <- lapply(arguments, ofModel, rows = rows, of = "equations", "trt")
  given <- Filter(Negate(is.null), given)
  group <- rows$groupOf$trt$name
  ## the variables of a term, by the names that the caller has for them
  sources <- function(e) {
    if (is.symbol(e)) {
      name <- as.character(e)
      of <- c(rows$made[name], rows$groups[name])
      of <- Filter(Negate(is.null), of)
      if (length(of) == 0L) {
        return(name)
      }
      e <- of[[1L]]$expr
    }
    e <- inColumns(e, rows, names(rows$parts))
    union(all.vars(withoutElements(e)), columnsMadeOf(e, rows$table, rows$env))
  }
  ## a term that is taken out of a sum, as after a '.', is not read
  readBy <- function(expr) {
    terms <- expandedTerms(withoutBars(expr))
    of <- unlist(lapply(terms, function(e) lapply(variablesOf(e), sources)))
    intersect(of, names(rows$table))
  }
  exprs <- lapply(given, `[[`, "expr")
  read <- unique(unlist(lapply(
    c(exprs, if (!is.null(group)) as.name(group)),
    readBy
  )))
  isAnswer <- length(rows$treatmentFrom) > 0L &&
    all(rows$treatmentFrom %in% read)
  answers <- if (isAnswer) rows$treatmentFrom
  ofTreatment <- c(names(rows$sets), answers)
  ## a term with the treatment's name in it is known by its values: a function's own
  ## argument can have that name
  isOfTreatment <- function(e) {
    text <- if (is.symbol(e)) as.character(e) else deparse1(e)
    isVariable <- is.symbol(e) && is.null(rows$made[[text]])
    text %in%
      c(rows$reads, rows$computed) ||
      isTRUE(rows$groups[[text]]$reads) ||
      any(sources(e) %in% if (isVariable) ofTreatment else answers)
  }
  reads <- function(e) any(vapply(variablesOf(e), isOfTreatment, NA))
  kept <- lapply(exprs, withoutTreatmentTerms, reads)
  ## an intercept is no confounder
  if (length(all.vars(kept$confounders)) == 0L) {
    left <- Filter(isOfTreatment, variablesOf(exprs$confounders))[[1L]]
    ## the columns of cbind(x, z * x), each as a term
    columns <- if (is.call(left) && identical(left[[1L]], quote(cbind))) {
      lapply(givenArguments(left), function(e) {
        if (is.call(e)) call("I", e) else e
      })
    }
    stop(
      "the propensity score model has no confounders: it leaves out the terms ",
      "that read the treatment, as '",
      deparse1(left),
      "' does; ",
      if (is.null(columns)) {
        "add a confounder that does not"
      } else {
        paste0("write its columns as terms, ", deparse1(sumOf(unname(columns))))
      },
      ", or use method.trt = \"none\"",
      call. = FALSE
    )
  }
  if (!is.null(group) && reads(as.name(group))) {
    group <- NULL
  }
  has <- unlist(lapply(c(kept, if (!is.null(group)) as.name(group)), readBy))
  ## a matrix in a call without data is there as its columns
  isThere <- function(name) all(colnames(rows$table[[name]]) %in% has)
  isMatrix <- vapply(rows$table[read], function(x) length(dim(x)) == 2L, NA)
  has <- c(has, Filter(isThere, read[isMatrix & !rows$hasData]))
  ## a column that only the treatment's own expression names was no confounder
  named <- lapply(given, function(of) {
    all.vars(inColumns(of$written, rows, names(rows$parts)))
  })
  madeOf <- if (isAnswer) intersect(rows$treatmentFrom, unlist(named))
  isOwn <- madeOf %in% rows$given
  madeOf[!isOwn] <- vapply(rows$parts[madeOf[!isOwn]], deparse1, "")
  list(
    confounders = kept$confounders,
    parametric = kept$parametric,
    group = group,
    lost = setdiff(read, c(ofTreatment, has)),
    madeOf = madeOf
  )
}

## The model of a fit: the outcome's, 'model' "rsp", or the propensity model, "trt",
## whose response is the treatment. The 'trees' are the terms that trees split on,
## the 'linear' ones those of a parametric part, and 'group' is group.by's column.
## 'treatment' and 'p.score' name the columns that bartc adds to the caller's
## predictors, 'missingRows' the 'rows' modeled that have no response, and
## 'arguments' are what a fit's call has beside its formula, to be read in 'env', a
## child of the 'from' that the settings are read in, whose names are 'taken'.
## 'other' is the table with each row at the treatment it did not get, NULL where the
## treatment's is the only column of it that differs.
modelOf <- function(
  rows,
  model,
  from,
  p.score = NULL,
  weights = NULL,
  taken = character()
) {
  isOutcome <- model == "rsp"
  terms <- if (isOutcome) {
    of <- c(confounders = "confounders", parametric = "parametric")
    of <- lapply(of, ofModel, rows = rows, of = "equations", "rsp")
    c(lapply(of, `[[`, "expr"), list(group = rows$groupOf$rsp$name))
  } else {
    propensityTerms(rows)
  }
  kept <- rows$keptBy[[model]]
  if (!is.null(p.score)) {
    kept.trt <- if ("trt" %in% rows$models) rows$keptBy$trt else rows$kept
    if (!identical(kept, kept.trt)) {
      stop(
        "the propensity scores are for other rows (",
        length(kept.trt),
        ") than the response model (",
        length(kept),
        "); both need the same rows",
        call. = FALSE
      )
    }
    name.p.score <- freeName("ps", c(names(rows$table), rows$taken))
    rows$table[[name.p.score]] <- replace(numeric(rows$n), kept, p.score)
  } else {
    name.p.score <- NULL
  }
  result <- list(
    response = as.name(if (isOutcome) rows$response else rows$treatment),
    trees = list(terms$confounders),
    linear = if (!is.null(terms$parametric)) list(terms$parametric),
    group = if (!is.null(terms$group)) as.name(terms$group),
    isRandom = !is.null(terms$group) && !rows$groupOf[[model]]$isFixed,
    data = rows$table,
    rows = kept,
    offset = rows$offsets[[model]]
  )
  if (isOutcome) {
    result$treatment <- rows$treatment
    result$p.score <- name.p.score
    result$missingRows <- is.na(rows$table[[rows$response]])[kept]
    changing <- c(names(rows$sets), rows$reads, rows$computed)
    changing <- setdiff(changing, rows$treatment)
    read <- unlist(lapply(terms[c("confounders", "parametric")], variablesOf))
    if (any(vapply(read, deparse1, "") %in% changing)) {
      result$other <- atArm(rows, 1L - rows$z$arm)
    }
    added <- lapply(c(rows$treatment, name.p.score), as.name)
    result$trees <- c(result$trees, rev(added))
    if (length(result$linear) > 0L) {
      result$linear <- c(added, result$linear)
    }
  }
  result$notes <- terms[c("lost", "madeOf")]

  ## the formula finds what is no column among what the terms read, and the
  ## settings of the fit are the caller's
  result$env <- new.env(parent = from)
  result$termsEnv <- new.env(parent = rows$env)
  data <- freeName("data", taken)
  result$env[[data]] <- result$data
  result$arguments <- list(data = as.name(data))
  if (!identical(kept, seq_len(rows$n))) {
    result <- withArgument(result, "subset", kept)
  }
  if (!is.null(weights)) {
    result <- withArgument(result, "weights", weights)
  }
  if (!is.null(result$offset)) {
    result <- withArgument(result, "offset", result$offset$is)
  }
  result
}

## A 'model' with the 'value' of one of its 'arguments', which a fit looks for in
## its data and then beside its formula
withArgument <- function(model, argument, value) {
  name <- paste0(".bartc.", argument)
  model$env[[name]] <- model$termsEnv[[name]] <- value
  model$arguments[[argument]] <- as.name(name)
  model
}

## 'stem', with 'suffix' after it until it is none of the names 'taken'
freeName <- function(stem, taken, suffix = stem) {
  name <- stem
  while (name %in% taken) {
    name <- paste0(name, suffix)
  }
  name
}

## The formula of a 'model', whose trees are of a bart() term where 'hasBartTerm'
modelFormula <- function(model, hasBartTerm = FALSE) {
  trees <- if (hasBartTerm) {
    list(call("bart", sumOf(model$trees)))
  } else {
    model$trees
  }
  right <- sumOf(c(model$linear, trees))
  if (!is.null(model$group)) {
    ## last, as groups are a predictor or have an intercept each
    right <- call(
      "+",
      right,
      if (model$isRandom) call("(", call("|", 1, model$group)) else model$group
    )
  }
  eval(call("~", model$response, right), model$termsEnv)
}

## The call of 'fn', a fitting function as an expression, for a 'model'
modelCall <- function(model, fn) {
  formula <- modelFormula(model, identical(fn, quote(stan4bart::stan4bart)))
  as.call(c(fn, formula, model$arguments))
}

## Whether only stan4bart fits a 'model': one with a parametric part or a varying
## intercept
isSemiparametric <- function(model) {
  length(model$linear) > 0L || model$isRandom
}

## Whether a 'model' has groups with coefficients of their own, which glmer fits
isMixedModel <- function(model) {
  model$isRandom || any(vapply(model$linear, hasBarTerm, NA))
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
## it takes but for those 'leftOut', in the spellings of 1.0-0, and as 'notUsed' the
## others, with why
withBartSettings <- function(fitCall, call, binary, leftOut = character()) {
  translated <- translateRetiredBartArguments(call, binary)
  given <- setdiff(names(translated$call), "")
  ## bart still takes the mixture of tree moves, in its '...'
  known <- c(names(formals(dbarts::bart)), "proposal.probs")
  notUsed <- translated$notUsed
  dropped <- setdiff(given, c(known, responseMethodArguments()))
  notUsed[dropped] <- "not an argument of dbarts::bart"
  fitCall <- withSettings(fitCall, translated$call, setdiff(known, leftOut))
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
    if (model$isRandom) as.character(model$group)
  )
}

## A 'model' as stan4bart is given it: a row that is missing its group is at a group
## of its own (withNewLevels), so that its response informs its group's effect, the
## trees and the groups' spread. The groups read a copy of the variable, which holds
## the new levels, so that the variable itself is what the rest of the model reads.
## 'copies' has by the name of each the variable it copies.
stan4bartModel <- function(model) {
  requireStan4bart()
  data <- model$data
  terms <- c(model$linear, model$trees)
  if (!is.null(model$group) && model$isRandom) {
    terms <- c(terms, call("|", 1, model$group))
  }
  groups <- unlist(lapply(terms, function(e) parametricVariables(e)$groups))
  isMissing <- function(name) anyNA(data[[name]][model$rows])
  copied <- Filter(isMissing, intersect(groups, names(data)))
  for (name in copied) {
    copy <- freeName(paste0(name, ".group"), names(data), "_")
    data[[copy]] <- as.factor(withNewLevels(data[[name]], name, rownames(data)))
    if (!is.null(model$other)) {
      model$other[[copy]] <- data[[copy]]
    }
    inBars <- function(e) {
      if (isBar(e)) {
        e[[3L]] <- swapTerm(e[[3L]], as.name(name), as.name(copy))
      } else if (isFormulaOperator(e)) {
        e[-1L] <- lapply(as.list(e)[-1L], inBars)
      }
      e
    }
    model$linear <- lapply(model$linear, inBars)
    model$trees <- lapply(model$trees, inBars)
    if (model$isRandom && identical(model$group, as.name(name))) {
      model$group <- as.name(copy)
    }
    model$copies[[copy]] <- name
  }
  if (length(copied) > 0L) {
    model$data <- data
    model$env[[as.character(model$arguments$data)]] <- data
  }
  model$call <- modelCall(model, quote(stan4bart::stan4bart))
  model
}

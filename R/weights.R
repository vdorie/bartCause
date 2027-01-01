## bartc takes two weight vectors. 'weights' are population weights: a row's
## share of the population the effects are averaged over, read only in those
## averages (and by a glm propensity model). 'weights.rsp' are the response
## fit's own weights, read by dbarts under its weights.type. Each is one value
## per row of data, checked on the rows kept, which are those that an effect is
## estimated for, those with a missing response included. Returns NULL where the
## 'argument' of 'rows' is absent or NULL, else a list of the values on the rows
## kept ('value') and on every row of data ('full').
rowWeights <- function(rows, argument) {
  kept <- rows$keptBy$rsp
  value <- rows$values[[argument]]
  if (is.null(value)) {
    return(NULL)
  }
  full <- rowValues(value, rows$n)
  if (!is.numeric(full) || !is.null(dim(full))) {
    stop(
      "'",
      argument,
      "' must be a numeric vector with one value for each row",
      if (argument == "weights") {
        paste0(
          "; for a survey design, pass weights(design), with the strata among ",
          "the confounders and the clusters in group.by"
        )
      },
      call. = FALSE
    )
  }
  if (length(full) != rows$n) {
    stop(
      "'",
      argument,
      "' must have one value for each row (",
      rows$n,
      "), but its length is ",
      length(full),
      call. = FALSE
    )
  }
  value <- full[kept]
  if (anyNA(value)) {
    stop(
      "'",
      argument,
      "' is missing at ",
      listRows(kept[is.na(value)]),
      "; give every row a weight, or leave the rows out with subset",
      call. = FALSE
    )
  }
  isBad <- !is.finite(value) | value < 0
  if (any(isBad)) {
    stop(
      "'",
      argument,
      "' must be finite and non-negative, which ",
      listRows(kept[isBad]),
      if (sum(isBad) > 1L) " are not" else " is not",
      call. = FALSE
    )
  }
  if (sum(value) <= 0) {
    stop(
      "'",
      argument,
      "' must be positive for at least one of the rows modeled",
      call. = FALSE
    )
  }
  list(value = value, full = full, rows = kept)
}

## Whether the response 'y' is 0 or 1 in the rows that 'weights' do not leave out
zeroOneValues <- function(y, weights) {
  if (length(weights) > 0L) {
    y <- y[weights > 0]
  }
  is.logical(y) ||
    is.factor(y) && nlevels(y) == 2L ||
    is.numeric(y) && all(y[!is.na(y)] %in% c(0, 1))
}

## Stops for a response 'y' of a binary fit that has another value, also in a row
## of weight 0
refuseOtherThanZeroOne <- function(y) {
  if (!all(y %in% c(0, 1, NA, NaN))) {
    stop(
      "the response of a binary fit must be 0 or 1 in every row, also where the ",
      "weight is 0; give any other row a 0 or a 1, or leave it out with 'subset'",
      call. = FALSE
    )
  }
}

## "row 3" or "rows 3, 9", naming up to five
listRows <- function(rows) {
  paste0(
    if (length(rows) > 1L) "rows " else "row ",
    paste0(head(rows, 5L), collapse = ", "),
    if (length(rows) > 5L) paste0(" and ", length(rows) - 5L, " more") else ""
  )
}

## Whether a family, as written in a call or given in a list of arguments
## (an expression or its value), plainly says gaussian: the string, a family
## object, a call of gaussian(), or a name whose value is stats::gaussian, as
## glm takes it. Any other spelling is not read here.
familyIsPlainlyGaussian <- function(family, env) {
  if (is.character(family)) {
    return(identical(family, "gaussian"))
  }
  if (inherits(family, "family")) {
    return(identical(family$family, "gaussian"))
  }
  if (is.call(family)) {
    fn <- family[[1L]]
    if (
      is.call(fn) &&
        (identical(fn[[1L]], quote(`::`)) || identical(fn[[1L]], quote(`:::`)))
    ) {
      fn <- fn[[3L]]
    }
    return(identical(fn, quote(gaussian)))
  }
  if (is.symbol(family)) {
    value <- tryCatch(eval(family, env), error = function(e) NULL)
    if (identical(value, stats::gaussian)) {
      return(TRUE)
    }
    return(
      !is.symbol(value) &&
        !is.call(value) &&
        familyIsPlainlyGaussian(value, env)
    )
  }
  FALSE
}

## The population weights of a fit over every row an effect is estimated for,
## or NULL for equal weights. A fit made before bartc stored them, by bartCause
## 1.0-10, read its weights back from the response fit, which there had them
## as precisions; it is read as it was.
populationWeights <- function(object) {
  if ("weights" %in% names(object)) {
    return(object[["weights"]])
  }

  weights <- if (inherits(object$fit.rsp, "stan4bartFit")) {
    object$fit.rsp$weights
  } else {
    object$data.rsp@weights
  }
  if (length(weights) == 0L) NULL else weights
}

## Whether the population weights were stored over every row, which a fit made
## before bartc stored them does not have for its missing-response rows.
populationWeightsAreStored <- function(object) {
  "weights" %in% names(object)
}

## The response fit's own weights over every row an effect is estimated for, or
## NULL for an unweighted fit. A fit made before bartc stored them had one
## vector in both jobs, the response fit's precisions.
responseFitWeights <- function(object) {
  if ("weights.rsp" %in% names(object)) {
    object[["weights.rsp"]]
  } else {
    populationWeights(object)
  }
}

## Whether the response fit reads its weights as counts of identical rows
## (dbarts's weights.type = "frequency"); stan4bart reads them as precisions.
responseFitWeightsAreCounts <- function(object) {
  fit <- object$fit.rsp
  if (inherits(fit, "stan4bartFit") || is.null(fit)) {
    return(FALSE)
  }
  identical(fit[["weights.type"]], "frequency")
}

## Whether the 'weights.type' and the 'family' of a call, expressions of 'env', plainly
## say that a dbarts response fit reads its weights as counts. Without a type a binary
## or a count response has no other reading. The fit says so where the family is written
## otherwise.
weightsAreCounts <- function(weights.type, family, env) {
  if (!is.null(weights.type)) {
    return(isTRUE(pmatch(eval(weights.type, env), "frequency") == 1L))
  }
  isBinomialFamily(family) ||
    familyToken(family, env) %in% c("logistic", "nbinom")
}

## How many people each row stands for: its weight in a response fit that reads these
## as counts, and otherwise one. A count of 0 leaves a row out of that fit alone, so
## that one in an average is one person. A dbarts fit of a binary or a count response
## has no weights.type and reads counts.
peopleOfRows <- function(object) {
  people <- rep_len(1, length(object$trt))
  if (
    responseFitWeightsAreCounts(object) ||
      (!inherits(object$fit.rsp, "stan4bartFit") &&
        responseKind(object) %in% c("binary", "count") &&
        !is.null(object[["weights.rsp"]]))
  ) {
    counts <- responseFitWeights(object)
    people[counts > 0] <- counts[counts > 0]
  }
  people
}

## The people that a row of a binary or a count response is drawn as, of 'people'
## (see peopleOfRows): a whole number, and at least one.
drawnPeople <- function(people) {
  pmax(1, round(people))
}

## The factor each row's noise standard deviation is sigma times, in the
## response fit as fit: a precision weight w gives sigma / sqrt(w), and a row
## of weight 0 has no noise scale, so its draws are NA. A count c is c
## identical rows, each drawn as one unit at sigma; where the draws are of a
## row's average over its units ('average'), that average is at
## sigma / sqrt(c). NULL where every row is at sigma.
noiseScale <- function(object, average = FALSE) {
  weights <- responseFitWeights(object)
  if (is.null(weights)) {
    return(NULL)
  }

  scale <- if (responseFitWeightsAreCounts(object) && !average) {
    rep_len(1, length(weights))
  } else {
    1 / sqrt(weights)
  }
  scale[weights <= 0] <- NA_real_
  scale
}

## The noise variance, in units of sigma^2, of a weighted average of rows
## whose shares are 'shares' (summing to one), each row's noise in the
## response fit as fit: sum(a_i^2 / w_i). Kish's 1 / n_eff for an unweighted
## fit, it is free of the population weights' scale, and of the fit weights'
## too when they are precisions, which sigma's units follow. Rows of no share
## add nothing.
averageNoiseVariance <- function(shares, fitWeights) {
  if (is.null(fitWeights)) {
    return(sum(shares^2))
  }
  rows <- shares > 0
  sum(shares[rows]^2 / fitWeights[rows])
}

## Whether a group of a grouped fit has no population weight over the rows
## its estimand averages ('weights' and 'trt' on the group's rows), so that
## its estimate is NA, the other groups estimated.
groupHasNoWeight <- function(weights, trt, estimand) {
  if (is.null(weights)) {
    return(FALSE)
  }
  rows <- switch(
    estimand[1L],
    ate = rep_len(TRUE, length(trt)),
    att = trt > 0,
    atc = trt <= 0
  )
  !(sum(weights[rows]) > 0)
}

## The refusal of a treatment that is not binary, written from its values: a
## character treatment is shown the factor() call that states its treated
## value, and a missing value the way to leave its rows out.
treatmentMessage <- function(z, expr) {
  base <- "treatment must be binary and not missing: 0/1 or logical, or a factor of two levels"
  if (anyNA(z)) {
    return(paste0(base, "; leave such rows out with subset or na.action"))
  }
  if (is.character(z)) {
    values <- sort(unique(z))
    if (length(values) == 2L) {
      ## the values are written as code that parses, and a dots placeholder is
      ## not an expression the caller wrote
      code <- function(x) paste0(deparse(x), collapse = "")
      name <- if (isDotsElement(expr)) {
        "the treatment"
      } else {
        code(expr)
      }
      return(paste0(
        "treatment must be binary, and a character treatment does not say which value is treated: ",
        "write factor(",
        name,
        ", levels = ",
        code(rev(values)),
        ") if ",
        code(values[1L]),
        " is the treated one, or factor(",
        name,
        ", levels = ",
        code(values),
        ") if ",
        code(values[2L]),
        " is, or 0/1"
      ))
    }
    return(paste0(
      "treatment must be binary: a character treatment has ",
      length(values),
      " values; give a factor of two levels, with the untreated value first, or 0/1"
    ))
  }
  base
}

## A treatment given as a matrix or a data frame of one column, as the vector
## it holds; anything else as it is.
oneColumn <- function(z) {
  if (is.data.frame(z) && length(z) == 1L) {
    z[[1L]]
  } else if (is.atomic(z) && !is.null(dim(z)) && NCOL(z) == 1L) {
    as.vector(z)
  } else {
    z
  }
}

## Given propensity scores, one for each row of the data or one for each row
## that is kept (what a fit on those rows stores), as a vector or a matrix of
## draws with a row for each; returned on the rows kept. Where the two lengths
## are equal, as when a subset repeats or reorders rows, they are read as one
## for each row of the data, but for those that an 'na.action' has 'isCut'. Any
## other length is refused, or is NULL where it can be that of the rows an
## 'na.action' returns, not 'isFinal'.
scoresOnRows <- function(scores, rows, isCut = FALSE, isFinal = TRUE) {
  isMatrix <- !is.null(dim(scores))
  kept <- length(rows$kept)
  if (!isCut && NROW(scores) == rows$n) {
    return(rowsOfColumn(scores, rows$kept))
  }
  if (NROW(scores) == kept) {
    return(scores)
  }
  if (isFinal) {
    stop(
      "'method.trt' must have one score for each row (",
      rows$n,
      ")",
      if (!is.null(rows$written[["subset"]]$expr)) {
        paste0(" or for each row subset keeps (", kept, ")")
      },
      ", but ",
      if (isMatrix) "it has " else "its length is ",
      NROW(scores),
      if (isMatrix) " rows",
      call. = FALSE
    )
  }
}

## Refuses given propensity scores outside 0 to 1, naming the range found. A
## score of exactly 0 or 1 is taken, as the estimators bound the scores; a
## missing score is not looked at here.
refuseScoresOutOfRange <- function(scores) {
  if (all(is.na(scores))) {
    return(invisible(NULL))
  }
  found <- range(scores, na.rm = TRUE)
  if (found[1L] >= 0 && found[2L] <= 1) {
    return(invisible(NULL))
  }
  ## digits are added until a bound that breaks the rule does not print as 0 or 1
  show <- function(value, bound) {
    for (digits in 3:17) {
      text <- format(value, digits = digits)
      if (as.numeric(text) != bound || value == bound) break
    }
    text
  }
  stop(
    "method.trt gives propensity scores from ",
    show(found[1L], 0),
    " to ",
    show(found[2L], 1),
    ", but scores must be between 0 and 1",
    call. = FALSE
  )
}

## Refuses given propensity scores with a missing value where the response
## method reads them (p.weight and tmle weight each row by its score), naming
## how many rows lack one. The BART response fit takes a missing score as it
## takes a missing confounder, so it is not looked at there. A matrix of draws
## counts the rows with a missing value in any draw.
refuseScoresMissing <- function(scores, method.rsp) {
  if (method.rsp %not_in% c("p.weight", "tmle")) {
    return(invisible(NULL))
  }
  missingRows <- if (is.null(dim(scores))) {
    is.na(scores)
  } else {
    apply(is.na(scores), 1L, any)
  }
  nMissing <- sum(missingRows)
  if (nMissing == 0L) {
    return(invisible(NULL))
  }
  stop(
    "method.rsp = \"",
    method.rsp,
    "\" cannot use a row with a missing propensity score, and method.trt gives none for ",
    nMissing,
    if (nMissing == 1L) " row" else " rows",
    "; leave ",
    if (nMissing == 1L) "it" else "them",
    " out with subset, or use method.rsp = \"bart\"",
    call. = FALSE
  )
}

## The variables of a 'parametric' equation: those of its random-effect
## grouping factors, right of a '|', and those of the rest.
parametricVariables <- function(expr) {
  groups <- character()
  strip <- function(e) {
    if (isBar(e)) {
      groups <<- c(groups, all.vars(e[[3L]]))
      return(strip(e[[2L]]))
    }
    if (!isFormulaOperator(e)) {
      return(e)
    }
    for (i in seq_along(e)[-1L]) {
      e[[i]] <- strip(e[[i]])
    }
    e
  }
  rest <- strip(expr)
  list(covariates = all.vars(rest), groups = unique(groups))
}

## 'x', the values of the grouping variable 'name' at the rows named 'rows',
## with each missing value given a level that no row holds, nor any of 'held':
## "new.<name>.<row>", so that a model with a varying intercept or slope reads
## each such row as at a new group of its own, and a reader of the fit's groups
## sees it as no group of the data. A numeric or other variable becomes a
## factor of its values, in their order, so that no new level reads as a value.
withNewLevels <- function(x, name, rows, held = character()) {
  missing <- which(is.na(x))
  if (length(missing) == 0L) {
    return(x)
  }
  if (!is.factor(x) && !is.character(x)) {
    x <- factor(x)
  }
  taken <- c(held, if (is.factor(x)) levels(x) else unique(as.character(x)))
  new <- paste0("new.", name, ".", rows[missing])
  while (any(new %in% taken)) {
    new <- paste0(new, ".")
  }
  if (is.factor(x)) {
    levels(x) <- c(levels(x), new)
  }
  x[missing] <- new
  x
}

## 'frame' with each row missing a variable of a grouping factor of 'formula'
## at a new group of its own (withNewLevels), none of 'held', the levels of a
## fit's groups. A grouping variable the formula reads elsewhere too keeps its
## missing value, which the rest of the model reads; it is a fit's copy that
## its groups read where a row it was fit on was missing it (withOwnGroups).
withNewGroups <- function(frame, formula, held = character()) {
  read <- parametricVariables(formula[[length(formula)]])
  groups <- intersect(
    setdiff(
      read$groups,
      if ("." %in% read$covariates) names(frame) else read$covariates
    ),
    names(frame)
  )
  for (name in groups) {
    frame[[name]] <- withNewLevels(frame[[name]], name, rownames(frame), held)
  }
  frame
}

## The levels of the groups of a stan4bart fit, which a new group's value avoids.
fittedGroupLevels <- function(fit) {
  unlist(lapply(fit$reTrms$flist, levels), use.names = FALSE)
}

## Stops where 'groups', those of new rows, hold one that no row fit took, under
## group.by as a fixed effect of a stan4bart, glm or glmer fit, in the words that
## dbarts has for its own, naming the 'argument' that gave them. A group that is a number has no levels.
checkFixedGroups <- function(fit, column, groups, argument) {
  if (inherits(fit, c("bart", "bartBCF"))) {
    return(invisible(NULL))
  }
  frame <- if (inherits(fit, "stan4bartFit")) {
    fit$frame
  } else {
    stats::model.frame(fit)
  }
  seen <- frame[[column]]
  if (!is.factor(seen) && !is.character(seen)) {
    return(invisible(NULL))
  }
  groups <- as.character(groups)
  unseen <- unique(groups[!is.na(groups) & groups %not_in% as.character(seen)])
  if (length(unseen) == 0L) {
    return(invisible(NULL))
  }
  stop(
    dbartsInternal("unseenLevelsMessage")(
      column,
      unseen,
      argument,
      declare = FALSE
    ),
    call. = FALSE
  )
}

## The terms of the sum 'e', by its expansion as a formula, and whether it has an
## intercept. Without data an argument is arithmetic, which can be no formula and
## is then one term.
expandedTerms <- function(e) {
  expanded <- tryCatch(
    stats::terms(eval(call("~", e), baseenv())),
    error = function(error) NULL
  )
  if (is.null(expanded)) {
    return(structure(list(e), intercept = TRUE))
  }
  structure(
    lapply(attr(expanded, "term.labels"), str2lang),
    intercept = attr(expanded, "intercept") == 1L
  )
}

## The equation 'expr' without its terms that read the treatment, as 'reads' says:
## its fixed terms, by their expansion, and the varying terms of each group, a group
## left with no varying term or itself read from the treatment dropped. NULL where
## no term remains.
withoutTreatmentTerms <- function(expr, reads) {
  if (is.null(expr) || !reads(expr)) {
    return(expr)
  }
  ## the terms of a sum that do not read the treatment, with its intercept:
  ## NULL where none remains but an intercept that 'implied' adds by itself
  keptTerms <- function(e, implied) {
    expanded <- expandedTerms(e)
    kept <- Filter(Negate(reads), expanded)
    intercept <- attr(expanded, "intercept")
    if (length(kept) == 0L) {
      return(
        if (intercept && !implied) {
          quote(1)
        } else if (!intercept && implied) {
          quote(0)
        }
      )
    }
    sumOf(c(if (!intercept) list(quote(0)), kept))
  }
  isGroup <- function(e) isBar(unparen(e))
  parts <- list()
  split <- function(e) {
    if (is.call(e) && identical(e[[1L]], as.name("+")) && length(e) == 3L) {
      split(e[[2L]])
      split(e[[3L]])
    } else {
      parts[[length(parts) + 1L]] <<- e
    }
  }
  split(expr)
  groups <- vapply(parts, isGroup, FALSE)
  kept <- if (any(!groups)) list(keptTerms(sumOf(parts[!groups]), TRUE))
  for (term in parts[groups]) {
    group <- unparen(term)
    if (reads(group[[3L]])) {
      next
    }
    if (reads(group[[2L]])) {
      varying <- keptTerms(group[[2L]], FALSE)
      if (is.null(varying)) {
        next
      }
      group[[2L]] <- varying
      term <- call("(", group)
    }
    kept[[length(kept) + 1L]] <- term
  }
  kept <- kept[!vapply(kept, is.null, FALSE)]
  if (length(kept) == 0L) NULL else sumOf(kept)
}

## Says which variables the propensity model has lost, by what 'without' has,
## propensityTerms's
reportVariablesLost <- function(without) {
  quoted <- function(names) paste0("'", names, "'", collapse = ", ")
  lost <- without$lost
  if (length(lost) > 0L) {
    message(
      "the propensity score model does not have ",
      quoted(lost),
      ", since it leaves out the terms that read the treatment; add ",
      if (length(lost) > 1L) "each as a term" else "it as a term",
      " of its own to have it there"
    )
  }
  madeOf <- without$madeOf
  if (length(madeOf) > 0L) {
    isOne <- length(madeOf) == 1L
    message(
      "the propensity score model leaves out ",
      quoted(madeOf),
      ", since the treatment is computed from ",
      if (isOne) {
        "it"
      } else {
        "them; confounders in args.trt can have some of them"
      }
    )
  }
}

## How many rows each of 'counts' is missing in, as a message reads it.
missingCountsText <- function(counts) {
  paste0(
    names(counts),
    " is missing in ",
    counts,
    ifelse(counts == 1L, " row", " rows"),
    collapse = ", "
  )
}

## Refuses a row kept that is missing a covariate of a 'parametric' equation of
## 'rows', before any fit: stan4bart fits the equation and leaves such a row out, so
## it has no estimate to average. A group.by beside it that is a fixed effect is one
## of its covariates.
stopIfParametricMissing <- function(rows) {
  counts <- integer()
  count <- function(value, label) {
    missing <- sum(rowsMissing(value)[rows$kept])
    if (missing > 0L) {
      counts[label] <<- missing
    }
  }
  for (model in rows$models) {
    equation <- ofModel(rows, "equations", "parametric", model)
    if (is.null(equation)) {
      next
    }
    group <- rows$groupOf[[model]]
    if (isTRUE(group$isFixed)) {
      count(rows$table[[group$name]], "group.by")
    }
    covariates <- parametricVariables(equation$expr)$covariates
    for (name in intersect(covariates, names(rows$table))) {
      label <- if (is.null(equation$label)) name else equation$label
      count(rows$table[[name]], paste0("'", label, "'"))
    }
  }
  if (length(counts) == 0L) {
    return(invisible(NULL))
  }
  stop(
    "a 'parametric' equation cannot use a row with a missing value, and ",
    missingCountsText(counts),
    "; leave those rows out with subset, or move the variable to the confounders",
    if ("group.by" %in% names(counts)) {
      ", or pass use.ranef = TRUE for group.by"
    },
    call. = FALSE
  )
}

## tmle estimates from both arms, which each group of a grouped fit has to have.
## 'z' is the treatment, 0/1, on the rows of 'group.by', and 'isRecorded' whether each
## has a response. Those of population weight 0 do not count, nor those without a
## response, nor does a group that the weights leave without an estimate.
refuseGroupsOfOneArm <- function(group.by, z, weights, estimand, isRecorded) {
  if (!is.null(weights)) {
    isNone <- vapply(
      split(seq_along(z), group.by),
      function(at) groupHasNoWeight(weights[at], z[at], estimand),
      NA
    )
    isIn <- weights > 0 & !group.by %in% names(isNone)[isNone]
    group.by <- group.by[isIn]
    z <- z[isIn]
    isRecorded <- isRecorded[isIn]
  }
  counts <- table(factor(group.by)[isRecorded], z[isRecorded])
  isOne <- rowSums(counts > 0) < 2L
  if (!any(isOne)) {
    return(invisible(NULL))
  }
  stop(
    "method.rsp = \"tmle\" with group.effects = TRUE needs both treatments in every group, but ",
    if (all(isOne)) {
      "no group has both"
    } else {
      paste0("group '", rownames(counts)[isOne][1L], "' lacks one")
    },
    if (!is.null(weights) || !all(isRecorded)) " among the rows",
    if (!is.null(weights)) " of positive weight",
    if (!all(isRecorded)) " with a response",
    "; use other groups, or method.rsp = \"bart\"",
    call. = FALSE
  )
}

## An estimand of no population weight over the rows it averages is an error.
stopIfNoWeight <- function(weights, trt, estimand) {
  if (groupHasNoWeight(weights, trt, estimand)) {
    stop(
      "the population weights are 0 on every row the estimate averages over",
      call. = FALSE
    )
  }
}

## Stops or warns, as 'report' does, where the numbers of 'people' of the 'rows' of the
## data are not whole. tmle is given a row for each person, so there they have to be.
reportCountsNotWhole <- function(people, rows, report) {
  isBad <- abs(people - round(people)) > sqrt(.Machine$double.eps)
  if (any(isBad)) {
    report(
      "'weights.rsp' says how many people each row stands for, so it ",
      if (identical(report, stop)) "must" else "should",
      " be whole numbers; ",
      listRows(rows[isBad]),
      if (sum(isBad) > 1L) " are not" else " is not",
      ". Give survey weights as 'weights' alone.",
      call. = FALSE
    )
  }
}

## tmle targets an estimate with the responses of both arms, so each has to have
## weight and a response that 'isRecorded'. Refused before any fit, naming the arm
## and the estimand.
stopIfTMLECannotTarget <- function(weights, trt, estimand, isRecorded) {
  hasWeight <- if (is.null(weights)) rep_len(TRUE, length(trt)) else weights > 0
  for (arm in c("treated", "control")) {
    rows <- hasWeight & if (arm == "treated") trt > 0 else trt <= 0
    if (any(rows) && !any(isRecorded[rows])) {
      stop(
        "method.rsp = \"tmle\" cannot target the ",
        estimand[1L],
        " when no ",
        arm,
        " row",
        if (!is.null(weights)) " of positive weight",
        " has a response",
        call. = FALSE
      )
    }
    if (!is.null(weights) && !any(rows)) {
      stop(
        "method.rsp = \"tmle\" cannot target the ",
        estimand[1L],
        " when the population weights are 0 on every ",
        arm,
        " row. Use method.rsp = \"bart\", which can",
        call. = FALSE
      )
    }
  }
  invisible(NULL)
}

## The estimates of a grouped propensity-weighted fit, NULL for the groups of
## no weight, given NA draws in the shape of the others; every group of no
## weight is an estimand of no weight, an error.
fillEmptyGroups <- function(est) {
  empty <- vapply(est, is.null, NA)
  if (all(empty)) {
    stop(
      "the population weights are 0 on every row the estimate averages over",
      call. = FALSE
    )
  }
  template <- est[[which(!empty)[1L]]]
  template[] <- NA_real_
  est[empty] <- list(template)
  est
}

## The shares of the population weights over 'rows', a logical vector over
## every row; NULL weights are equal.
weightShares <- function(weights, rows) {
  if (is.null(weights)) {
    return(rep_len(1 / sum(rows), sum(rows)))
  }
  weights <- weights[rows]
  total <- sum(weights)
  if (!(total > 0)) {
    stop(
      "the population weights are 0 on every row the estimate averages over",
      call. = FALSE
    )
  }
  weights / total
}

## The response over every row an effect is estimated for, NA where it is
## missing: a stan4bart fit's frame holds every row, read as stan4bart reads
## its response, and the data of a dbarts fit the rows with a response only.
responseOnRows <- function(fit, data, missingRows) {
  if (inherits(fit, "stan4bartFit")) {
    return(as.double(model.response(fit$frame)))
  }
  y <- data@y
  if (length(y) == length(missingRows) || !any(missingRows)) {
    return(y)
  }
  result <- rep_len(NA_real_, length(missingRows))
  result[!missingRows] <- y
  result
}

observedResponse <- function(object) {
  responseOnRows(object$fit.rsp, object$data.rsp, object$missingRows)
}

## The variance, over samples of the population, of the average of each column of 'x'
## by the 'weights' of its rows, a vector or one column for each of 'x', or NULL for
## equal ones: the sum of the squared shares times the squared deviations, which with
## equal weights is the variance of the rows over their number. A row of weight 0 is
## none of the sample, and a sample of one row does not say how another would differ.
## 'people' has how many people each row stands for, who share its weight.
averageVariance <- function(x, weights = NULL, people = 1) {
  weights <- matrix(if (is.null(weights)) 1 else weights, nrow(x), ncol(x))
  n <- colSums((weights > 0) * people)
  total <- colSums(weights)
  deviations <- t(t(x) - colSums(weights * x) / total)
  result <- colSums((weights * deviations)^2 / people) / total^2 * n / (n - 1)
  result[n < 2] <- NA_real_
  result
}

## The average of each column of 'x' over a sample of the population drawn anew, by
## the 'weights' and the 'people' of averageVariance: the weights are random, each
## person's share of the row's times an exponential draw. The variance of the result
## is that of averageVariance, up to the number of people less or plus one.
averageOfNewSample <- function(x, weights, people = 1) {
  random <- if (all(people == 1)) {
    rexp(length(x))
  } else {
    rgamma(length(x), people) / people
  }
  weights <- matrix(weights * random, nrow(x), ncol(x))
  result <- colSums(weights * x) / colSums(weights)
  result[colSums((weights > 0) * people) < 2] <- NA_real_
  result
}

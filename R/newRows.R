## How predict reads new rows as bartc and bcf read theirs. A fit keeps, as
## 'newRows', a record without the rows themselves:
## - treatment: how a treatment that was written as an expression is computed, NULL
##   for a variable
## - name, isLogical, sets: the treatment's column, and what changes with it, as
##   'rows' has them
## - made: the columns that are terms of an equation, as readVariable has them
## - groups, offsets, parts: as 'rows' has them
## - equations: the variables of each and how its 'terms' are read
## - models: for each model the columns that it has of 'made', its 'group', those
##   that new rows need for the terms that stayed as they were written, and its
##   'equations'
## - reads: whether a term of the outcome's model changes with the treatment, and
##   'isScoreInTerm', whether one is computed from the propensity score

## The record of 'rows' for the formulas of the 'models' that are fit, a list by "rsp" and
## "trt"
recordOf <- function(rows, models) {
  expr <- rows$z$expr
  treatment <- if (is.call(expr)) {
    env <- rows$written$treatment$env
    neededAlone(expr, visibleIn(rows, env), env)
  }
  readBy <- lapply(
    structure(names(models), names = names(models)),
    function(model) {
      of <- models[[model]]
      formula <- modelFormula(of)
      read <- all.vars(formula[[3L]])
      own <- c(
        names(rows$sets),
        of$p.score,
        names(of$copies),
        names(rows$groups)
      )
      read <- intersect(read, names(rows$table))
      arguments <- c("parametric", "confounders")
      arguments <- vapply(arguments, argumentOf, "", rows = rows, model)
      list(
        made = intersect(read, names(rows$made)),
        columns = setdiff(read, c(names(rows$made), own)),
        group = if (!is.null(of$group)) rows$groupOf[[model]],
        labels = setdiff(
          intersect(read, names(rows$groups)),
          c(rows$groupOf[[model]]$name, rows$given)
        ),
        copies = of$copies,
        equations = arguments[arguments %in% names(rows$equations)]
      )
    }
  )
  ## what group.by is written as can be a term of the other model
  groups <- Filter(function(of) is.call(of$expr), rows$groups)
  groups <- lapply(groups, function(of) list(kept = of$expr, place = of$place))
  ## saving an environment that is below a package warns
  asLists <- function(of) {
    list(kept = of$kept, place = as.list(of$place, all.names = TRUE))
  }
  list(
    hasData = rows$hasData,
    treatment = treatment,
    name = rows$treatment,
    isLogical = is.logical(rows$table[[rows$treatment]]),
    levels = rows$z$levels,
    sets = rows$sets,
    parts = Filter(is.language, rows$parts),
    equations = lapply(rows$equations, function(of) {
      ## a matrix or a data frame is its columns
      expr <- if (is.null(of$shown)) of$expr else of$shown
      list(
        expr = expr,
        label = of$label,
        terms = lapply(c(of$terms, groups), asLists)
      )
    }),
    made = lapply(rows$made, function(of) {
      of[c("kept", "expr", "isHeld", "reads", "columns", "place")]
    }),
    groups = rows$groups,
    offsets = Filter(Negate(is.null), lapply(rows$offsets, `[[`, "record")),
    models = readBy,
    reads = length(rows$reads) > 0L,
    isScoreInTerm = any(vapply(
      expandedTerms(models$rsp$trees[[1L]]),
      function(e) !is.symbol(e) && any(models$rsp$p.score %in% all.vars(e)),
      NA
    ))
  )
}

## The rows 'x' in the columns of a 'model', each at the treatment 'arm', 0 or 1, by
## the 'record' of a fit, with their 'groups' where the model has some. Where 'isOwn'
## says that the treatment is the one a row got, a variable that it has is its own.
atNewRows <- function(
  record,
  x,
  model,
  arm = NULL,
  isOwn = FALSE,
  groups = NULL
) {
  of <- record$models[[model]]
  given <- withArmSet(record, x, arm, isOwn)
  x <- given
  for (name in of$made) {
    made <- record$made[[name]]
    if (made$isHeld) {
      refuseHeld(deparse1(made$expr), made$reads, record$name)
    }
    refuseLacking(setdiff(made$columns, names(given)), model)
    x[[name]] <- eval(made$kept, given, made$place)
  }
  for (name in of$labels) {
    label <- record$groups[[name]]
    if (label$isHeld) {
      refuseHeld(deparse1(label$expr), label$reads, record$name)
    }
    refuseLacking(setdiff(label$columns, names(given)), model)
    x[[name]] <- eval(label$expr, given, label$place)
  }
  if (!is.null(arm)) {
    x[[record$name]] <- if (record$isLogical) as.logical(arm) else arm
  }
  if (!is.null(groups)) {
    ## numbers, as the ids of clinics are, are names where groups are a predictor
    isId <- of$group$isFixed && is.numeric(groups)
    x[[of$group$name]] <- if (isId) factor(groups) else groups
  }
  for (copy in names(of$copies)) {
    x[[copy]] <- x[[of$copies[[copy]]]]
  }
  x
}

## The rows 'x' with the treatment 'arm' of each as the caller's terms read it, and
## with the variables that have one value under each
withArmSet <- function(record, x, arm, isOwn = FALSE) {
  if (is.null(arm)) {
    return(x)
  }
  for (name in names(record$sets)) {
    if (name == record$name || !isOwn || is.null(x[[name]])) {
      x[[name]] <- record$sets[[name]][arm + 1L]
    }
  }
  x
}

## Stops for a term, 'text', whose values are those of the rows that were fit alone
refuseHeld <- function(text, reads, treatment) {
  stop(
    "'",
    text,
    "' can't be used with new rows; add ",
    if (reads) partToAdd(treatment) else "it to 'data' as a column",
    " and fit again",
    call. = FALSE
  )
}

## What to add for a term that changes with the 'treatment', which no column does
partToAdd <- function(treatment) {
  paste0(
    "its part without the treatment to 'data' as a column, write the term with '",
    treatment,
    "' itself,"
  )
}

refuseLacking <- function(lacking, model, hasData = TRUE) {
  if (length(lacking) > 0L) {
    stop(
      "newdata lacks the column",
      if (length(lacking) > 1L) "s " else " ",
      paste0("'", lacking, "'", collapse = ", "),
      " of the ",
      if (model == "trt") "treatment" else "response",
      " model",
      if (!hasData) {
        "; a fit made without data names its columns as names(fit$data.rsp) shows"
      },
      call. = FALSE
    )
  }
}

## The value on the rows 'x' of what 'read' has of an argument, the treatment or
## the groups, NULL where they have none
valueOnNewRows <- function(read, x) {
  isRead <- !is.null(read) &&
    !read$isHeld &&
    all(read$columns %in% names(x))
  if (isRead) {
    oneColumn(withoutAsIs(valueIfAny(eval(read$expr, x, read$place))))
  }
}

## The treatment of the rows 'x' as 0 and 1, from its column or from what it is
## computed from; NULL where they have neither. The labels of a factor are those of
## the fit, for which 0 and 1 will do too; another stops where it 'isStrict'.
armOfNewRows <- function(record, x, isStrict = TRUE) {
  z <- x[[record$name]]
  if (is.null(z)) {
    z <- valueOnNewRows(record$treatment, x)
  }
  if (is.null(z) || is.null(record$levels)) {
    return(if (!is.null(z)) as.numeric(z))
  }
  if (!is.factor(z) && !is.character(z) && all(z %in% c(0, 1, NA))) {
    if (!all(as.character(z) %in% c(record$levels, NA))) {
      return(as.numeric(z))
    }
  }
  if (isStrict && !all(as.character(z) %in% c(record$levels, NA))) {
    stop(
      "newdata's treatment holds values other than the levels it was fit with, ",
      paste0("'", record$levels, "'", collapse = " and "),
      call. = FALSE
    )
  }
  match(as.character(z), record$levels) - 1
}

## What the 'models' of a fit read of the new rows 'x', for variablesShown: as 'rows'
## has it, by the 'record' of the fit. Beside the terms stand the treatment, where
## the rows have it, the 'groups' of each model and the offset that the fit has for
## it, but where the 'offset' given to predict stands in its place; one that reads
## the treatment is left as written.
rowsRead <- function(record, x, models, groups, offset, p.score = NULL) {
  rows <- record[c("hasData", "parts", "sets")]
  rows$table <- x
  rows$n <- nrow(x)
  rows$given <- names(x)
  rows$values <- rows$written <- structure(list(), names = character())
  equations <- lapply(record$models[models], `[[`, "equations")
  rows$equations <- record$equations[unique(unlist(equations))]
  add <- function(argument, value, expr, label = NULL) {
    rows$values[[argument]] <<- value
    rows$written[[argument]] <<- list(expr = expr, label = label)
  }
  z <- x[[record$name]]
  add(
    "treatment",
    if (is.null(z)) valueOnNewRows(record$treatment, x) else z,
    if (is.null(record$treatment)) {
      as.name(record$name)
    } else {
      record$treatment$expr
    }
  )
  for (model in names(groups)) {
    of <- record$models[[model]]$group
    add(of$argument, groups[[model]], record$groups[[of$name]]$expr)
  }
  for (model in models) {
    of <- record$offsets[[model]]
    value <- if (readsTreatment(of$expr, rows)) {
      of$expr
    } else {
      ownOffset(of, x, if (model == "rsp") offset)
    }
    add(paste0("offset.", model), value, of$expr, of$argument)
  }
  if (!is.null(p.score)) {
    add("p.score", x[[p.score]], NULL)
  }
  rows
}

## The groups of the rows 'x' for each of the 'models' that has some: its own, where
## args.rsp or args.trt gave it some, or those 'given' to predict, or else what the
## fit's group.by is there
groupsOfNewRows <- function(record, x, models, given = NULL) {
  has <- Filter(function(model) !is.null(record$models[[model]]$group), models)
  isOwn <- vapply(
    has,
    function(model) record$models[[model]]$group$argument != "group.by",
    NA
  )
  if (!is.null(given) && all(isOwn)) {
    warnArgumentsNotUsed(c(
      group.by = if (length(has) > 0L) {
        "the model has groups of its own, from args.rsp or args.trt, which are read from 'newdata'"
      } else {
        "the model was fit without groups"
      }
    ))
  }
  lapply(structure(has, names = has), function(model) {
    if (!is.null(given) && !isOwn[[model]]) {
      return(given)
    }
    read <- record$groups[[record$models[[model]]$group$name]]
    groups <- valueOnNewRows(read, x)
    if (length(groups) != nrow(x)) {
      refuseNewGroups(read, model, isOwn[[model]], names(x))
    }
    groups
  })
}

## Stops where new rows, which have the columns 'names', do not have the groups of a
## 'model' that were read as 'read' has it, from the model's own list where 'isOwn'
refuseNewGroups <- function(read, model, isOwn, names) {
  from <- if (model == "trt") "args.trt" else "args.rsp"
  lacking <- setdiff(read$columns, names)
  isWritten <- is.language(read$expr)
  add <- paste0(
    "add ",
    if (length(lacking) > 0L) {
      paste0("'", paste(lacking, collapse = "' and '"), "' to newdata")
    } else {
      "the groups to 'data' as a column and fit again"
    }
  )
  stop(
    if (isOwn) paste(from, "gave the model ") else "the fit is grouped by ",
    if (isWritten) {
      paste0("group.by = ", deparse1(read$expr))
    } else if (isOwn) {
      "its groups as values"
    } else {
      "values that were given"
    },
    ", which newdata does not ",
    if (length(lacking) > 0L) "have; " else "say; ",
    if (isOwn) {
      add
    } else {
      paste0(
        if (length(lacking) > 0L) paste0(add, ", or "),
        "pass the new rows' groups as group.by"
      )
    },
    call. = FALSE
  )
}

## Warns of the terms of the equations of 'models', a character vector, that new
## rows cannot have, so that predict will stop for them
warnOfHeldTerms <- function(rows, models) {
  exprs <- lapply(models, function(model) {
    lapply(
      c("confounders", "parametric"),
      function(argument) ofModel(rows, "equations", argument, model)$expr
    )
  })
  read <- unlist(lapply(unlist(exprs), all.vars))
  made <- rows$made[intersect(names(rows$made), read)]
  held <- Filter(function(of) isTRUE(of$isHeld), made)
  texts <- vapply(held, function(of) deparse1(of$expr), "")
  reads <- vapply(held, `[[`, NA, "reads")
  dbartsInternal("warnHeld")(unname(texts[!reads]))
  for (text in unique(texts[reads])) {
    warning(
      "predict() will not work for new rows: '",
      text,
      "' depends on the training rows; to predict, add ",
      partToAdd(rows$treatment),
      " and fit again",
      call. = FALSE,
      immediate. = TRUE
    )
  }
}

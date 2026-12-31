## An 'na.action' given to bartc or bcf does what one given to dbarts's bart or
## to lm does, for the whole analysis: it is applied once, before anything is
## fit, to every variable the analysis uses on the rows of 'subset', and each
## model and average reads the values and the rows it returns. Only one written
## in the call counts, never R's option of that name.

## The function that an 'na.action' is, which can be given by its name in 'env';
## NULL is left as it is
asNaAction <- function(action, env) {
  if (is.null(action)) {
    return(NULL)
  }
  if (is.character(action) && length(action) == 1L && !is.na(action)) {
    name <- action
    action <- tryCatch(
      get(name, envir = env, mode = "function"),
      error = function(e) {
        stop(
          "'na.action' is \"",
          name,
          "\", and there is no function of that name",
          call. = FALSE
        )
      }
    )
  }
  if (!is.function(action)) {
    stop(
      "'na.action' must be a function, the name of one, or NULL",
      call. = FALSE
    )
  }
  action
}

isOneOf <- function(action, ...) any(vapply(list(...), identical, NA, action))

## The 'action' of predict for the models that it asks, on 'n' new rows. Each model
## judges its own terms: 'forModel' is what each is given, by which it keeps the
## places of the rows it leaves out, so that the rows of one model are those of
## another. 'leaves' is whether it can leave out a row that lacks its treatment,
## and 'seesGroups' one that lacks its group. 'cut' takes the rows that were left
## out from the draws or scores that predict gives, unless they keep their places.
##
## A function of the caller's can leave out any row and change any value. 'ask'
## calls it once, as the fit does, on all that the 'models' read, and gives the new
## rows 'x', the 'groups' and the 'record' of the fit with the values it returned;
## 'offset' is what predict was given, and 'p.score' names a column of scores. A term
## it was shown, as log(x), takes the place of the one that a model computes. 'left'
## are the rows it left out.
naActionInPlace <- function(action, n) {
  isOmit <- isOneOf(action, stats::na.omit)
  isOwn <- !dbartsInternal("onlyDropsRows")(action)
  left <- integer()
  keepsPlaces <- FALSE
  terms <- list()
  ask <- function(
    record,
    x,
    models,
    groups,
    offset,
    readsTreatment,
    p.score = NULL
  ) {
    rows <- rowsRead(record, x, models, groups, offset, p.score)
    before <- rows$values$treatment
    shown <- variablesShown(rows, FALSE)
    asked <- columnsShown(shown, n, seq_len(n), !rows$hasData, FALSE)
    answer <- applyNaAction(
      action,
      asked$given,
      rownames(x),
      function() NULL,
      stats::terms(~1)
    )
    at <- dbartsInternal("rowsReturned")(answer)
    left <<- setdiff(seq_len(n), at)
    keepsPlaces <<- inherits(answer$omitted, "exclude")
    rows <- withReturned(rows, shown, asked, answer, at)
    terms <<- lapply(rows$ofAction, `[[`, "value")
    x <- rows$table
    x[[record$name]] <- z <- rows$values$treatment
    if (!is.null(p.score)) {
      x[[p.score]] <- rows$values$p.score
    }
    if (readsTreatment) {
      warnTreatmentFilledIn(
        before[at],
        z[at],
        rows$written$treatment$expr,
        "the predictions are made"
      )
    }
    for (model in names(groups)) {
      of <- record$models[[model]]$group
      groups[[model]] <- rows$values[[of$argument]]
      record$groups[[of$name]]$expr <- groups[[model]]
    }
    for (model in models) {
      value <- rows$values[[paste0("offset.", model)]]
      ## one that reads the treatment is computed from what was returned
      if (!is.null(value) && !is.language(value)) {
        of <- list(expr = value, isHeld = FALSE, place = baseenv())
        record$offsets[[model]] <- of
      }
    }
    list(record = record, x = x, groups = groups)
  }
  ## one model can be asked for the rows twice over, at both treatments, and
  ## another for those alone that are left
  asReturned <- function(object, ...) {
    places <- seq_len(n)
    if (nrow(object) < n) {
      places <- setdiff(places, left)
    }
    places <- rep_len(places, nrow(object))
    for (name in intersect(names(object), names(terms))) {
      object[[name]] <- rowsOfColumn(terms[[name]], places)
    }
    gone <- which(places %in% left)
    if (length(gone) > 0L) {
      object <- object[-gone, , drop = FALSE]
      attr(object, "na.action") <- structure(gone, class = "exclude")
    }
    object
  }
  ofRows <- function(result, rows) {
    if (is.null(dim(result))) {
      result[rows]
    } else if (length(dim(result)) > 2L) {
      result[,, rows, drop = FALSE]
    } else {
      result[, rows, drop = FALSE]
    }
  }
  list(
    forModel = if (isOwn) {
      asReturned
    } else if (isOmit) {
      stats::na.exclude
    } else {
      action
    },
    isOwn = isOwn,
    leaves = isOmit || isOneOf(action, stats::na.exclude),
    seesGroups = isOmit ||
      isOneOf(action, stats::na.exclude, stats::na.fail),
    ask = ask,
    left = function() left,
    cut = function(result) {
      if (isOwn) {
        if (keepsPlaces || length(left) == 0L) {
          result
        } else {
          ofRows(result, -left)
        }
      } else if (!isOmit) {
        result
      } else if (is.null(dim(result))) {
        result[!is.na(result)]
      } else {
        ofRows(result, !apply(is.na(result), length(dim(result)), any))
      }
    }
  )
}

## Whether a value is read as columns of its own: a data frame, a list or a
## matrix is, and one of a class, as poly(x, 2) has, is one variable
holdsColumns <- function(value) {
  is.data.frame(value) ||
    (is.list(value) && !is.object(value)) ||
    (is.atomic(value) && !is.object(value) && length(dim(value)) == 2L)
}

## The columns of 'value' with one value for each of 'n' rows, named for 'name',
## or by their own names alone where 'bare'
columnsOf <- function(value, n, name, bare) {
  isObject <- is.list(value) && is.object(value) && !is.data.frame(value)
  if (is.function(value) || isObject || NROW(value) != n && !is.list(value)) {
    ## a list that has a class, as a fitted model, is no list of columns
    return(list())
  }
  if (!holdsColumns(value)) {
    if (!is.atomic(value)) {
      value <- whereMissing(value)
    }
    return(structure(list(value), names = name))
  }
  columns <- if (is.list(value)) {
    as.list(value)
  } else {
    lapply(seq_len(ncol(value)), function(j) as.vector(value[, j]))
  }
  labels <- if (is.list(value)) names(value) else colnames(value)
  names(columns) <- if (is.null(labels)) {
    paste0(name, seq_along(columns))
  } else if (bare) {
    labels
  } else {
    paste(name, labels, sep = ".")
  }
  Filter(function(column) is.atomic(column) && NROW(column) == n, columns)
}

## 0 for each row of the object 'x', and NA where one of its values is missing.
## Of a sparse one the values stored are read, so that it is never copied whole.
whereMissing <- function(x) {
  n <- NROW(x)
  rows <- if (methods::is(x, "sparseFactor")) {
    x@i[is.na(x@values)]
  } else if (methods::is(x, "sparseVector")) {
    if (.hasSlot(x, "x")) x@i[is.na(x@x)]
  } else if (methods::is(x, "sparseMatrix")) {
    x <- methods::as(methods::as(x, "CsparseMatrix"), "generalMatrix")
    if (.hasSlot(x, "x")) x@i[is.na(x@x)] + 1L
  } else {
    which(rowSums(is.na(as.matrix(x))) > 0)
  }
  replace(numeric(n), rows, NA_real_)
}

## A vector or matrix of the Matrix package, or a sparse factor, as the ordinary
## one; anything else as it is
ordinaryValue <- function(x) {
  if (methods::is(x, "sparseFactor")) {
    factor(as.character(x), levels = x@levels)
  } else if (methods::is(x, "Matrix")) {
    as.matrix(x)
  } else if (methods::is(x, "sparseVector")) {
    as.vector(x)
  } else {
    x
  }
}

## 'value', the ordinary form of 'was' with what an 'na.action' returned in it,
## with each part that was sparse stored so again where that takes less memory,
## which is dbarts' to say. The fits read the rows 'left' alone, and any other is
## 0.
sparseAgain <- function(value, was, left) {
  if (is.list(was)) {
    if (is.list(value)) {
      isSparse <- vapply(was, isOpaque, NA)
      value[isSparse] <- Map(
        sparseAgain,
        value[isSparse],
        was[isSparse],
        list(left)
      )
    }
    return(value)
  }
  if (methods::is(was, "denseMatrix")) {
    return(value)
  }
  if (!is.object(value) && (is.numeric(value) || is.logical(value))) {
    others <- seq_len(NROW(value)) %not_in% left
    if (is.matrix(value)) {
      value[others, ] <- 0
    } else {
      value[others] <- 0
    }
  }
  dbartsInternal("sparseAgain")(value, was)
}

## 'value' with its columns, as columnsOf gives them, replaced by 'columns'
withColumns <- function(value, columns, label) {
  if (!holdsColumns(value)) {
    if (!is.atomic(value)) {
      stop(
        "'na.action' can leave out rows of ",
        label,
        " but not change its values, as it is of class \"",
        class(value)[1L],
        "\"",
        call. = FALSE
      )
    }
    return(columns[[1L]])
  }
  if (is.list(value)) {
    n <- NROW(columns[[1L]])
    isColumn <- vapply(value, function(x) is.atomic(x) && NROW(x) == n, NA)
    value[isColumn] <- columns
    return(value)
  }
  isEntries <- function(x) (is.numeric(x) || is.logical(x)) && is.null(dim(x))
  if (all(vapply(columns, isEntries, NA))) {
    value[] <- unlist(columns, use.names = FALSE)
    return(value)
  }
  names(columns) <- colnames(value)
  attr(columns, "row.names") <- .set_row_names(nrow(value))
  class(columns) <- "data.frame"
  columns
}

## The rows 'at' of a column or of a matrix that is one
rowsOfColumn <- function(x, at) {
  if (is.null(dim(x))) x[at] else x[at, , drop = FALSE]
}

## Whether 'a' and 'b' have the same values in the same class, levels and shape,
## whatever type a number is stored as
sameColumn <- function(a, b) {
  values <- function(x) {
    x <- as.vector(x)
    if (is.integer(x) || is.logical(x)) as.double(x) else x
  }
  identical(a, b) ||
    is.atomic(a) &&
      is.atomic(b) &&
      identical(oldClass(a), oldClass(b)) &&
      identical(levels(a), levels(b)) &&
      identical(dim(a), dim(b)) &&
      identical(values(a), values(b))
}

## What 'action' returns for 'columns', a named list with the outcome first, of
## the rows 'rowNames'. It is called once, by dbarts, whose rule says which rows
## came back: those columns, in the order given; 'names', its rows' names, NULL
## where they are only numbered; 'at', the positions of its rows, NULL where
## nothing tells; 'omitted', the record of the rows it left out; and
## 'isChanged', whether each column has other values than those rows had, or
## nothing tells the rows. 'ifNone' is for no row returned. By the 'terms' an action
## can read which column is the outcome, as na.keepPredictors does; new rows have none.
applyNaAction <- function(
  action,
  columns,
  rowNames,
  ifNone,
  terms = stats::terms(outcome ~ 1)
) {
  frame <- structure(
    columns,
    names = make.unique(as.character(names(columns))),
    row.names = make.unique(as.character(rowNames)),
    class = "data.frame",
    terms = terms
  )
  taken <- dbartsInternal("callNaAction")(action, frame, ifNone)
  returned <- unname(as.list(taken$frame))
  names <- attr(taken$frame, "row.names")
  before <- lapply(columns, rowsOfColumn, taken$at)
  list(
    columns = returned,
    names = if (is.character(names)) names,
    at = taken$at,
    omitted = attr(taken$frame, "na.action"),
    isChanged = is.null(taken$at) | !mapply(sameColumn, before, returned)
  )
}

## Warns where an 'na.action' gave a value to a row that was missing its
## treatment: 'before' and 'after' are the treatment on the rows it returned, and
## 'what' is what is then made as if those had been observed.
warnTreatmentFilledIn <- function(
  before,
  after,
  treatment,
  what = "the effects are estimated"
) {
  filled <- sum(is.na(before) & !is.na(after))
  if (filled > 0L) {
    warning(
      "'na.action' filled in ",
      variableLabel(treatment, "treatment"),
      ", the treatment, for ",
      filled,
      if (filled == 1L) " row" else " rows",
      "; ",
      what,
      " as if those treatments had been observed",
      call. = FALSE
    )
  }
}

## Stops where an 'na.action' left no row of the 'columns' it was given, which go
## by 'labels', or rows of one treatment alone: 'z' is the treatment as given
## and 'after' as returned.
refuseRowsLeft <- function(columns, labels, z, after, treatment) {
  values <- unique(as.character(z[!is.na(z)]))
  left <- unique(as.character(after))
  oneGroup <- length(after) < length(z) &&
    length(values) > 1L &&
    length(left) == 1L &&
    !is.na(left)
  if (length(after) > 0L && !oneGroup) {
    return(invisible(NULL))
  }
  isMissing <- lapply(columns, rowsMissing)
  missing <- vapply(
    split(isMissing, factor(labels, unique(labels))),
    function(columns) sum(Reduce(`|`, columns)),
    0L
  )
  missing <- missing[missing > 0L]
  stop(
    "'na.action' leaves ",
    if (length(after) == 0L) {
      "out every row"
    } else {
      paste0(
        "only rows where ",
        variableLabel(treatment, "treatment"),
        " is ",
        left,
        ", and an effect needs both treatment groups"
      )
    },
    if (length(missing) > 0L) paste0(": ", missingCountsText(missing)),
    call. = FALSE
  )
}

## The rows 'at' of 'value', of its elements where it is a list, where it has
## one for each of 'n' rows; anything else as it is
rowsOfValue <- function(value, n, at) {
  if (is.data.frame(value) && anyNA(at)) {
    ## a sparse column has no row that is unknown
    isSparse <- vapply(value, function(x) isOpaque(x) && !is.list(x), NA)
    value[isSparse] <- NA_real_
  }
  if (is.data.frame(value) || !is.list(value) || is.object(value)) {
    if (is.function(value) || is.language(value) || NROW(value) != n) {
      return(value)
    }
    if (is.null(dim(value))) {
      return(value[at])
    }
    ## an array has more margins than a matrix
    margins <- unname(rep_len(alist(all = ), length(dim(value)) - 1L))
    rows <- do.call(`[`, c(list(value, at), margins, drop = FALSE))
    if (is.atomic(value)) {
      ## as poly(x, 2) has one, by which it is one variable
      oldClass(rows) <- oldClass(value)
    }
    return(rows)
  }
  value[] <- lapply(value, rowsOfValue, n, at)
  value
}

## Whether 'value' is, or has, an object that is no vector, as a sparse one is
isOpaque <- function(value) {
  if (is.list(value)) {
    return(any(vapply(value, isOpaque, NA)))
  }
  isS4(value) && !is.function(value)
}

## Whether 'expr' takes a part out of an object, as d$x does
isPart <- function(expr) {
  is.call(expr) &&
    is.symbol(expr[[1L]]) &&
    as.character(expr[[1L]]) %in% c("$", "@", "[[", "[")
}

## Stops where something an 'na.action' was not given has to be put on the rows
## it returned, and nothing tells them.
stopRowsUnknown <- function() dbartsInternal("knownRows")(NA)

## 'x', one value for each row that 'inSample' marks among the rows modeled,
## with NA in the places of the rows that na.exclude left out, as dbarts and
## lm put them back for fitted and residuals. 'leftOutInSample' says which of
## those rows would be in the sample. Any other fit's is as it is.
padRowsLeftOut <- function(
  x,
  omitted,
  inSample = rep_len(TRUE, length(x)),
  leftOutInSample = rep_len(TRUE, length(omitted))
) {
  if (!inherits(omitted, "exclude")) {
    return(x)
  }
  at <- rep_len(NA_integer_, length(inSample))
  at[inSample] <- seq_along(x)
  at <- stats::naresid(omitted, at)
  inFull <- !is.na(at)
  inFull[omitted] <- leftOutInSample
  full <- x[at]
  if (!is.null(names(x))) {
    names(full)[omitted] <- names(omitted)
  }
  full[inFull]
}

## The rows modeled that 'sample' asks of a bartc fit: under "inferential",
## those of the group its estimand averages over. 'trt' is the treatment.
rowsInSample <- function(trt, estimand, sample) {
  if (sample == "inferential" && estimand == "att") {
    trt > 0
  } else if (sample == "inferential" && estimand == "atc") {
    trt <= 0
  } else {
    rep_len(TRUE, length(trt))
  }
}

## padRowsLeftOut for 'x', one value for each row of 'sample' of a bartc fit. A
## row left out with no treatment is in neither group.
padFitRows <- function(x, object, sample) {
  omitted <- object[["na.action"]]
  if (!inherits(omitted, "exclude")) {
    return(x)
  }
  leftOut <- rowsInSample(object[["trt.excluded"]], object$estimand, sample)
  padRowsLeftOut(
    x,
    omitted,
    rowsInSample(object$trt, object$estimand, sample),
    leftOut & !is.na(leftOut)
  )
}

## What a print method says of the rows an 'na.action' left out, in base R's
## words, or nothing.
printRowsLeftOut <- function(omitted) {
  if (length(omitted) > 0L) {
    cat("  (", stats::naprint(omitted), ")\n", sep = "")
  }
}

## The variables that the models of 'rows' read, as an 'na.action' is given them:
## what a model frame has, the outcome first, then the arguments beside the terms,
## as "(weights)". Each has its 'value', the 'name' of its columns, its 'label' in a
## message and where in 'rows' it is, 'to'. A term that reads the treatment, which
## is needed at both, is what it reads, but for an action that only drops rows,
## 'isWhole', and for a message.
variablesShown <- function(rows, isWhole) {
  shown <- list()
  show <- function(value, name, label, to, ...) {
    has <- any(vapply(shown, function(of) of$name == name, NA))
    if (!is.null(value) && !is.function(value) && !has) {
      of <- list(value = value, name = name, label = label, to = to, ...)
      shown[[length(shown) + 1L]] <<- of
    }
  }
  showColumns <- function(names, as = names) {
    for (name in intersect(names, names(rows$table))) {
      as <- if (length(names) == 1L) as else name
      show(rows$table[[name]], as, paste0("'", as, "'"), c("table", name))
    }
  }
  isRead <- function(e) !isWhole && readsTreatment(e, rows)
  showVariables <- function(e) {
    showColumns(all.vars(withoutElements(
      inColumns(e, rows, names(rows$parts)[-1L])
    )))
  }
  isVariable <- grepl("^(response|treatment|group.by)", names(rows$values))
  first <- names(rows$values)[isVariable]
  for (argument in unique(c("response", "treatment", first))) {
    expr <- rows$written[[argument]]$expr
    base <- sub("[.](rsp|trt)$", "", argument)
    show(
      rows$values[[argument]],
      if (is.language(expr)) deparse1(expr) else base,
      variableLabel(expr, base),
      c("values", argument)
    )
  }
  for (of in rows$equations) {
    for (e in variablesOf(of$expr)) {
      text <- deparse1(e)
      if (is.symbol(e)) {
        showColumns(as.character(e), as = c(of$label, text)[1L])
      } else if (isRead(e)) {
        showVariables(e)
      } else {
        ## on new rows, by what it kept of those that were fit
        read <- of$terms[[text]]
        env <- if (is.null(read)) of$env else alone(read$place)
        kept <- if (is.null(read)) e else read$kept
        value <- valueIfAny(eval(kept, visibleIn(rows, env), env))
        if (NROW(value) == rows$n) {
          label <- paste0("'", text, "'")
          show(value, text, label, "term", expr = e, env = of$env)
        }
      }
    }
  }
  others <- names(rows$values)[!isVariable]
  for (argument in others[!startsWith(others, "subset")]) {
    expr <- rows$written[[argument]]$expr
    value <- rows$values[[argument]]
    if (startsWith(argument, "offset.rsp") && isRead(expr)) {
      showVariables(expr)
      next
    }
    isParts <- is.list(value) && !is.data.frame(value)
    for (part in if (isParts) names(value) else "") {
      label <- rows$written[[argument]]$label
      base <- c(label, sub("^own[.]", "", argument))[1L]
      name <- paste(c(base, if (isParts) part), collapse = ".")
      show(
        if (isParts) value[[part]] else value,
        paste0("(", name, ")"),
        paste0("'", name, "'"),
        c("values", argument, if (isParts) part)
      )
    }
  }
  shown
}

## TRUE for each row of 'value', a variable, that misses a value
rowsMissing <- function(value) {
  if (isOpaque(value)) {
    value <- whereMissing(value)
  }
  rowSums(is.na(as.matrix(value))) > 0
}

## Stops for a missing value on the rows kept in what the models of 'rows' read,
## as na.fail does
refuseAnyMissing <- function(rows) {
  counts <- integer()
  for (of in variablesShown(rows, TRUE)) {
    count <- sum(rowsMissing(of$value)[rows$kept])
    label <- of$label
    if (count > 0L) counts[label] <- count
  }
  if (length(counts) > 0L) {
    stop(
      "na.action = na.fail allows no missing value, and ",
      missingCountsText(counts),
      call. = FALSE
    )
  }
}

## The columns 'given' to an 'na.action' for the variables 'shown' on the rows 'kept'
## of 'n', each 'from' the one that it is part of, and 'ordinary' and 'columns', these
## on all rows. Of a sparse one an action that only drops rows, 'isDropping', is
## given where it is missing. 'bare' is as in columnsOf.
columnsShown <- function(shown, n, kept, bare, isDropping) {
  ordinary <- lapply(shown, function(of) {
    if (!isOpaque(of$value)) {
      of$value
    } else if (isDropping) {
      whereMissing(of$value)
    } else {
      ordinaryValue(of$value)
    }
  })
  names <- vapply(shown, `[[`, "", "name")
  columns <- lapply(seq_along(shown), function(i) {
    columnsOf(ordinary[[i]], n, names[i], bare)
  })
  list(
    n = n,
    ordinary = ordinary,
    columns = columns,
    from = rep.int(seq_along(shown), lengths(columns)),
    given = lapply(
      unlist(unname(columns), recursive = FALSE),
      rowsOfColumn,
      kept
    )
  )
}

## 'rows' with the 'answer' of an 'na.action' to the columns 'asked', columnsShown's:
## each of the variables 'shown' that it changed in the place of the one it was
## given, a term in 'ofAction'. The answer is for the rows 'left' or, where nothing
## tells which these are, 'isAlone', for all that there now are.
withReturned <- function(rows, shown, asked, answer, left, isAlone = FALSE) {
  isChanged <- isAlone |
    vapply(
      seq_along(shown),
      function(i) any(answer$isChanged[asked$from == i]),
      NA
    )
  changed <- vapply(shown[isChanged], `[[`, "", "name")
  ## a term of what was changed is shown, and stays, by itself
  isOfChanged <- function(of) {
    of$to[1L] == "term" && any(all.vars(of$expr) %in% changed)
  }
  others <- if (!isAlone) setdiff(seq_len(rows$n), left)
  ## the other rows of the data keep what they had
  onRows <- function(now, was) {
    now <- rowsOfColumn(now, match(seq_len(rows$n), left))
    if (is.null(dim(now)) && identical(attributes(now), attributes(was))) {
      now[others] <- was[others]
    }
    now
  }
  for (i in seq_along(shown)) {
    of <- shown[[i]]
    if (!isChanged[i] && !isOfChanged(of)) {
      next
    }
    now <- Map(onRows, answer$columns[asked$from == i], asked$columns[[i]])
    was <- asked$ordinary[[i]]
    if (isAlone) {
      was <- rowsOfValue(was, asked$n, rep_len(1L, rows$n))
    }
    value <- withColumns(was, now, of$label)
    if (isOpaque(of$value)) {
      value <- sparseAgain(value, of$value, left)
    }
    if (of$to[1L] == "term") {
      rows$ofAction[[of$name]] <- list(value = value, shown = of)
    } else {
      rows[[of$to]] <- value
      ## a variable of the caller's has the new values in every term
      if (of$to[1L] == "values" && (isAlone || of$name %in% rows$given)) {
        rows$table[[of$name]] <- value
        if (of$name %not_in% rows$given) rows$found[[of$name]] <- of$value
      }
    }
  }
  rows
}

## 'rows', whose treatment is not read yet, on those that 'action' returns, with a
## value that it changed in the place of the one it was given. Where nothing tells
## which rows it returned they are read alone, without the others of the data. The
## 'scores' that were given are among the variables where an estimate 'readsScores'.
withNaAction <- function(rows, action, scores = NULL, readsScores = TRUE) {
  n <- rows$n
  if (length(unique(rows$keptBy)) > 1L) {
    rows$kept <- unique(unlist(rows$keptBy))
  }
  isDropping <- dbartsInternal("onlyDropsRows")(action)
  shown <- variablesShown(rows, isDropping)
  onKept <- if (!is.null(scores)) scoresOnRows(scores, rows, isFinal = FALSE)
  if (!is.null(onKept) && readsScores) {
    of <- rowsOfColumn(onKept, match(seq_len(n), rows$kept))
    label <- "'method.trt'"
    of <- list(value = of, name = "(method.trt)", label = label, to = "scores")
    shown[[length(shown) + 1L]] <- of
  }
  labels <- vapply(shown, `[[`, "", "label")
  asked <- columnsShown(shown, n, rows$kept, !rows$hasData, isDropping)
  expr <- rows$written$treatment$expr
  z <- rows$values$treatment[rows$kept]
  refuseLeft <- function(after) {
    refuseRowsLeft(asked$given, labels[asked$from], z, after, expr)
  }
  answer <- applyNaAction(
    action,
    asked$given,
    rownames(rows$table)[rows$kept],
    function() refuseLeft(z[0L])
  )
  newZ <- answer$columns[[match(2L, asked$from)]]
  warnTreatmentFilledIn(z[answer$at], newZ, expr)
  refuseLeft(newZ)
  rows$omitted <- answer$omitted
  rows$z.omitted <- if (!is.null(answer$omitted)) z[answer$omitted]

  at <- answer$at
  was <- rows$kept
  left <- was[at]
  ## copies of a row that 'subset' made can have been told apart
  isApart <- anyDuplicated(left) > 0L &&
    !all(vapply(
      answer$columns,
      function(x) sameColumn(rowsOfColumn(x, match(left, left)), x),
      NA
    ))
  isAlone <- is.null(at) || isApart
  before <- rows
  if (isAlone) {
    rows <- withRowsAlone(rows, answer, length(newZ))
    left <- rows$kept
  }
  rows$kept <- left
  rows$keptBy <- lapply(rows$keptBy, function(own) {
    if (identical(own, was)) {
      left
    } else if (isAlone) {
      which(was[at] %in% own)
    } else {
      own[own %in% left]
    }
  })
  rows$kept <- rows$keptBy[[1L]]
  rows <- withReturned(rows, shown, asked, answer, left, isAlone)
  rows$ofAction <- lapply(rows$ofAction, function(of) {
    env <- of$shown$env
    kept <- keptCall(of$shown$value, of$shown$expr)
    needs <- newdataVars(list(term = kept), visibleIn(before, env), env)
    c(
      list(value = of$value, expr = of$shown$expr, kept = kept),
      list(reads = FALSE, isRecast = TRUE),
      neededBy("term", needs)
    )
  })
  if (!is.null(rows$scores)) {
    rows$scores <- rowsOfColumn(rows$scores, left)
  } else if (!is.null(onKept)) {
    if (is.null(at)) {
      stopRowsUnknown()
    }
    rows$scores <- rowsOfColumn(onKept, at)
  }
  ## an offset that reads the treatment, of the values that there are now
  for (argument in grep("offset.rsp$", names(rows$values), value = TRUE)) {
    of <- rows$written[[argument]]
    if (!isDropping && readsTreatment(of$expr, rows)) {
      rows$values[[argument]] <- eval(of$expr, visibleIn(rows, of$env), of$env)
    }
  }
  rows
}

## 'rows' without its table, for the 'n' that an 'na.action' returned where nothing
## tells which they are. What it was not given of the rows cannot be put on them.
withRowsAlone <- function(rows, answer, n) {
  isOwn <- lengths(rows$keptBy) != length(rows$kept)
  if (is.null(answer$at) && any(isOwn)) {
    stopRowsUnknown()
  }
  rows$isAlone <- TRUE
  rows$n <- n
  rows$table <- readTable(NULL, n)$table
  if (!is.null(answer$names)) {
    attr(rows$table, "row.names") <- answer$names
  }
  rows$kept <- seq_len(n)
  rows
}

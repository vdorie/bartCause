## group.by rides in the formula rather than as a separate argument: a modeled
## intercept becomes an lmer-style (1 | g) term that stan4bart or lme4 reads,
## an unmodeled one just another right-hand-side term
addGroupTerm <- function(formula, group.by, use.ranef) {
  if (is.null(group.by)) {
    return(formula)
  }

  term <- group.by
  if (use.ranef) {
    term <- quote((1 | g))
    term[[2L]][[3L]] <- group.by
  }
  formula[[3L]] <- call("+", formula[[3L]], term)

  formula
}

## What group.by names: its value within data first, as the model frame reads
## a column or a function of columns, then where the call was written for
## whatever the expression needs that is not a column. A grouping factor is one value
## per row of data, so the value is checked against it before any subset is
## applied, and a group that the subset leaves out is none.
getGroupBy <- function(data, subset, group.by) {
  dataAreMissing <- missing(data)
  subsetIsMissing <- missing(subset)

  matchedCall <- match.call()

  if (is.null(matchedCall$group.by)) {
    return(NULL)
  }

  if (!dataAreMissing) {
    group.by <- eval(
      matchedCall$group.by,
      envir = data,
      enclos = parent.frame()
    )
  }

  if (!dataAreMissing && is.data.frame(data)) {
    checkGroupByLength(group.by, nrow(data), data)
  }

  ## subset is read as the model frame reads it, within data first, so an
  ## expression of columns does not have to be found in the caller's frame
  if (!subsetIsMissing) {
    subset <- if (dataAreMissing) {
      subset
    } else {
      eval(matchedCall$subset, envir = data, enclos = parent.frame())
    }
    group.by <- group.by[subset]
  }

  factor(group.by)
}

## Whether 'group.by' is a predictor of the model that 'arguments' are given to,
## those of 'call' or of one of its lists, and not a varying intercept
groupIsFixed <- function(arguments, call, env) {
  if ("use.ranef" %not_in% names(arguments)) {
    arguments <- call
  }
  use.ranef <- eval(arguments[["use.ranef"]], env)
  !is.null(use.ranef) && !isTRUE(use.ranef)
}

## Groups that are a predictor as the fits read them: numbers, as the ids of clinics
## are, name groups, and are a factor
asGroups <- function(groups) {
  if (is.numeric(groups) && is.null(dim(groups))) factor(groups) else groups
}

## The 'call' of a model that has 'group.by' as a predictor, with its groups a
## column of a copy of 'data' where they are numbers or an expression. The column has
## the name that group.by was written with, by which the settings of the trees know it,
## or that in factor( ) where the model reads the numbers too. What says which rows
## are fit and at what weight reads them under another name.
withFixedGroups <- function(call, data, env) {
  result <- list(call = call, data = data, env = env)
  expr <- call[["group.by"]]
  ## as addArgsList has the column of one from a list given by value
  if (is.call(expr) && identical(expr[[1L]], quote(quote))) {
    call[["group.by"]] <- expr <- expr[[2L]]
    result$call <- call
  }
  given <- evalAhead(expr, data, env)
  groups <- asGroups(given)
  if (is.symbol(expr) && identical(groups, given)) {
    return(result)
  }
  ## values given as they are have no writing to be named by
  term <- if (is.language(expr)) expr else quote(g)
  name <- if (is.symbol(term)) as.character(term) else deparse1(term)
  equations <- c("response", "treatment", "confounders", "parametric")
  if (!identical(groups, given)) {
    ## a term, or an operand of one, as the column's name writes it, or a variable
    written <- tryCatch(str2lang(name), error = function(e) term)
    group <- list(of = unparen(written), name = name)
    isTerm <- vapply(
      as.list(call)[c("confounders", "parametric")],
      function(e) {
        !identical(withGroupColumn(e, group, get0("generated names", env)), e)
      },
      NA
    )
    read <- namesRead(call, env, setdiff(names(call), c("", equations)))
    if (any(isTerm) || name %in% read) {
      name <- deparse1(call("factor", written))
    }
  }
  while (name %in% names(data) && !identical(as.name(name), expr)) {
    name <- paste0(name, ".")
  }
  for (argument in c("subset", "weights")) {
    if (name %in% all.vars(call[[argument]])) {
      numbers <- uniqueName(name, call, env, data)
      data[[numbers]] <- evalAhead(as.name(name), data, env)
      swap <- list(from = as.name(name), to = as.name(numbers))
      call[[argument]] <- swapTerms(call[[argument]], list(swap))
    }
  }
  data[[name]] <- groups
  call[["group.by"]] <- as.name(name)
  result[c("call", "env")] <- withValueBound(call, env, "data", data)
  result$data <- data
  result
}

## The equation that 'expr', an argument as written, gives: its 'value' in 'env'
## where that is an expression or a string of one, as a variable can hold, else
## 'expr' itself. The columns of 'data' come first, as in lm: where 'expr' has
## another value with them than in 'env', it reads one, and is itself a term.
equationOf <- function(expr, data, env, value) {
  if (is.null(expr) || !is.language(value) && !is.character(value)) {
    return(expr)
  }
  if (any(all.vars(expr) %in% names(data))) {
    ofColumns <- withSeedKept(tryCatch(
      suppressWarnings(eval(expr, data, env)),
      error = function(e) NULL
    ))
    ## a formula made in a function has another environment each time
    ofCode <- function(e) {
      if (is.call(e)) {
        attributes(e) <- NULL
      }
      e
    }
    if (!identical(ofCode(ofColumns), ofCode(value))) {
      return(expr)
    }
  }
  if (is.character(value)) str2lang(value) else value
}

## The calls that equationAhead has found to give no equation, 'known', a list for
## as long as a call to bartc lasts: they are not run again to see
termsRead <- new.env(parent = emptyenv())

isKnownTerm <- function(expr) {
  any(vapply(termsRead$known, identical, NA, expr))
}

## 'call', the matched call of the function whose frame is 'frame', with its
## equations read (equationOf); 'env' is where the call was written.
withEquationsRead <- function(call, frame, env) {
  for (argument in c("confounders", "parametric")) {
    if (is.null(call[[argument]]) || isKnownTerm(call[[argument]])) {
      next
    }
    value <- tryCatch(
      get(argument, frame),
      error = function(e) NULL,
      warning = function(w) NULL
    )
    call[[argument]] <- equationOf(call[[argument]], frame$data, env, value)
  }
  call
}

## The equation that 'expr' gives (equationOf), read ahead of the fits: they are
## left the random numbers and the warnings of its evaluation. It is 'expr'
## where a string is no equation, which is the fits' to report.
equationAhead <- function(expr, data, env) {
  ## a sum of terms gives numbers, never an equation
  isSum <- is.call(expr) && deparse1(expr[[1L]]) %in% c("+", "-", "*", ":", "^")
  if (is.null(expr) || isSum || isKnownTerm(expr) || "." %in% all.vars(expr)) {
    return(expr)
  }
  read <- function() {
    tryCatch(evalAhead(expr, NULL, env), error = function(e) NULL)
  }
  ## a symbol can be an argument of the caller's, which is evaluated once
  value <- if (is.symbol(expr)) read() else withSeedKept(read())
  isValue <- is.call(expr) && !is.language(value) && !is.character(value)
  if (isValue && !is.null(termsRead$known)) {
    termsRead$known <- c(termsRead$known, expr)
  }
  tryCatch(equationOf(expr, data, env, value), error = function(e) expr)
}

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

isListOfColumns <- function(data) {
  is.list(data) && !is.data.frame(data) && !is.null(names(data))
}

## Whether the confounders of 'call' are one matrix or data frame that is an
## element of the list 'data', or a part of it, and its one equation. That is no
## column of a data frame, and the fits read it by itself, as they do one given
## without data.
isMatrixOfList <- function(call, data, env) {
  isMatrix <- function(x) length(dim(x)) == 2L
  matrices <- names(data)[vapply(data, isMatrix, NA)]
  isWhole <- function(given) {
    expr <- given[["confounders"]]
    if (is.call(expr) && identical(expr[[1L]], quote(`~`))) {
      expr <- expr[[length(expr)]]
    }
    is.null(expr) ||
      any(all.vars(expr) %in% matrices) &&
        (is.symbol(expr) || isPart(expr)) &&
        isMatrix(evalAhead(expr, data, env))
  }
  lists <- Filter(isListCall, as.list(call)[c("args.rsp", "args.trt")])
  !is.null(call[["confounders"]]) &&
    is.null(call[["parametric"]]) &&
    all(vapply(c(list(call), lists), isWhole, NA))
}

## 'expr', the 'argument' of a model as equationAhead gives it, with a formula
## that has no left side as its right side
rightSide <- function(expr, argument) {
  if (!is.call(expr) || !identical(expr[[1L]], quote(`~`))) {
    return(expr)
  }
  if (length(expr) == 3L) {
    stop(
      "a formula given as '",
      argument,
      "' must have no left side, as in ~ x1 + x2",
      call. = FALSE
    )
  }
  expr[[2L]]
}

## bartc's 'call' and 'args', its lists of arguments that were given by value, with
## what 'read' gives in the place of the arguments of the call and of those of each
## model's list, written out in the call or given by value. It is given these, the
## name of the list, "call" for the call, and the call as it is by then.
withListsRead <- function(call, args, read) {
  call <- read(call, "call", call)
  for (name in names(args)) {
    if (isListCall(call[[name]])) {
      call[[name]] <- read(call[[name]], name, call)
    } else if (is.list(args[[name]])) {
      args[[name]] <- read(args[[name]], name, call)
    }
  }
  list(call = call, args = args)
}

## The equations that a model reads: those in its list, 'own', each in the place of
## the call's, 'ofCall'
equationsOfModel <- function(own, ofCall) {
  all <- c(own, ofCall)
  all[!duplicated(names(all))]
}

## The 'call' to bartc with its data and its equations each in the one form that
## the fits read, the 'env' to read it in and the lists of arguments, 'args',
## those of 'args.rsp' and 'args.trt', given by value. A list of data is its data
## frame, and each equation is as readEquation has it. 'beside' has, for each
## model, what predict has to know of the columns that this added to the data,
## and 'columns' are their names. What draws random numbers does so from 'seed',
## where one is given, as the fits do.
withDataRead <- function(call, env, args, seed) {
  result <- list(call = call, env = env, args = args)
  data <- if (!is.null(call[["data"]])) eval(call[["data"]], env)
  given <- data
  others <- list()
  if (!is.null(seed)) {
    around <- .GlobalEnv[[".Random.seed"]]
    on.exit(restoreSeed(around))
    set.seed(seed)
  }
  overLists <- function(read) {
    is <- withListsRead(call, args, function(arguments, label, now) {
      call <<- now
      read(arguments, label)
    })
    call <<- is$call
    args <<- is$args
  }
  if (is.null(data)) {
    ## each equation is its value, of which x1 + x2 is a sum. It is evaluated once
    ## where it draws random numbers or another is a formula, whose variables are
    ## to be columns, of a data frame that has none.
    env <- new.env(parent = env)
    values <- isRandom <- list()
    overLists(function(arguments, label) {
      for (argument in c("confounders", "parametric")) {
        key <- paste(label, argument)
        seed <- .GlobalEnv[[".Random.seed"]]
        ## a term such as (1 | g) has no value: what holds one is read as the
        ## formula that it is, whose variables are found as a formula's are
        equation <- NULL
        from <- env
        if (argument == "parametric") {
          equation <- arguments[[argument]]
          ## one that came through '...' is what was written, where it was
          of <- if (is.symbol(equation)) {
            get0("generated names", env)[[as.character(equation)]]
          }
          if (!is.null(of)) {
            equation <- of$expr
            ## in a child, so that readEquation does not take the whole of it
            ## back to the name it came under
            from <- new.env(parent = of$from)
          }
          equation <- equationAhead(equation, NULL, from)
        }
        values[[key]] <<- tryCatch(
          if (hasBarTerm(equation) && !inherits(equation, "formula")) {
            eval(call("~", equation), from)
          } else {
            eval(arguments[[argument]], env)
          },
          error = function(e) NULL
        )
        isRandom[[key]] <<- !identical(seed, .GlobalEnv[[".Random.seed"]])
      }
      arguments
    })
    noColumns <- function() {
      n <- NROW(evalAhead(call[["treatment"]], NULL, env))
      as.data.frame(matrix(0, n, 0L))
    }
    ## a group that reads the treatment needs columns too, for withTreatedTerms
    hasFormula <- any(vapply(values, inherits, NA, "formula")) ||
      is.call(call[["group.by"]]) &&
        isTreatedGroup(call[["group.by"]], call, noColumns(), env)
    generated <- get0("generated names", env)
    overLists(function(arguments, label) {
      for (argument in c("confounders", "parametric")) {
        expr <- arguments[[argument]]
        value <- values[[paste(label, argument)]]
        isBound <- hasFormula || isRandom[[paste(label, argument)]]
        if (inherits(value, "formula")) {
          refuseWithoutData(value, argument)
          arguments[[argument]] <- value
        } else if (isBound && is.call(expr) && !is.null(value)) {
          name <- uniqueName(argument, call, env)
          generated[[name]] <<- list(expr = expr, from = parent.env(env))
          env[[name]] <- value
          arguments[[argument]] <- as.name(name)
        }
      }
      arguments
    })
    env[["generated names"]] <- generated
    if (hasFormula) {
      data <- noColumns()
    }
  }
  if (isListOfColumns(data) && !isMatrixOfList(call, data, env)) {
    n <- NROW(tryCatch(
      evalAhead(call[["treatment"]], data, env),
      error = function(e) NULL
    ))
    if (n == 0L) {
      n <- max(0L, vapply(data, NROW, 0L))
    }
    asFrame <- listAsDataFrame(data, n)
    data <- asFrame$data
    others <- asFrame$others
    env <- list2env(others, parent = env)
  }

  columns <- data
  ## what group.by was written as, and its column, where one was made
  group <- NULL
  ## what was read of the call's arguments, and of those of each list
  read <- list()
  readArguments <- function(arguments, label) {
    read[[label]] <<- list()
    for (argument in c("confounders", "parametric", "group.by")) {
      expr <- arguments[[argument]]
      if (is.null(expr)) {
        next
      }
      ## a group with an intercept of its own is resolveGroupColumn's, and one that
      ## reads the treatment withTreatedTerms's
      isOther <- argument == "group.by" &&
        (!groupIsFixed(arguments, call, env) ||
          isTreatedGroup(expr, call, data, env))
      if (isOther) {
        next
      }
      equation <- readEquation(
        expr,
        argument,
        call,
        data,
        env,
        columns,
        others
      )
      data <<- equation$data
      env <<- equation$env
      ## a term that is numbers stays one: as a group they are a factor
      if (
        !is.null(equation$group) &&
          !is.numeric(equation$data[[equation$group$name]])
      ) {
        group <<- equation$group
      }
      read[[label]][[argument]] <<- equation[besideParts]
      if (!identical(equation$expr, expr)) {
        arguments[[argument]] <- equation$expr
      }
    }
    arguments
  }
  besideParts <- c("columns", "held", "read", "others")
  overLists(readArguments)
  ## a term of a 'parametric' equation that is a column among the confounders of a
  ## model is that column: kept apart, the two would have one name
  made <- do.call(c, lapply(unname(read), function(of) of$confounders$read))
  if (length(made) > 0L) {
    overLists(function(arguments, label) {
      expr <- arguments[["parametric"]]
      for (e in Filter(is.call, if (is.language(expr)) termsOf(expr))) {
        name <- deparse1(asWritten(e, get0("generated names", env)))
        if (name %in% names(made)) {
          swap <- list(from = e, to = as.name(name))
          arguments[["parametric"]] <-
            swapTerms(arguments[["parametric"]], list(swap))
          read[[label]][["parametric"]]$read[[name]] <<- made[[name]]
        }
      }
      arguments
    })
  }
  ## a term of an equation that is what group.by is written as is the group's
  ## column: kept apart, the two would have one name
  if (!is.null(group)) {
    generated <- get0("generated names", env)
    overLists(function(arguments, label) {
      for (argument in c("confounders", "parametric")) {
        expr <- arguments[[argument]]
        if (!is.null(expr)) {
          swapped <- withGroupColumn(expr, group, generated)
          if (!identical(swapped, expr)) {
            arguments[[argument]] <- swapped
          }
        }
      }
      arguments
    })
  }
  result$args <- args

  beside <- lapply(structure(names(args), names = names(args)), function(name) {
    own <- unname(equationsOfModel(read[[name]], read$call))
    lapply(
      structure(besideParts, names = besideParts),
      function(part) unlist(lapply(own, `[[`, part), recursive = FALSE)
    )
  })
  result$beside <- Filter(function(of) any(lengths(of) > 0L), beside)
  result$columns <- setdiff(names(data), names(given))
  if (!identical(data, given)) {
    bound <- withValueBound(call, env, "data", data)
    call <- bound$call
    env <- bound$env
  }
  result$call <- call
  result$env <- env
  result$data <- data
  result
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

## 'e' with what each made-up name in 'generated' stands for put back
asWritten <- function(e, generated) {
  do.call(substitute, list(e, lapply(generated, `[[`, "expr")))
}

## Whether 'e', an equation, has a group's term
hasBarTerm <- function(e) {
  isBar(e) ||
    isFormulaOperator(e) && any(vapply(as.list(e)[-1L], hasBarTerm, NA))
}

## Stops for a formula of a call without data that has a '.', or an offset
refuseWithoutData <- function(formula, argument) {
  if ("." %in% all.vars(formula)) {
    stop("'.' in formula and no 'data' argument", call. = FALSE)
  }
  if (hasOffsetTerm(formula)) {
    refuseOffsetTerm(argument)
  }
}

## 'expr', the 'argument' of a model that is an equation, or a group that is a
## confounder, as the fits read it from the 'data' and the 'env' that are returned
## with it. A formula is its right side, read in 'given', the columns of the data
## as it was given, then in the 'others' of a list of data, and then in the
## formula's environment.
##
## The fits hold what is in no column at the values it had, in the rows at the
## other treatment and in those of predict as well. So a variable of the
## caller's with a value for each row is made a column, and so is a term for
## whose values the fits would have others (columnOfTerm).
##
## For predict, 'columns' are those that new rows need, with the names they were
## written with. 'held' are the terms that are at the values of the rows that were
## fit, and 'read' the formulas of the others.
readEquation <- function(expr, argument, call, data, env, given, others) {
  isGroup <- argument == "group.by"
  writer <- NULL
  if (!isGroup) {
    ## without data an argument is its value, which the fits read
    if (is.null(data)) {
      return(list(expr = expr, data = data, env = env))
    }
    expr <- equationAhead(expr, data, env)
    writer <- environment(expr)
    expr <- rightSide(expr, argument)
  }
  generated <- get0("generated names", env)
  written <- function(e) deparse1(asWritten(e, generated))
  if (is.symbol(expr) && as.character(expr) %not_in% names(data)) {
    ## a data frame is no variable, and its columns are
    value <- get0(as.character(expr), env)
    if (is.data.frame(value)) {
      expr <- sumOf(lapply(names(value), function(x) call("[[", expr, x)))
    }
  }
  result <- list(expr = expr, data = data, env = env)
  isTable <- is.language(expr) && is.data.frame(given) && nrow(given) > 1L

  if (isTable) {
    from <- if (is.null(writer)) env else list2env(others, parent = writer)
    ofTreatment <- union(
      namesWritten(call[["treatment"]], generated, writer),
      columnsMadeOf(call[["treatment"]], given, env)
    )
    ofModel <- c(
      ofTreatment,
      namesWritten(call[["response"]], generated, writer)
    )
    ofCall <- all.vars(call)
    ofCall <- if ("." %in% ofCall) {
      names(given)
    } else {
      intersect(names(given), ofCall)
    }
    left <- rowsOfFits(call, given, env, argument)
    treatment <- treatmentOfCall(call, given, env)
    ## what the fits read in place of 'e', NULL where it stays as it is written
    asColumn <- function(e) {
      isTreated <- any(all.vars(e) %in% ofTreatment) ||
        !isGroup && changesWithTreatment(e, treatment, given, from)
      of <- columnOfTerm(
        e,
        given,
        from,
        ofTreatment,
        ofModel,
        isGroup,
        ## withTreatedTerms works one that reads the treatment out on every row
        if (!isTreated || isGroup) left,
        ## a 'parametric' equation can have one, and the coefficient its name
        ofUser = argument == "confounders" &&
          !isTreated &&
          callsUser(e, given, from)
      )
      if (!is.null(of$value)) {
        ## the column of the treatment has no part in it
        refuseSameAtBoth(e, treatment, generated, of$value)
      }
      if (isTreated && !isGroup && is.null(of$value)) {
        refuseTreatmentOfOthers(e, treatment, given, from, written(e))
      }
      if (of$isHeld && is.null(of$value) && anyNA(given[ofCall], TRUE)) {
        ## the rows that are left out are not left out of what it reads
        refuseTreatmentWithElements(deparse1(e))
      }
      if (of$isHeld && !isGroup) {
        result$held <<- c(result$held, written(e))
      }
      if (is.null(of$value)) {
        return(NULL)
      }
      name <- written(e)
      while (
        name %in%
          names(result$data) &&
          !identical(result$data[[name]], of$value)
      ) {
        name <- paste0(name, ".")
      }
      result$data[[name]] <<- of$value
      if (!isGroup && !of$isHeld) {
        result$read[[name]] <<- stats::as.formula(call("~", of$kept), of$env)
        asked <- vapply(lapply(of$asked, as.name), written, "")
        result$columns <<- c(result$columns, structure(asked, names = asked))
      }
      as.name(name)
    }
    terms <- Filter(is.call, if (isGroup) list(expr) else termsOf(expr))
    swaps <- lapply(terms, function(e) list(from = e, to = asColumn(e)))
    swaps <- Filter(function(swap) !is.null(swap$to), swaps)
    expr <- swapTerms(expr, swaps)
    for (swap in swaps) {
      if (!all(all.vars(swap$to) %in% all.vars(expr))) {
        text <- "the values of '%s' cannot be put on the rows of the fit; make it a column of 'data'"
        stop(sprintf(text, written(swap$from)), call. = FALSE)
      }
    }
  }

  if (!is.null(writer)) {
    own <- c(names(result$data), names(others), names(data))
    bound <- boundFrom(expr, writer, own, call, env)
    expr <- bound$expr
    env <- bound$env
    generated <- get0("generated names", env)
  }
  if (isTable) {
    ofModel <- unlist(lapply(
      as.list(call)[names(call) %in% c("response", "treatment")],
      all.vars
    ))
    terms <- if (isGroup) list(expr) else termsOf(expr)
    treated <- all.vars(call[["treatment"]])
    roles <- rolesOfTerms(terms, result$data, env, treated)
    ## the fits find no variable but a column in a function written out
    inFunctions <- unlist(lapply(terms, namesInFunctions))
    inFunctions <- intersect(c(roles$tables, roles$unread), inFunctions)
    beside <- union(roles$beside, inFunctions)
    beside <- setdiff(beside, c(ofModel, names(given)))
    ## what is no column is the fits' own to read
    beside <- Filter(
      function(name) isColumnOf(get(name, env), nrow(given)),
      beside
    )
    for (name in beside) {
      result$data[[name]] <- get(name, env)
    }
    if (!isGroup) {
      columns <- vapply(lapply(beside, as.name), written, "")
      result$columns <- c(result$columns, structure(columns, names = beside))
      ## new rows can have the tables too, and what is one number, by the names
      ## that they were written with
      tables <- setdiff(all.vars(expr), beside)
      tables <- Filter(
        function(name) !is.function(get0(name, env)),
        intersect(tables, as.character(names(generated)))
      )
      tables <- vapply(
        structure(tables, names = tables),
        function(name) {
          of <- generated[[name]]$expr
          if (is.symbol(of) && !isDotsElement(of)) as.character(of) else name
        },
        ""
      )
      isRenamed <- tables != names(tables) & tables %not_in% names(given)
      result$others <- tables[isRenamed]
      ## those of the data as well, as the caller can have one of their name
      read <- all.vars(expr)
      if ("." %in% read) {
        read <- c(read, names(given))
      }
      ofData <- setdiff(
        intersect(read, names(given)),
        c(
          columnsMadeOf(call[["response"]], given, env),
          columnsMadeOf(call[["treatment"]], given, env)
        )
      )
      result$columns <- c(result$columns, structure(ofData, names = ofData))
    }
  }
  ## a group that is not one column is made one, named as it was written, so that
  ## predict has a column to put the new rows' groups in
  if (isGroup && is.data.frame(given) && nrow(given) > 1L && !is.symbol(expr)) {
    value <- eval(expr, result$data, env)
    checkGroupByLength(value, nrow(result$data), result$data)
    ## values given as they are have no writing to be named by
    if (is.language(expr)) {
      of <- written(expr)
      name <- of
      ## a column that a term of the same writing was made is the group's too
      while (
        name %in%
          names(result$data) &&
          (name %in% names(given) || !identical(result$data[[name]], value))
      ) {
        name <- paste0(name, ".")
      }
      result$group <- list(
        of = asWritten(unparen(expr), generated),
        name = name
      )
    } else {
      name <- "g"
      while (name %in% c(names(result$data), all.vars(call))) {
        name <- paste0(name, "g")
      }
    }
    result$data[[name]] <- value
    expr <- as.name(name)
  }
  result$expr <- expr
  result$env <- env
  result
}

## The variables that 'expr' of bartc's call, whose 'generated' names stand for
## others, reads, by the names they have in 'writer', or where the call is
## for NULL
namesWritten <- function(expr, generated, writer) {
  unlist(lapply(all.vars(expr), function(name) {
    is <- generated[[name]]
    if (is.null(writer) || is.null(is)) {
      name
    } else if (identical(is$from, writer)) {
      all.vars(is$expr)
    }
  }))
}

## What a column of the term 'e' of an equation has, evaluated as it was written:
## in 'given', the data's columns, and then in 'from', where it was written. Its
## 'value' is NULL where it needs no column. It needs one where the fits, which
## have only the values of its variables, would get another from them, since a
## function as with(rates, v) or rates %$% v finds an element by a name that is a
## variable's too, or since it draws random numbers, once for each model and
## again for the rows at the other treatment, or since it has a bar, a logical
## "or" that lme4 reads as a group's term. It also needs one where it reads what
## no column can hold, as a sparse vector, and where it 'isHeld' at a value for
## each row that new rows do not have, or where it has other values on some of the
## rows 'left' (rowsOfFits) than on all, as I(x - mean(x)) does, or where it calls
## a function 'ofUser', which dbarts does not keep. 'asked' are the
## variables that new rows need for it, and 'env' is where 'kept' is evaluated on
## them.
##
## A term that reads the treatment, one of the names 'ofTreatment', differs in the
## rows at the other one and can be no column. Such a one whose value the fits
## would not get stops the call.
columnOfTerm <- function(
  e,
  given,
  from,
  ofTreatment,
  ofModel,
  isGroup,
  left,
  ofUser
) {
  result <- list(isHeld = FALSE)
  n <- nrow(given)
  read <- function(e, data) {
    tryCatch(suppressWarnings(eval(e, data, from)), error = function(e) NULL)
  }
  before <- .GlobalEnv[[".Random.seed"]]
  value <- read(e, given)
  after <- .GlobalEnv[[".Random.seed"]]
  restoreSeed(before)
  if (!is.atomic(value) || NROW(value) != n) {
    return(result)
  }

  roles <- variableRoles(e, given, from)
  beside <- setdiff(roles$beside, ofModel)
  rows <- as.list(given[intersect(names(given), all.vars(e))])
  rows[beside] <- mget(beside, from, inherits = TRUE)
  result$isHeld <- roles$isHeld
  isObject <- !all(vapply(rows[beside], isColumnOf, NA, n))
  held <- withValues(e, names(given), from)
  isOther <- !identical(held$expr, e) &&
    !haveSameValues(value, withSeedKept(read(held$expr, given))) ||
    length(held$missing) > 0L
  isRandom <- !identical(before, after)
  ofGroup <- isGroup && length(beside) > 0L
  ## the fits find no variable but a column in a function written out
  isUnfound <- any(c(roles$tables, roles$unread) %in% namesInFunctions(e))
  ## lme4 reads a bar anywhere in a formula as a group's term, one inside a
  ## function too, so a term that has one is a column, which has none
  isBarred <- any(c("|", "||") %in% all.names(e))
  if (isGroup) {
    ## nor one that was handed on, by the name it has here
    generated <- names(get0("generated names", from))
    functions <- setdiff(all.names(e, unique = TRUE), c(names(given), beside))
    handedOn <- lapply(intersect(functions, generated), get0, from)
    isUnfound <- isUnfound || any(vapply(handedOn, is.function, NA))
  }
  kept <- stats::makepredictcall(value, e)
  ## the v that sd(v) reads has the rows of the fits where another term makes it
  ## a column
  others <- Filter(
    function(name) isColumnOf(get0(name, from), n),
    setdiff(c(roles$tables, roles$unread), ofModel)
  )
  whole <- c(rows, mget(others, from, inherits = TRUE))
  isOfAll <- any(vapply(
    left,
    function(at) {
      onRows <- withSeedKept(read(kept, rowsOfValue(whole, n, at)))
      !sameOnRows(as.vector(onRows), as.vector(rowsOfValue(value, n, at)))
    },
    NA
  ))
  needsColumn <- c(
    isOther,
    isRandom,
    ofGroup,
    isUnfound,
    isBarred,
    isObject,
    isOfAll,
    ofUser
  )
  if (!any(needsColumn, result$isHeld)) {
    return(result)
  }

  ## leaving one that it reads as it was gives another value
  isRead <- function(name) {
    asOn <- function(at, names) {
      rows[names] <- rowsOfValue(rows[names], n, at)
      withSeedKept(read(e, rows))
    }
    any(vapply(
      c(list(-n), otherOrders(n)),
      function(at) {
        whole <- asOn(at, setdiff(names(rows), name))
        NROW(whole) != length(seq_len(n)[at]) ||
          !haveSameValues(whole, asOn(at, names(rows)))
      },
      NA
    ))
  }
  if (any(vapply(intersect(all.vars(e), ofTreatment), isRead, NA))) {
    if (isOther) {
      refuseTreatmentWithElements(deparse1(e))
    }
    return(result)
  }
  if (isRandom) {
    restoreSeed(after)
  }
  if (!result$isHeld) {
    result$asked <- setdiff(roles$columns, ofModel)
  }
  result$env <- roles$env
  result$kept <- kept
  result$value <- value
  result
}

## The rows of 'data' that the fits of 'call' may be left with, as positions,
## where these are not every row once: those that 'subset' keeps, and with them
## those with a missing response again, which the test rows have at both
## treatments, and as predict does with every new row. A 'parametric' equation is
## evaluated on every row but where the test rows are given. What an 'na.action'
## leaves is not known yet: a call that has one is read again once it is applied.
rowsOfFits <- function(call, data, env, argument) {
  if (!is.null(call[["na.action"]])) {
    return(NULL)
  }
  all <- seq_len(nrow(data))
  read <- function() {
    rows <- treatmentAndRows(call, env)$rows
    isMissing <- is.na(eval(call[["response"]], data, env))[rows]
    left <- list(c(rows, rows[isMissing]))
    if (argument == "parametric") {
      return(left[any(isMissing)])
    }
    Filter(function(at) !identical(at, all), c(left, list(rows)))
  }
  c(valueIfAny(read()), list(c(all, all)))
}

## The treatment of 'call' as what is written with it reads it (treatmentToSet),
## NULL where it has no value for each row of 'data'
treatmentOfCall <- function(call, data, env) {
  read <- treatmentAndRows(call, env)
  if (!is.null(read) && length(read$z) == nrow(data)) {
    treatmentToSet(call[["treatment"]], read$z, read$rows, data, env)
  }
}

## Whether the 'group' of 'call' has another value at the other treatment
isTreatedGroup <- function(group, call, data, env) {
  is.data.frame(data) &&
    changesWithTreatment(group, treatmentOfCall(call, data, env), data, env)
}

## The names of the 'treatment', a variable or those it is written with, as they
## were written
namesOfTreatment <- function(treatment, generated) {
  names <- lapply(names(treatment$variables), as.name)
  vapply(lapply(names, asWritten, generated), deparse1, "")
}

## Whether 'e' may read the 'treatment': it has its name in it, or it reads
## variables that it does not name, as get("z") does
mayReadTreatment <- function(e, treatment, data, env) {
  names <- c(
    all.vars(treatment$expr),
    names(treatment$variables),
    namesOfTreatment(treatment, get0("generated names", env))
  )
  read <- dbartsInternal("expressionDataNames")(e, withParts = TRUE)
  any(c(all.vars(e), read) %in% names) ||
    dbartsInternal("readsByWays")(
      e,
      dbartsInternal("variablesPlace")(data, env)
    )
}

## Whether 'e' calls a function that is no package's
callsUser <- function(e, data, env) {
  dbartsInternal("callsUser")(e, dbartsInternal("variablesPlace")(data, env))
}

## Whether 'e' has another value with each row at the 'treatment' it did not get,
## as get("z") does
changesWithTreatment <- function(e, treatment, data, env) {
  valueAt <- function(arm) {
    valueIfAny(evalAtTreatment(e, treatment, arm, data, env))
  }
  !is.null(treatment) &&
    mayReadTreatment(e, treatment, data, env) &&
    !sameOnRows(valueAt(treatment$arm), valueAt(1L - treatment$arm))
}

## Stops for a term 'e', written as 'text', whose value in a row changes with the
## treatment of other rows, as mean(z) does
refuseTreatmentOfOthers <- function(e, treatment, data, from, text) {
  if (is.null(treatment)) {
    return(invisible(NULL))
  }
  valueAt <- function(arm) {
    valueIfAny(evalAtTreatment(e, treatment, arm, data, from))
  }
  e <- stats::makepredictcall(valueAt(treatment$arm), e)
  if (dbartsInternal("readsOtherRows")(treatment$arm, valueAt)) {
    refuseOtherRows(text, treatment)
  }
}

## Stops for a term 'e' that has the same 'value' at both treatments where the
## name of the 'treatment' is in it as it was written, as in I(d$z * x)
refuseSameAtBoth <- function(e, treatment, generated, value) {
  e <- asWritten(e, generated)
  dbartsInternal("refuseSameAtBoth")(
    e,
    deparse1(e),
    namesOfTreatment(treatment, generated),
    rowsOfValue(value, NROW(value), treatment$rows)
  )
}

## Stops for an offset or a term, written as 'text', that reads the treatment of
## other rows. The treatment has a center as a number: that of a factor is of
## whether a row is treated.
refuseOtherRows <- function(text, treatment) {
  centered <- treatment$expr
  if (is.factor(treatment$z)) {
    centered <- call("==", centered, as.character(treatment$values[2L]))
  }
  minus <- if (is.call(centered)) call("(", centered) else centered
  stop(
    "'",
    text,
    "' cannot be worked out at the other treatment: its value in a row ",
    "depends on the treatment of other rows, as mean(",
    deparse1(centered),
    ") does. Work the center out before the fit and write ",
    deparse1(call("-", minus, quote(m))),
    call. = FALSE
  )
}

## The variables that the functions written out in 'e' read from outside them
namesInFunctions <- function(e) {
  if (!is.call(e)) {
    return(NULL)
  }
  if (!identical(e[[1L]], quote(`function`))) {
    return(unlist(lapply(as.list(e), namesInFunctions)))
  }
  found <- character()
  mapTerms(e, function(e, hidden, mode) {
    if (mode == "any" && is.symbol(e)) {
      found <<- union(found, setdiff(as.character(e), hidden))
    }
    NULL
  })
  found
}

## The call 'e' with the value in 'from' of each variable in it that is not among
## 'own', as a fit that keeps no environment has it, as 'expr', and the names of
## the 'missing' ones, which are not there and which such a fit asks for
withValues <- function(e, own, from) {
  own <- c(own, namesAssigned(e))
  missing <- character()
  expr <- mapTerms(e, function(e, hidden, mode) {
    name <- if (mode == "any" && is.symbol(e)) as.character(e) else ""
    if (name %in% c("", own, hidden)) {
      return(NULL)
    }
    if (!isDotsElement(e) && !exists(name, from)) {
      missing <<- c(missing, name)
      return(NULL)
    }
    tryCatch(eval(e, from), error = function(e) NULL)
  })
  list(expr = expr, missing = missing)
}

## Whether 'a' and 'b' have the same values in the same shape, whatever the names
haveSameValues <- function(a, b) {
  identical(a, b) ||
    is.atomic(a) &&
      is.atomic(b) &&
      identical(dim(a), dim(b)) &&
      identical(as.vector(a), as.vector(b))
}

## Stops for 'text', which cannot be read at both treatments: what it takes of
## the treatment differs between them, and what else it reads is found by its
## own functions alone
refuseTreatmentWithElements <- function(text) {
  stop(
    "'",
    text,
    "' reads the treatment and a value that is not a column of 'data'; ",
    "add that value to 'data'",
    call. = FALSE
  )
}

## 'expr', the right side of a formula made in 'from', with its variables and
## functions that are not among 'own', the names of the data, read from there by
## names bound in a child of 'env', which is returned with it. The names of its
## 'call' are not taken.
boundFrom <- function(expr, from, own, call, env) {
  bound <- new.env(parent = env)
  generated <- get0("generated names", env)
  taken <- c(own, namesRead(call, env))
  expr <- mapTerms(
    expr,
    function(e, hidden, mode) {
      is <- list(expr = e, from = from)
      as <- names(generated)[vapply(generated, identical, NA, is)]
      if (mode == "any" && length(as) > 0L && !any(all.vars(e) %in% hidden)) {
        return(as.symbol(as[1L]))
      }
      name <- if (is.symbol(e)) as.character(e) else ""
      if (name %in% c("", if (mode == "any") c(".", own, hidden))) {
        return(NULL)
      }
      isDots <- isDotsElement(e)
      isThere <- isDots || exists(name, from, mode = mode)
      if (
        isShared(e, from, env, mode) ||
          !isDots && identical(holderOf(name, from), holderOf(name, env)) ||
          !isThere && !exists(name, env, mode = mode)
      ) {
        return(NULL)
      }
      if (!isThere) {
        ## one of that name where bartc was called is another
        stop("object '", name, "' not found", call. = FALSE)
      }
      as <- if (isDots) ".variable" else name
      while (as %in% taken || exists(as, bound)) {
        as <- paste0(as, ".")
      }
      bound[[as]] <- if (isDots) eval(e, from) else get(name, from, mode = mode)
      generated[[as]] <<- is
      as.symbol(as)
    }
  )
  bound[["generated names"]] <- generated
  list(expr = expr, env = bound)
}

## What the term 'expr' reads, by newdataVars: 'beside' are the variables
## that are not in 'data' and that new rows need, 'tables' the others with a value
## for each row, which it only looks values up in, as pop[state] or
## area[match(state, keys)] do, and 'unread' those that no row of 'data' made it
## read. 'columns' are all that new rows need. 'isHeld' is whether it has values
## that belong to the rows of 'data', so that others have none, and 'env' where
## it is evaluated on new rows.
variableRoles <- function(expr, data, env) {
  n <- nrow(data)
  found <- character()
  mapTerms(expr, function(e, hidden, mode) {
    name <- if (mode == "any" && is.symbol(e)) as.character(e) else ""
    if (name %not_in% c("", ".", names(data), hidden, found)) {
      value <- get0(name, env)
      if (isColumnOf(value, n)) {
        found <<- c(found, name)
      }
    }
    NULL
  })
  isOne <- is.symbol(expr) &&
    (length(found) > 0L ||
      as.character(expr) %in% names(data) ||
      length(get0(as.character(expr), env)) != n)
  if (n < 2L || isOne) {
    ofData <- intersect(all.vars(expr), names(data))
    return(list(
      beside = found,
      columns = c(ofData, found),
      isHeld = FALSE,
      env = env
    ))
  }
  needs <- newdataVars(list(term = expr), data, env)
  isHeld <- length(needs$held) > 0L
  beside <- if (isHeld) found else needs$outside
  list(
    beside = beside,
    tables = setdiff(found, c(beside, needs$unread)),
    unread = needs$unread,
    columns = needs$columns$term,
    isHeld = isHeld,
    env = needs$env
  )
}

## What the variables of 'formula', a formula or a named list of expressions, need
## of new rows
newdataVars <- function(formula, data, env = environment(formula)) {
  dbartsInternal("newdataVars")(formula, data, env)
}

## Whether 'x' can be a column of 'n' rows
isColumnOf <- function(x, n) {
  is.atomic(x) && !isS4(x) && length(dim(x)) < 3L && NROW(x) == n
}

## The roles of the variables in 'terms': one that is a table in some of them
## alone is one that new rows need. So is one that no row made a term written
## with the treatment, one of the names 'ofTreatment', read: the rows at the
## other treatment can.
rolesOfTerms <- function(terms, data, env, ofTreatment = NULL) {
  roles <- lapply(terms, variableRoles, data, env)
  isTreated <- vapply(terms, function(e) any(all.vars(e) %in% ofTreatment), NA)
  of <- function(roles, part) unique(unlist(lapply(roles, `[[`, part)))
  beside <- union(of(roles, "beside"), of(roles[isTreated], "unread"))
  list(
    beside = beside,
    tables = setdiff(of(roles, "tables"), beside),
    unread = setdiff(of(roles, "unread"), beside)
  )
}

sameOnRows <- function(a, b) {
  isTRUE(all.equal(a, b, check.attributes = FALSE))
}

## 'expr' with other names for its variables, but for those that are a
## function's own
withNames <- function(expr, names) {
  mapTerms(expr, function(e, hidden, mode) {
    if (mode == "any" && is.symbol(e) && as.character(e) %not_in% hidden) {
      names[[as.character(e)]]
    }
  })
}

## The terms of an equation, its variables as a model frame has them, with those
## that name a group or without
termsOf <- function(expr, withGroups = TRUE) {
  if ("." %in% all.vars(expr)) {
    expr <- dotWrittenOut(expr, character(), character())
  }
  if (withGroups) {
    expr <- withoutBars(expr)
  }
  tryCatch(
    as.list(attr(
      stats::terms(eval(call("~", expr), baseenv())),
      "variables"
    ))[-1L],
    error = function(e) NULL
  )
}

## The value of 'expr' on the 'n' rows of 'data', NULL where it has none
valueOnRows <- function(expr, data, env, n) {
  value <- valueIfAny(eval(expr, data, env))
  if (is.list(value)) lapply(value, rowValues, n) else rowValues(value, n)
}

## Two orders of 'n' rows, without random numbers, in which none is in its place
otherOrders <- function(n) {
  lapply(sqrt(2:3), function(step) {
    cycle <- order((seq_len(n)^2 * step) %% 1)
    at <- integer(n)
    at[cycle] <- cycle[c(seq_len(n)[-1L], 1L)]
    at
  })
}

## 'newdata' with the columns that a model's fit read beside its data, by what
## 'beside' has of them (readEquation). Stops where it lacks one, or where a term
## was held at the values of the rows that were fit.
withColumnsBeside <- function(newdata, beside) {
  for (name in setdiff(names(beside$columns), names(newdata))) {
    newdata[[name]] <- newdata[[beside$columns[[name]]]]
  }
  for (name in names(beside$others)) {
    newdata[[name]] <- newdata[[beside$others[[name]]]]
  }
  lacking <- setdiff(names(beside$columns), names(newdata))
  lacking <- unname(beside$columns[lacking])
  if (length(lacking) == 0L && length(beside$held) == 0L) {
    return(withReadColumns(newdata, beside$read, areNeeded = TRUE))
  }
  name <- c(lacking, beside$held)[1L]
  stop(
    "the fit's '",
    name,
    "' has no value for the rows of 'newdata'; ",
    if (length(lacking) > 0L) {
      paste0("add a column '", name, "' to it")
    } else {
      "refit with it as a column of 'data' that 'newdata' has as well"
    },
    ", or use fitted or extract if they are the training rows",
    call. = FALSE
  )
}

## The names that the expressions of 'call' read, those of an equation held in a
## variable or written as a string included. A column that a fit adds to a copy
## of the data takes none of them: it would be read in the place of a variable
## of the caller's that is not in the data. One that gives way to a column of its
## name is not told apart, which costs a longer name alone. What 'except' names is
## not read.
namesRead <- function(call, env, except = character()) {
  for (argument in intersect(except, names(call))) {
    call[[argument]] <- NULL
  }
  equations <- lapply(c("confounders", "parametric"), function(argument) {
    ## one with a group's term has its names as written, and is not evaluated
    written <- forwardedExpression(call[[argument]], env)
    all.vars(
      if (hasBarTerm(written)) {
        written
      } else {
        equationAhead(call[[argument]], NULL, env)
      }
    )
  })
  unique(c(all.vars(call), unlist(equations)))
}

## The equation 'expr' with its terms, and the operands of its interactions, that
## are written as group$of, parentheses apart, replaced by the column
## group$name. A formula operator,
## as in g:a, is left: there it makes columns of its own operands, not one factor.
withGroupColumn <- function(expr, group, generated) {
  if (!is.language(expr)) {
    return(expr)
  }
  if (isFormulaOperator(expr)) {
    for (i in seq_along(expr)[-1L]) {
      expr[[i]] <- withGroupColumn(expr[[i]], group, generated)
    }
    return(expr)
  }
  ## as language: a column named `factor(s)` is not the call factor(s)
  if (isSameTerm(asWritten(expr, generated), group$of)) {
    as.name(group$name)
  } else {
    expr
  }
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

## The columns of 'data' that 'expr' is made of: those it names, and those it
## takes out of the data under another name, as in d$z or d["z"], which are
## told from another object's by their values. A name that resolveForwardedDots
## generated is made of what the expression it stands for is.
columnsMadeOf <- function(expr, data, env) {
  found <- character()
  look <- function(e) {
    if (is.symbol(e)) {
      name <- as.character(e)
      of <- get0("generated names", env)[[name]]
      found <<- c(
        found,
        if (is.null(of)) name else columnsMadeOf(of$expr, data, of$from)
      )
    }
    if (!is.call(e)) {
      return(invisible(NULL))
    }
    head <- if (is.symbol(e[[1L]])) as.character(e[[1L]]) else ""
    given <- givenArguments(e)
    if (head %in% c("$", "@", "[[", "[")) {
      byName <- if (head %in% c("$", "@")) {
        as.character(given[[2L]])
      } else {
        unlist(Filter(is.character, given[-1L]))
      }
      byName <- intersect(byName, names(data))
      if (length(byName) > 0L) {
        value <- tryCatch(eval(e, data, env), error = function(e) NULL)
        for (name in byName) {
          one <- if (is.list(value)) value[[name]] else oneColumn(value)
          if (identical(as.vector(one), as.vector(data[[name]]))) {
            found <<- c(found, name)
          }
        }
      }
      if (head %in% c("$", "@")) {
        given <- given[1L]
      }
    } else if (head == "") {
      look(e[[1L]])
    }
    for (one in given) {
      look(one)
    }
  }
  look(expr)
  intersect(found, names(data))
}

## An equation with its '.' written out as the columns 'columns' of the data
## but those of 'madeOf', what the response and the treatment are made of. This
## is the one reading of '.', for every equation of bartc and bcf: a formula's
## own leaves out a response, and a treatment, only where each is a column by
## itself. One of them the equation names beside the '.' stays. 'treatment' is
## a column that the response model's formula has as its treatment: a '.' that
## is only added to other terms keeps it, where it adds nothing, in its place
## among the columns.
dotWrittenOut <- function(expr, columns, madeOf, treatment = character()) {
  if (!is.language(expr) || "." %not_in% all.vars(expr)) {
    return(expr)
  }
  isAdded <- function(e) {
    if (!is.call(e) || "." %not_in% all.vars(e)) {
      return(TRUE)
    }
    deparse1(e[[1L]]) %in%
      c("+", "-", "(", "~") &&
      all(vapply(as.list(e)[-1L], isAdded, NA))
  }
  leftOut <- if (isAdded(expr)) setdiff(madeOf, treatment) else madeOf
  columns <- setdiff(columns, leftOut)
  written <- if (length(columns) > 0L) sumOf(lapply(columns, as.name)) else 1
  do.call(substitute, list(expr, list(. = written)))
}

## 'call' with each '.' of its equations written out (dotWrittenOut), where its
## data is a data frame.
withDotWrittenOut <- function(call, env, madeOf, treatment = character()) {
  ## without data an argument is its value
  if (is.null(call[["data"]])) {
    return(call)
  }
  for (argument in c("confounders", "parametric")) {
    expr <- equationAhead(call[[argument]], eval(call[["data"]], env), env)
    if (!is.language(expr) || "." %not_in% all.vars(expr)) {
      next
    }
    data <- eval(call[["data"]], env)
    if (is.data.frame(data)) {
      call[[argument]] <- dotWrittenOut(expr, names(data), madeOf, treatment)
    }
  }
  call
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

## A modeled grouping factor (use.ranef = TRUE) rides the formula as
## (1 | <group.by as written>), and the mixed-model fitters look that grouping
## factor up in the model frame, where a function of columns, an element of the
## caller's list or a variable of the caller's is not to be found. As 1.0-10
## did, group.by is resolved to a vector first (getGroupBy); it is handed to
## the fit as a column of a copy of 'data' under a name nothing in the call
## uses, the copy bound under another such name in a child of 'env', and
## 'dataCall', the call to a data-call builder, is pointed at both. A group.by
## that is a bare column of data is left alone, so that the fit names its
## grouping factor as the user did. Returns the call and the environment to
## evaluate it in.
resolveGroupColumn <- function(matchedCall, dataCall, data, env, use.ranef) {
  unchanged <- list(call = dataCall, env = env)
  groupExpr <- matchedCall[["group.by"]]
  if (is.null(groupExpr) || !isTRUE(use.ranef)) {
    return(unchanged)
  }

  ## the rows are those of data: a subset is the model frame's to apply
  groupCall <- redirectCall(matchedCall, quoteInNamespace(getGroupBy))
  if (!is.null(groupCall[["subset"]])) {
    groupCall[["subset"]] <- NULL
  }
  ## its length is checked there, for a column too
  value <- eval(groupCall, envir = env)

  if (is.symbol(groupExpr) && as.character(groupExpr) %in% names(data)) {
    return(unchanged)
  }

  taken <- c(names(data), namesRead(matchedCall, env))
  columnName <- "g"
  while (columnName %in% taken) {
    columnName <- paste0(columnName, "g")
  }
  data[[columnName]] <- value
  dataCall[["group.by"]] <- as.symbol(columnName)
  withValueBound(dataCall, env, "data", data)
}

# set up call to look inside 'data'
getTreatmentDataCall <- function(
  fn,
  treatment,
  confounders,
  parametric,
  data,
  subset,
  weights,
  group.by,
  use.ranef,
  use.lmer
) {
  matchedCall <- match.call()
  matchedCall <- withEquationsRead(
    matchedCall,
    environment(),
    parent.frame(1L)
  )

  env <- parent.frame(1L)
  groupIsPresent <- !is.null(matchedCall[["group.by"]])
  if (groupIsPresent && !use.ranef) {
    grouped <- withFixedGroups(matchedCall, data, env)
    matchedCall <- grouped$call
    env <- grouped$env
  }

  if (is.null(matchedCall[["parametric"]])) {
    if (!groupIsPresent || !use.ranef || use.lmer) {
      formula <- a ~ b
      formula[[2L]] <- matchedCall$treatment
      formula[[3L]] <- matchedCall$confounders
    } else {
      ## a modeled intercept with no parametric equation is fit by stan4bart,
      ## which takes the nonparametric part as a bart() term
      formula <- a ~ bart(b)
      formula[[2L]] <- matchedCall$treatment
      formula[[3L]][[2L]] <- matchedCall$confounders
    }
  } else {
    if (!use.lmer) {
      formula <- treatment ~ parametrics + bart(nonParametrics)
      formula[[2L]] <- matchedCall$treatment
      formula[[3L]][[2L]] <- matchedCall$parametric
      formula[[3L]][[3L]][[2L]] <- matchedCall$confounders
    } else {
      formula <- treatment ~ parametrics + nonParametrics
      formula[[2L]] <- matchedCall$treatment
      formula[[3L]][[2L]] <- matchedCall$parametric
      formula[[3L]][[3L]] <- matchedCall$confounders
    }
  }

  formula <- addGroupTerm(
    formula,
    if (groupIsPresent) matchedCall$group.by else NULL,
    use.ranef
  )

  environment(formula) <- env

  fn <- matchedCall$fn
  matchedCall$fn <- NULL
  result <- redirectCall(matchedCall, fn)
  result <- addCallArgument(result, 1L, formula)

  list(call = result, env = env)
}

getResponseDataCall <- function(
  fn,
  response,
  treatment,
  confounders,
  parametric,
  data,
  subset,
  weights,
  offset,
  p.score,
  group.by,
  use.ranef
) {
  matchedCall <- match.call()
  groupIsPresent <- !is.null(matchedCall[["group.by"]])
  matchedCall <- withEquationsRead(
    matchedCall,
    environment(),
    parent.frame(1L)
  )
  callingEnv <- parent.frame(1L)
  if (groupIsPresent && !use.ranef) {
    grouped <- withFixedGroups(matchedCall, data, callingEnv)
    matchedCall <- grouped$call
    data <- grouped$data
    callingEnv <- grouped$env
  }

  if (is.null(matchedCall$p.score)) {
    evalEnv <- callingEnv

    if (is.null(matchedCall[["parametric"]])) {
      if (!groupIsPresent || !use.ranef) {
        formula <- a ~ b
        formula[[2L]] <- matchedCall$response
        formula[[3L]] <- quote(a + b)
        formula[[3L]][[2L]] <- matchedCall$confounders
        formula[[3L]][[3L]] <- matchedCall$treatment
      } else {
        formula <- a ~ bart(b + c)
        formula[[2L]] <- matchedCall$response
        formula[[3L]][[2L]][[2L]] <- matchedCall$confounders
        formula[[3L]][[2L]][[3L]] <- matchedCall$treatment
      }
    } else {
      formula <- response ~ treatment +
        bart(confounders + treatment) +
        parametric
      # ~(response, RHS)
      formula[[2L]] <- matchedCall$response
      # formula[[3L]] := +(treatment + bart(confounders), parametric)
      formula[[3L]][[3L]] <- matchedCall$parametric
      formula[[3L]][[2L]][[3L]][[2L]][[3L]] <- matchedCall$treatment
      formula[[3L]][[2L]][[3L]][[2L]][[2L]] <- matchedCall$confounders
      formula[[3L]][[2L]][[2L]] <- matchedCall$treatment
    }
  } else {
    # if the p.score is present it was likely estimated (or just given) and thus not
    # present in 'data' or data's environment

    evalEnv <- callingEnv
    # check to see if p.score is in the calling environment
    p.scoreEval <- tryCatch(p.score, error = function(e) e)
    if (!inherits(p.scoreEval, "error")) {
      # add it to data, copy data into a new environment
      taken <- c(
        names(data),
        namesRead(matchedCall, evalEnv, c("fn", "data", "p.score"))
      )
      pScoreName <- "ps"
      while (pScoreName %in% taken) {
        pScoreName <- paste0(pScoreName, "ps")
      }

      ## p.scoreEval is fit on the subset only (its length is length(subset), not
      ## nrow(data)); assigning it straight into the full-length column errors when
      ## the lengths don't divide and silently recycles/misaligns when they do
      ## (subset can refer to 'data', so resolve it the same way bcf.R does).
      ## Place it at the subset positions instead, mirroring getResponseLiteralCall;
      ## a missing value in subset drops its row, as the fits' model frames do.
      if (!is.null(matchedCall$subset)) {
        subsetValue <- normalizeBCFSubset(
          eval(matchedCall$subset, data, evalEnv),
          nrow(data),
          rownames(data)
        )
        data[[pScoreName]] <- numeric(nrow(data))
        data[[pScoreName]][subsetValue] <- p.scoreEval
      } else {
        data[[pScoreName]] <- p.scoreEval
      }

      evalEnv <- new.env(parent = callingEnv)
      ## the call reads the copy, by a name of nothing else it reads
      dataName <- "data"
      while (dataName %in% taken) {
        dataName <- paste0(dataName, "data")
      }
      evalEnv[[dataName]] <- data
      matchedCall$data <- as.symbol(dataName)
    } else {
      pScoreName <- deparse(matchedCall$p.score)
    }

    if (is.null(matchedCall[["parametric"]])) {
      if (!groupIsPresent || !use.ranef) {
        formula <- a ~ b
        formula[[2L]] <- matchedCall$response
        formula[[3L]] <- quote(a + b)
        formula[[3L]][[2L]] <- quote(a + b)
        formula[[3L]][[2L]][[2L]] <- matchedCall$confounders
        formula[[3L]][[2L]][[3L]] <- str2lang(pScoreName)
        formula[[3L]][[3L]] <- matchedCall$treatment
      } else {
        formula <- a ~ bart(b + c + d)
        formula[[2L]] <- matchedCall$response
        formula[[3L]][[2L]][[2L]][[2L]] <- matchedCall$confounders
        formula[[3L]][[2L]][[2L]][[3L]] <- str2lang(pScoreName)
        formula[[3L]][[2L]][[3L]] <- matchedCall$treatment
      }
    } else {
      if (exists("pScoreName")) {
        formula <- response ~ treatment +
          p.score +
          bart(confounders + treatment + p.score) +
          parametric
        formula[[2L]] <- matchedCall$response
        # formula[[3L]] is all of RHS
        # modify parse tree from end of RHS back, since the tails of binary ops are scalars
        formula[[3L]][[3L]] <- matchedCall$parametric

        # formula[[3L]][[2L]][[3L]] - all of bart(); formula[[3L]][[2L]][[3L]][[2L]] - what's inside
        formula[[3L]][[2L]][[3L]][[2L]][[3L]] <- str2lang(pScoreName)
        formula[[3L]][[2L]][[3L]][[2L]][[2L]][[3L]] <- matchedCall$treatment
        formula[[3L]][[2L]][[3L]][[2L]][[2L]][[2L]] <- matchedCall$confounders

        # linear model part
        formula[[3L]][[2L]][[2L]][[3L]] <- str2lang(pScoreName)
        formula[[3L]][[2L]][[2L]][[2L]] <- matchedCall$treatment
      } else {
        formula <- response ~ treatment +
          bart(confounders + treatment) +
          parametric
        formula[[2L]] <- matchedCall$response
        # formula[[3L]] is all of RHS
        # modify parse tree from end of RHS back, since the tails of binary ops are scalars
        formula[[3L]][[3L]] <- matchedCall$parametric

        # formula[[3L]][[2L]][[3L]] - all of bart(); formula[[3L]][[2L]][[3L]][[2L]] - what's inside
        formula[[3L]][[2L]][[3L]][[2L]][[3L]] <- matchedCall$treatment
        formula[[3L]][[2L]][[3L]][[2L]][[2L]] <- matchedCall$confounders

        # linear model part
        formula[[3L]][[2L]][[2L]] <- matchedCall$treatment
      }
    }
  }

  formula <- addGroupTerm(
    formula,
    if (groupIsPresent) matchedCall$group.by else NULL,
    use.ranef
  )

  environment(formula) <- evalEnv

  fn <- matchedCall$fn
  matchedCall$fn <- NULL
  result <- redirectCall(matchedCall, fn)
  result <- addCallArgument(result, 1L, formula)

  ## the response as the model frame reads it: an expression of the columns, as
  ## well as a column
  responseVar <- as.vector(eval(
    result[[2L]][[2L]],
    eval(result$data, evalEnv),
    evalEnv
  ))
  ## the propensity score's column name is RETURNED rather than re-derived by a
  ## fitter: with a confounder named "psps" no ladder over colnames(data@x) can
  ## tell the score from the confounder, and the bcf fitter has to know which
  ## column to keep out of the treatment forest. Appended, so the four-target
  ## massign calls that consume this list positionally never see it.
  list(
    call = result,
    env = evalEnv,
    trt = deparse1(matchedCall$treatment),
    missingRows = is.na(responseVar),
    p.score = if (is.null(matchedCall$p.score)) NULL else pScoreName
  )
}

## The names of the columns of 'x', a vector or a matrix given without data: V1, V2
## and so on for those without one, as as.data.frame has them. cbind(x1, x1^2) names
## only the first of its two.
columnLabels <- function(x, suffix = "") {
  labels <- colnames(x)
  if (is.null(labels)) {
    labels <- character(NCOL(x))
  }
  for (i in which(is.na(labels) | !nzchar(labels))) {
    label <- paste0("V", i, suffix)
    while (label %in% labels) {
      label <- paste0(label, "_")
    }
    labels[i] <- label
  }
  labels
}

# treat args as literals
getTreatmentLiteralCall <- function(
  fn,
  treatment,
  confounders,
  parametric,
  subset,
  weights,
  group.by,
  use.ranef,
  use.lmer
) {
  matchedCall <- match.call()
  treatment <- treatmentCoded(treatment)
  if (is.null(matchedCall[["group.by"]])) {
    group.by <- NULL
  }

  x <- NULL # R CMD check
  treatmentName <- "z"

  if (is.null(matchedCall[["parametric"]])) {
    confounderNames <- columnLabels(confounders)

    while (treatmentName %in% confounderNames) {
      treatmentName <- paste0(treatmentName, "z")
    }

    df <- as.data.frame(cbind(treatment, confounders))
    colnames(df) <- c(treatmentName, confounderNames)

    if (!is.null(group.by)) {
      checkGroupByLength(group.by, nrow(df))
      group.byName <- "g"
      while (group.byName %in% colnames(df)) {
        group.byName <- paste0(group.byName, "g")
      }
      df[[group.byName]] <- if (use.ranef) group.by else asGroups(group.by)
    }

    if (is.null(group.by) || !use.ranef || use.lmer) {
      formula <- a ~ b
      formula[[2L]] <- str2lang(treatmentName)
      formula[[3L]] <- sumOf(lapply(confounderNames, as.name))
    } else {
      formula <- a ~ bart(b)
      formula[[2L]] <- str2lang(treatmentName)
      formula[[3L]][[2L]] <- sumOf(lapply(confounderNames, as.name))
    }
  } else {
    confounderNames <- columnLabels(confounders, "_bart")
    parametricNames <- columnLabels(parametric)

    nameCollidedConfoundersExpression <- evalx(
      confounderNames,
      quote(x[x %in% parametricNames])
    )
    evalx(
      nameCollidedConfoundersExpression,
      x <- paste0(x, "_bart"),
      forceX = TRUE
    )

    while (
      treatmentName %in% confounderNames || treatmentName %in% parametricNames
    ) {
      treatmentName <- paste0(treatmentName, "z")
    }

    df <- as.data.frame(cbind(treatment, confounders, parametric))
    colnames(df) <- c(treatmentName, confounderNames, parametricNames)

    if (!is.null(group.by)) {
      checkGroupByLength(group.by, nrow(df))
      group.byName <- "g"
      while (group.byName %in% colnames(df)) {
        group.byName <- paste0(group.byName, "g")
      }
      df[[group.byName]] <- if (use.ranef) group.by else asGroups(group.by)
    }

    if (!use.lmer) {
      formula <- treatment ~ parametrics + bart(nonParametrics)
      formula[[2L]] <- str2lang(treatmentName)
      formula[[3L]][[2L]] <- sumOf(lapply(parametricNames, as.name))
      formula[[3L]][[3L]][[2L]] <- sumOf(lapply(confounderNames, as.name))
    } else {
      formula <- treatment ~ allTerms
      formula[[2L]] <- str2lang(treatmentName)
      formula[[3L]] <- sumOf(lapply(
        c(parametricNames, confounderNames),
        as.name
      ))
    }
  }

  formula <- addGroupTerm(
    formula,
    if (!is.null(group.by)) str2lang(group.byName) else NULL,
    use.ranef
  )

  result <- quote(functionName(formula, data = df))
  result[[1L]] <- matchedCall$fn
  result[[2L]] <- formula

  if (!is.null(matchedCall$subset)) {
    result$subset <- subset
  }
  if (!is.null(matchedCall$weights)) {
    result$weights <- weights
  }

  list(call = result, df = df)
}

## The data frame of a response and the numeric columns beside it, for
## arguments given as bare vectors. The response keeps its class, a factor or
## character one included, as a column of 'data' would; cbind would turn a
## factor into its codes and a character vector into the other columns' type.
bareVectorsFrame <- function(response, predictors) {
  cbind(
    data.frame(response, stringsAsFactors = FALSE),
    as.data.frame(predictors)
  )
}

## The name of the treatment's column in a fit of vectors by themselves. One
## 'written' as an expression is named for it, so that predict reads the
## expression from newdata rather than a column of the variable it names; a
## variable, d$z as well as z, is "z". It is none of 'taken', the names of the
## other predictors.
literalTreatmentName <- function(written, taken) {
  name <- if (
    is.call(written) &&
      !is.element(
        deparse1(written[[1L]]),
        c("$", "[[", "[", "@", "::", ":::")
      )
  ) {
    make.names(paste0(deparse(written), collapse = ""))
  } else {
    "z"
  }
  while (name %in% taken) {
    name <- paste0(name, "z")
  }
  name
}

getResponseLiteralCall <- function(
  fn,
  response,
  treatment,
  confounders,
  parametric,
  subset,
  weights,
  offset,
  p.score,
  group.by,
  use.ranef
) {
  matchedCall <- match.call()
  treatment <- treatmentCoded(treatment)
  if (is.null(matchedCall[["group.by"]])) {
    group.by <- NULL
  }

  x <- NULL # R CMD check

  responseName <- "y"
  treatmentCall <- attr(treatment, "written")
  if (is.null(treatmentCall)) {
    treatmentCall <- matchedCall$treatment
  }
  if (is.null(matchedCall[["parametric"]])) {
    confounderNames <- columnLabels(confounders)

    while (responseName %in% confounderNames) {
      responseName <- paste0(responseName, "y")
    }
    treatmentName <- literalTreatmentName(treatmentCall, confounderNames)

    df <- bareVectorsFrame(response, cbind(treatment, confounders))
    colnames(df) <- c(responseName, treatmentName, confounderNames)

    if (!is.null(matchedCall$p.score)) {
      pScoreName <- "ps"
      while (pScoreName %in% names(df)) {
        pScoreName <- paste0(pScoreName, "ps")
      }

      if (!is.null(matchedCall$subset)) {
        df[[pScoreName]] <- numeric(nrow(df))
        df[[pScoreName]][normalizeBCFSubset(subset, nrow(df), NULL)] <- p.score
      } else {
        df[[pScoreName]] <- p.score
      }
    }

    if (!is.null(group.by)) {
      checkGroupByLength(group.by, nrow(df))
      group.byName <- "g"
      while (group.byName %in% colnames(df)) {
        group.byName <- paste0(group.byName, "g")
      }
      df[[group.byName]] <- if (use.ranef) group.by else asGroups(group.by)
    }

    modelNames <- setdiff(
      colnames(df),
      if (is.null(group.by)) responseName else c(responseName, group.byName)
    )
    if (is.null(group.by) || !use.ranef) {
      formula <- a ~ b
      formula[[2L]] <- str2lang(responseName)
      formula[[3L]] <- sumOf(lapply(modelNames, as.name))
    } else {
      formula <- a ~ bart(b)
      formula[[2L]] <- str2lang(responseName)
      formula[[3L]][[2L]] <- sumOf(lapply(modelNames, as.name))
    }
  } else {
    confounderNames <- columnLabels(confounders, "_bart")
    parametricNames <- columnLabels(parametric)

    nameCollidedConfoundersExpression <- evalx(
      confounderNames,
      quote(x[x %in% parametricNames])
    )
    evalx(
      nameCollidedConfoundersExpression,
      x <- paste0(x, "_bart"),
      forceX = TRUE
    )

    while (
      responseName %in% confounderNames || responseName %in% parametricNames
    ) {
      responseName <- paste0(responseName, "y")
    }

    treatmentName <- literalTreatmentName(
      treatmentCall,
      c(confounderNames, parametricNames)
    )

    df <- bareVectorsFrame(
      response,
      cbind(treatment, confounders, parametric)
    )
    colnames(df) <- c(
      responseName,
      treatmentName,
      confounderNames,
      parametricNames
    )

    if (!is.null(group.by)) {
      checkGroupByLength(group.by, nrow(df))
      group.byName <- "g"
      while (group.byName %in% colnames(df)) {
        group.byName <- paste0(group.byName, "g")
      }
      df[[group.byName]] <- if (use.ranef) group.by else asGroups(group.by)
    }

    if (!is.null(matchedCall$p.score)) {
      pScoreName <- "ps"
      while (pScoreName %in% colnames(df)) {
        pScoreName <- paste0(pScoreName, "ps")
      }

      if (!is.null(matchedCall$subset)) {
        df[[pScoreName]] <- numeric(nrow(df))
        df[[pScoreName]][normalizeBCFSubset(subset, nrow(df), NULL)] <- p.score
      } else {
        df <- cbind(df, p.score)
        colnames(df)[ncol(df)] <- pScoreName
      }

      allParametricNames <- c(treatmentName, pScoreName, parametricNames)
      nonParametricNames <- c(confounderNames, treatmentName, pScoreName)
    } else {
      allParametricNames <- c(treatmentName, parametricNames)
      nonParametricNames <- c(confounderNames, treatmentName)
    }

    formula <- response ~ parametrics + bart(nonParametrics)
    formula[[2L]] <- str2lang(responseName)
    formula[[3L]][[2L]] <- sumOf(lapply(allParametricNames, as.name))
    formula[[3L]][[3L]][[2L]] <- sumOf(lapply(nonParametricNames, as.name))
  }

  formula <- addGroupTerm(
    formula,
    if (!is.null(group.by)) str2lang(group.byName) else NULL,
    use.ranef
  )

  result <- quote(functionName(formula, data = df))
  result[[1L]] <- matchedCall$fn
  result[[2L]] <- formula

  if (!is.null(matchedCall$subset)) {
    result$subset <- subset
  }
  if (!is.null(matchedCall$weights)) {
    result$weights <- weights
  }
  if (!is.null(matchedCall$offset)) {
    result$offset <- offset
  }

  ## as in getResponseDataCall: the resolved propensity-score column name is
  ## appended for the bcf fitter's moderator exclusion, and positional consumers
  ## of the first four elements are unaffected
  list(
    call = result,
    df = df,
    trt = treatmentName,
    missingRows = is.na(as.vector(df[, responseName])),
    p.score = if (is.null(matchedCall$p.score)) NULL else pScoreName
  )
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
  defaultChains = 10L,
  ownFormals = NULL,
  residualScale = TRUE
) {
  argNames <- names(args)

  ## the arguments that go on to be translated below or read by the caller are
  ## accounted for; any other name stan4bart has no formal for is dropped by the
  ## call builders, which 'ownFormals' (the caller's own arguments) lets this say.
  ## sigdf and sigquant are dbarts' prior on the residual scale, which the
  ## parametric component draws here, so they have nowhere to go.
  if (!is.null(ownFormals)) {
    accountedFor <- c(
      "n.samples",
      "n.burn",
      "n.chains",
      "n.thin",
      "n.threads",
      treeSettings(),
      "combineChains",
      names(formals(stan4bart::stan4bart)),
      ownFormals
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
  }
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
      defaultChains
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

## 'tree.prior' never shipped on bartc, which ran it in 1.0-10 as an argument
## no fit read, and it has left dbarts' fitting functions; the refusal names
## the plain arguments the value translates to, where it is written as cgm() or
## dart(), and says to leave out a NULL, as dbarts::bart does
refuseRetiredTreePrior <- function(expr) {
  if (is.null(expr)) {
    stop(
      "'tree.prior' is not an argument of 'bartc': leave it out",
      call. = FALSE
    )
  }
  if (is.call(expr) && identical(expr[[1L]], quote(quote))) {
    expr <- expr[[2L]]
  }
  shown <- NULL
  head <- if (is.call(expr)) {
    fn <- expr[[1L]]
    if (is.call(fn)) {
      fn <- fn[[length(fn)]]
    }
    if (is.symbol(fn)) as.character(fn)
  }
  if (!is.null(head) && head %in% c("cgm", "dart")) {
    signature <- switch(
      head,
      cgm = function(power, base, split.probs) NULL,
      dart = function(
        power,
        base,
        a,
        b,
        rho,
        alpha,
        update.alpha,
        update.delay
      ) {
        NULL
      }
    )
    args <- as.list(match.call(signature, expr))[-1L]
    shown <- vapply(
      intersect(c("power", "base"), names(args)),
      function(name) paste(name, "=", deparse1(args[[name]])),
      ""
    )
    rest <- args[setdiff(names(args), c("power", "base"))]
    split <- if (head == "dart") {
      as.call(c(list(quote(dart)), rest))
    } else {
      rest$split.probs
    }
    if (!is.null(split)) {
      shown <- c(shown, paste("split.probs =", deparse1(split)))
    }
  }
  stop(
    "'tree.prior' is not an argument of 'bartc': ",
    if (length(shown) > 0L) {
      paste0(
        "write the tree prior as plain arguments, ",
        paste(shown, collapse = ", ")
      )
    } else {
      "write the tree prior as plain arguments, power, base and split.probs"
    },
    call. = FALSE
  )
}

## The expression written for an argument a wrapper forwarded through its
## dots, which the matched call holds as ..1, ..2, and so on
forwardedExpression <- function(expr, env) {
  if (!isDotsElement(expr)) {
    return(expr)
  }
  given <- tryCatch(
    as.list(eval(quote((function(...) substitute(list(...)))(...)), env))[-1L],
    error = function(e) NULL
  )
  index <- as.integer(substring(as.character(expr), 3L))
  if (is.null(given) || index > length(given)) expr else given[[index]]
}

## The same refusal for a tree.prior in args.rsp or args.trt, whose entry the
## fits would otherwise report as an argument they do not use and fit the
## default depth. 'argsExpr' and 'args' are as for addArgsList.
refuseRetiredTreePriorInList <- function(argsExpr, args) {
  if (
    !hasArgsList(argsExpr, args) ||
      "tree.prior" %not_in% argsListNames(argsExpr, args)
  ) {
    return(invisible(NULL))
  }
  written <- is.call(argsExpr) && identical(argsExpr[[1L]], quote(list))
  refuseRetiredTreePrior(
    if (written) argsExpr[["tree.prior"]] else args[["tree.prior"]]
  )
}

## A call to a function of dbarts' prior vocabulary, chi(1.25, Inf) or fixed(2)
## as written in the call, which only the fits know how to evaluate
isPriorCall <- function(expr) {
  is.call(expr) &&
    is.symbol(expr[[1L]]) &&
    as.character(expr[[1L]]) %in% names(dbarts::dbartsPriors)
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

## The call of a fit of bartc's or bcf's without 'na.action', which none of them
## is given: the effects are averages over every row modeled, so no fit may
## leave one out by itself, and one of bartc's or bcf's own has been applied for
## every fit (withNaActionApplied). na.fail stops where a variable of the model
## is missing on those rows, na.pass is what a fit does, and any other is said to
## be unused.
## The propensity model's call has the 'outcome' too, which is no variable of
## it.
withoutNaAction <- function(call, env, outcome = TRUE) {
  if ("na.action" %not_in% names(call)) {
    return(call)
  }
  action <- eval(call[["na.action"]], env)
  if (identical(action, stats::na.fail) || identical(action, "na.fail")) {
    counts <- missingCounts(modelVariables(call, env, outcome), call, env)
    if (length(counts) > 0L) {
      stop(
        "na.action = na.fail allows no missing value, and ",
        missingCountsText(counts),
        call. = FALSE
      )
    }
  } else if (
    !is.null(action) &&
      !identical(action, stats::na.pass) &&
      !identical(action, "na.pass")
  ) {
    warnArgumentsNotUsed(c(
      na.action = paste0(
        "it is not applied to one model alone; to apply it to the whole ",
        "analysis, give 'na.action' to 'bartc' itself"
      )
    ))
  }
  call[["na.action"]] <- NULL
  call
}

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

## The variables that a call of a fit names for its model, as expressions named
## for a message; a '.' stands for the other columns of data
modelVariables <- function(call, env, outcome) {
  allData <- data <- if (!is.null(call[["data"]])) eval(call[["data"]], env)
  if (is.data.frame(data)) {
    madeOf <- lapply(
      list(call[["response"]], call[["treatment"]]),
      columnsMadeOf,
      data,
      env
    )
    data <- data[setdiff(names(data), unlist(madeOf))]
  }
  given <- as.list(call)
  columns <- c(if (outcome) "response", "treatment", "group.by")
  equations <- given[
    names(given) %in% c("formula", "confounders", "parametric")
  ]
  equations <- equations[!vapply(equations, is.null, NA)]
  labeled <- function(exprs, argument) {
    labels <- vapply(exprs, variableLabel, "", argument, USE.NAMES = FALSE)
    structure(exprs, names = labels)
  }
  ofEquations <- lapply(names(equations), function(argument) {
    expr <- parametricEquation(equations[[argument]], allData, env)
    if (!is.language(expr)) {
      return(labeled(list(expr), argument))
    }
    isFormula <- is.call(expr) && identical(expr[[1L]], quote(`~`))
    ## without a data frame an argument of bartc's is its value, not a sum of
    ## terms
    if (!isFormula && !is.data.frame(data)) {
      return(labeled(list(expr), argument))
    }
    equation <- eval(
      if (isFormula) expr else call("~", withoutBars(expr)),
      env
    )
    labeled(
      as.list(attr(stats::terms(equation, data = data), "variables"))[-1L],
      argument
    )
  })
  ofColumns <- lapply(
    intersect(names(given), columns),
    function(argument) labeled(given[argument], argument)
  )
  unlist(c(ofColumns, ofEquations), recursive = FALSE)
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

## What bartc's '...' carries for the response method it was asked for -
## maxIter and posteriorOfTMLE for "tmle", a forest's moderators for "bcf" -
## travels to the BART fits as well, which have no use for it and are not to
## report it as dropped: "p.weight" and "tmle" fit their response through
## getBartResponseFit, and the propensity fit sees whatever the response does.
responseMethodArguments <- function() {
  unique(unlist(lapply(
    list(
      getBartResponseFit,
      getStan4BartResponseFit,
      getPWeightResponseFit,
      getTMLEResponseFit,
      getBCFResponseFit,
      bcf
    ),
    function(fn) names(formals(fn))
  )))
}

## The arguments that a response method has of its own, which no BART fit reads
ownMethodArguments <- function(method) {
  fits <- switch(
    method,
    bcf = list(getBCFResponseFit, bcf),
    tmle = list(getTMLEResponseFit),
    p.weight = list(getPWeightResponseFit)
  )
  setdiff(
    unlist(lapply(fits, function(fn) names(formals(fn)))),
    c(
      names(formals(getBartResponseFit)),
      names(formals(dbarts::bart)),
      names(formals(dbarts::dbartsControl))
    )
  )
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

## args.rsp and args.trt hand arguments to a fit. Written as a list() call, each
## element is an expression that the fit evaluates as though it were written in
## its own call, as 1.0-10 took it. Any other expression - a variable, a
## function's result - is evaluated here to a list of values, which go into the
## call as they are, a symbol or call among them quoted so that the fit
## receives it rather than evaluating it. 'args' is that value, 'argsExpr' the
## expression it came from.
## Whether there is a list to add. A list() call written out is empty or not by
## its call alone, so it is not evaluated here; 'args' is a promise, forced only
## for any other expression.
hasArgsList <- function(argsExpr, args) {
  if (is.call(argsExpr) && identical(argsExpr[[1L]], quote(list))) {
    return(length(argsExpr) > 1L)
  }
  !is.null(args) && length(args) > 0L
}

## The names an args list gives, read as addArgsList reads them.
argsListNames <- function(argsExpr, args) {
  if (is.call(argsExpr) && identical(argsExpr[[1L]], quote(list))) {
    names(argsExpr)[-1L]
  } else {
    names(args)
  }
}

## Whether an element of an args list is NULL, which gives nothing.
argsListElementIsNull <- function(argsExpr, args, name) {
  if (is.call(argsExpr) && identical(argsExpr[[1L]], quote(list))) {
    return(is.null(argsExpr[[name]]))
  }
  is.null(args[[name]])
}

addArgsList <- function(call, argsExpr, args, argName) {
  written <- is.call(argsExpr) && identical(argsExpr[[1L]], quote(list))
  if (!written && !is.list(args)) {
    stop(
      "'",
      argName,
      "' must be a list of arguments, each element named for the argument it gives",
      call. = FALSE
    )
  }
  argNames <- if (written) names(argsExpr)[-1L] else names(args)
  if (is.null(argNames) || anyNA(argNames) || any(argNames == "")) {
    stop(
      "every element of '",
      argName,
      "' must be named for the argument it gives",
      call. = FALSE
    )
  }

  if (written) {
    call <- dropOverriddenSpellings(call, argNames, argName)
    call[argNames] <- argsExpr[-1L]
    return(call)
  }

  call <- dropOverriddenSpellings(call, argNames, argName)
  for (i in seq_along(args)) {
    value <- args[i]
    if (is.language(value[[1L]])) {
      value[[1L]] <- call("quote", value[[1L]])
    }
    call[argNames[i]] <- value
  }
  call
}

## The list overrides what the fit was given among bartc's other arguments, and
## a retired name and its successor, which translateRetiredBartArguments
## refuses together, are one argument spelled two ways: where the list gives
## one, the other is taken out of the call so that the list entry governs. What
## is taken out is named, with the reason, in the "overridden" attribute of the
## call returned, for bartc to warn of: a dropped argument is never silent. The
## list is of one fit, the other of which may still use the argument, so the
## reason says which fit it governs.
retiredSpellings <- list(family = c("sigdf", "sigquant"), seed = "rngSeed")
dropOverriddenSpellings <- function(call, listNames, argName = "the list") {
  overridden <- character()
  for (successor in names(retiredSpellings)) {
    retired <- retiredSpellings[[successor]]
    if (successor %in% listNames) {
      governing <- successor
      dropped <- retired
    } else if (any(retired %in% listNames)) {
      governing <- intersect(retired, listNames)
      dropped <- successor
    } else {
      next
    }
    for (name in intersect(setdiff(dropped, listNames), names(call))) {
      call[[name]] <- NULL
      overridden[name] <- paste0(
        argName,
        " gives ",
        paste0("'", governing, "'", collapse = ", "),
        if (length(governing) > 1L) ", which govern" else ", which governs",
        switch(
          argName,
          args.trt = " in the propensity fit",
          args.rsp = " in the response fit",
          ""
        )
      )
    }
  }
  attr(call, "overridden") <- overridden
  call
}

## bartc(y, z, x1 + x2, d) binds d to 'parametric', the fourth argument, and
## fails on x1 with nothing to say that d was taken for something else. A data
## frame is a legitimate 'parametric' only for the vector form of the call,
## where the confounders are values too, so the call is refused when data is
## missing, the fourth argument evaluates to a data frame and the confounders
## are not values the caller can see, of any type: a formula and a string of one
## are none, nor is the function that a column's name can be. Each is evaluated in
## the caller's frame
## where an error or a warning means "not a value there", and nothing else is
## forced.
refuseDataGivenByPosition <- function(matchedCall, env) {
  if (is.null(matchedCall[["parametric"]]) || !is.null(matchedCall[["data"]])) {
    return(invisible(NULL))
  }

  valueOf <- function(expr) {
    tryCatch(eval(expr, env), error = function(e) NULL, warning = function(w) {
      NULL
    })
  }

  fourth <- valueOf(matchedCall[["parametric"]])
  if (!is.data.frame(fourth)) {
    return(invisible(NULL))
  }
  confounders <- valueOf(matchedCall[["confounders"]])
  if (
    is.atomic(confounders) &&
      length(confounders) > 1L ||
      !is.null(dim(confounders))
  ) {
    return(invisible(NULL))
  }

  stop(
    "the fourth argument of bartc is 'parametric', which was given a data frame; ",
    "'data' must be passed by name, data = ",
    paste0(deparse(matchedCall[["parametric"]]), collapse = " "),
    call. = FALSE
  )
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

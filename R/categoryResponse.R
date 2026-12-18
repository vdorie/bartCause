## A response of categories has a treatment effect bartc can estimate only at
## two categories, where it is the effect on the probability of the second.
## dbarts fits family = "ordinal" at two categories as exactly its probit
## model, so that response is fit as the probit model of the indicator of its
## second category, on every route. At three or more categories, ordered or
## not, and for family = "multinomial", there is no single effect, and the
## fit is refused before any model is fit.

## The family a dbarts fit is given, read from the family argument as written
## in a call or given in a list (an expression or its value), as dbarts reads
## it: a token, matched partially, a constructor call or name of its own
## vocabulary, or a variable holding either; NA where it is not given or
## cannot be read here, which leaves it to the fit.
familyToken <- function(family, env) {
  tokens <- eval(formals(dbarts::bart)[["family"]])
  if (is.null(family)) {
    return(NA_character_)
  }
  if (is.character(family)) {
    if (length(family) != 1L || is.na(family)) {
      return(NA_character_)
    }
    hit <- pmatch(family, tokens)
    return(if (is.na(hit)) NA_character_ else tokens[hit])
  }
  if (inherits(family, "dbartsFamily")) {
    return(methods::slot(family, "token"))
  }
  if (is.call(family)) {
    fn <- family[[1L]]
    if (
      is.call(fn) &&
        (identical(fn[[1L]], quote(`::`)) || identical(fn[[1L]], quote(`:::`)))
    ) {
      fn <- fn[[3L]]
    }
    if (is.symbol(fn) && as.character(fn) %in% tokens) return(as.character(fn))
  }
  if (is.symbol(family) || is.call(family)) {
    value <- tryCatch(eval(family, env), error = function(e) NULL)
    if (is.null(value) || is.function(value)) {
      return(
        if (is.symbol(family) && as.character(family) %in% tokens) {
          as.character(family)
        } else {
          NA_character_
        }
      )
    }
    if (is.language(value)) {
      return(NA_character_)
    }
    return(familyToken(value, env))
  }
  NA_character_
}

## Whether a family as written is binomial: the string, the name, or a call of it.
isBinomialFamily <- function(family) {
  if (is.character(family)) {
    return(identical(family, "binomial"))
  }
  if (is.symbol(family)) {
    return(identical(as.character(family), "binomial"))
  }
  if (is.call(family)) {
    fn <- family[[1L]]
    if (
      is.call(fn) &&
        (identical(fn[[1L]], quote(`::`)) || identical(fn[[1L]], quote(`:::`)))
    ) {
      fn <- fn[[3L]]
    }
    return(identical(fn, quote(binomial)))
  }
  FALSE
}

## The family given to the response fit, by its name, where it is neither
## continuous (gaussian) nor binary; NULL for one that is, for none given, and
## for one not read here, which the fit then reads.
offRouteFamily <- function(family, env) {
  if (
    is.null(family) ||
      isBinomialFamily(family) ||
      familyIsPlainlyGaussian(family, env)
  ) {
    return(NULL)
  }
  token <- familyToken(family, env)
  if (!is.na(token)) {
    return(
      if (token %in% c("auto", "gaussian", "probit", "logistic")) {
        NULL
      } else {
        token
      }
    )
  }
  value <- if (is.language(family)) {
    tryCatch(eval(family, env), error = function(e) NULL)
  } else {
    family
  }
  if (
    inherits(value, "family") && value$family %not_in% c("gaussian", "binomial")
  ) {
    return(value$family)
  }
  NULL
}

## The refusal, before any fit, of a response family that the route fitting
## the response cannot fit: bcf and the crossvalidation of the response fit a
## continuous or a binary response only.
refuseFamilyOffRoute <- function(
  matchedCall,
  args.rsp,
  env,
  method.rsp,
  stan4bartRoute,
  crossvalidate
) {
  ## stan4bart reads the family itself and refuses one it cannot fit
  if (stan4bartRoute) {
    return(invisible(NULL))
  }
  given <- givenResponseFamily(matchedCall, args.rsp)
  family <- offRouteFamily(given, env)
  if (is.null(family)) {
    return(invisible(NULL))
  }
  named <- paste0("family = \"", family, "\"")
  if (method.rsp == "bcf") {
    stop(
      "method.rsp = \"bcf\" fits a continuous or binary response only, not ",
      named,
      ". Use method.rsp = \"bart\"",
      call. = FALSE
    )
  }
  if (isTRUE(crossvalidate) || identical(crossvalidate, "rsp")) {
    stop(
      "crossvalidate fits a continuous or binary response only, not ",
      named,
      ". Leave out crossvalidate, ",
      "or give crossvalidate = \"trt\" for the treatment model alone",
      call. = FALSE
    )
  }
  invisible(NULL)
}

## The response as written, over every row; NULL where it cannot be read here
## (the fits then find any problem with it).
responseAsWritten <- function(matchedCall, env) {
  tryCatch(
    {
      data <- if (!is.null(matchedCall[["data"]])) {
        eval(matchedCall[["data"]], env)
      } else {
        NULL
      }
      y <- eval(matchedCall[["response"]], data, env)
      if (inherits(y, "AsIs")) {
        class(y) <- setdiff(class(y), "AsIs")
      }
      y
    },
    error = function(e) NULL
  )
}

## The response on the rows modeled, as written; NULL where it cannot be read
## here, or is not one column.
responseOnRowsKept <- function(matchedCall, env) {
  y <- responseAsWritten(matchedCall, env)
  if (is.null(y) || !is.null(dim(y))) {
    return(NULL)
  }
  tryCatch(
    {
      if (!is.null(matchedCall[["subset"]])) {
        data <- if (!is.null(matchedCall[["data"]])) {
          eval(matchedCall[["data"]], env)
        } else {
          NULL
        }
        y <- y[normalizeBCFSubset(
          eval(matchedCall[["subset"]], data, env),
          NROW(y),
          if (is.data.frame(data)) rownames(data) else NULL
        )]
      }
      y
    },
    error = function(e) NULL
  )
}

## The categories of a response, over the rows modeled: the levels of a factor
## that some row holds, as the treatment's are read, and the distinct values
## of anything else, sorted. NULL for a numeric response that is not whole
## numbers.
responseCategories <- function(y) {
  if (is.factor(y)) {
    return(levels(droplevels(y)))
  }
  values <- sort(unique(y[!is.na(y)]))
  if (is.numeric(values) && any(values != round(values))) {
    return(NULL)
  }
  values
}

## The response as the user wrote it, for a message: the expression forwarded
## through dots as it was written, and "y" for one with no written form.
responseLabel <- function(response, written = list()) {
  if (!is.null(written[["response"]])) {
    response <- written[["response"]]
  }
  if (is.symbol(response) && grepl("^\\.\\.[0-9]+$", as.character(response))) {
    return("y")
  }
  paste0(deparse(response), collapse = "")
}

## The refusal of a response of two character values, written from them: a
## character vector does not say which value is the success, and its sort
## order, which depends on the locale, would decide. The values are listed in
## code point order, so the message is the same in every locale.
characterResponseMessage <- function(values, name) {
  values <- sort(values, method = "radix")
  code <- function(x) paste0(deparse(x), collapse = "")
  paste0(
    "the response must be binary, and a character response does not say which value is the success: ",
    "write factor(",
    name,
    ", levels = ",
    code(rev(values)),
    ") if ",
    code(values[1L]),
    " is the success, or factor(",
    name,
    ", levels = ",
    code(values),
    ") if ",
    code(values[2L]),
    " is, or 0/1"
  )
}

## The refusal of a response of three or more categories, with the comparison
## that makes it binary, or of the multinomial family at fewer.
categoryResponseMessage <- function(categories, ordered, name) {
  code <- function(value) {
    if (is.numeric(value)) {
      format(value)
    } else {
      paste0(deparse(value), collapse = "")
    }
  }
  n <- length(categories)
  if (n < 3L) {
    return(paste0(
      "bartc does not fit family = \"multinomial\". It fits a continuous, count or binary ",
      "response. For a response of two categories, leave out family for a probit model, or ",
      "give family = \"logistic\""
    ))
  }
  example <- if (ordered) {
    paste0(name, " >= ", code(categories[2L]))
  } else {
    paste0(name, " == ", code(categories[n]))
  }
  paste0(
    "bartc cannot fit a response of ",
    n,
    if (ordered) " ordered" else "",
    " categories",
    ", which has no single treatment effect. It fits a continuous, count or binary response. ",
    if (ordered) {
      "To compare the higher categories with the lower ones"
    } else {
      "To compare one category with the others"
    },
    ", give a binary response, such as response = ",
    example
  )
}

## The response fit of a call whose response is of categories: refused at
## three or more, or under family = "multinomial", before any model is fit;
## at two under family = "ordinal", fit by dbarts's probit model, which is the
## same model there, of the response coded 0/1 by its second category, the
## family taken out of the call and of args.rsp (stan4bart is given
## binomial("probit") in its place, which it reads). stan4bart, which reads no
## factor response as bartc codes it, is given a two-category factor or
## character response so coded under any binary family ('stan4bart'). A
## matrix response is refused.
## Returns the call and the environment to read it in, and the value of
## args.rsp where it is not written as a list() call and the family is taken
## out of it; a list() call is not evaluated here. args.rsp's family governs in
## the response fit where both give one. 'written' holds the expressions
## forwarded through dots as they were written.
categoryResponseCall <- function(
  matchedCall,
  args.rsp,
  env,
  written = list(),
  stan4bart = FALSE
) {
  result <- list(call = matchedCall, env = env)
  name <- responseLabel(matchedCall[["response"]], written)
  whole <- responseAsWritten(matchedCall, env)
  if (NCOL(whole) > 1L) {
    stop(
      "bartc takes a response of one column, and ",
      name,
      " has ",
      NCOL(whole),
      " columns. A matrix ",
      "response is not supported, successes and failures included. Give a continuous, count or binary ",
      "response",
      call. = FALSE
    )
  }
  argsExpr <- matchedCall[["args.rsp"]]
  argsWritten <- is.call(argsExpr) && identical(argsExpr[[1L]], quote(list))
  given <- if (argsWritten && "family" %in% names(argsExpr)) {
    argsExpr[["family"]]
  } else if (
    !argsWritten && is.list(args.rsp) && "family" %in% names(args.rsp)
  ) {
    args.rsp[["family"]]
  } else {
    matchedCall[["family"]]
  }
  token <- if (is.null(given)) "auto" else familyToken(given, env)
  ## binomial is the binary family of glm, read by dbarts as logistic
  if (is.na(token) && !is.null(given) && isBinomialFamily(given)) {
    token <- "logistic"
  }
  if (
    is.na(token) ||
      token %not_in% c("auto", "probit", "logistic", "ordinal", "multinomial")
  ) {
    return(result)
  }
  y <- responseOnRowsKept(matchedCall, env)
  if (is.null(y)) {
    return(result)
  }
  categories <- responseCategories(y)
  ## a factor or character response of one category among the rows fit has no
  ## effect to estimate; a numeric or logical one is left to dbarts
  onlyOne <- function() {
    if ((is.factor(y) || is.character(y)) && length(categories) == 1L) {
      stop(
        "the response ",
        name,
        " has one category among the rows fit, ",
        deparse(categories),
        ". bartc needs two",
        call. = FALSE
      )
    }
  }
  ## the success of a character response of two values is not stated by it
  refuseCharacter <- function() {
    if (is.character(y) && length(categories) == 2L) {
      stop(characterResponseMessage(categories, name), call. = FALSE)
    }
  }
  coded <- function(result) {
    result[c("call", "env")] <- responseCodedInData(
      matchedCall,
      env,
      as.numeric(whole == categories[[2L]]),
      written
    )
    result
  }

  if (token %in% c("auto", "probit", "logistic")) {
    if (!is.factor(y) && !is.character(y)) {
      return(result)
    }
    ## dbarts fits a factor or character response of three or more categories
    ## as one of them, ordinal where it is ordered
    onlyOne()
    refuseCharacter()
    if (token == "auto" && length(categories) >= 3L) {
      stop(
        categoryResponseMessage(categories, is.ordered(y), name),
        call. = FALSE
      )
    }
    ## a factor declaring a level that no row fit holds is read by the two in use
    if (
      length(categories) == 2L &&
        (stan4bart || (is.factor(y) && nlevels(y) > 2L))
    ) {
      result <- coded(result)
    }
    return(result)
  }

  if (token == "multinomial") {
    stop(
      categoryResponseMessage(
        if (is.null(categories)) character() else categories,
        is.ordered(y),
        name
      ),
      call. = FALSE
    )
  }
  if (is.null(categories)) {
    stop(
      "family = \"ordinal\" needs a response of categories: a factor, or whole numbers",
      call. = FALSE
    )
  }
  onlyOne()
  refuseCharacter()
  if (length(categories) >= 3L) {
    stop(categoryResponseMessage(categories, TRUE, name), call. = FALSE)
  }
  ## dbarts refuses fewer than two categories itself
  if (length(categories) < 2L) {
    return(result)
  }

  if (!(is.numeric(y) && all(categories %in% c(0, 1)))) {
    result <- coded(result)
  }
  if (!is.null(result$call[["family"]])) {
    result$call[["family"]] <- NULL
  }
  ## stan4bart reads no "ordinal", so it is handed the probit model it is here
  if (stan4bart) {
    result$call[["family"]] <- quote(binomial("probit"))
  }
  if (argsWritten && "family" %in% names(argsExpr)) {
    argsExpr[["family"]] <- NULL
    result$call[["args.rsp"]] <- argsExpr
  } else if (is.list(args.rsp) && "family" %in% names(args.rsp)) {
    result$args.rsp <- args.rsp[names(args.rsp) != "family"]
  }
  result
}

## The call with its response replaced by 'coded', the response's value over
## every row, as treatmentCodedInData places a coded treatment: a column of a
## copy of data where data can be read by row, named as the response is (an
## expression by make.names), else a variable in a new frame of the
## environment. A 'subset' that reads a variable the coding replaces is read
## first, on the response as given. Returns the call and the environment.
responseCodedInData <- function(matchedCall, env, coded, written = list()) {
  data <- if (!is.null(matchedCall[["data"]])) {
    eval(matchedCall[["data"]], env)
  } else {
    NULL
  }
  byRow <- !is.null(data) && is.list(data) && length(coded) == NROW(data)
  response <- matchedCall[["response"]]
  ## a response forwarded through dots is read as ..1, which no binding of
  ## that name can replace: it is named as it was written
  isDots <- function(e) is.symbol(e) && grepl("^\\.\\.[0-9]+$", as.character(e))
  label <- if (isDots(response) && !is.null(written[["response"]])) {
    written[["response"]]
  } else {
    response
  }
  name <- if (isDots(label)) {
    "response"
  } else if (is.symbol(label)) {
    as.character(label)
  } else {
    make.names(paste0(deparse(label), collapse = ""))
  }
  taken <- c(all.vars(matchedCall), if (byRow) names(data))
  while (!is.symbol(label) && name %in% taken) {
    name <- paste0(name, "_")
  }
  taken <- c(taken, name)
  freeName <- function(name) {
    while (name %in% taken) {
      name <- paste0(name, "_")
    }
    taken <<- c(taken, name)
    name
  }
  call <- matchedCall
  codedEnv <- new.env(parent = env)
  if (
    is.symbol(label) &&
      !is.null(call[["subset"]]) &&
      name %in% all.vars(call[["subset"]])
  ) {
    subsetName <- freeName("subset")
    codedEnv[[subsetName]] <- eval(call[["subset"]], data, env)
    call[["subset"]] <- as.symbol(subsetName)
  }
  if (byRow) {
    data[[name]] <- coded
    dataName <- freeName("data")
    codedEnv[[dataName]] <- data
    call[["data"]] <- as.symbol(dataName)
  } else {
    codedEnv[[name]] <- coded
  }
  call[["response"]] <- as.symbol(name)
  list(call = call, env = codedEnv)
}

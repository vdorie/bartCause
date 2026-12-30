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

## The refusal, before any fit, of a response family 'given' that the route fitting
## the response cannot fit. stan4bart reads the family itself: bcf and the crossvalidation of the response fit a
## continuous or a binary response only.
refuseFamilyOffRoute <- function(
  given,
  env,
  method.rsp,
  crossvalidate
) {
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
responseLabel <- function(response) {
  if (isDotsElement(response)) {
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

## The response fit of 'rows' whose response is of categories: refused at three or
## more, or under family = "multinomial", before any model is fit; at two under
## family = "ordinal", fit by dbarts's probit model, which is the same model there,
## of the response coded 0/1 by its second category, 'isProbit' then. stan4bart,
## which reads no factor response as bartc codes it, is given a two-category factor
## or character response so coded under any binary family ('isStan4bart'). 'given' is
## the family of the response fit, read in 'env'.
withCategoriesCoded <- function(rows, given, env, isStan4bart) {
  rows$isProbit <- FALSE
  name <- responseLabel(rows$written$response$expr)
  whole <- rows$table[[rows$response]]
  token <- if (is.null(given)) "auto" else familyToken(given, env)
  ## binomial is the binary family of glm, read by dbarts as logistic
  if (is.na(token) && !is.null(given) && isBinomialFamily(given)) {
    token <- "logistic"
  }
  if (
    token %not_in%
      c("auto", "probit", "logistic", "ordinal", "multinomial")
  ) {
    return(rows)
  }
  y <- whole[rows$keptBy$rsp]
  isLabel <- is.factor(y) || is.character(y)
  isBinary <- token %in% c("auto", "probit", "logistic")
  if (isBinary && !isLabel) {
    return(rows)
  }
  categories <- responseCategories(y)
  if (token == "multinomial") {
    stop(
      categoryResponseMessage(as.character(categories), is.ordered(y), name),
      call. = FALSE
    )
  }
  if (is.null(categories)) {
    stop(
      "family = \"ordinal\" needs a response of categories: a factor, or whole numbers",
      call. = FALSE
    )
  }
  ## a factor or character response of one category among the rows fit has no
  ## effect to estimate; a numeric or logical one is left to dbarts
  if (isLabel && length(categories) == 1L) {
    stop(
      "the response ",
      name,
      " has one category among the rows fit, ",
      deparse(categories),
      ". bartc needs two",
      call. = FALSE
    )
  }
  ## the success of a character response of two values is not stated by it
  if (is.character(y) && length(categories) == 2L) {
    stop(characterResponseMessage(categories, name), call. = FALSE)
  }
  ## dbarts fits a factor or character response of three or more categories
  ## as one of them, ordinal where it is ordered
  if (length(categories) >= 3L && token %in% c("auto", "ordinal")) {
    stop(
      categoryResponseMessage(
        categories,
        token == "ordinal" || is.ordered(y),
        name
      ),
      call. = FALSE
    )
  }
  ## dbarts refuses fewer than two categories itself
  if (length(categories) != 2L) {
    return(rows)
  }
  ## a factor declaring a level that no row fit holds is read by the two in use
  isCoded <- if (isBinary) {
    isStan4bart || nlevels(y) > 2L
  } else {
    isLabel || !all(categories %in% c(0, 1))
  }
  if (isCoded) {
    rows$table[[rows$response]] <- as.numeric(whole == categories[[2L]])
  }
  rows$isProbit <- token == "ordinal"
  rows
}

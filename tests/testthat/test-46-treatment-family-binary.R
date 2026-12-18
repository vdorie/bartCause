context("a binary treatment's model has a binary family")

binaryHint <- "but the treatment is binary"

## the fit's error for an args.trt family, written as given
trtError <- function(family, ..., method.trt = "glm") {
  tryCatch(
    fit(
      method.trt = method.trt,
      args.trt = call("list", family = family),
      seed = 3L,
      ...
    ),
    error = conditionMessage
  )
}

heldGaussian <- gaussian
heldName <- "gaussian"
heldList <- list(family = gaussian)

test_that("a glm propensity model refuses a family that is not binomial, in every spelling", {
  spellings <- list(
    "gaussian",
    "poisson",
    gaussian,
    quote(gaussian),
    quote(gaussian()),
    quote(stats::gaussian()),
    quote(poisson(link = "log")),
    quote(heldGaussian),
    quote(heldName),
    gaussian(),
    quote(dbarts::dbartsFamilies$gaussian()),
    quote(dbarts::dbartsFamilies$student()),
    dbarts::dbartsFamilies$gaussian()
  )
  for (family in spellings) {
    refused <- trtError(family)
    expect_match(refused, binaryHint, fixed = TRUE, info = deparse(family)[1L])
    expect_match(
      refused,
      "binomial or quasibinomial",
      fixed = TRUE,
      info = deparse(family)[1L]
    )
  }
  ## a list that is a value, not written out
  expect_match(
    tryCatch(
      fit(method.trt = "glm", args.trt = quote(heldList), seed = 3L),
      error = conditionMessage
    ),
    binaryHint,
    fixed = TRUE
  )
  ## the message names the family, and the response model is not reached
  printed <- capture.output(
    refused <- tryCatch(
      bartCause::bartc(
        y,
        z,
        x1 + x2,
        data = formData,
        n.samples = 10L,
        n.burn = 10L,
        n.chains = 1L,
        n.threads = 1L,
        n.trees = 10L,
        method.trt = "glm",
        verbose = TRUE,
        args.trt = list(family = gaussian)
      ),
      error = conditionMessage
    )
  )
  expect_match(refused, "args.trt gives the family 'gaussian'", fixed = TRUE)
  expect_false(any(grepl("fitting response model", printed, fixed = TRUE)))
})

test_that("a glm propensity model fits the binary families", {
  for (family in list(
    "binomial",
    binomial,
    quote(binomial()),
    quote(quasibinomial()),
    "quasibinomial",
    quote(binomial("probit")),
    "logistic",
    "probit",
    quote(binomial(link = "cloglog"))
  )) {
    fitted <- fit(
      method.trt = "glm",
      args.trt = call("list", family = family),
      seed = 3L
    )
    expect_true(
      all(fitted$p.score > 0 & fitted$p.score < 1),
      info = deparse(family)[1L]
    )
  }
  expect_equal(
    family(
      fit(
        method.trt = "glm",
        args.trt = quote(list(family = quasibinomial)),
        seed = 3L
      )$fit.trt
    )$family,
    "quasibinomial"
  )
})

test_that("a BART propensity model refuses a family that is not probit or logistic, in every spelling", {
  spellings <- list(
    "gaussian",
    "student",
    "poisson",
    "quasibinomial",
    quote(gaussian),
    quote(gaussian()),
    quote(stats::gaussian()),
    quote(heldName),
    gaussian,
    gaussian(),
    quote(dbarts::dbartsFamilies$gaussian()),
    dbarts::dbartsFamilies$student(),
    dbarts::dbartsFamilies$gaussian()
  )
  for (method.rsp in c("bart", "bcf")) {
    for (family in spellings) {
      info <- paste(method.rsp, deparse(family)[1L])
      refused <- trtError(family, method.trt = "bart", method.rsp = method.rsp)
      expect_match(refused, binaryHint, fixed = TRUE, info = info)
      expect_match(
        refused,
        "\"probit\" or \"logistic\"",
        fixed = TRUE,
        info = info
      )
    }
  }
  ## the dbarts families and the names it reads are binary
  for (family in list(
    "logistic",
    "probit",
    quote(logistic),
    quote(probit()),
    "binomial",
    quote(binomial("probit")),
    dbarts::dbartsFamilies$probit(),
    quote(dbarts::dbartsFamilies$logistic())
  )) {
    fitted <- fit(
      method.trt = "bart",
      args.trt = call("list", family = family),
      seed = 3L
    )
    expect_true(
      all(fitted$p.score > 0 & fitted$p.score < 1),
      info = deparse(family)[1L]
    )
  }
})

test_that("the glmer propensity model refuses a family that is not binomial and reads the others", {
  skip_if_not_installed("lme4")
  trtData <- formData
  trtData$g <- factor(rep(letters[1:4], length.out = nrow(trtData)))
  formData$g <- trtData$g
  expect_error(
    bartCause:::getGLMTreatmentFit(
      y,
      z,
      x1 + x2,
      data = trtData,
      group.by = g,
      family = gaussian()
    ),
    binaryHint,
    fixed = TRUE
  )
  expect_error(
    fit(
      method.trt = "glm",
      group.by = quote(g),
      args.trt = quote(list(family = gaussian)),
      seed = 3L
    ),
    binaryHint,
    fixed = TRUE
  )
  grouped <- suppressMessages(bartCause:::getGLMTreatmentFit(
    y,
    z,
    x1 + x2,
    data = trtData,
    group.by = g,
    family = binomial("probit")
  ))
  expect_true(inherits(grouped$fit, "glmerMod"))
  expect_identical(grouped$fit@call[["family"]], quote(binomial("probit")))
})

test_that("a treatment that is not binary is refused as it was, whatever the family", {
  continuous <- formData
  continuous$z <- continuous$x1
  plain <- tryCatch(
    bartCause::bartc(
      y,
      z,
      x1 + x2,
      data = continuous,
      method.trt = "glm",
      verbose = FALSE
    ),
    error = conditionMessage
  )
  given <- tryCatch(
    bartCause::bartc(
      y,
      z,
      x1 + x2,
      data = continuous,
      method.trt = "glm",
      verbose = FALSE,
      args.trt = list(family = gaussian)
    ),
    error = conditionMessage
  )
  expect_identical(given, plain)
  expect_false(grepl(binaryHint, plain, fixed = TRUE))
})

userFamilyCalls <- new.env()
userFamilyCalls$n <- 0L
userFamily <- function(link = "probit") {
  userFamilyCalls$n <- userFamilyCalls$n + 1L
  binomial(link)
}

test_that("a family expression is evaluated once, fit with its value, and shown as written", {
  userFamilyCalls$n <- 0L
  given <- fit(
    method.trt = "glm",
    args.trt = quote(list(family = userFamily())),
    seed = 3L
  )
  expect_equal(userFamilyCalls$n, 1L)
  expect_identical(given$fit.trt$call$family, quote(userFamily()))
  expect_equal(family(given$fit.trt)$link, "probit")
  expect_identical(
    given$p.score,
    fit(
      method.trt = "glm",
      args.trt = quote(list(family = binomial("probit"))),
      seed = 3L
    )$p.score
  )
  ## a call that is not of a base constructor, and one with a call inside it
  for (family in list(
    quote(userFamily(link = "logit")),
    quote(binomial(link = make.link("probit")))
  )) {
    shown <- fit(
      method.trt = "glm",
      args.trt = call("list", family = family),
      seed = 3L
    )
    expect_identical(shown$fit.trt$call$family, family)
    expect_equal(length(deparse(shown$fit.trt$call$family)), 1L)
  }
  ## the fit's call reruns
  userFamilyCalls$n <- 0L
  again <- update(given$fit.trt)
  expect_equal(userFamilyCalls$n, 1L)
  expect_equal(family(again)$link, "probit")
})

test_that("a name bartc translated is kept translated, and the call reruns", {
  for (family in list(
    "probit",
    "logistic",
    dbarts::dbartsFamilies$probit(),
    quote(dbarts::dbartsFamilies$logistic())
  )) {
    given <- fit(
      method.trt = "glm",
      args.trt = call("list", family = family),
      seed = 3L
    )
    kept <- given$fit.trt$call$family
    expect_true(
      grepl("binomial", paste(deparse(kept), collapse = ""), fixed = TRUE),
      info = deparse(family)[1L]
    )
    expect_equal(
      family(update(given$fit.trt))$link,
      family(given$fit.trt)$link,
      info = deparse(family)[1L]
    )
  }
})

bartFamilyCalls <- new.env()
bartFamilyCalls$n <- 0L
makeFamily <- function(name = "probit") {
  bartFamilyCalls$n <- bartFamilyCalls$n + 1L
  switch(
    name,
    gaussian = dbarts::dbartsFamilies$gaussian(),
    probit = dbarts::dbartsFamilies$probit(),
    logistic = dbarts::dbartsFamilies$logistic()
  )
}

test_that("a BART propensity model checks a function or a call once, and shows it as written", {
  for (family in list(
    function() dbarts::dbartsFamilies$gaussian(),
    function() gaussian(),
    quote(makeFamily("gaussian")),
    quote((function() gaussian())())
  )) {
    bartFamilyCalls$n <- 0L
    refused <- trtError(family, method.trt = "bart")
    expect_match(refused, binaryHint, fixed = TRUE, info = deparse(family)[1L])
    expect_lte(bartFamilyCalls$n, 1L)
  }
  bartFamilyCalls$n <- 0L
  given <- fit(
    method.trt = "bart",
    args.trt = quote(list(family = makeFamily("logistic"))),
    seed = 3L
  )
  expect_equal(bartFamilyCalls$n, 1L)
  expect_identical(given$fit.trt$call$family, quote(makeFamily("logistic")))
  expect_identical(
    given$p.score,
    fit(
      method.trt = "bart",
      args.trt = quote(list(family = "logistic")),
      seed = 3L
    )$p.score
  )
  ## a function value that is binary
  fnFit <- fit(
    method.trt = "bart",
    args.trt = quote(list(family = function() dbarts::dbartsFamilies$probit())),
    seed = 3L
  )
  expect_identical(fnFit$p.score, fit(method.trt = "bart", seed = 3L)$p.score)
})

stringCalls <- new.env()
stringCalls$n <- 0L
stringFamily <- function(name) {
  stringCalls$n <- stringCalls$n + 1L
  name
}

test_that("a BART propensity model's family call that returns a string runs once", {
  stringCalls$n <- 0L
  given <- fit(
    method.trt = "bart",
    args.trt = quote(list(family = stringFamily("logistic"))),
    seed = 3L
  )
  expect_equal(stringCalls$n, 1L)
  expect_identical(given$fit.trt$call$family, quote(stringFamily("logistic")))
  expect_identical(
    given$p.score,
    fit(
      method.trt = "bart",
      args.trt = quote(list(family = "logistic")),
      seed = 3L
    )$p.score
  )
  stringCalls$n <- 0L
  refused <- tryCatch(
    fit(
      method.trt = "bart",
      args.trt = quote(list(family = stringFamily("gaussian"))),
      seed = 3L
    ),
    error = conditionMessage
  )
  expect_equal(stringCalls$n, 1L)
  expect_match(refused, binaryHint, fixed = TRUE)
})

heldOrdinal <- "ordinal"

test_that("ordinal for a binary treatment is the probit model, on the BART and glm routes", {
  for (method.trt in c("bart", "glm")) {
    probit <- fit(
      method.trt = method.trt,
      args.trt = list(family = "probit"),
      seed = 3L
    )
    for (family in list(
      "ordinal",
      if (method.trt == "bart") "ord" else "ordinal",
      quote(ordinal()),
      quote(ordinal),
      quote(heldOrdinal),
      dbarts::dbartsFamilies$ordinal(),
      quote(dbarts::dbartsFamilies$ordinal())
    )) {
      info <- paste(method.trt, deparse(family)[1L])
      ordinal <- fit(
        method.trt = method.trt,
        args.trt = call("list", family = family),
        seed = 3L
      )
      expect_identical(ordinal$p.score, probit$p.score, info = info)
    }
  }
  expect_equal(
    family(
      fit(
        method.trt = "glm",
        args.trt = list(family = "ordinal"),
        seed = 3L
      )$fit.trt
    )$link,
    "probit"
  )
})

test_that("a family that is not binary stays refused, ordinal's neighbors included", {
  for (method.trt in c("bart", "glm")) {
    for (family in list(
      if (method.trt == "bart") "nbinom" else "poisson",
      "gaussian"
    )) {
      expect_match(
        trtError(family, method.trt = method.trt),
        binaryHint,
        fixed = TRUE,
        info = paste(method.trt, family)
      )
    }
  }
})

test_that("a name glm cannot resolve is refused as a family that is not binary", {
  for (family in c("nbinom", "student", "multinomial", "ord")) {
    refused <- trtError(family, method.trt = "glm")
    expect_match(refused, binaryHint, fixed = TRUE, info = family)
    expect_false(grepl("was not found", refused, fixed = TRUE), info = family)
  }
})

heldGenerators <- list(
  probit = dbarts::dbartsFamilies[["probit"]],
  logistic = dbarts::dbartsFamilies[["logistic"]],
  ordinal = dbarts::dbartsFamilies[["ordinal"]]
)
heldGaussianGenerator <- dbarts::dbartsFamilies[["gaussian"]]

test_that("an uncalled dbarts family generator is read on the glm route as its string is", {
  for (token in c("probit", "logistic", "ordinal")) {
    string <- fit(
      method.trt = "glm",
      args.trt = list(family = token),
      seed = 3L
    )
    spellings <- list(
      heldGenerators[[token]],
      call("[[", quote(heldGenerators), token),
      call("$", quote(heldGenerators), as.name(token))
    )
    for (family in spellings) {
      given <- fit(
        method.trt = "glm",
        args.trt = call("list", family = family),
        seed = 3L
      )
      expect_identical(
        given$p.score,
        string$p.score,
        info = paste(token, deparse(family)[1L])
      )
    }
  }
  for (family in list(
    heldGaussianGenerator,
    quote(heldGaussianGenerator),
    quote(dbarts::dbartsFamilies$gaussian)
  )) {
    expect_match(
      trtError(family, method.trt = "glm"),
      binaryHint,
      fixed = TRUE,
      info = deparse(family)[1L]
    )
  }
})

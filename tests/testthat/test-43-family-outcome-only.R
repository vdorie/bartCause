context("family sets the response model only")

famData <- formData
famData$yb <- as.integer(famData$y > median(famData$y))

## the fit of a binary response, as the helper's fit is of a continuous one
fitBinary <- function(...) {
  eval(
    as.call(c(
      list(
        quote(bartCause::bartc),
        quote(yb),
        quote(z),
        quote(x1 + x2),
        data = quote(famData)
      ),
      small,
      list(...)
    )),
    parent.frame()
  )
}

## the fit's warnings, with the fit
fitWarned <- function(..., binary = FALSE) {
  warned <- character()
  result <- withCallingHandlers(
    if (binary) fitBinary(...) else fit(...),
    warning = function(w) {
      warned <<- c(warned, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  list(fit = result, warned = warned)
}

test_that("a family in the call reaches the response fit and not a BART propensity fit", {
  with <- fitWarned(family = "gaussian", seed = 3L)
  without <- fitWarned(seed = 3L)
  expect_equal(with$warned, character())
  expect_equal(with$fit$fit.rsp$call$family, "gaussian")
  expect_null(with$fit$fit.trt$call$family)
  ## the propensity model is the one fit without a family
  expect_identical(with$fit$p.score, without$fit$p.score)
  expect_true(all(with$fit$p.score > 0 & with$fit$p.score < 1))
})

test_that("a family in the call is not read by a glm propensity fit", {
  without <- fitWarned(method.trt = "glm", seed = 3L, binary = TRUE)
  for (family in c("gaussian", "logistic", "probit")) {
    given <- fitWarned(
      method.trt = "glm",
      family = family,
      seed = 3L,
      binary = TRUE
    )
    expect_equal(given$warned, character(), info = family)
    expect_identical(given$fit$p.score, without$fit$p.score, info = family)
  }
  expect_equal(family(without$fit$fit.trt)$family, "binomial")
})

test_that("args.trt gives the propensity model its own family", {
  both <- fitWarned(
    family = "gaussian",
    args.trt = quote(list(family = "logistic")),
    seed = 3L
  )
  expect_equal(both$warned, character())
  expect_equal(both$fit$fit.rsp$call$family, "gaussian")
  expect_equal(both$fit$fit.trt$call$family, "logistic")
  probit <- fitWarned(
    method.trt = "glm",
    family = "gaussian",
    args.trt = quote(list(family = binomial(link = "probit"))),
    seed = 3L
  )
  expect_equal(probit$warned, character())
  expect_equal(family(probit$fit$fit.trt)$link, "probit")
})

test_that("a family in the call that args.rsp takes the place of reaches no fit, and is named", {
  for (method.trt in c("bart", "glm", "none")) {
    fitted <- fitWarned(
      method.trt = method.trt,
      family = "logistic",
      args.rsp = quote(list(family = "gaussian"))
    )
    expect_equal(
      fitted$warned,
      "arguments not used: 'family' (args.rsp gives 'family', which governs in the response fit)",
      info = method.trt
    )
  }
})

test_that("an args.trt entry where there is no propensity model to fit is named", {
  tree <- "(method.trt = \"none\" fits no propensity model)"
  expect_equal(
    fitWarned(method.trt = "none", args.trt = quote(list(n.trees = 5L)))$warned,
    paste0("arguments not used: 'n.trees' ", tree)
  )
  expect_equal(
    fitWarned(
      method.trt = "none",
      args.trt = quote(list(family = "logistic", k = 2))
    )$warned,
    paste0("arguments not used: 'family', 'k' ", tree)
  )
  given <- fitWarned(
    method.trt = rep(0.5, nrow(formData)),
    args.trt = quote(list(n.trees = 5L))
  )
  expect_equal(
    given$warned,
    "arguments not used: 'n.trees' (the propensity scores are given, so no propensity model is fit)"
  )
  ## an entry of NULL gives nothing, and is not named
  expect_equal(
    fitWarned(
      method.trt = "none",
      args.trt = quote(list(n.trees = NULL))
    )$warned,
    character()
  )
  expect_equal(
    fitWarned(
      method.trt = "none",
      args.trt = quote(list(n.trees = NULL, k = 2))
    )$warned,
    paste0("arguments not used: 'k' ", tree)
  )
  ## the same under a glm propensity model, which names the others
  expect_equal(
    fitWarned(
      method.trt = "glm",
      args.trt = quote(list(n.trees = NULL))
    )$warned,
    character()
  )
  expect_equal(
    fitWarned(
      method.trt = "glm",
      args.trt = quote(list(n.trees = NULL, k = 2))
    )$warned,
    "arguments not used: 'k' (not an argument of the glm propensity model)"
  )
  ## an empty list has nothing to name
  expect_equal(
    fitWarned(method.trt = "none", args.trt = list())$warned,
    character()
  )
})

test_that("an argument bcf does not take is named in bcf's wording", {
  warned <- fitWarned(method.rsp = "bcf", kappa = 1)$warned
  expect_equal(
    warned,
    "arguments not used: 'kappa' (not an argument of dbarts::dbarts or dbartsControl)"
  )
  ## named once where the BART propensity fit gives its own reason as well
  once <- fitWarned(method.rsp = "bcf", rngKind = "Mersenne-Twister")$warned
  expect_equal(
    once,
    "arguments not used: 'rngKind' (dbarts 1.0-0 has no choice of random number generator)"
  )
})

test_that("a family given with group.by that stan4bart fits as given is not named as unused", {
  skip_on_cran()
  skip_if_not_installed("stan4bart")
  warned <- fitWarned(
    group.by = quote(country),
    family = "gaussian",
    n.chains = 1L
  )$warned
  expect_equal(warned, character())
  warned <- fitWarned(
    group.by = quote(country),
    family = "probit",
    n.chains = 1L,
    binary = TRUE
  )$warned
  expect_equal(warned, character())
})

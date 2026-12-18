context("args.trt family spellings with a glm propensity model")

formData$g <- factor(rep(letters[1:4], length.out = nrow(formData)))

fitTrt <- function(args.trt, ..., method.trt = "glm", seed = 3L) {
  fit(method.trt = method.trt, args.trt = args.trt, seed = seed, ...)
}

trtFamily <- function(fit) {
  f <- family(fit$fit.trt)
  paste(f$family, f$link)
}

test_that("'logistic' and 'probit' name the models a BART propensity model fits for them", {
  logistic <- fitTrt(quote(list(family = "logistic")))
  expect_equal(trtFamily(logistic), "binomial logit")
  expect_identical(
    logistic$p.score,
    fitTrt(quote(list(family = binomial)))$p.score
  )
  probit <- fitTrt(quote(list(family = "probit")))
  expect_equal(trtFamily(probit), "binomial probit")
  expect_identical(
    probit$p.score,
    fitTrt(quote(list(family = binomial("probit"))))$p.score
  )
})

test_that("a dbarts family object is read by its name", {
  probit <- fitTrt(quote(list(family = dbarts::dbartsFamilies$probit())))
  expect_equal(trtFamily(probit), "binomial probit")
  expect_equal(
    trtFamily(fitTrt(quote(list(family = dbarts::dbartsFamilies$logistic())))),
    "binomial logit"
  )
  ## the others are not binary, and the treatment is
  expect_error(
    fitTrt(quote(list(family = dbarts::dbartsFamilies$gaussian()))),
    "but the treatment is binary"
  )
  expect_error(
    fitTrt(quote(list(family = dbarts::dbartsFamilies$student()))),
    "but the treatment is binary"
  )
})

test_that("what glm reads by itself is left as it is", {
  default <- fitTrt(NULL)
  expect_equal(trtFamily(default), "binomial logit")
  for (family in list(
    "binomial",
    binomial,
    binomial(),
    quote(binomial(link = "logit"))
  )) {
    given <- fitTrt(call("list", family = family))
    expect_equal(trtFamily(given), "binomial logit")
    expect_identical(given$p.score, default$p.score)
  }
  expect_equal(
    trtFamily(fitTrt(quote(list(family = binomial(link = "probit"))))),
    "binomial probit"
  )
})

test_that("a name glm does not read is refused as not binary", {
  for (family in c("logit", "auto", "Binomial")) {
    expect_error(
      fitTrt(call("list", family = family)),
      "but the treatment is binary",
      info = family
    )
  }
})

test_that("the grouped glmer propensity fit reads the same spellings", {
  skip_if_not_installed("stan4bart")
  skip_if_not_installed("lme4")
  grouped <- fitTrt(quote(list(family = "probit")), group.by = quote(g))
  expect_true(inherits(grouped$fit.trt, "glmerMod"))
  expect_equal(trtFamily(grouped), "binomial probit")
})

familyCalls <- new.env()
countingFamily <- function() {
  familyCalls$n <- familyCalls$n + 1L
  binomial("probit")
}

test_that("a family expression is evaluated once, by the glm and glmer routes", {
  skip_if_not_installed("lme4")
  familyCalls$n <- 0L
  fitted <- fitTrt(quote(list(family = countingFamily())))
  expect_equal(familyCalls$n, 1L)
  expect_equal(trtFamily(fitted), "binomial probit")
  ## the grouped fit goes through stan4bart
  skip_if_not_installed("stan4bart")
  familyCalls$n <- 0L
  grouped <- fitTrt(quote(list(family = countingFamily())), group.by = quote(g))
  expect_equal(familyCalls$n, 1L)
  expect_equal(trtFamily(grouped), "binomial probit")
})

test_that("a base family call on constants stays as written in the fit's call", {
  given <- fitTrt(quote(list(family = binomial("probit"))))
  expect_identical(given$fit.trt$call$family, quote(binomial("probit")))
  expect_identical(
    fitTrt(quote(list(
      family = stats::binomial(link = probit)
    )))$fit.trt$call$family,
    quote(stats::binomial(link = probit))
  )
})

failing <- function() {
  familyCalls$n <- familyCalls$n + 1L
  stop("no such family")
}

test_that("an error in a family expression is raised once, as it is", {
  familyCalls$n <- 0L
  expect_error(fitTrt(quote(list(family = failing()))), "no such family")
  expect_equal(familyCalls$n, 1L)
})

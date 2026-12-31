context("rng")

source(system.file("common", "linearData.R", package = "bartCause"))

test_that("bartc with fixed seed is reproducible", {
  # As of dbarts 1.0-0, a seeded fit no longer depends on the thread count:
  # each chain runs its own generator seeded deterministically from `seed`, so
  # the same seed reproduces bit-for-bit whether run with one thread or two, and
  # different seeds give different draws.
  fit1 <- bartc(
    y,
    z,
    x,
    data = testData,
    method.rsp = "bart",
    method.trt = "bart",
    verbose = FALSE,
    n.samples = 5L,
    n.burn = 0L,
    n.trees = 7L,
    n.chains = 2L,
    n.threads = 1L,
    seed = 12345L
  )

  fit2 <- bartc(
    y,
    z,
    x,
    data = testData,
    method.rsp = "bart",
    method.trt = "bart",
    verbose = FALSE,
    n.samples = 5L,
    n.burn = 0L,
    n.trees = 7L,
    n.chains = 2L,
    n.threads = 1L,
    seed = 12345L
  )

  expect_equal(fit1$mu.hat.obs, fit2$mu.hat.obs)
  expect_equal(fit1$p.score, fit2$p.score)

  fit3 <- bartc(
    y,
    z,
    x,
    data = testData,
    method.rsp = "bart",
    method.trt = "bart",
    verbose = FALSE,
    n.samples = 5L,
    n.burn = 0L,
    n.trees = 7L,
    n.chains = 2L,
    n.threads = 2L,
    seed = 12345L
  )

  fit4 <- bartc(
    y,
    z,
    x,
    data = testData,
    method.rsp = "bart",
    method.trt = "bart",
    verbose = FALSE,
    n.samples = 5L,
    n.burn = 0L,
    n.trees = 7L,
    n.chains = 2L,
    n.threads = 2L,
    seed = 12345L
  )

  expect_equal(fit3$mu.hat.obs, fit4$mu.hat.obs)
  expect_equal(fit3$p.score, fit4$p.score)

  # same seed is now invariant to the thread count
  expect_equal(fit1$mu.hat.obs, fit3$mu.hat.obs)
  expect_equal(fit1$p.score, fit3$p.score)

  # a different seed gives different draws
  fit5 <- bartc(
    y,
    z,
    x,
    data = testData,
    method.rsp = "bart",
    method.trt = "bart",
    verbose = FALSE,
    n.samples = 5L,
    n.burn = 0L,
    n.trees = 7L,
    n.chains = 2L,
    n.threads = 1L,
    seed = 67890L
  )

  expect_true(any(fit1$mu.hat.obs != fit5$mu.hat.obs))
  expect_true(any(fit1$p.score != fit5$p.score))
})

test_that("seed defaults to NULL, and seed = NA reads as NULL with one warning", {
  expect_null(formals(bartc)$seed)
  expect_null(formals(bcf)$seed)

  fitBartc <- function(...) {
    bartc(
      y,
      z,
      x,
      data = testData,
      verbose = FALSE,
      n.samples = 5L,
      n.burn = 0L,
      n.trees = 7L,
      n.chains = 2L,
      n.threads = 1L,
      ...
    )
  }

  # the default and seed = NULL fit without a warning, on every method route
  expect_warning(fitDefault <- fitBartc(), NA)
  expect_warning(fitBartc(seed = NULL), NA)
  expect_warning(fitBartc(method.trt = "glm", seed = NULL), NA)
  expect_warning(fitBartc(method.trt = "none", seed = NULL), NA)
  ## without the package, the "tmle" route warns of that
  if (requireNamespace("tmle", quietly = TRUE)) {
    expect_warning(
      fitBartc(method.rsp = "tmle", method.trt = "glm", seed = NULL),
      NA
    )
  }
  expect_warning(fitBartc(method.rsp = "p.weight", seed = NULL), NA)
  expect_warning(
    fitBartc(method.rsp = "bcf", method.trt = "glm", seed = NULL),
    NA
  )
  expect_warning(
    fitBCF <- bcf(
      y ~ x,
      testData,
      treatment = z,
      n.samples = 5L,
      n.burn = 0L,
      n.trees = 7L,
      n.chains = 2L,
      n.threads = 1L,
      verbose = FALSE
    ),
    NA
  )

  # seed = NA warns once, naming NULL and the release that removes it, and
  # fits as NULL
  warned <- bartCause:::seedNAWarned
  rm(list = ls(warned), envir = warned)
  set.seed(7L)
  expect_warning(
    fitNA <- fitBartc(seed = NA_integer_),
    "'seed = NA' is now 'seed = NULL' on 'bartc'.*removed in bartCause 1.2-0"
  )
  expect_warning(fitBartc(seed = NA_integer_), NA)
  set.seed(7L)
  fitNull <- fitBartc(seed = NULL)
  expect_equal(fitNA$mu.hat.obs, fitNull$mu.hat.obs)

  expect_warning(
    bcf(
      y ~ x,
      testData,
      treatment = z,
      n.samples = 5L,
      n.burn = 0L,
      n.trees = 7L,
      n.chains = 2L,
      n.threads = 1L,
      verbose = FALSE,
      seed = NA_integer_
    ),
    "'seed = NA' is now 'seed = NULL' on 'bcf'.*removed in bartCause 1.2-0"
  )
})

test_that("seed = NaN is refused by name on each fitter", {
  expect_error(
    bartc(y, z, x, data = testData, verbose = FALSE, seed = NaN),
    "'seed' must be a number or NULL on 'bartc'; NaN is neither",
    fixed = TRUE
  )
  expect_error(
    bcf(y ~ x, testData, treatment = z, verbose = FALSE, seed = NaN),
    "'seed' must be a number or NULL on 'bcf'; NaN is neither",
    fixed = TRUE
  )
})

test_that("an extract() that stops leaves R's random numbers as they were", {
  fit <- bartc(
    y,
    z,
    x,
    data = testData,
    method.rsp = "bart",
    method.trt = "glm",
    verbose = FALSE,
    n.samples = 5L,
    n.burn = 0L,
    n.trees = 7L,
    n.chains = 1L,
    n.threads = 1L
  )
  set.seed(3)
  session <- .GlobalEnv$.Random.seed
  testthat::local_mocked_bindings(
    noiseScale = function(...) stop("stopped"),
    .package = "bartCause"
  )
  expect_error(extract(fit, type = "ite"), "stopped")
  ## expect_identical() overflows in saying how two seeds differ
  expect_true(identical(.GlobalEnv$.Random.seed, session))
})

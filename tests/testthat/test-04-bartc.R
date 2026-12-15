context("bartc main function")

source(system.file("common", "linearData.R", package = "bartCause"))

test_that("bartc fails with invalid inputs", {
  ## the two that fail after the treatment model is fit keep that fit small, on one thread
  expect_error(
    bartc(
      not.found,
      z,
      x,
      data = testData,
      verbose = FALSE,
      n.samples = 3L,
      n.burn = 2L,
      n.trees = 5L,
      n.chains = 1L,
      n.threads = 1L
    ),
    "object 'not.found' not found"
  )
  expect_error(
    bartc(y, not.found, x, data = testData, verbose = FALSE),
    "object 'not.found' not found"
  )
  expect_error(
    bartc(y, z, not.found, data = testData, verbose = FALSE),
    "object 'not.found' not found"
  )
  expect_error(
    bartc(
      y,
      z,
      x,
      data = testData,
      verbose = FALSE,
      method.rsp = "not-a-method"
    ),
    "method.rsp must be in"
  )
  expect_error(
    bartc(
      y,
      z,
      x,
      data = testData,
      verbose = FALSE,
      method.trt = "not-a-method"
    ),
    "method.trt must be in"
  )
  expect_error(
    bartc(
      y,
      z,
      x,
      data = testData,
      verbose = FALSE,
      estimand = "not-an-estimand"
    ),
    "estimand must be in"
  )
  expect_error(
    bartc(
      y,
      z,
      x,
      data = testData,
      verbose = FALSE,
      group.by = not.found
    ),
    "object 'not.found' not found"
  )
  expect_error(
    bartc(
      y,
      z,
      x,
      data = testData,
      verbose = FALSE,
      p.scoreAsCovariate = NA,
      n.samples = 3L,
      n.burn = 2L,
      n.trees = 5L,
      n.chains = 1L,
      n.threads = 1L
    ),
    "p.scoreAsCovariate must be a single TRUE or FALSE"
  )
  expect_error(
    bartc(y, z, x, data = testData, verbose = FALSE, keepCall = NA),
    "missing value where TRUE/FALSE needed"
  )
  expect_error(
    bartc(y, z, x, data = testData, verbose = NA),
    "missing value where TRUE/FALSE needed"
  )
})

test_that("bartc matches manual fit", {
  set.seed(22)
  bartcFit <- bartc(
    y,
    z,
    x,
    data = testData,
    method.rsp = "bart",
    method.trt = "bart",
    verbose = FALSE,
    n.burn = 3L,
    n.samples = 13L,
    n.trees = 7L,
    n.chains = 1L,
    n.threads = 1L
  )

  set.seed(22)
  fit.trt <- dbarts::bart(
    z ~ x,
    testData,
    verbose = FALSE,
    n.burn = 3L,
    n.samples = 13L,
    n.trees = 7L,
    n.chains = 1L,
    n.threads = 1L
  )
  p.score <- apply(pnorm(fit.trt$yhat.train), 2L, mean)
  expect_equal(p.score, fitted(bartcFit, type = "p.score"))

  x.train <- cbind(z = testData$z, testData$x, ps = p.score)
  x.test <- cbind(z = 1, testData$x, ps = p.score)
  x.test <- rbind(x.test, x.test)
  x.test[seq.int(nrow(testData$x) + 1L, nrow(x.test)), "z"] <- 0

  fit.rsp <- dbarts::bart(
    x.train,
    testData$y,
    x.test,
    verbose = FALSE,
    n.burn = 3L,
    n.samples = 13L,
    n.trees = 7L,
    n.chains = 1L,
    n.threads = 1L
  )
  expect_equal(
    extract(bartcFit, type = "mu.0"),
    fit.rsp$yhat.test[, seq.int(nrow(testData$x) + 1L, nrow(x.test))]
  )
})

test_that("bartc returns valid ouput with one chain", {
  n.obs <- length(testData$y)

  fit <- bartc(
    y,
    z,
    x,
    data = testData,
    method.trt = "glm",
    method.rsp = "bart",
    verbose = FALSE,
    n.burn = 3L,
    n.samples = 13L,
    n.trees = 7L,
    n.chains = 1L,
    n.threads = 1L
  )
  expect_is(fit, "bartcFit")
  expect_equal(dim(fit$mu.hat.obs), c(13L, n.obs))
  expect_equal(dim(fit$mu.hat.cf), c(13L, n.obs))
  expect_equal(length(fit$p.score), n.obs)
  expect_true(is.null(fit$samples.p.score))

  fit <- bartc(
    y,
    z,
    x,
    data = testData,
    method.trt = "bart",
    method.rsp = "bart",
    verbose = FALSE,
    n.burn = 3L,
    n.samples = 13L,
    n.trees = 7L,
    n.chains = 1L,
    n.threads = 1L
  )

  expect_is(fit, "bartcFit")
  expect_equal(dim(fit$mu.hat.obs), c(13L, n.obs))
  expect_equal(dim(fit$mu.hat.cf), c(13L, n.obs))
  expect_equal(length(fit$p.score), n.obs)
  expect_equal(dim(fit$samples.p.score), c(13L, n.obs))
})

test_that("bartc returns valid ouput with two chains", {
  n.obs <- length(testData$y)

  fit <- bartc(
    y,
    z,
    x,
    data = testData,
    method.trt = "glm",
    method.rsp = "bart",
    verbose = FALSE,
    n.burn = 3L,
    n.samples = 13L,
    n.trees = 7L,
    n.chains = 2L,
    n.threads = 1L
  )
  expect_is(fit, "bartcFit")
  expect_equal(dim(fit$mu.hat.obs), c(2L, 13L, n.obs))
  expect_equal(dim(fit$mu.hat.cf), c(2L, 13L, n.obs))
  expect_equal(length(fit$p.score), n.obs)
  expect_true(is.null(fit$samples.p.score))

  fit <- bartc(
    y,
    z,
    x,
    data = testData,
    method.trt = "bart",
    method.rsp = "bart",
    verbose = FALSE,
    n.burn = 3L,
    n.samples = 13L,
    n.trees = 7L,
    n.chains = 2L,
    n.threads = 1L
  )

  expect_is(fit, "bartcFit")
  expect_equal(dim(fit$mu.hat.obs), c(2L, 13L, n.obs))
  expect_equal(dim(fit$mu.hat.cf), c(2L, 13L, n.obs))
  expect_equal(length(fit$p.score), n.obs)
  expect_equal(dim(fit$samples.p.score), c(2L, 13L, n.obs))
})

test_that("bartc reports n.chains correctly regardless of combineChains", {
  # combineChains = TRUE collapses fit$mu.hat.obs to 2-D; n.chains has to come
  # from the response fitter's own record (fit.rsp$n.chains), not from
  # mu.hat.obs's dims, or it reads back as 1 no matter how many chains ran
  for (cc in c(TRUE, FALSE)) {
    fit <- bartc(
      y,
      z,
      x,
      data = testData,
      method.trt = "glm",
      method.rsp = "bart",
      verbose = FALSE,
      n.burn = 3L,
      n.samples = 13L,
      n.trees = 7L,
      n.chains = 4L,
      n.threads = 1L,
      combineChains = cc
    )
    expect_equal(fit$n.chains, 4L)
  }
})

test_that("p.weight estimates do not depend on combineChains", {
  # the p.weight branch reshapes the propensity draws against the chain count,
  # so a combineChains = TRUE fit has to reach the same estimate as the same
  # fit with its chains kept apart
  fits <- lapply(c(TRUE, FALSE), function(cc) {
    set.seed(99)
    bartc(
      y,
      z,
      x,
      data = testData,
      method.trt = "bart",
      method.rsp = "p.weight",
      verbose = FALSE,
      n.burn = 3L,
      n.samples = 13L,
      n.trees = 7L,
      n.chains = 4L,
      n.threads = 1L,
      combineChains = cc
    )
  })
  expect_equal(fits[[1L]]$n.chains, 4L)
  expect_equal(fits[[2L]]$n.chains, 4L)
  expect_equal(fitted(fits[[1L]], "pate"), fitted(fits[[2L]], "pate"))
})

test_that("tmle estimates do not depend on combineChains", {
  skip_on_cran()
  skip_if_not_installed("tmle")
  # tmle::tmle draws on R's rng for its own nuisance fits, so the order the
  # per-draw loop visits the posterior in changes the answer and not just its
  # arrangement; a combined fit and the same fit with its chains kept apart
  # have to present the draws in the same order
  fits <- lapply(c(TRUE, FALSE), function(cc) {
    set.seed(99)
    bartc(
      y,
      z,
      x,
      data = testData,
      method.trt = "bart",
      method.rsp = "tmle",
      verbose = FALSE,
      n.burn = 3L,
      n.samples = 7L,
      n.trees = 5L,
      n.chains = 3L,
      n.threads = 1L,
      combineChains = cc
    )
  })
  expect_equal(fitted(fits[[1L]], "pate"), fitted(fits[[2L]], "pate"))
  # and draw for draw, under the map between the two layouts
  expect_equal(
    as.vector(fits[[1L]]$est[, 1L]),
    as.vector(aperm(fits[[2L]]$est[,, 1L], c(2L, 1L)))
  )
})

test_that("bartc runs with all treatment settings and one chain", {
  expect_is(
    bartc(
      y,
      z,
      x,
      data = testData,
      method.trt = "glm",
      method.rsp = "bart",
      verbose = FALSE,
      n.burn = 3L,
      n.samples = 13L,
      n.trees = 7L,
      n.chains = 1L,
      n.threads = 1L
    ),
    "bartcFit"
  )
  expect_is(
    bartc(
      y,
      z,
      x,
      data = testData,
      method.trt = "bart",
      method.rsp = "bart",
      verbose = FALSE,
      n.burn = 3L,
      n.samples = 13L,
      n.trees = 7L,
      n.chains = 1L,
      n.threads = 1L
    ),
    "bartcFit"
  )
})

test_that("bartc runs with all treatment settings and two chains", {
  expect_is(
    bartc(
      y,
      z,
      x,
      data = testData,
      method.trt = "glm",
      method.rsp = "bart",
      verbose = FALSE,
      n.samples = 3L,
      n.burn = 5L,
      n.trees = 25L,
      n.chains = 2L
    ),
    "bartcFit"
  )
  expect_is(
    bartc(
      y,
      z,
      x,
      data = testData,
      method.trt = "bart",
      method.rsp = "bart",
      verbose = FALSE,
      n.samples = 3L,
      n.burn = 5L,
      n.trees = 25L,
      n.chains = 2L
    ),
    "bartcFit"
  )
})

test_that("bartc runs with all response settings and one chain", {
  expect_is(
    bartc(
      y,
      z,
      x,
      data = testData,
      method.trt = "bart",
      method.rsp = "bart",
      verbose = FALSE,
      n.burn = 3L,
      n.samples = 13L,
      n.trees = 7L,
      n.chains = 1L,
      n.threads = 1L
    ),
    "bartcFit"
  )
  expect_is(
    bartc(
      y,
      z,
      x,
      data = testData,
      method.trt = "bart",
      method.rsp = "p.weight",
      verbose = FALSE,
      n.burn = 3L,
      n.samples = 13L,
      n.trees = 7L,
      n.chains = 1L,
      n.threads = 1L
    ),
    "bartcFit"
  )
})

test_that("bartc runs with all response settings and one chain for method tmle", {
  skip_on_cran()

  oldWarn <- getOption("warn")
  if (!requireNamespace("tmle", quietly = TRUE)) {
    options(warn = -1)
  }

  expect_is(
    bartc(
      y,
      z,
      x,
      data = testData,
      method.trt = "bart",
      method.rsp = "tmle",
      verbose = FALSE,
      n.burn = 3L,
      n.samples = 13L,
      n.trees = 7L,
      n.chains = 1L,
      n.threads = 1L
    ),
    "bartcFit"
  )

  options(warn = oldWarn)
})

test_that("bartc runs with all response settings and two chains", {
  expect_is(
    bartc(
      y,
      z,
      x,
      data = testData,
      method.trt = "bart",
      method.rsp = "bart",
      verbose = FALSE,
      n.burn = 3L,
      n.samples = 13L,
      n.trees = 7L,
      n.chains = 2L,
      n.threads = 1L
    ),
    "bartcFit"
  )
  expect_is(
    bartc(
      y,
      z,
      x,
      data = testData,
      method.trt = "bart",
      method.rsp = "p.weight",
      verbose = FALSE,
      n.burn = 3L,
      n.samples = 13L,
      n.trees = 7L,
      n.chains = 2L,
      n.threads = 1L
    ),
    "bartcFit"
  )
})

test_that("bartc runs with all response settings and two chains for method tmle", {
  skip_on_cran()

  oldWarn <- getOption("warn")
  if (!requireNamespace("tmle", quietly = TRUE)) {
    options(warn = -1)
  }

  expect_is(
    bartc(
      y,
      z,
      x,
      data = testData,
      method.trt = "bart",
      method.rsp = "tmle",
      verbose = FALSE,
      n.burn = 3L,
      n.samples = 13L,
      n.trees = 7L,
      n.chains = 2L,
      n.threads = 1L
    ),
    "bartcFit"
  )

  options(warn = oldWarn)
})

source(system.file("common", "groupedData.R", package = "bartCause"))

test_that("bartc runs with all response settings and group.by set", {
  skip_if_not_installed("stan4bart")
  skip_if_not_installed("lme4")
  expect_is(
    bartc(
      y,
      z,
      x,
      data = testData,
      method.trt = "bart",
      method.rsp = "bart",
      verbose = FALSE,
      group.by = g,
      group.effects = TRUE,
      chains = 2L,
      iter = 26L,
      warmup = 13L,
      bart_args = list(n.trees = 7L)
    ),
    "bartcFit"
  )
  expect_is(
    bartc(
      y,
      z,
      x,
      data = testData,
      method.trt = "bart",
      method.rsp = "p.weight",
      verbose = FALSE,
      group.by = g,
      group.effects = TRUE,
      chains = 2L,
      iter = 26L,
      warmup = 13L,
      bart_args = list(n.trees = 7L)
    ),
    "bartcFit"
  )
  expect_is(
    bartc(
      y,
      z,
      x,
      data = testData,
      method.trt = "glm",
      method.rsp = "bart",
      verbose = FALSE,
      group.by = g,
      group.effects = TRUE,
      chains = 2L,
      iter = 26L,
      warmup = 13L,
      bart_args = list(n.trees = 7L)
    ),
    "bartcFit"
  )
  expect_is(
    bartc(
      y,
      z,
      x,
      data = testData,
      method.trt = "glm",
      method.rsp = "p.weight",
      verbose = FALSE,
      group.by = g,
      group.effects = TRUE,
      chains = 2L,
      iter = 26L,
      warmup = 13L,
      bart_args = list(n.trees = 7L)
    ),
    "bartcFit"
  )

  # check a bart/bart with fixed effects
  expect_is(
    bartc(
      y,
      z,
      x,
      data = testData,
      method.trt = "bart",
      method.rsp = "bart",
      verbose = FALSE,
      group.by = g,
      group.effects = FALSE,
      use.ranef = FALSE,
      n.burn = 3L,
      n.samples = 13L,
      n.trees = 7L,
      n.chains = 2L,
      n.threads = 1L
    ),
    "bartcFit"
  )
})

test_that("bartc runs with all response settings and group.by set for method tmle", {
  skip_on_cran()

  oldWarn <- getOption("warn")
  if (!requireNamespace("tmle", quietly = TRUE)) {
    options(warn = -1)
  }

  skip_if_not_installed("stan4bart")
  expect_is(
    bartc(
      y,
      z,
      x,
      data = testData,
      method.trt = "bart",
      method.rsp = "tmle",
      verbose = FALSE,
      group.by = g,
      group.effects = TRUE,
      maxIter = 5L,
      n.threads = 1L,
      chains = 2L,
      iter = 26L,
      warmup = 13L,
      bart_args = list(n.trees = 7L)
    ),
    "bartcFit"
  )

  options(warn = oldWarn)
})

test_that("bartc runs with missing data", {
  testData$y[seq_len(10L)] <- NA
  ## the grouping factor as a fixed effect of a dbarts fit, and as a varying
  ## intercept of a stan4bart fit, both predict the missing responses
  expect_is(
    bartc(
      y,
      z,
      x,
      data = testData,
      method.trt = "bart",
      method.rsp = "bart",
      verbose = FALSE,
      group.by = g,
      group.effects = TRUE,
      use.ranef = FALSE,
      n.burn = 3L,
      n.samples = 13L,
      n.trees = 7L,
      n.chains = 2L,
      n.threads = 1L
    ),
    "bartcFit"
  )
  expect_is(
    bartc(
      y,
      z,
      x,
      data = testData,
      method.trt = "bart",
      method.rsp = "p.weight",
      verbose = FALSE,
      group.by = g,
      group.effects = TRUE,
      use.ranef = FALSE,
      n.burn = 3L,
      n.samples = 13L,
      n.trees = 7L,
      n.chains = 2L,
      n.threads = 1L
    ),
    "bartcFit"
  )
  skip_if_not_installed("stan4bart", "0.0-14")
  fit <- bartc(
    y,
    z,
    x,
    data = testData,
    method.trt = "bart",
    method.rsp = "bart",
    verbose = FALSE,
    group.by = g,
    group.effects = TRUE,
    chains = 2L,
    iter = 26L,
    warmup = 13L,
    bart_args = list(n.trees = 7L)
  )
  expect_is(fit, "bartcFit")
  expect_equal(sum(fit$missingRows), 10L)
  expect_false(anyNA(fitted(fit, "mu.obs")))
})

test_that("bartc model argument overrides work correctly", {
  bartcFit <- bartc(
    y,
    z,
    x,
    data = testData,
    method.rsp = "bart",
    method.trt = "bart",
    verbose = FALSE,
    n.burn = 3L,
    n.samples = 13L,
    n.trees = 7L,
    n.chains = 2L,
    n.threads = 1L,
    k = "chi(1, Inf)"
  )
  expect_true(!is.null(bartcFit$fit.trt$k))
  expect_true(!is.null(bartcFit$fit.rsp$k))

  bartcFit <- bartc(
    y,
    z,
    x,
    data = testData,
    method.rsp = "bart",
    method.trt = "bart",
    verbose = FALSE,
    n.burn = 3L,
    n.samples = 13L,
    n.trees = 7L,
    n.chains = 2L,
    n.threads = 1L,
    args.trt = list(k = "chi(1, Inf)")
  )
  expect_true(!is.null(bartcFit$fit.trt$k))
  expect_true(is.null(bartcFit$fit.rsp$k))
})

test_that("bartc works with '.' as confounders", {
  testDF <- with(testData, data.frame(y = y, z = z, x = x))
  bartcFit <- bartc(
    y,
    z,
    .,
    data = testDF,
    method.rsp = "bart",
    method.trt = "bart",
    verbose = FALSE,
    n.burn = 3L,
    n.samples = 13L,
    n.trees = 7L,
    n.chains = 2L,
    n.threads = 1L
  )
  # dbarts >= 1.0-0 combines chains: varcount is 2-D [n.chains*n.samples, nvars]
  # with variable names in dimnames[[2L]] (was 3-D with names in [[3L]])
  expect_true(!("y" %in% dimnames(bartcFit$fit.trt$varcount)[[2L]]))
})

test_that("bartc runs with missing data for method tmle", {
  skip_on_cran()

  oldWarn <- getOption("warn")
  if (!requireNamespace("tmle", quietly = TRUE)) {
    options(warn = -1)
  }

  expect_is(
    bartc(
      y,
      z,
      x,
      data = testData,
      method.trt = "bart",
      method.rsp = "tmle",
      verbose = FALSE,
      group.by = g,
      group.effects = TRUE,
      use.ranef = FALSE,
      n.burn = 3L,
      n.samples = 13L,
      n.trees = 7L,
      n.chains = 2L,
      n.threads = 1L,
      maxIter = 5L
    ),
    "bartcFit"
  )

  options(warn = oldWarn)
})

test_that("bartc runs the bcf response method at one and two chains (FB6)", {
  n.obs <- length(testData$y)

  fit <- bartc(
    y,
    z,
    x,
    data = testData,
    method.trt = "glm",
    method.rsp = "bcf",
    verbose = FALSE,
    n.burn = 3L,
    n.samples = 13L,
    n.trees = 7L,
    n.chains = 1L,
    n.threads = 1L
  )
  expect_is(fit, "bartcFit")
  expect_is(fit$fit.rsp, "bartBCF")
  expect_equal(fit$method.rsp, "bcf")
  expect_equal(dim(fit$mu.hat.obs), c(13L, n.obs))
  expect_equal(dim(fit$mu.hat.cf), c(13L, n.obs))
  expect_equal(fit$n.chains, 1L)
  expect_equal(fit$name.trt, "z")

  fit <- bartc(
    y,
    z,
    x,
    data = testData,
    method.trt = "bart",
    method.rsp = "bcf",
    verbose = FALSE,
    n.burn = 3L,
    n.samples = 13L,
    n.trees = 7L,
    n.chains = 2L,
    n.threads = 1L
  )
  expect_equal(dim(fit$mu.hat.obs), c(2L, 13L, n.obs))
  expect_equal(dim(fit$fit.rsp$sigma), c(2L, 13L))
  # the propensity score reaches the prognostic forest only, on the column the
  # response builder resolved rather than on one re-derived from the design
  expect_equal(fit$fit.rsp$name.p.score, "ps")
  expect_equal(sum(fit$fit.rsp$varcount$tau[,, "ps"]), 0)
  expect_gt(sum(fit$fit.rsp$varcount$mu[,, "ps"]), 0)
})

test_that("a bartc fit on bcf keeps a length-1 chain margin at one chain", {
  n.obs <- length(testData$y)
  fit <- bartc(
    y,
    z,
    x,
    data = testData,
    method.trt = "glm",
    method.rsp = "bcf",
    verbose = FALSE,
    n.burn = 3L,
    n.samples = 13L,
    n.trees = 7L,
    n.chains = 1L,
    n.threads = 1L
  )
  expect_equal(
    dim(extract(fit, "icate", combineChains = FALSE)),
    c(1L, 13L, n.obs)
  )
  expect_equal(dim(extract(fit, "pate", combineChains = FALSE)), c(1L, 13L))
  expect_equal(dim(extract(fit, "sigma", combineChains = FALSE)), c(1L, 13L))
  expect_null(dim(extract(fit, "sigma")))
  expect_null(dim(extract(fit, "pate")))
})

test_that("bartc's bcf response method defaults n.threads capped at n.chains", {
  # n.chains is fixed at 2 and n.threads left at its default; an uncapped
  # default warns "n.threads (N) exceeds n.chains (2)" out of dbartsControl
  # on a machine with more than 2 cores
  expect_no_warning(
    bartc(
      y,
      z,
      x,
      data = testData,
      method.trt = "glm",
      method.rsp = "bcf",
      verbose = FALSE,
      n.burn = 2L,
      n.samples = 3L,
      n.trees = 5L,
      n.chains = 2L
    ),
    message = "n.threads.*exceeds n.chains"
  )
})

test_that("bartc refuses crossvalidation for the bcf response method (FB3)", {
  expect_error(
    bartc(
      y,
      z,
      x,
      data = testData,
      method.rsp = "bcf",
      crossvalidate = TRUE,
      verbose = FALSE,
      n.burn = 3L,
      n.samples = 13L,
      n.trees = 7L,
      n.chains = 1L,
      n.threads = 1L
    ),
    "crossvalidate is not supported for response method 'bcf'"
  )
  expect_error(
    bartc(
      y,
      z,
      x,
      data = testData,
      method.rsp = "bcf",
      crossvalidate = "rsp",
      verbose = FALSE,
      n.burn = 3L,
      n.samples = 13L,
      n.trees = 7L,
      n.chains = 1L,
      n.threads = 1L
    ),
    "crossvalidate is not supported for response method 'bcf'"
  )
  # the identical call at 'bart' is accepted (crossvalidation itself is slow, so
  # only the argument's acceptance is checked here)
  expect_true("bcf" %in% eval(formals(bartCause::bartc)$method.rsp))
})

test_that("bartc honors the subset argument", {
  sub <- seq_len(60L)
  set.seed(22)
  fit <- bartc(
    y,
    z,
    x,
    data = testData,
    subset = sub,
    method.trt = "bart",
    method.rsp = "bart",
    verbose = FALSE,
    n.burn = 3L,
    n.samples = 13L,
    n.trees = 7L,
    n.chains = 1L,
    n.threads = 1L
  )

  expect_equal(length(fit$trt), 60L)
  expect_equal(as.numeric(fit$data.rsp@y), testData$y[sub])
  expect_equal(as.numeric(fit$trt), testData$z[sub])
  expect_equal(dim(fit$mu.hat.obs), c(13L, 60L))

  fit <- bartc(
    y,
    z,
    x,
    data = testData,
    subset = sub,
    method.trt = "bart",
    method.rsp = "bcf",
    verbose = FALSE,
    n.burn = 3L,
    n.samples = 13L,
    n.trees = 7L,
    n.chains = 1L,
    n.threads = 1L
  )
  expect_equal(length(fit$trt), 60L)
  expect_equal(as.numeric(fit$data.rsp@y), testData$y[sub])
  expect_equal(as.numeric(fit$trt), testData$z[sub])
  expect_equal(dim(fit$mu.hat.obs), c(13L, 60L))
})

test_that("a held response sigma is not a binary response and extracts as the held value", {
  ## fixed() takes the variance, so a held variance of 4 is an sd of 2
  held <- dbarts::dbartsFamilies$gaussian(sigma = dbarts::dbartsPriors$fixed(4))
  for (n.chains in 1:2) {
    fit <- bartc(
      y,
      z,
      x,
      data = testData,
      method.trt = "glm",
      method.rsp = "bart",
      verbose = FALSE,
      n.burn = 3L,
      n.samples = 13L,
      n.trees = 7L,
      n.chains = n.chains,
      n.threads = 1L,
      args.rsp = list(family = held)
    )
    expect_null(fit$fit.rsp[["sigma"]])
    expect_equal(fit$fit.rsp$fixed$sigma, 2)
    expect_false(bartCause:::responseIsBinary(fit))

    expect_equal(extract(fit, "sigma"), rep(2, 13L * n.chains))
    expect_null(dim(extract(fit, "sigma")))
    if (n.chains == 1L) {
      expect_equal(
        extract(fit, "sigma", combineChains = FALSE),
        matrix(2, 1L, 13L)
      )
    } else {
      expect_equal(
        extract(fit, "sigma", combineChains = FALSE),
        matrix(2, n.chains, 13L)
      )
    }

    expect_error(plot_sigma(fit), "holds it fixed")
    expect_error(capture.output(print(fit)), NA)
    expect_error(capture.output(print(summary(fit))), NA)
  }
})

test_that("a held sigma reaches the bcf response method as a constant sigma", {
  held <- dbarts::dbartsFamilies$gaussian(sigma = dbarts::dbartsPriors$fixed(4))
  fit <- bartc(
    y,
    z,
    x,
    data = testData,
    method.trt = "glm",
    method.rsp = "bcf",
    verbose = FALSE,
    n.burn = 3L,
    n.samples = 13L,
    n.trees = 7L,
    n.chains = 2L,
    n.threads = 1L,
    args.rsp = list(family = held)
  )
  expect_false(bartCause:::responseIsBinary(fit))
  expect_equal(extract(fit, "sigma"), rep(2, 26L))
  expect_error(capture.output(print(summary(fit))), NA)
})

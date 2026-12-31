context("bartc response fits")

source(system.file("common", "linearData.R", package = "bartCause"))

test_that("bart fit matches manual call", {
  set.seed(22)
  bartcFit <- bartc(
    y,
    z,
    x,
    data = testData,
    method.trt = "none",
    verbose = FALSE,
    n.chains = 1L,
    n.threads = 1L,
    n.burn = 3L,
    n.samples = 13L,
    n.trees = 7L
  )
  x.train <- with(testData, cbind(x, z))
  x.test <- x.train
  x.test[, "z"] <- 1 - x.test[, "z"]
  y <- testData$y
  set.seed(22)
  bartFit <- dbarts::bart(
    x.train,
    y,
    x.test,
    n.chains = 1L,
    n.threads = 1L,
    n.burn = 3L,
    n.samples = 13L,
    n.trees = 7L,
    verbose = FALSE
  )

  # the formula fit names its rows, train and test, the matrix one does not
  expect_equal(bartFit$yhat.train, unname(bartcFit$fit.rsp$yhat.train))
  expect_equal(bartFit$yhat.test, unname(bartcFit$fit.rsp$yhat.test))
})

test_that("bcf fit matches manual call", {
  n <- length(testData$y)
  bcfFit <- bartc(
    y,
    z,
    x,
    data = testData,
    method.rsp = "bcf",
    method.trt = "none",
    verbose = FALSE,
    n.chains = 1L,
    n.threads = 1L,
    n.burn = 3L,
    n.samples = 13L,
    n.trees = 7L,
    seed = 5L
  )
  # both forests are masked out of the treatment column
  df <- with(
    testData,
    data.frame(y = y, z = z, V1 = x[, 1], V2 = x[, 2], V3 = x[, 3])
  )
  data <- dbarts::dbartsData(
    y ~ V1 + V2 + V3 + z,
    data = df,
    subset = seq_len(n),
    keep.data = FALSE
  )
  ## the fit's own seed is the first number that bartc's gives
  set.seed(5L)
  seed <- sample.int(.Machine$integer.max, 1L)
  control <- dbarts::dbartsControl(
    n.chains = 1L,
    n.threads = 1L,
    n.burn = 3L,
    n.samples = 13L,
    verbose = FALSE,
    updateState = FALSE,
    seed = seed
  )
  sampler <- dbarts::dbarts(
    data,
    control = control,
    power = 2.0,
    base = 0.95,
    forests = list(
      forest(
        vars = c("V1", "V2", "V3"),
        n.trees = 7L,
        amplitude = student(1),
        sd = 2 * sd(data@y)
      ),
      forest(
        vars = c("V1", "V2", "V3"),
        n.trees = 50L,
        base = 0.25,
        power = 3,
        basis = factor(df$z, levels = c(0, 1))
      )
    )
  )
  sampler$sampleTreesFromPrior(updateState = FALSE)
  burn <- sampler$run(0L, 3L, updateState = FALSE)
  samples <- sampler$run(0L, 13L, updateState = FALSE)

  ## equal and not identical, since sums can round differently where the
  ## columns lie elsewhere in memory
  expect_equal(bcfFit$fit.rsp$forests$mu, t(samples$forestFits[, 1L, ]))
  expect_equal(bcfFit$fit.rsp$forests$tau, t(samples$forestFits[, 2L, ]))
  expect_equal(bcfFit$mu.hat.obs, t(samples$train))
  expect_equal(bcfFit$fit.rsp$sigma, matrix(samples$sigma, nrow = 1L))
  expect_equal(bcfFit$fit.rsp$first.sigma, matrix(burn$sigma, nrow = 1L))
  expect_equal(bcfFit$name.trt, "z")
  expect_equal(as.vector(bcfFit$trt), testData$z)
  expect_equal(bcfFit$missingRows, rep_len(FALSE, n))
})

test_that("a bcf fit defaults n.chains to 10 and refuses what bcf cannot express", {
  fitBCF <- function(...) {
    bartc(
      y,
      z,
      x,
      data = testData,
      method.rsp = "bcf",
      method.trt = "none",
      verbose = FALSE,
      n.threads = 1L,
      n.burn = 2L,
      n.samples = 3L,
      n.trees = 3L,
      ...
    )
  }
  expect_equal(
    dim(fitBCF()$mu.hat.obs),
    c(10L, 3L, length(testData$y))
  )
  expect_error(
    fitBCF(crossvalidate = TRUE),
    "crossvalidate is not supported for response method 'bcf'"
  )
  expect_error(fitBCF(parametric = x[, 1L]), "does not support 'parametric'")
  expect_error(
    fitBCF(estimand = "bogus"),
    "estimand must be in 'ate', 'att', 'atc'"
  )
})

test_that("p.weight fits", {
  set.seed(22)
  testData$w <- 1 + rpois(length(testData$y), 0.5)

  testCall <- quote(bartc(
    y,
    z,
    x,
    data = testData,
    method.trt = "glm",
    method.rsp = "p.weight",
    n.chains = 1L,
    n.threads = 1L,
    n.samples = 13L,
    n.burn = 3L,
    n.trees = 7L,
    verbose = FALSE
  ))

  expect_is(eval(testCall), "bartcFit")

  testCall$method.trt <- "bart"
  expect_is(eval(testCall), "bartcFit")

  testCall$method.trt <- "glm"
  testCall$weights <- quote(w)
  expect_is(eval(testCall), "bartcFit")

  ## As of dbarts 1.0-0 a weighted probit BART has no tractable latent form and
  ## is refused, so a BART propensity model is fit unweighted and says so once;
  ## the weights still enter the treatment-effect estimators.
  testCall$method.trt <- "bart"
  expect_message(
    expect_is(eval(testCall), "bartcFit"),
    "propensity score model is fit unweighted"
  )

  ## multiple chains
  testCall$n.chains <- 4L
  testCall$method.trt <- "glm"
  testCall$weights <- NULL

  expect_is(eval(testCall), "bartcFit")

  testCall$method.trt <- "bart"
  expect_is(eval(testCall), "bartcFit")

  testCall$method.trt <- "glm"
  testCall$weights <- quote(w)
  expect_is(eval(testCall), "bartcFit")

  testCall$method.trt <- "bart"
  expect_message(
    expect_is(eval(testCall), "bartcFit"),
    "propensity score model is fit unweighted"
  )
})

test_that("a matrix of given scores has the rows of the data and a column for each draw", {
  fitGiven <- function(scores, method.rsp, n.chains) {
    suppressWarnings(bartc(
      y,
      z,
      x,
      data = testData,
      method.trt = scores,
      method.rsp = method.rsp,
      n.chains = n.chains,
      n.threads = 1L,
      n.samples = 4L,
      n.burn = 3L,
      n.trees = 7L,
      seed = 2L,
      verbose = FALSE
    ))
  }
  p.score <- as.vector(testData$p.score)
  for (method.rsp in c("p.weight", "tmle")) {
    for (n.chains in 1:2) {
      n.draws <- 4L * n.chains
      repeated <- matrix(p.score, length(p.score), n.draws)
      fit <- fitGiven(repeated, method.rsp, n.chains)
      one <- fitGiven(p.score, method.rsp, n.chains)
      expect_equal(fit$est, one$est)
      expect_equal(suppressWarnings(refit(fit, n.threads = 1L))$est, one$est)
      expect_error(
        fitGiven(repeated[, -1L], method.rsp, n.chains),
        paste("have", n.draws - 1L, "draws and the response model has", n.draws)
      )
    }
  }
})

test_that("p.weight and tmle take the draws of two fits of which one has its chains combined", {
  fitCombined <- function(method.rsp, ...) {
    suppressWarnings(bartc(
      y,
      z,
      x,
      data = testData,
      method.rsp = method.rsp,
      n.chains = 2L,
      n.threads = 1L,
      n.samples = 4L,
      n.burn = 3L,
      n.trees = 7L,
      seed = 2L,
      verbose = FALSE,
      ...
    ))
  }
  combined <- list(combineChains = TRUE)
  for (method.rsp in c("p.weight", "tmle")) {
    neither <- fitCombined(method.rsp)
    both <- fitCombined(method.rsp, combineChains = TRUE)
    trt <- fitCombined(method.rsp, args.trt = combined)
    rsp <- fitCombined(method.rsp, args.rsp = combined)
    expect_equal(trt$est, neither$est, label = method.rsp)
    expect_equal(rsp$est, both$est, label = method.rsp)
    expect_equal(
      suppressWarnings(refit(trt, n.threads = 1L))$est,
      trt$est,
      label = method.rsp
    )
    expect_equal(
      suppressWarnings(refit(rsp, n.threads = 1L))$est,
      rsp$est,
      label = method.rsp
    )
  }
})

source(system.file("common", "groupedData.R", package = "bartCause"))

test_that("varying intercept fit matches manual call", {
  skip_if_not_installed("stan4bart")
  df <- with(
    testData,
    data.frame(y = y, z = z, V1 = x[, 1L], V2 = x[, 2L], V3 = x[, 3L], g = g)
  )

  set.seed(22)
  bartcFit <- suppressWarnings(bartc(
    y,
    z,
    x,
    data = testData,
    group.by = g,
    method.trt = "none",
    verbose = FALSE,
    chains = 1L,
    iter = 16L,
    warmup = 8L,
    bart_args = list(n.trees = 7L)
  ))
  expect_true(inherits(bartcFit$fit.rsp, "stan4bartFit"))
  expect_equal(
    bartcFit$fit.rsp$call$formula,
    y ~ bart(V1 + V2 + V3 + z) + (1 | g),
    ignore_attr = TRUE
  )

  set.seed(22)
  s4bFit <- stan4bart::stan4bart(
    y ~ bart(V1 + V2 + V3 + z) + (1 | g),
    df,
    treatment = z,
    chains = 1L,
    iter = 16L,
    warmup = 8L,
    verbose = -1L,
    bart_args = list(n.trees = 7L)
  )

  expect_equal(
    bartcFit$mu.hat.obs,
    aperm(
      dbarts::extract(s4bFit, sample = "train", combine_chains = FALSE),
      c(3L, 2L, 1L)
    )
  )
  expect_equal(
    bartcFit$mu.hat.cf,
    aperm(
      dbarts::extract(s4bFit, sample = "test", combine_chains = FALSE),
      c(3L, 2L, 1L)
    )
  )
})

test_that("bartc rejects a response fit without what it needs", {
  expect_error(
    bartc(y, z, x, data = testData, estimand = "bogus", method.trt = "none"),
    "estimand must be in 'ate', 'att', 'atc'"
  )
  expect_error(
    bartc(y, z, data = testData, method.trt = "none", verbose = FALSE),
    "'confounders' variable must be specified"
  )
  skip_if_not_installed("stan4bart")
  expect_error(
    bartc(
      y,
      z,
      x,
      data = testData,
      group.by = g,
      method.trt = "none",
      verbose = FALSE,
      crossvalidate = TRUE
    ),
    "crossvalidation not yet supported"
  )
})

test_that("a fit with varying intercepts predicts a missing response", {
  skip_if_not_installed("stan4bart", "0.0-14")
  missData <- testData
  missData$y[seq_len(5L)] <- NA
  fit <- suppressWarnings(bartc(
    y,
    z,
    x,
    data = missData,
    group.by = g,
    method.trt = "none",
    verbose = FALSE,
    chains = 1L,
    iter = 16L,
    warmup = 8L,
    bart_args = list(n.trees = 7L)
  ))
  expect_equal(which(fit$missingRows), seq_len(5L))
  expect_equal(
    dim(fit$mu.hat.obs)[length(dim(fit$mu.hat.obs))],
    length(missData$y)
  )
  expect_false(anyNA(fit$mu.hat.obs))
  expect_false(anyNA(fit$mu.hat.cf))
})

test_that("a response fit defaults n.chains to 10", {
  res <- bartc(
    y,
    z,
    x,
    data = testData,
    method.trt = "none",
    verbose = FALSE,
    n.threads = 1L,
    n.burn = 2L,
    n.samples = 3L,
    n.trees = 3L
  )
  expect_equal(dim(res$mu.hat.obs), c(10L, 3L, length(testData$y)))
})

test_that("bartc handles missing response data with a single chain (no combined-chains reshape)", {
  missData <- testData
  missData$y[seq_len(10L)] <- NA

  fit <- bartc(
    y,
    z,
    x,
    data = missData,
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
  expect_equal(fit$n.chains, 1L)
  expect_equal(dim(fit$mu.hat.obs), c(13L, length(missData$y)))
  expect_equal(sum(fit$missingRows), 10L)

  icate <- extract(fit, "icate", combineChains = FALSE)
  expect_false(anyNA(icate))
  expect_equal(dim(icate), c(1L, 13L, length(missData$y)))
})

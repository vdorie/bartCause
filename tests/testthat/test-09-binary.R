context("binary outcomes")

source(system.file("common", "binaryData.R", package = "bartCause"))

set.seed(22)
bartcFit <- bartc(
  y,
  z,
  x,
  data = testData,
  method.rsp = "bart",
  method.trt = "bart",
  verbose = FALSE,
  n.samples = 5L,
  n.burn = 5L,
  n.chains = 1L,
  n.threads = 1L
)

test_that("binary outcome model matches manual", {
  set.seed(22)
  fit.trt <- dbarts::bart(
    z ~ x,
    testData,
    verbose = FALSE,
    n.samples = 5L,
    n.burn = 5L,
    n.chains = 1L,
    n.threads = 1L
  )
  p.score <- apply(pnorm(fit.trt$yhat.train), 2L, mean)
  expect_equal(p.score, fitted(bartcFit, type = "p.score"))

  x.train <- cbind(testData$x, ps = p.score, z = testData$z)
  x.test <- cbind(testData$x, ps = p.score, z = 1)
  x.test <- rbind(x.test, x.test)
  x.test[seq.int(nrow(testData$x) + 1L, nrow(x.test)), "z"] <- 0

  fit.rsp <- dbarts::bart(
    x.train,
    testData$y,
    x.test,
    verbose = FALSE,
    n.samples = 5L,
    n.burn = 5L,
    n.chains = 1L,
    n.threads = 1L
  )
  expect_equal(
    extract(bartcFit, type = "mu.0"),
    pnorm(fit.rsp$yhat.test)[, seq.int(nrow(testData$x) + 1L, nrow(x.test))]
  )
})

test_that("summary works for binary outcomes", {
  expect_is(summary(bartcFit), "bartcFit.summary")
  expect_is(summary(bartcFit, target = "sate"), "bartcFit.summary")
  expect_is(summary(bartcFit, target = "cate"), "bartcFit.summary")
})


test_that("binary outcome runs with tmle", {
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
      method.rsp = "tmle",
      method.trt = "bart",
      verbose = FALSE,
      n.samples = 5L,
      n.burn = 5L,
      n.chains = 1L,
      n.threads = 1L
    ),
    "bartcFit"
  )

  options(warn = oldWarn)
})

test_that("extract and predict draw {0,1} posterior predictive samples for binary outcomes", {
  n.samples <- 7L
  n.chains <- 2L
  set.seed(22)
  fit <- bartc(
    y,
    z,
    x,
    data = testData,
    method.rsp = "bart",
    method.trt = "bart",
    verbose = FALSE,
    n.samples = n.samples,
    n.burn = 3L,
    n.chains = n.chains,
    n.threads = 1L,
    keepTrees = TRUE
  )

  mu.cf <- extract(fit, "mu.cf", combineChains = FALSE)
  y.cf <- extract(fit, "y.cf", combineChains = FALSE)
  expect_equal(dim(y.cf), dim(mu.cf))
  expect_true(all(y.cf %in% c(0, 1)))

  ite <- extract(fit, "ite", combineChains = FALSE)
  expect_true(all(ite %in% c(-1, 0, 1)))

  n.train <- 80L
  x.new <- testData$x[seq.int(n.train + 1L, nrow(testData$x)), ]
  mu <- predict(fit, cbind(x.new, z = 1), type = "mu", combineChains = FALSE)

  set.seed(404)
  y.pred <- predict(fit, cbind(x.new, z = 1), type = "y", combineChains = FALSE)
  set.seed(404)
  manual <- array(rbinom(length(mu), 1L, mu), dim(mu), dimnames = dimnames(mu))
  expect_equal(y.pred, manual)
})

test_that("a binary response other than 0 or 1 is refused, at weight 0 too", {
  set.seed(1)
  n <- 40L
  d <- data.frame(x = rnorm(n), z = rep(c(0, 1), n / 2L))
  d$y <- rep(c(0, 0, 1, 1), n / 4L)
  d$w <- rep(c(0, 1, 1, 1, 1), n / 5L)
  d$y[d$w == 0] <- 999
  fit <- function(...) {
    bartc(
      y,
      z,
      x,
      data = d,
      method.trt = "glm",
      weights.rsp = w,
      n.samples = 5L,
      n.burn = 3L,
      n.chains = 1L,
      n.threads = 1L,
      n.trees = 5L,
      verbose = FALSE,
      ...
    )
  }
  refusal <- "must be 0 or 1 in every row, also where the weight is 0"

  methods <- c(
    "bart",
    "p.weight",
    if (requireNamespace("tmle", quietly = TRUE)) "tmle"
  )
  for (method in methods) {
    expect_error(
      fit(method.rsp = method, args.rsp = list(family = "probit")),
      refusal
    )
  }

  ## with no family named, the fit is binary where the rows of 999 weigh 0 in
  ## the average too
  skip_if_not_installed("tmle")
  for (method in methods) {
    expect_error(fit(method.rsp = method, weights = w), refusal)
  }
})

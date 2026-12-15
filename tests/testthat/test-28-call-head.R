context("bartc called through another name")

source(system.file("common", "linearData.R", package = "bartCause"))

test_that("bartc reads its arguments the same under any name", {
  direct <- function(m) {
    bartc(
      y,
      z,
      x,
      data = testData,
      method.trt = m,
      verbose = FALSE,
      seed = 7,
      n.samples = 6L,
      n.burn = 3L,
      n.trees = 5L,
      n.chains = 1L,
      n.threads = 1L
    )
  }
  ## fn and call name formals of the functions that build the fits' calls, and
  ## f is found only in the calling function
  underFn <- function(fn, m) {
    fn(
      y,
      z,
      x,
      data = testData,
      method.trt = m,
      verbose = FALSE,
      seed = 7,
      n.samples = 6L,
      n.burn = 3L,
      n.trees = 5L,
      n.chains = 1L,
      n.threads = 1L
    )
  }
  underCall <- function(call, m) {
    call(
      y,
      z,
      x,
      data = testData,
      method.trt = m,
      verbose = FALSE,
      seed = 7,
      n.samples = 6L,
      n.burn = 3L,
      n.trees = 5L,
      n.chains = 1L,
      n.threads = 1L
    )
  }
  underF <- function(f, m) {
    f(
      y,
      z,
      x,
      data = testData,
      method.trt = m,
      verbose = FALSE,
      seed = 7,
      n.samples = 6L,
      n.burn = 3L,
      n.trees = 5L,
      n.chains = 1L,
      n.threads = 1L
    )
  }
  ## args and replace are names the internals also use
  underArgs <- function(args, m) {
    args(
      y,
      z,
      x,
      data = testData,
      method.trt = m,
      verbose = FALSE,
      seed = 7,
      n.samples = 6L,
      n.burn = 3L,
      n.trees = 5L,
      n.chains = 1L,
      n.threads = 1L
    )
  }
  underReplace <- function(replace, m) {
    replace(
      y,
      z,
      x,
      data = testData,
      method.trt = m,
      verbose = FALSE,
      seed = 7,
      n.samples = 6L,
      n.burn = 3L,
      n.trees = 5L,
      n.chains = 1L,
      n.threads = 1L
    )
  }
  for (m in c("bart", "glm", "none")) {
    expected <- direct(m)
    expect_equal(length(extract(expected, "cate")), 6L, label = m)
    for (fit in list(
      underFn(bartc, m),
      underCall(bartc, m),
      underF(bartc, m),
      underArgs(bartc, m),
      underReplace(bartc, m),
      lapply(m, function(m, f) underF(f, m), f = bartc)[[1L]]
    )) {
      expect_equal(fit$est, expected$est, label = m)
      expect_equal(fit$p.score, expected$p.score, label = m)
    }
  }
})

test_that("the stored call keeps the name bartc was called by", {
  viaName <- bartc
  fit <- viaName(
    y,
    z,
    x,
    data = testData,
    method.trt = "none",
    verbose = FALSE,
    seed = 7,
    n.samples = 6L,
    n.burn = 3L,
    n.trees = 5L,
    n.chains = 1L,
    n.threads = 1L
  )
  expect_identical(fit$call[[1L]], quote(viaName))
})

test_that("every response method reads its arguments under another name", {
  run <- function(fn, m) {
    fn(
      y,
      z,
      x,
      data = testData,
      method.rsp = m,
      method.trt = "glm",
      verbose = FALSE,
      seed = 7,
      n.samples = 6L,
      n.burn = 3L,
      n.trees = 5L,
      n.chains = 1L,
      n.threads = 1L
    )
  }
  for (m in c("bart", "bcf", "p.weight")) {
    expected <- bartc(
      y,
      z,
      x,
      data = testData,
      method.rsp = m,
      method.trt = "glm",
      verbose = FALSE,
      seed = 7,
      n.samples = 6L,
      n.burn = 3L,
      n.trees = 5L,
      n.chains = 1L,
      n.threads = 1L
    )
    expect_equal(run(bartc, m)$est, expected$est, label = m)
  }
})

test_that("group.by and crossvalidate read their arguments under another name", {
  skip_if_not_installed("stan4bart")
  skip_if_not_installed("lme4")
  source(
    system.file("common", "groupedData.R", package = "bartCause"),
    local = TRUE
  )

  grouped <- bartc(
    y,
    z,
    x,
    data = testData,
    method.trt = "none",
    verbose = FALSE,
    seed = 7,
    group.by = g,
    chains = 1L,
    iter = 16L,
    warmup = 8L,
    bart_args = list(n.trees = 5L)
  )
  groupedFn <- function(fn) {
    fn(
      y,
      z,
      x,
      data = testData,
      method.trt = "none",
      verbose = FALSE,
      seed = 7,
      group.by = g,
      chains = 1L,
      iter = 16L,
      warmup = 8L,
      bart_args = list(n.trees = 5L)
    )
  }
  expect_equal(
    length(extract(groupedFn(bartc), "cate")),
    length(extract(grouped, "cate"))
  )
  expect_equal(groupedFn(bartc)$est, grouped$est)

  cv <- bartc(
    y,
    z,
    x,
    data = testData,
    method.trt = "none",
    verbose = FALSE,
    seed = 7,
    crossvalidate = TRUE,
    n.samples = 6L,
    n.burn = 3L,
    n.trees = 5L,
    n.chains = 1L,
    n.threads = 1L
  )
  cvFn <- function(fn) {
    fn(
      y,
      z,
      x,
      data = testData,
      method.trt = "none",
      verbose = FALSE,
      seed = 7,
      crossvalidate = TRUE,
      n.samples = 6L,
      n.burn = 3L,
      n.trees = 5L,
      n.chains = 1L,
      n.threads = 1L
    )
  }
  expect_equal(length(extract(cvFn(bartc), "cate")), 6L)
  expect_equal(cvFn(bartc)$est, cv$est)
})

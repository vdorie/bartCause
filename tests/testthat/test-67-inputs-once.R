context("one statement of an estimate's inputs and of the threads")

set.seed(67)
n <- 60L
inputData <- data.frame(x = rnorm(n), w = rexp(n))
inputData$z <- rbinom(n, 1L, plogis(0.4 * inputData$x))
inputData$y <- inputData$x + inputData$z + rnorm(n)
inputData$g <- rep(c("a", "b"), length.out = n)

inputFit <- function(method.rsp, ...) {
  suppressWarnings(bartc(
    y,
    z,
    x, # nolint: object_usage_linter. a column of 'data'
    data = inputData,
    method.rsp = method.rsp,
    method.trt = "glm",
    verbose = FALSE,
    n.samples = 5L,
    n.burn = 5L,
    n.trees = 5L,
    n.chains = 2L,
    seed = 2L,
    ...
  ))
}

## args.rsp = list(group.effects = ) is the one argument that the fit read
## from a place that refit() did not
test_that("refit() works an estimate out from the inputs that bartc() did", {
  fit <- inputFit(
    "p.weight",
    weights = w,
    group.by = g,
    use.ranef = FALSE,
    args.rsp = list(group.effects = TRUE)
  )
  expect_identical(names(fit$est), c("a", "b"))
  expect_identical(refit(fit)$est, fit$est)
  fit <- inputFit(
    "p.weight",
    group.by = g,
    use.ranef = FALSE,
    group.effects = 1
  )
  expect_identical(names(fit$est), c("a", "b"))
})

test_that("the default number of threads is dbarts', and one where cores are unknown", {
  limit <- Sys.getenv("_R_CHECK_LIMIT_CORES_", unset = NA)
  on.exit(
    if (is.na(limit)) {
      Sys.unsetenv("_R_CHECK_LIMIT_CORES_")
    } else {
      Sys.setenv("_R_CHECK_LIMIT_CORES_" = limit)
    }
  )
  cores <- 64L
  local_mocked_bindings(
    guessNumCores = function() cores,
    .package = "dbarts"
  )
  Sys.setenv("_R_CHECK_LIMIT_CORES_" = "true")
  expect_identical(defaultThreads(), 2L)
  expect_identical(defaultThreads(1L), 1L)
  cores <- NA_integer_
  expect_identical(defaultThreads(), 1L)
})

## a cluster is started only for more than one thread
test_that("refit() of a tmle fit takes the threads that the fit was given", {
  local_mocked_bindings(
    guessNumCores = function() 2L,
    .package = "dbarts"
  )
  local_mocked_bindings(makeCluster = function(...) stop("cluster started"))
  fit <- inputFit("tmle", n.threads = 1L)
  expect_identical(refit(fit)$est, fit$est)
  expect_error(refit(fit, n.threads = 2L), "cluster started")
  ## a fit saved by an earlier version has no count of its own
  fit$n.threads <- NULL
  expect_error(refit(fit), "cluster started")
})

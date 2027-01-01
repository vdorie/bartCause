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
    x,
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
})

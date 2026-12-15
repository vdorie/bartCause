context("a confounder missing in the rows whose response is missing")

set.seed(42)
mcN <- 60L
mcData <- data.frame(x = rnorm(mcN), x2 = rnorm(mcN))
mcData$z <- rbinom(mcN, 1L, plogis(mcData$x))
mcData$y <- mcData$x + mcData$z * (1 + 0.5 * mcData$x) + rnorm(mcN)
mcMissing <- c(3L, 14L, 41L)
mcData$y[mcMissing] <- NA

mcFit <- function(data, ...) {
  bartCause::bartc(
    y,
    z,
    x + x2,
    data = data,
    method.trt = "none",
    p.scoreAsCovariate = FALSE,
    verbose = FALSE,
    seed = 5L,
    n.samples = 10L,
    n.burn = 6L,
    n.trees = 8L,
    n.chains = 2L,
    n.threads = 1L,
    ...
  )
}

test_that("a confounder missing in every missing-response row and in some other rows fits", {
  data <- mcData
  data$x[c(mcMissing, 9L, 27L)] <- NA
  fit <- mcFit(data)
  expect_equal(which(fit$missingRows), mcMissing)
  expect_equal(dim(fit$mu.hat.cf)[3L], mcN)
  expect_false(anyNA(fit$mu.hat.cf[,, -mcMissing]))
  ## the rows' own counterfactuals are predicted at their predictors, NA routed
  ## down the learned path
  expect_false(anyNA(fit$mu.hat.cf))
  expect_false(anyNA(fit$mu.hat.obs))
  ## and under another estimand
  expect_s3_class(mcFit(data, estimand = "att"), "bartcFit")
})

test_that("a confounder missing only where the response is missing is refused in bartc's words", {
  data <- mcData
  data$x[mcMissing] <- NA
  expect_error(
    mcFit(data),
    "the confounder 'x' is missing in rows whose responses are missing and observed in every row with a response"
  )
  data$x2[mcMissing] <- NA
  expect_error(mcFit(data), "the confounders 'x', 'x2' are missing")
})

test_that("the data's row names reach the draws with and without missing responses", {
  data <- mcData
  rownames(data) <- paste0("r", seq_len(mcN))
  for (missing in c(FALSE, TRUE)) {
    d <- data
    if (!missing) {
      d$y[mcMissing] <- 0
    }
    fit <- mcFit(d)
    expect_equal(names(fit$sd.cf), rownames(data))
    expect_equal(colnames(extract(fit, "ite")), rownames(data))
  }
})

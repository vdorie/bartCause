context("a missing value in a numeric subset")

set.seed(36)
nsN <- 80L
nsData <- data.frame(x1 = rnorm(nsN), x2 = rnorm(nsN), x3 = rnorm(nsN))
nsData$z <- rbinom(nsN, 1L, pnorm(0.4 * nsData$x1))
nsData$y <- nsData$x2 + nsData$z + rnorm(nsN, 0, 0.5)

nsFit <- function(subset, ..., data = TRUE) {
  args <- list(...)
  base <- list(
    verbose = FALSE,
    seed = 5L,
    n.samples = 15L,
    n.burn = 15L,
    n.trees = 10L,
    n.chains = 1L,
    n.threads = 1L,
    subset = subset
  )
  call <- if (data) {
    c(
      list(
        quote(bartCause::bartc),
        quote(y),
        quote(z),
        quote(x1 + x2),
        data = quote(nsData)
      ),
      base,
      args
    )
  } else {
    c(
      list(
        quote(bartCause::bartc),
        quote(nsData$y),
        quote(nsData$z),
        quote(cbind(nsData$x1, nsData$x2))
      ),
      base,
      args
    )
  }
  eval(as.call(call))
}
nsSumm <- function(fit) {
  list(est = as.vector(extract(fit, "cate")), trt = fit$trt)
}

test_that("a missing value in a numeric subset drops its row on every route, as lm's does", {
  expect_equal(nobs(lm(y ~ x1, nsData, subset = c(1:5, NA, 7:20))), 19L)
  withNA <- c(1:5, NA, 7:20)
  without <- c(1:5, 7:20)
  for (method.trt in c("none", "glm", "bart")) {
    for (data in c(TRUE, FALSE)) {
      fit <- nsFit(withNA, method.trt = method.trt, data = data)
      expect_equal(length(fit$trt), 19L)
      expect_equal(
        nsSumm(fit),
        nsSumm(nsFit(without, method.trt = method.trt, data = data))
      )
    }
  }
  ## given scores, for the rows kept or for every row
  expect_equal(
    nsSumm(nsFit(withNA, method.trt = rep(0.5, 19L))),
    nsSumm(nsFit(without, method.trt = rep(0.5, 19L)))
  )
  expect_equal(
    nsSumm(nsFit(withNA, method.trt = rep(0.5, nsN))),
    nsSumm(nsFit(without, method.trt = rep(0.5, nsN)))
  )
  expect_equal(
    length(nsFit(withNA, method.trt = "glm", method.rsp = "bcf")$trt),
    19L
  )
})

test_that("a missing value mixed with negative positions in a subset is refused as R refuses it", {
  expect_error(
    nsFit(c(-1L, NA), method.trt = "none"),
    "only 0's may be mixed with negative subscripts"
  )
})

test_that("given scores and a subset reach a fit with a parametric part written as vectors", {
  skip_if_not_installed("stan4bart")
  sub <- 1:40
  ps <- plogis(nsData$x1)[sub]
  fit <- bartc(
    nsData$y,
    nsData$z,
    cbind(nsData$x1, nsData$x2),
    parametric = cbind(p = nsData$x3),
    subset = sub,
    method.trt = ps,
    verbose = FALSE,
    seed = 5L,
    n.samples = 15L,
    n.burn = 15L,
    n.trees = 10L,
    n.chains = 1L,
    n.threads = 1L
  )
  expect_equal(length(fit$trt), 40L)
  expect_equal(fit$p.score, ps)
})

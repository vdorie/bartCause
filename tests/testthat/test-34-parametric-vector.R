context("parametric given as a bare vector")

## a bare vector is one unnamed column, V1, and fits as a one-column matrix does

mkVec <- function(n = 60L) {
  set.seed(41)
  x <- rnorm(n)
  x2 <- rnorm(n)
  z <- rbinom(n, 1L, pnorm(0.4 * x))
  list(
    x = x,
    x2 = x2,
    z = z,
    y = x + z + 0.5 * x2 + rnorm(n),
    yb = rbinom(n, 1L, pnorm(0.3 * x + 0.5 * z + 0.3 * x2))
  )
}

test_that("a bare vector fits as the one-column matrix does, for each response and chain count", {
  skip_if_not_installed("stan4bart")
  d <- mkVec()
  x2 <- d$x2
  xm <- cbind(x = d$x)
  x <- d$x
  z <- d$z
  small <- list(
    n.samples = 12L,
    n.burn = 8L,
    n.trees = 8L,
    n.threads = 1L,
    verbose = FALSE,
    seed = 3L
  )
  fit <- function(...) eval(as.call(c(list(quote(bartc)), list(...), small)))
  for (resp in c("y", "yb")) {
    y <- d[[resp]]
    for (chains in 1:2) {
      info <- paste(resp, chains, "chains")
      vec <- fit(
        quote(y),
        quote(z),
        quote(xm),
        parametric = quote(x2),
        n.chains = chains
      )
      mat <- fit(
        quote(y),
        quote(z),
        quote(xm),
        parametric = quote(matrix(x2, ncol = 1L)),
        n.chains = chains
      )
      expect_equal(extract(vec, "cate"), extract(mat, "cate"), info = info)
      expect_equal(
        vec$fit.rsp$call$formula,
        mat$fit.rsp$call$formula,
        info = info
      )
      expect_equal(
        vec$fit.trt$call$formula,
        mat$fit.trt$call$formula,
        info = info
      )
      expect_equal(
        vec$fit.rsp$call$formula,
        quote(y ~ z + ps + V1 + bart(x + z + ps)),
        info = info
      )

      ## a bare confounder with it, and the vector found in data
      bare <- fit(
        quote(y),
        quote(z),
        quote(x),
        parametric = quote(x2),
        n.chains = chains
      )
      expect_equal(
        length(extract(bare, "cate")),
        length(extract(vec, "cate")),
        info = info
      )
      df <- data.frame(y = y, z = z, x = x, x2 = x2)
      inData <- fit(
        quote(y),
        quote(z),
        quote(x),
        parametric = quote(x2),
        data = quote(df),
        n.chains = chains
      )
      expect_equal(extract(inData, "cate"), extract(vec, "cate"), info = info)
    }
  }
})

test_that("a vector given through a wrapper fits, is stored as written with data, and updates", {
  skip_if_not_installed("stan4bart")
  d <- mkVec()
  dat <- data.frame(y = d$y, z = d$z, x = d$x, x2 = d$x2)
  wrap <- function(...) {
    bartc(
      ...,
      verbose = FALSE,
      seed = 3L,
      n.samples = 12L,
      n.burn = 8L,
      n.trees = 8L,
      n.chains = 1L,
      n.threads = 1L
    )
  }
  direct <- function(...) {
    bartc(
      ...,
      verbose = FALSE,
      seed = 3L,
      n.samples = 12L,
      n.burn = 8L,
      n.trees = 8L,
      n.chains = 1L,
      n.threads = 1L
    )
  }

  fit <- wrap(y, z, x, parametric = x2, data = dat)
  ref <- direct(y, z, x, parametric = x2, data = dat)
  expect_equal(getCall(fit)$parametric, quote(x2))
  expect_equal(extract(fit, "cate"), extract(ref, "cate"))
  expect_equal(
    extract(update(fit, n.samples = 16L), "cate"),
    extract(update(ref, n.samples = 16L), "cate")
  )

  ## without data the arguments are read as they are in a direct call
  xm <- cbind(x = d$x)
  inFn <- function(y, z, xm, pv, f) f(y, z, xm, parametric = pv)
  expect_equal(
    extract(inFn(d$y, d$z, xm, d$x2, wrap), "cate"),
    extract(inFn(d$y, d$z, xm, d$x2, direct), "cate")
  )
})

test_that("columns that share a name are each a predictor of both models", {
  d <- mkVec()
  y <- d$y
  z <- d$z
  same <- cbind(a = d$x, a = d$x2)
  distinct <- cbind(a = d$x, b = d$x2)
  fitTo <- function(x, ...) {
    bartc(
      y,
      z,
      x,
      n.samples = 12L,
      n.burn = 8L,
      n.trees = 8L,
      n.chains = 1L,
      n.threads = 1L,
      seed = 3L,
      verbose = FALSE,
      ...
    )
  }
  for (method.rsp in c("bart", "bcf")) {
    for (method.trt in c("bart", "glm")) {
      label <- paste(method.rsp, method.trt)
      fit <- fitTo(same, method.rsp = method.rsp, method.trt = method.trt)
      ref <- fitTo(distinct, method.rsp = method.rsp, method.trt = method.trt)
      expect_equal(unname(fit$p.score), unname(ref$p.score), label = label)
      expect_equal(extract(fit, "cate"), extract(ref, "cate"), label = label)
    }
  }
  fit <- fitTo(same, keepTrees = TRUE)
  expect_equal(colnames(fit$data.rsp@x), c("z", "a", "a.1", "ps"))
  ref <- fitTo(distinct, keepTrees = TRUE)
  expect_equal(
    predict(fit, same, type = "mu.1"),
    predict(ref, distinct, type = "mu.1")
  )

  skip_if_not_installed("stan4bart")
  g <- rep_len(1:5, length(y))
  fit <- suppressWarnings(fitTo(same, group.by = g))
  ref <- suppressWarnings(fitTo(distinct, group.by = g))
  expect_equal(fit$p.score, ref$p.score)
  expect_equal(extract(fit, "cate"), extract(ref, "cate"))
})

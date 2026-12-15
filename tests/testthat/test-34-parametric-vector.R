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

test_that("the literal builders name a bare vector, as an unnamed matrix, V1", {
  d <- mkVec()
  x2 <- d$x2
  xm <- cbind(x = d$x)
  trt <- bartCause:::getTreatmentLiteralCall(
    stats::glm,
    d$z,
    xm,
    parametric = x2,
    use.lmer = TRUE
  )
  expect_equal(trt$call, str2lang("stats::glm(z ~ V1 + x, data = df)"))
  expect_equal(colnames(trt$df), c("z", "x", "V1"))
  rsp <- bartCause:::getResponseLiteralCall(
    stats::lm,
    d$y,
    d$z,
    xm,
    parametric = x2
  )
  expect_equal(
    rsp$call,
    str2lang("stats::lm(y ~ z + V1 + bart(x + z), data = df)")
  )

  ## the same column from a one-column matrix
  ref <- bartCause:::getResponseLiteralCall(
    stats::lm,
    d$y,
    d$z,
    xm,
    parametric = matrix(x2, ncol = 1L)
  )
  expect_equal(rsp$call, ref$call)
  expect_equal(rsp$df, ref$df)

  ## an expression that is not a name, and an unnamed matrix, take V1
  rsp <- bartCause:::getResponseLiteralCall(
    stats::lm,
    d$y,
    d$z,
    xm,
    parametric = x2 + 1
  )
  expect_equal(
    rsp$call,
    str2lang("stats::lm(y ~ z + V1 + bart(x + z), data = df)")
  )
  rsp <- bartCause:::getResponseLiteralCall(
    stats::lm,
    d$y,
    d$z,
    xm,
    parametric = matrix(x2, ncol = 1L)
  )
  expect_equal(
    rsp$call,
    str2lang("stats::lm(y ~ z + V1 + bart(x + z), data = df)")
  )

  ## a bare vector of confounders alongside a parametric one
  rsp <- bartCause:::getResponseLiteralCall(
    stats::lm,
    d$y,
    d$z,
    d$x,
    parametric = x2
  )
  expect_equal(
    rsp$call,
    str2lang("stats::lm(y ~ z + V1 + bart(V1_bart + z), data = df)")
  )
})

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

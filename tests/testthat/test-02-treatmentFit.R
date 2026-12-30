context("bartc treatment fits")

source(system.file("common", "groupedData.R", package = "bartCause"))

## bartc on the grouped data, with a small BART response fit
fitTreatment <- function(...) {
  sizes <- alist(
    n.chains = 1L,
    n.threads = 1L,
    n.burn = 3L,
    n.samples = 13L,
    n.trees = 7L
  )
  given <- as.list(substitute(list(...)))[-1L]
  sizes <- sizes[setdiff(names(sizes), names(given))]
  call <- quote(bartc(y, z, x, data = testData, verbose = FALSE))
  eval(as.call(c(as.list(call), given, sizes)))
}

test_that("glm fit matches manual call", {
  res <- fitTreatment(method.trt = "glm")
  expect_equal(
    res$p.score,
    fitted(stats::glm(z ~ x, testData, family = stats::binomial))
  )
})

test_that("glm with fixef fit matches manual call", {
  res <- fitTreatment(method.trt = "glm", group.by = g, use.ranef = FALSE)
  expect_equal(
    res$p.score,
    fitted(stats::glm(z ~ x + factor(g), testData, family = stats::binomial))
  )
})

test_that("glmer fit matches manual call", {
  skip_if_not_installed("lme4")
  skip_if_not_installed("stan4bart")
  res <- suppressWarnings(fitTreatment(method.trt = "glm", group.by = g))
  expect_equal(
    res$p.score,
    fitted(lme4::glmer(z ~ x + (1 | g), testData, family = stats::binomial))
  )
})

test_that("glm fit passes arguments to glm", {
  res <- fitTreatment(
    method.trt = "glm",
    args.trt = list(start = c(0, 0, 0, 0))
  )
  expect_equal(
    res$p.score,
    fitted(stats::glm(
      z ~ x,
      testData,
      family = stats::binomial,
      start = c(0, 0, 0, 0)
    ))
  )
})

test_that("bart fit matches manual call", {
  set.seed(22)
  res <- fitTreatment(method.trt = "bart")
  set.seed(22)
  expect_equal(
    res$p.score,
    apply(
      pnorm(
        dbarts::bart(
          z ~ x,
          testData,
          n.chains = 1L,
          n.threads = 1L,
          n.burn = 3L,
          n.samples = 13L,
          n.trees = 7L,
          verbose = FALSE
        )$yhat.train
      ),
      2L,
      mean
    )
  )
})

test_that("bart fit with fixef matches manual call", {
  set.seed(22)
  res <- fitTreatment(method.trt = "bart", group.by = g, use.ranef = FALSE)
  set.seed(22)
  expect_equal(
    res$p.score,
    apply(
      pnorm(
        dbarts::bart(
          z ~ x + factor(g),
          testData,
          n.chains = 1L,
          n.threads = 1L,
          n.burn = 3L,
          n.samples = 13L,
          n.trees = 7L,
          verbose = FALSE
        )$yhat.train
      ),
      2L,
      mean
    )
  )
})

test_that("varying intercept fit matches manual call", {
  skip_if_not_installed("stan4bart")
  df <- with(
    testData,
    data.frame(z = z, V1 = x[, 1L], V2 = x[, 2L], V3 = x[, 3L], g = g)
  )

  set.seed(22)
  res <- suppressWarnings(bartc(
    y,
    z,
    x,
    data = testData,
    chains = 1L,
    iter = 16L,
    warmup = 8L,
    bart_args = list(n.trees = 7L),
    group.by = g,
    verbose = FALSE
  ))
  expect_true(inherits(res$fit.trt, "stan4bartFit"))
  expect_equal(
    res$fit.trt$call$formula,
    str2lang("z ~ bart(V1 + V2 + V3) + (1 | g)")
  )

  set.seed(22)
  s4bFit <- stan4bart::stan4bart(
    z ~ bart(V1 + V2 + V3) + (1 | g),
    df,
    chains = 1L,
    iter = 16L,
    warmup = 8L,
    verbose = -1L,
    bart_args = list(n.trees = 7L)
  )
  expect_equal(
    res$p.score,
    apply(dbarts::extract(s4bFit, combine_chains = FALSE), 1L, mean)
  )
})

test_that("bart fit adds extra defaults", {
  set.seed(22)
  res <- bartc(
    y,
    z,
    x,
    data = testData,
    n.threads = 1L,
    n.burn = 3L,
    n.samples = 13L,
    n.trees = 7L,
    keepTrees = TRUE,
    verbose = FALSE
  )
  expect_equal(dim(res$samples.p.score), c(10L, 13L, nrow(testData$x)))
  expect_true(!is.null(res$fit.trt$fit))
  expect_true(res$fit.trt$fit$control@keepTrees)
})

## the treatment is checked once, in bartc(), before any route splits; the
## propensity fits trust their caller
test_that("bartc refuses a non-binary treatment on every route, as a column and as an expression", {
  small <- list(
    n.chains = 1L,
    n.threads = 1L,
    n.burn = 3L,
    n.samples = 13L,
    n.trees = 7L,
    verbose = FALSE
  )
  message <- "treatment must be binary and not missing"
  nonBinary <- testData
  nonBinary$z <- testData$z + 1
  scores <- rep_len(0.5, length(testData$z))
  for (method.trt in list("glm", "bart", "none", scores)) {
    label <- if (is.character(method.trt)) method.trt else "given"
    expect_error(
      do.call(
        bartCause::bartc,
        c(
          list(
            quote(y),
            quote(z),
            quote(x),
            data = nonBinary,
            method.trt = method.trt
          ),
          small
        )
      ),
      message,
      label = label
    )
    expect_error(
      do.call(
        bartCause::bartc,
        c(
          list(
            quote(y),
            quote(z + 1),
            quote(x),
            data = testData,
            method.trt = method.trt
          ),
          small
        )
      ),
      message,
      label = label
    )
  }
  ## a data.frame, with the variables in the caller's frame as well
  data <- data.frame(z = testData$z + 1, y = testData$y, x = testData$x)
  for (method.trt in c("glm", "bart")) {
    expect_error(
      do.call(
        bartCause::bartc,
        c(
          list(
            quote(y),
            quote(z),
            quote(x.1 + x.2 + x.3),
            data = data,
            method.trt = method.trt
          ),
          small
        )
      ),
      message,
      label = method.trt
    )
  }
})

test_that("glm and bart treatment fits require confounders", {
  for (method.trt in c("glm", "bart")) {
    expect_error(
      bartc(y, z, data = testData, method.trt = method.trt, verbose = FALSE),
      "'confounders' variable must be specified"
    )
  }
})

test_that("glm fit works with '.' as confounders and a data.frame", {
  df <- with(testData, data.frame(y = y, z = z, x = x))
  res <- bartc(
    y,
    z,
    .,
    data = df,
    method.trt = "glm",
    n.samples = 2L,
    n.burn = 1L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE
  )
  manual <- fitted(stats::glm(
    z ~ x.1 + x.2 + x.3,
    df,
    family = stats::binomial
  ))
  expect_equal(unname(res$p.score), unname(manual))
})

test_that("a varying intercept rejects crossvalidate", {
  skip_if_not_installed("stan4bart")
  expect_error(
    fitTreatment(method.trt = "bart", group.by = g, crossvalidate = TRUE),
    "crossvalidation not yet supported"
  )
})

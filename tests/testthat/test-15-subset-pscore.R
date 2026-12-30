context("subset propensity score alignment")

## data = <data.frame>, subset = <...>, and scores for the rows of subset alone,
## which go to those rows of the data.

test_that("a p.score-producing method.trt aligns to subset when lengths divide (bug1, silent)", {
  n <- 120L
  set.seed(101)
  df <- data.frame(
    x1 = rnorm(n),
    x2 = rnorm(n),
    z = rbinom(n, 1, 0.5),
    y = rnorm(n)
  )
  sub <- seq(2L, n, by = 2L) # 60 rows, divides n
  scores <- seq(0.01, 0.60, by = 0.01) # subset-length, distinguishable from any recycling

  fit <- bartc(
    y,
    z,
    x1 + x2,
    data = df,
    subset = sub,
    method.trt = scores,
    method.rsp = "bart",
    verbose = FALSE,
    n.burn = 3L,
    n.samples = 5L,
    n.trees = 5L,
    n.chains = 1L,
    n.threads = 1L
  )

  ## the response design must train on the scores at the subset rows, not a
  ## recycled-then-subset column, and must agree with what the fit reports
  expect_equal(as.numeric(fit$data.rsp@x[, "ps"]), scores)
  expect_equal(as.numeric(fit$data.rsp@x[, "ps"]), fit$p.score)
})

test_that("a p.score-producing method.trt no longer errors when subset length doesn't divide nrow (bug1, loud)", {
  n <- 100L
  set.seed(102)
  df <- data.frame(
    x1 = rnorm(n),
    x2 = rnorm(n),
    z = rbinom(n, 1, 0.5),
    y = rnorm(n)
  )
  sub <- seq_len(73L) # does not divide n = 100

  set.seed(103)
  fit <- bartc(
    y,
    z,
    x1 + x2,
    data = df,
    subset = sub,
    method.trt = "bart",
    method.rsp = "bart",
    verbose = FALSE,
    n.burn = 3L,
    n.samples = 5L,
    n.trees = 5L,
    n.chains = 1L,
    n.threads = 1L
  )
  expect_is(fit, "bartcFit")
  expect_equal(length(fit$trt), 73L)
  expect_equal(as.numeric(fit$data.rsp@x[, "ps"]), unname(fit$p.score))

  set.seed(103)
  fit <- bartc(
    y,
    z,
    x1 + x2,
    data = df,
    subset = sub,
    method.trt = "bart",
    method.rsp = "bcf",
    verbose = FALSE,
    n.burn = 3L,
    n.samples = 5L,
    n.trees = 5L,
    n.chains = 1L,
    n.threads = 1L
  )
  expect_is(fit, "bartcFit")
  expect_equal(length(fit$trt), 73L)
})

test_that("p.score = <vector> gives a message naming p.scoreAsCovariate, not a length error (bug2)", {
  df <- data.frame(x1 = rnorm(10), z = rbinom(10, 1, 0.5), y = rnorm(10))
  expect_error(
    bartc(
      y,
      z,
      x1,
      data = df,
      p.score = runif(10),
      method.trt = "none",
      verbose = FALSE
    ),
    "p.scoreAsCovariate must be a single TRUE or FALSE; to supply propensity scores directly, use method.trt = <vector>",
    fixed = TRUE
  )
})

test_that("a logical subset and an expression subset fit with missing responses, as the rows do given as the data", {
  set.seed(15)
  n <- 80L
  frame <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
  frame$z <- rbinom(n, 1, pnorm(0.5 * frame$x1))
  frame$y <- frame$x1 + frame$z + rnorm(n)
  frame$y[c(2L, 5L, 9L)] <- NA
  keep <- frame$x1 > 0
  ## rows kept hold a missing response, and so does one dropped
  missingKept <- which(keep & is.na(frame$y))
  stopifnot(length(missingKept) > 0L, any(!keep & is.na(frame$y)))

  fitWith <- function(method.trt, data = frame, subset) {
    call <- bquote(bartc(
      y,
      z,
      x1 + x2,
      data = data,
      method.trt = .(method.trt),
      method.rsp = "bart",
      n.samples = 8L,
      n.burn = 5L,
      n.trees = 5L,
      n.chains = 1L,
      n.threads = 1L,
      verbose = FALSE,
      seed = 15L
    ))
    if (!missing(subset)) {
      call$subset <- subset
    }
    eval(call)
  }

  for (method.trt in c("bart", "none")) {
    rows <- fitWith(method.trt, frame[keep, ])
    for (subset in list(
      quote(keep),
      quote(x1 > 0),
      quote(which(keep)),
      quote(-which(!keep))
    )) {
      label <- paste(method.trt, deparse(subset))
      fit <- fitWith(method.trt, subset = subset)
      ## the complete rows are fit, and the missing ones are among those modeled
      expect_equal(
        nrow(fit$data.rsp@x),
        sum(keep) - length(missingKept),
        label = label
      )
      expect_equal(length(fit$trt), sum(keep), label = label)
      expect_equal(length(fit$missingRows), sum(keep), label = label)
      expect_equal(sum(fit$missingRows), length(missingKept), label = label)
      expect_equal(fit$mu.hat.obs, rows$mu.hat.obs, label = label)
      expect_equal(fit$mu.hat.cf, rows$mu.hat.cf, label = label)
    }
  }

  ## nothing is missing among the rows kept
  clean <- which(keep & !is.na(frame$y))
  fit <- fitWith("none", subset = quote(x1 > 0 & !is.na(y)))
  expect_equal(sum(fit$missingRows), 0L)
  expect_equal(length(fit$missingRows), length(clean))
})

test_that("a response with missing values leaves the caller's data as they were", {
  ## the rows with a missing response are found by writing into a copy of the data
  set.seed(15)
  n <- 40L
  frame <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
  frame$z <- rbinom(n, 1, pnorm(0.5 * frame$x1))
  frame$y <- frame$x1 + frame$z + rnorm(n)
  frame$y[c(2L, 5L, 9L)] <- NA
  yBefore <- frame$y

  bartc(
    y,
    z,
    x1 + x2,
    data = frame,
    method.trt = "none",
    n.samples = 8L,
    n.burn = 5L,
    n.trees = 5L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE
  )
  expect_identical(frame$y, yBefore)

  expect_warning(
    bartc(
      y,
      z,
      x1 + x2,
      data = frame,
      p.scoreAsCovariate = FALSE,
      n.samples = 8L,
      n.burn = 5L,
      n.trees = 5L,
      n.chains = 1L,
      n.threads = 1L,
      verbose = FALSE
    ),
    "propensity score not used unless included as covariate"
  )
  expect_identical(frame$y, yBefore)
})

test_that("given propensity scores with a subset: one for each row of the data is cut, the kept length is taken", {
  set.seed(31)
  n <- 60L
  frame <- data.frame(
    x1 = rnorm(n),
    x2 = rnorm(n),
    z = rbinom(n, 1, 0.5),
    y = rnorm(n)
  )
  scores <- seq(0.01, 0.60, by = 0.01)
  keep <- frame$x1 > 0
  stopifnot(sum(keep) > 5L, sum(keep) < n)
  fitWith <- function(method.trt, ..., data = TRUE) {
    call <- if (data) {
      bquote(bartc(
        response = y,
        treatment = z,
        confounders = x1 + x2,
        data = frame,
        method.trt = .(method.trt),
        method.rsp = "bart",
        n.samples = 6L,
        n.burn = 3L,
        n.trees = 5L,
        n.chains = 1L,
        n.threads = 1L,
        verbose = FALSE,
        seed = 31L
      ))
    } else {
      bquote(bartc(
        response = frame$y,
        treatment = frame$z,
        confounders = frame[c("x1", "x2")],
        method.trt = .(method.trt),
        method.rsp = "bart",
        n.samples = 6L,
        n.burn = 3L,
        n.trees = 5L,
        n.chains = 1L,
        n.threads = 1L,
        verbose = FALSE,
        seed = 31L
      ))
    }
    extra <- list(...)
    for (name in names(extra)) {
      call[[name]] <- extra[[name]]
    }
    suppressWarnings(eval(call))
  }

  for (data in c(TRUE, FALSE)) {
    for (subset in list(
      quote(keep),
      quote(which(keep)),
      quote(-which(!keep))
    )) {
      label <- paste(if (data) "data" else "no data", deparse(subset))
      cut <- fitWith(scores, subset = subset, data = data)
      kept <- fitWith(scores[keep], subset = subset, data = data)
      expect_equal(
        as.numeric(cut$data.rsp@x[, "ps"]),
        scores[keep],
        label = label
      )
      expect_equal(cut$p.score, scores[keep], label = label)
      expect_equal(kept$p.score, scores[keep], label = label)
      expect_equal(cut$mu.hat.obs, kept$mu.hat.obs, label = label)
      expect_equal(cut$est, kept$est, label = label)
    }
  }

  ## a matrix has a row for each row of the data, or for each row kept
  samples <- matrix(scores, n, 6L) + rep(c(0, 0.001), length.out = 6L * n)
  cut <- fitWith(samples, subset = quote(keep))
  expect_equal(cut$p.score, unname(rowMeans(samples[keep, ])))
  expect_equal(cut$est, fitWith(samples[keep, ], subset = quote(keep))$est)

  ## no subset: one score for each row
  expect_equal(fitWith(scores)$p.score, scores)
})

test_that("given propensity scores of any other length are refused, with or without a subset", {
  set.seed(32)
  n <- 60L
  frame <- data.frame(
    x1 = rnorm(n),
    x2 = rnorm(n),
    z = rbinom(n, 1, 0.5),
    y = rnorm(n)
  )
  keep <- frame$x1 > 0
  m <- sum(keep)
  stopifnot(m > 5L, m < n)
  fit <- function(method.trt, ...) {
    bartc(
      y,
      z,
      x1 + x2,
      data = frame,
      method.trt = method.trt,
      n.samples = 6L,
      n.burn = 3L,
      n.trees = 5L,
      n.chains = 1L,
      n.threads = 1L,
      verbose = FALSE,
      ...
    )
  }

  expect_error(
    fit(runif(30L), subset = keep),
    paste0(
      "'method.trt' must have one score for each row (60) or for each row subset keeps (",
      m,
      "), but its length is 30"
    ),
    fixed = TRUE
  )
  expect_error(fit(0.5, subset = keep), "but its length is 1", fixed = TRUE)
  expect_error(
    fit(runif(m + 1L), subset = keep),
    "but its length is",
    fixed = TRUE
  )
  ## where a length recycled before
  expect_error(
    fit(runif(30L)),
    "'method.trt' must have one score for each row (60), but its length is 30",
    fixed = TRUE
  )
  expect_error(
    fit(runif(m)),
    "'method.trt' must have one score for each row (60), but its length is",
    fixed = TRUE
  )
  expect_error(
    fit(matrix(runif(30L * 4L), 30L), subset = keep),
    "but it has 30 rows",
    fixed = TRUE
  )
})

test_that("given scores where a subset keeps as many rows as the data are read as one for each row of the data", {
  set.seed(33)
  n <- 30L
  frame <- data.frame(
    x1 = rnorm(n),
    x2 = rnorm(n),
    z = rbinom(n, 1, 0.5),
    y = rnorm(n)
  )
  scores <- seq(0.02, 0.60, length.out = n)
  rows <- rev(seq_len(n))
  fit <- suppressWarnings(bartc(
    y,
    z,
    x1 + x2,
    data = frame,
    subset = rows,
    method.trt = scores,
    n.samples = 6L,
    n.burn = 3L,
    n.trees = 5L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE
  ))
  expect_equal(fit$p.score, scores[rows])
})

test_that("a missing value in subset drops its row on every route, with data and without, as lm does", {
  set.seed(34)
  n <- 80L
  frame <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
  frame$z <- rbinom(n, 1, pnorm(0.5 * frame$x1))
  frame$y <- frame$x1 + frame$z + rnorm(n)
  frame$zna <- frame$z
  frame$zna[c(1L, 5L, 9L)] <- NA
  kept <- which(!is.na(frame$zna))
  expect_equal(nrow(model.frame(y ~ x1, frame, subset = zna < 2)), length(kept))

  fitWith <- function(method.trt, subset, data = TRUE) {
    call <- if (data) {
      quote(bartc(
        y,
        z,
        x1 + x2,
        data = frame,
        n.samples = 6L,
        n.burn = 3L,
        n.trees = 5L,
        n.chains = 1L,
        n.threads = 1L,
        verbose = FALSE,
        seed = 34L
      ))
    } else {
      quote(bartc(
        frame$y,
        frame$z,
        frame[c("x1", "x2")],
        n.samples = 6L,
        n.burn = 3L,
        n.trees = 5L,
        n.chains = 1L,
        n.threads = 1L,
        verbose = FALSE,
        seed = 34L
      ))
    }
    call$method.trt <- method.trt
    call$subset <- subset
    eval(call)
  }

  for (data in c(TRUE, FALSE)) {
    for (method.trt in c("none", "glm", "bart")) {
      label <- paste(if (data) "data" else "no data", method.trt)
      ## the treatment has no missing value among the rows the subset keeps
      na <- if (data) quote(zna < 2) else quote(frame$zna < 2)
      fit <- fitWith(method.trt, na, data)
      expect_equal(length(fit$trt), length(kept), label = label)
      positions <- fitWith(method.trt, kept, data)
      expect_equal(fit$est, positions$est, label = label)
      expect_equal(fit$mu.hat.obs, positions$mu.hat.obs, label = label)
      expect_equal(fit$p.score, positions$p.score, label = label)
    }
  }
})

test_that("propensity scores for other rows than the response model's stop", {
  set.seed(35)
  n <- 60L
  frame <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
  frame$z <- rbinom(n, 1, 0.5)
  frame$y <- rnorm(n)
  frame$first <- rep(c(TRUE, FALSE), each = 30L)
  fit <- function(...) {
    bartc(
      y,
      z,
      x1 + x2,
      data = frame,
      n.samples = 6L,
      n.burn = 3L,
      n.trees = 5L,
      n.chains = 1L,
      n.threads = 1L,
      verbose = FALSE,
      seed = 35L,
      ...
    )
  }
  for (method.rsp in c("bart", "bcf", "p.weight", "tmle")) {
    expect_error(
      fit(method.rsp = method.rsp, args.trt = list(subset = 1:32)),
      "propensity scores are for other rows (32) than the response model (60); both need the same rows",
      fixed = TRUE,
      label = method.rsp
    )
  }
  ## scores that no estimate reads
  suppressWarnings(
    alone <- fit(p.scoreAsCovariate = FALSE, args.trt = list(subset = first))
  )
  expect_equal(length(alone$p.score), 30L)
  expect_equal(length(alone$trt), n)
  ## a length that divides that of the data, and scores that are no covariate
  expect_error(
    fit(
      method.rsp = "p.weight",
      p.scoreAsCovariate = FALSE,
      args.trt = list(subset = first)
    ),
    "both need the same rows"
  )
  expect_error(fit(args.rsp = list(subset = first)), "both need the same rows")
  ## scores that are given are of the rows of the data
  given <- runif(n)
  expect_equal(
    fit(method.trt = given, args.rsp = list(subset = first))$est,
    fit(method.trt = given, subset = first)$est
  )
  expect_error(
    fit(args.trt = list(data = frame[1:40, ])),
    "'data' cannot be given in 'args.trt'",
    fixed = TRUE
  )
  ## as many rows, of other people
  expect_error(
    fit(args.trt = list(subset = first), args.rsp = list(subset = !first)),
    "for other rows (30) than the response model (30)",
    fixed = TRUE
  )
  ## the same rows, given to each
  expect_equal(
    fit(args.trt = list(subset = first), args.rsp = list(subset = 1:30))$est,
    fit(subset = first)$est
  )
  ## names are no part of the rows
  named <- structure(frame$first, names = paste0("p", seq_len(n)))
  expect_equal(
    fit(args.trt = list(subset = named), args.rsp = list(subset = 1:30))$est,
    fit(subset = first)$est
  )
})

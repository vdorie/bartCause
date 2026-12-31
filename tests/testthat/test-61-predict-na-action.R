## 'na.action' of predict for a bartc fit: a new row that is missing a confounder

actionData <- local({
  set.seed(62)
  n <- 60L
  data <- data.frame(
    x1 = runif(n),
    x2 = rnorm(n),
    w = runif(n),
    g = factor(rep_len(c("a", "b", "c"), n)),
    z = rep_len(c(0, 1, 1, 0, 1), n)
  )
  data$y <- data$x1 + data$z + rnorm(n)
  data$b <- as.integer(data$y > median(data$y))
  data
})
actionWhole <- local({
  data <- actionData[1:5, ]
  rownames(data) <- letters[1:5]
  data
})
actionNew <- local({
  data <- actionWhole
  data$x2[2L] <- NA
  data
})

actionFit <- function(call, n.chains = 2L) {
  small <- alist(
    data = actionData,
    n.trees = 8L,
    n.samples = 5L,
    n.burn = 4L,
    n.threads = 1L,
    seed = 3L,
    verbose = FALSE,
    keepTrees = TRUE
  )
  call[names(small)] <- small
  call$n.chains <- n.chains
  suppressMessages(eval(call))
}

## the rows of draws, or of the scores of glm, which has no draws
ofRows <- function(x, rows) {
  if (is.null(dim(x))) {
    x[rows]
  } else if (length(dim(x)) == 2L) {
    x[, rows, drop = FALSE]
  } else {
    x[,, rows, drop = FALSE]
  }
}

## that the rows left are as they are among whole rows, and the one that is not
## has no value or no place
expectLeftOut <- function(fit, types, info) {
  for (type in types) {
    for (combine in c(TRUE, FALSE)) {
      draws <- function(rows, ...) {
        predict(fit, rows, type = type, combineChains = combine, ...)
      }
      info <- paste(info, type, combine)
      kept <- ofRows(draws(actionWhole), -2L)
      expect_equal(draws(actionNew, na.action = na.omit), kept, info = info)
      placed <- draws(actionNew, na.action = "na.exclude")
      expect_equal(ofRows(placed, -2L), kept, info = info)
      expect_true(all(is.na(ofRows(placed, 2L))), info = info)
      ## every row left out
      none <- draws(actionNew[2L, ], na.action = na.omit)
      expect_identical(length(none), 0L, info = info)
    }
  }
}
actionTypes <- c("mu", "mu.0", "mu.1", "icate")

test_that("the scores of the rows that na.action leaves are put in those rows", {
  for (method in c("bart", "bcf")) {
    call <- bquote(bartc(y, z, x1 + x2, method.rsp = .(method)))
    fit <- actionFit(call)
    expectLeftOut(fit, c("p.score", actionTypes), method)
    expect_error(
      predict(fit, actionNew, type = "icate", na.action = na.fail),
      "'x2'"
    )
  }
})

test_that("both treatments are read at the rows that na.action leaves", {
  for (method in c("bart", "bcf")) {
    for (n.chains in 1:2) {
      call <- bquote(bartc(
        y,
        z,
        x1 + x2,
        method.rsp = .(method),
        method.trt = "none"
      ))
      expectLeftOut(actionFit(call, n.chains), actionTypes, method)
    }
  }
})

test_that("na.action keeps the rows of the scores of glm in their places", {
  calls <- alist(
    bartc(y, z, x1 + x2),
    bartc(y, z, x1 + x2, offset.trt = w),
    bartc(y, z, x1 + x2, method.rsp = "bcf")
  )
  for (call in calls) {
    call$method.trt <- "glm"
    expectLeftOut(actionFit(call), c("p.score", actionTypes), deparse1(call))
  }
})

test_that("na.action is used for a fit with random intercepts", {
  skip_if_not_installed("stan4bart")
  call <- quote(bartc(y, z, x1 + x2, group.by = g, offset.rsp = w))
  expectLeftOut(actionFit(call), c("p.score", actionTypes), "grouped")
})

test_that("a new row missing its group follows na.action, and is at a new group without one", {
  skip_if_not_installed("stan4bart")
  new <- actionWhole
  new$g[2L] <- NA
  fit <- actionFit(quote(bartc(y, z, x1 + x2, group.by = g)))
  for (type in c("p.score", actionTypes)) {
    draws <- function(rows, ...) predict(fit, rows, type = type, ...)
    kept <- ofRows(draws(actionWhole), -2L)
    expect_equal(draws(new, na.action = na.omit), kept, info = type)
    placed <- draws(new, na.action = na.exclude)
    expect_equal(ofRows(placed, -2L), kept, info = type)
    expect_true(all(is.na(ofRows(placed, 2L))), info = type)
    expect_error(draws(new, na.action = na.fail), "missing values")
    for (drawn in list(draws(new), draws(new, na.action = na.pass))) {
      expect_false(anyNA(drawn), info = type)
      expect_identical(dim(drawn), c(10L, 5L), info = type)
    }
  }
})

test_that("an outcome is not drawn at a new row that na.action leaves out", {
  for (method in c("bart", "bcf")) {
    call <- bquote(bartc(
      b,
      z,
      x1 + x2,
      method.rsp = .(method),
      method.trt = "none"
    ))
    fit <- actionFit(call)
    for (type in c("y", "y.1", "ite")) {
      expect_silent(
        y <- predict(fit, actionNew, type = type, na.action = na.exclude)
      )
      expect_true(is.integer(y))
      expect_identical(which(colSums(is.na(y)) > 0), c(b = 2L))
      expect_silent(
        y <- predict(fit, actionNew, type = type, na.action = na.omit)
      )
      expect_true(is.integer(y))
      expect_identical(colnames(y), c("a", "c", "d", "e"))
      expect_false(anyNA(y))
    }
  }
})

## type "mu" and "y" are at each new row's own treatment
actionNoTreatment <- local({
  data <- actionWhole
  data$z[2L] <- NA
  data
})

## as expectLeftOut, for a row that lacks what only these types read
expectTreatmentLeftOut <- function(fit, info, new = actionNoTreatment) {
  for (combine in c(TRUE, FALSE)) {
    draws <- function(rows, ...) {
      predict(fit, rows, type = "mu", combineChains = combine, ...)
    }
    info <- paste(info, combine)
    kept <- ofRows(draws(actionWhole), -2L)
    expect_equal(draws(new, na.action = na.omit), kept, info = info)
    placed <- draws(new, na.action = na.exclude)
    expect_equal(ofRows(placed, -2L), kept, info = info)
    expect_true(all(is.na(ofRows(placed, 2L))), info = info)
    expect_identical(
      length(draws(new[2L, ], na.action = na.omit)),
      0L,
      info = info
    )
    for (stops in list(
      quote(draws(new)),
      quote(draws(new, na.action = na.pass)),
      quote(draws(new, na.action = na.fail))
    )) {
      expect_error(eval(stops), "newdata must have 'z' column filled")
    }
  }
}

test_that("a new row missing its treatment leaves by na.omit and na.exclude", {
  calls <- alist(
    bartc(y, z, x1 + x2),
    bartc(y, z, x1 + x2, method.trt = "glm"),
    bartc(y, z, x1 + x2, method.trt = "none"),
    bartc(y, z, x1 + x2, method.rsp = "bcf"),
    bartc(y, z, x1 + x2, offset.rsp = z * w, method.trt = "none"),
    bartc(y, z, x1 + x2, offset.rsp = z * w, method.rsp = "bcf"),
    bartc(y, z, x1, args.trt = list(confounders = x1 + x2))
  )
  for (call in calls) {
    expectTreatmentLeftOut(actionFit(call), deparse1(call))
  }
})

test_that("groups given beside newdata stay in line with the rows left", {
  skip_if_not_installed("stan4bart")
  fit <- actionFit(quote(bartc(
    y,
    z,
    x1 + x2,
    group.by = g,
    method.trt = "glm"
  )))
  bare <- actionNoTreatment[names(actionNoTreatment) != "g"]
  expect_equal(
    predict(fit, bare, group.by = actionWhole$g, na.action = na.omit),
    ofRows(predict(fit, actionWhole), -2L)
  )
})

test_that("an outcome is not drawn at a new row missing its treatment", {
  for (method in c("bart", "bcf")) {
    call <- bquote(bartc(b, z, x1 + x2, method.rsp = .(method)))
    fit <- actionFit(call)
    expect_silent(
      y <- predict(fit, actionNoTreatment, type = "y", na.action = na.omit)
    )
    expect_identical(colnames(y), c("a", "c", "d", "e"))
    expect_false(anyNA(y))
  }
})

test_that("a new row missing its treatment or group leaves with random intercepts", {
  skip_if_not_installed("stan4bart")
  calls <- alist(
    bartc(y, z, x1 + x2, group.by = g),
    bartc(y, z, x1 + x2, group.by = g, method.trt = "glm")
  )
  for (call in calls) {
    expectTreatmentLeftOut(actionFit(call), deparse1(call))
  }

  ## the scores of glm with random groups, which have none for a row without one
  new <- actionWhole
  new$g[2L] <- NA
  ## outcomes that are not recorded are not read
  new$y <- NA_real_
  fit <- actionFit(calls[[2L]])
  for (type in c("p.score", actionTypes)) {
    draws <- function(rows, ...) predict(fit, rows, type = type, ...)
    kept <- ofRows(draws(actionWhole), -2L)
    expect_equal(draws(new, na.action = na.omit), kept, info = type)
    placed <- draws(new, na.action = na.exclude)
    expect_equal(ofRows(placed, -2L), kept, info = type)
    expect_true(all(is.na(ofRows(placed, 2L))), info = type)
    expect_identical(
      length(draws(new[2L, ], na.action = na.omit)),
      0L,
      info = type
    )
    for (stops in list(
      quote(draws(new)),
      quote(draws(new, na.action = na.pass)),
      quote(draws(new, na.action = na.fail))
    )) {
      expect_error(eval(stops), "missing")
    }
  }
})

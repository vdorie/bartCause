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

## functions of a caller's own: one that fills in each value that is missing, and
## those that leave its row out
actionFill <- function(object, ...) {
  object[] <- lapply(object, function(x) {
    replace(x, is.na(x), if (is.factor(x)) levels(x)[1L] else 0.5)
  })
  object
}
actionDrop <- function(object, ...) {
  object[stats::complete.cases(object), , drop = FALSE]
}
actionPlace <- function(object, ...) stats::na.exclude(object)

## that a value filled in is predicted as though 'new' had it, and that rows are
## left out as by na.omit and na.exclude
expectOwnFunction <- function(fit, types, info, new = actionNew) {
  whole <- actionFill(new)
  for (type in types) {
    draws <- function(rows, ...) {
      set.seed(4L)
      predict(fit, rows, type = type, ...)
    }
    label <- paste(info, type)
    expect_equal(draws(new, na.action = actionFill), draws(whole), info = label)
    expect_identical(
      draws(new, na.action = actionDrop),
      draws(new, na.action = na.omit),
      info = label
    )
    expect_identical(
      draws(new, na.action = actionPlace),
      draws(new, na.action = na.exclude),
      info = label
    )
    none <- draws(new, na.action = function(x, ...) x[0L, , drop = FALSE])
    expect_identical(length(none), 0L, info = label)
  }
}

test_that("predict uses what a caller's own na.action returns", {
  calls <- alist(
    bartc(y, z, x1 + x2),
    bartc(b, z, x1 + x2, method.trt = "glm"),
    bartc(y, z, x1 + x2, method.trt = "none", offset.rsp = z * w),
    bartc(y, z, x1 + x2 + g, method.rsp = "bcf")
  )
  for (call in calls) {
    types <- c(
      "mu",
      "y",
      "icate",
      if (identical(call$method.trt, "glm")) "p.score"
    )
    expectOwnFunction(actionFit(call), types, deparse1(call))
  }
})

test_that("predict uses what a caller's own na.action returns for groups", {
  skip_if_not_installed("stan4bart")
  new <- actionNew
  new$g[4L] <- NA
  calls <- alist(
    bartc(y, z, x1 + x2, group.by = g),
    bartc(y, z, x1 + x2, group.by = g, method.trt = "glm")
  )
  numbers <- function(object, ...) {
    isNumber <- vapply(object, is.numeric, NA)
    object[isNumber] <- actionFill(object[isNumber])
    object
  }
  for (call in calls) {
    fit <- actionFit(call)
    expectOwnFunction(fit, c("p.score", "mu", "icate"), deparse1(call), new)
    ## a group that the function leaves missing is a new group, the same one at
    ## both treatments
    left <- function(rows, ...) {
      set.seed(4L)
      predict(fit, rows, type = "icate", ...)
    }
    if (is.null(call$method.trt)) {
      expect_equal(
        left(new, na.action = numbers),
        left(replace(new, "x2", actionFill(new["x2"])))
      )
    } else {
      expect_error(left(new, na.action = numbers), "missing group")
    }
  }
})

test_that("a caller's own na.action can leave out any row, and see terms", {
  fit <- actionFit(quote(bartc(y, z, log(x1) + x2)))
  expect_identical(
    predict(fit, actionWhole, na.action = function(x) x[-1L, , drop = FALSE]),
    ofRows(predict(fit, actionWhole), -1L)
  )
  ## log(x1) is missing where x1 is not
  new <- actionWhole
  new$x1[2L] <- -1
  for (action in list(actionDrop, stats::na.omit)) {
    expect_equal(
      suppressWarnings(predict(fit, new, na.action = action)),
      ofRows(predict(fit, actionWhole), -2L)
    )
  }
})

test_that("a function that makes the frame again has its rows taken as given", {
  remade <- function(object, ...) {
    as.data.frame(lapply(actionFill(object), identity), check.names = FALSE)
  }
  calls <- alist(
    bartc(y, z, x1 + x2),
    bartc(y, z, x1 + x2, method.trt = "glm"),
    bartc(y, z, x1 + x2, method.rsp = "bcf")
  )
  for (call in calls) {
    fit <- actionFit(call)
    for (type in c("mu", "icate")) {
      expect_equal(
        predict(fit, actionNew, type = type, na.action = remade),
        predict(fit, actionFill(actionNew), type = type)
      )
    }
    ## but not where it has moved them too
    expect_error(
      predict(fit, actionNew, na.action = function(x) remade(x[5:1, ])),
      "cannot tell which rows 'na.action' returned"
    )
  }
  fit <- actionFit(quote(bcf(y ~ x1 + x2, treatment = z)))
  expect_equal(
    predict(fit, actionNew, na.action = remade),
    predict(fit, actionFill(actionNew))
  )
})

## what an action returned each time that it was called
actionSeen <- new.env()
actionShow <- function(action) {
  actionSeen$returned <- list()
  function(object, ...) {
    object <- action(object)
    actionSeen$returned <- c(actionSeen$returned, list(object))
    object
  }
}

test_that("a caller's own na.action is called once, for both models and treatments", {
  random <- function(object, ...) {
    isMissing <- is.na(object$x2)
    object$x2[isMissing] <- rnorm(sum(isMissing))
    object
  }
  new <- actionNew[names(actionNew) != "z"]
  calls <- alist(
    bartc(b, z, x1 + x2),
    bartc(b, z, x1 + x2, method.trt = "glm"),
    bartc(b, z, x1 + x2, method.rsp = "bcf")
  )
  for (call in calls) {
    fit <- actionFit(call)
    for (type in c("p.score", "mu", "icate")) {
      rows <- if (type == "icate") new else actionNew
      drawn <- predict(fit, rows, type = type, na.action = actionShow(random))
      expect_length(actionSeen$returned, 1L)
      returned <- actionSeen$returned[[1L]]
      shown <- c(if (type != "icate") "z", "x1", "x2")
      expect_identical(names(returned), shown, info = type)
      rows$x2 <- returned$x2
      expect_equal(drawn, predict(fit, rows, type = type), info = type)
    }
  }
})

test_that("a function sees the arguments of bcf under their names", {
  asGiven <- function(object, ...) object
  call <- quote(bcf(y ~ x1, treatment = z, offset = w, p.score = x2))
  call$na.action <- actionShow(asGiven)
  fit <- actionFit(call)
  read <- c("z", "x1", "(offset)", "(p.score)")
  expect_identical(names(actionSeen$returned[[1L]]), c("y", read))
  predict(fit, actionWhole, na.action = actionShow(asGiven))
  expect_identical(names(actionSeen$returned[[1L]]), read)
})

test_that("a fill by group gives both models one value", {
  byGroup <- function(object, ...) {
    isMissing <- is.na(object$x1)
    means <- tapply(object$x1, object$z, mean, na.rm = TRUE)
    object$x1[isMissing] <- means[as.character(object$z[isMissing])]
    object
  }
  new <- replace(actionWhole, "x1", list(replace(actionWhole$x1, 2L, NA)))
  whole <- replace(new, "x1", list(byGroup(new)$x1))
  calls <- alist(
    bartc(y, z, x1 + x2),
    bartc(y, z, x1 + x2, method.trt = "glm"),
    bartc(y, z, x1 + x2, args.trt = list(confounders = x1 + log(w)))
  )
  for (call in calls) {
    fit <- actionFit(call)
    for (type in c("p.score", "mu", "mu.0")) {
      expect_equal(
        predict(fit, new, type = type, na.action = byGroup),
        predict(fit, whole, type = type),
        info = paste(deparse1(call), type)
      )
    }
  }
})

test_that("a term with the treatment is computed from what na.action returns", {
  byName <- function(object, ...) {
    object$x1[is.na(object$x1)] <- 0.5
    object
  }
  new <- replace(actionWhole, "x1", list(replace(actionWhole$x1, 2L, NA)))
  whole <- replace(new, "x1", list(replace(new$x1, 2L, 0.5)))
  fits <- list(
    actionFit(quote(bartc(y, z, x2 + I(x1 * z), method.trt = "none"))),
    actionFit(quote(bcf(y ~ x2 + I(x1 * z), treatment = z)))
  )
  for (fit in fits) {
    own <- if (inherits(fit, "bartBCF")) "mu.obs" else "mu"
    for (type in c(own, "mu.0", "icate")) {
      expect_equal(
        predict(fit, new, type = type, na.action = byName),
        predict(fit, whole, type = type),
        info = type
      )
    }
  }
})

test_that("an offset and a term of several columns can be filled in", {
  ## the values are those of the fourth row
  fourth <- function(object, ...) {
    object[] <- lapply(object, function(x) {
      if (is.null(dim(x))) {
        replace(x, is.na(x), x[4L])
      } else {
        x[is.na(x[, 1L]), ] <- x[4L, ]
        x
      }
    })
    object
  }
  new <- actionWhole
  new$w[1L] <- NA
  new$x1[2L] <- NA
  whole <- replace(new, c("w", "x1"), fourth(new[c("w", "x1")]))
  calls <- alist(
    bartc(y, z, poly(x1, 2) + x2, offset.rsp = w),
    bartc(y, z, poly(x1, 2) + x2, offset.trt = w, method.trt = "glm"),
    bartc(y, z, poly(x1, 2) + x2, offset.rsp = w * z, method.rsp = "bcf")
  )
  for (call in calls) {
    fit <- actionFit(call)
    for (type in c("p.score", "mu", "icate")) {
      ## what is given is added to the fit's own
      offset <- if (type != "p.score") 1:5
      expect_equal(
        predict(fit, new, type = type, offset = offset, na.action = fourth),
        predict(fit, whole, type = type, offset = offset),
        info = paste(deparse1(call), type)
      )
    }
  }
})

test_that("a log of a negative number can be filled in beside random intercepts", {
  skip_if_not_installed("stan4bart")
  third <- function(object, ...) {
    object[] <- lapply(object, function(x) replace(x, is.na(x), x[3L]))
    object
  }
  new <- actionWhole
  new$x1[2L] <- -1
  whole <- replace(new, "x1", list(replace(new$x1, 2L, new$x1[3L])))
  groups <- whole$g
  for (method in c("bart", "glm")) {
    call <- quote(bartc(y, z, log(x1) + x2, group.by = g))
    call$method.trt <- method
    fit <- actionFit(call)
    for (type in c("p.score", "mu", "icate")) {
      draws <- function(rows, groups, ...) {
        rows <- rows[names(rows) != "g"]
        suppressWarnings(
          predict(fit, rows, type = type, group.by = groups, ...)
        )
      }
      missing <- replace(groups, 5L, NA)
      expect_equal(
        draws(new, missing, na.action = third),
        draws(whole, replace(groups, 5L, groups[3L])),
        info = paste(method, type)
      )
    }
  }
})

test_that("a treatment that na.action fills in is used, with a warning", {
  treated <- function(object, ...) {
    if (!is.null(object$z)) {
      object$z[is.na(object$z)] <- 1
    }
    object
  }
  new <- replace(actionWhole, "z", list(replace(actionWhole$z, 2L, 1)))
  for (method in c("bart", "bcf")) {
    fit <- actionFit(bquote(bartc(y, z, x1 + x2, method.rsp = .(method))))
    expect_warning(
      filled <- predict(fit, actionNoTreatment, na.action = treated),
      "'na.action' filled in 'z', the treatment, for 1 row; the predictions are"
    )
    expect_equal(filled, predict(fit, new))
    expect_silent(
      dropped <- predict(fit, actionNoTreatment, na.action = actionDrop)
    )
    expect_equal(dropped, ofRows(predict(fit, new), -2L))
    ## one that it leaves missing is asked for
    expect_error(
      predict(fit, actionNoTreatment, na.action = function(x) x),
      "newdata must have 'z' column filled"
    )
  }
})

test_that("predict of a bcf fit uses what a caller's own na.action returns", {
  call <- quote(bcf(y ~ log(x1) + x2, treatment = z, offset = w))
  fit <- actionFit(call)
  new <- actionWhole
  new$x2[2L] <- NA
  new$w[4L] <- NA
  whole <- replace(new, c("x2", "w"), actionFill(new[c("x2", "w")]))
  for (type in c("mu.obs", "mu.cf", "icate", "mu", "tau")) {
    draws <- function(rows, ...) predict(fit, rows, type = type, ...)
    expect_equal(draws(new, na.action = actionFill), draws(whole), info = type)
    expect_identical(
      draws(new, na.action = actionDrop),
      draws(new, na.action = na.omit),
      info = type
    )
  }
  expect_warning(
    filled <- predict(
      fit,
      actionWhole,
      treatment = replace(actionWhole$z, 2L, NA),
      na.action = function(x) replace(x, is.na(x), 1)
    ),
    "filled in 'z', the treatment, for 1 row"
  )
  expect_false(anyNA(filled))
})

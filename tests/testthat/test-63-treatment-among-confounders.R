## A confounder that is the treatment or the response is left out with a warning,
## whatever its name and its type

amongData <- local({
  set.seed(63)
  n <- 80L
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  z <- rbinom(n, 1L, plogis(x1))
  g <- letters[rep_len(1:4, n)]
  data.frame(y = x1 + z + rnorm(n), z = z, x1 = x1, x2 = x2, g = g)
})

amongFit <- function(expr, env = parent.frame()) {
  small <- list(
    n.samples = 4L,
    n.burn = 2L,
    n.chains = 1L,
    n.threads = 1L,
    n.trees = 5L,
    verbose = FALSE,
    seed = 3L
  )
  eval(as.call(c(as.list(expr), small)), env)
}

## what 'expr' warns of, and its value
warned <- function(expr) {
  said <- character()
  value <- withCallingHandlers(expr, warning = function(w) {
    said <<- c(said, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  list(said = said, value = value)
}

## what dbarts is given for the two models: the rows, those at the other treatment,
## which a bcf fit has not, and the response; and the draws
givenOf <- function(fit) {
  if (inherits(fit, "bartBCF")) {
    return(lapply(unclass(fit)[c("mu.hat.obs", "mu.hat.cf")], as.vector))
  }
  data <- fit$data.rsp
  rows <- function(x) if (!is.null(x)) unname(as.matrix(x))
  list(
    rows(data@x),
    rows(data@x.test),
    as.vector(data@y),
    as.vector(fit$p.score),
    as.vector(extract(fit, "mu.obs", "all")),
    as.vector(extract(fit, "mu.cf", "all"))
  )
}

## that 'expr' fits what 'byHand' does and gives the one warning 'said'
expect_left_out <- function(expr, said, byHand, env = parent.frame()) {
  force(env)
  info <- paste(deparse(expr), collapse = "")
  fit <- warned(amongFit(expr, env))
  expect_identical(fit$said, said, info = info)
  expect_equal(givenOf(fit$value), givenOf(amongFit(byHand, env)), info = info)
}

leftOut <- function(..., is = "is the treatment") {
  paste("confounder", c(...), is, "and is left out", collapse = "; ")
}

test_that("a confounder that is the treatment is left out, whatever its type", {
  d <- amongData
  y <- d$y
  z <- d$z
  x1 <- d$x1
  x2 <- d$x2
  clean <- quote(bartc(y, z, ~ x1 + x2))
  for (copy in list(
    z,
    as.integer(z),
    z == 1,
    factor(z),
    as.character(z),
    1 - z,
    z == 0
  )) {
    held <- data.frame(x1, x2, copy)
    named <- data.frame(x1, x2, z = copy)
    said <- leftOut("'copy'")
    expect_left_out(quote(bartc(y, z, held)), said, clean)
    expect_left_out(quote(bartc(y, z, named)), leftOut("'z'"), clean)
    expect_left_out(quote(bartc(y, z, x1 + x2 + copy)), said, clean)
    expect_left_out(
      quote(bartc(y, z, x1 + x2 + copy, data = held)),
      said,
      clean
    )
  }
  ## labels of a factor
  trt <- factor(z, labels = c("placebo", "drug"))
  held <- data.frame(x1, x2, arm = as.character(trt))
  expect_left_out(
    quote(bartc(y, trt, held)),
    leftOut("'arm'"),
    quote(bartc(y, trt, ~ x1 + x2))
  )
})

test_that("a matrix is without the column of it that is the treatment", {
  d <- amongData
  y <- d$y
  z <- d$z
  trt <- z
  x1 <- d$x1
  x2 <- d$x2
  clean <- quote(bartc(y, z, ~ x1 + x2))
  X <- cbind(x1, x2, z)
  Xt <- cbind(x1, x2, treat = z)
  bare <- unname(X)
  frame <- as.data.frame(X)
  for (expr in alist(
    bartc(y, z, X),
    bartc(y, z, frame),
    bartc(y, d$z, X),
    bartc(y, d$z, frame),
    bartc(y, trt, X),
    bartc(y, trt, frame),
    bartc(y, z, X, data = d),
    bartc(y, z, frame, data = d),
    bartc(y, z, cbind(x1, x2, z)),
    bartc(y, z, model.matrix(~ x1 + x2 + z)[, -1]),
    bartc(y, z, x1 + x2 + z, data = d),
    bartc(y, z == 1, x1 + x2 + z, data = d)
  )) {
    expect_left_out(expr, leftOut("'z'"), clean)
  }
  expect_left_out(quote(bartc(y, z, Xt)), leftOut("'treat'"), clean)
  expect_left_out(quote(bartc(y, z, bare)), leftOut("column 3"), clean)
  expect_left_out(
    quote(bartc(y, z, bare, data = d)),
    leftOut("column 3"),
    clean
  )
  ## of a matrix with a column that is computed from the treatment too
  expect_left_out(
    quote(bartc(y, z, model.matrix(~ x1 * z)[, -1], method.trt = "none")),
    leftOut("'z'"),
    quote(bartc(y, z, x1 + I(z * x1), method.trt = "none"))
  )
})

test_that("'.' is without the treatment in silence, and warns of a copy", {
  d <- amongData[c("y", "z", "x1", "x2")]
  clean <- quote(bartc(y, z, x1 + x2, data = d))
  expect_left_out(quote(bartc(y, z, ., data = d)), character(), clean)
  copied <- cbind(d, copy = 1 - d$z)
  expect_left_out(
    quote(bartc(y, z, ., data = copied)),
    leftOut("'copy'"),
    clean
  )
  trt <- d$z
  expect_left_out(
    quote(bartc(y, trt, ., data = d)),
    leftOut("'z'"),
    quote(bartc(y, trt, x1 + x2, data = d))
  )
})

test_that("bcf leaves the treatment out of its confounders", {
  d <- cbind(amongData, copy = amongData$z == 0)
  X <- cbind(x1 = d$x1, z = d$z)
  clean <- quote(bcf(y ~ x1, d, treatment = z))
  expect_left_out(
    quote(bcf(y ~ x1 + copy, d, treatment = z)),
    leftOut("'copy'"),
    clean
  )
  expect_left_out(
    quote(bcf(X, d$y, treatment = d$z)),
    leftOut("'z'"),
    quote(bcf(X[, "x1", drop = FALSE], d$y, treatment = d$z))
  )
  expect_left_out(
    quote(bartc(y, z, x1 + copy, data = d, method.rsp = "bcf")),
    leftOut("'copy'"),
    quote(bartc(y, z, x1, data = d, method.rsp = "bcf"))
  )
})

test_that("a variable with one value in each group is left out, by what it is", {
  d <- amongData
  d$months <- ifelse(d$z == 1, 12, 6)
  each <- "takes one value in each treatment group"
  clean <- quote(bartc(y, z, x1 + x2, data = d))
  expect_left_out(
    quote(bartc(y, z, x1 + x2 + months, data = d)),
    leftOut("'months'", is = each),
    clean
  )
  ## by the rows that are fit
  d$months[1:3] <- 9
  expect_left_out(
    quote(bartc(y, z, x1 + x2 + months, data = d, subset = -(1:3))),
    leftOut("'months'", is = each),
    quote(bartc(y, z, x1 + x2, data = d, subset = -(1:3)))
  )
  expect_silent(amongFit(quote(bartc(y, z, x1 + months, data = d))))
  ## no value in one group is one thing too, which trees split on
  d$months <- ifelse(d$z == 1, 12, NA)
  expect_left_out(
    quote(bartc(y, z, x1 + x2 + months, data = d)),
    leftOut("'months'", is = each),
    clean
  )
})

test_that("a confounder that is the response is left out", {
  d <- cbind(amongData, outcome = amongData$y)
  clean <- quote(bartc(d$y, d$z, d[c("x1", "x2")]))
  whole <- d[c("y", "x1", "x2")]
  is <- "is the response"
  expect_left_out(
    quote(bartc(d$y, d$z, whole)),
    leftOut("'y'", is = is),
    clean
  )
  expect_left_out(
    quote(bartc(y, z, x1 + x2 + outcome, data = d)),
    leftOut("'outcome'", is = is),
    clean
  )
  whole$z <- d$z
  expect_left_out(
    quote(bartc(d$y, d$z, whole)),
    paste(leftOut("'y'", is = is), leftOut("'z'"), sep = "; "),
    clean
  )
})

test_that("a call whose only confounder is the treatment stops", {
  d <- amongData
  for (expr in alist(
    bartc(y, z, ~z, data = d),
    bartc(d$y, d$z, d["z"]),
    bcf(y ~ z, d, treatment = z)
  )) {
    expect_error(
      suppressWarnings(amongFit(expr)),
      "'confounders' variable must be specified",
      fixed = TRUE
    )
  }
})

test_that("the parametric part has the treatment, and no copy of it", {
  skip_if_not_installed("stan4bart")
  d <- cbind(amongData, copy = 1 - amongData$z)
  formulaOf <- function(expr) {
    fit <- warned(suppressMessages(amongFit(expr)))
    list(fit$said, all.vars(fit$value$fit.rsp$call$formula))
  }
  own <- formulaOf(quote(bartc(y, z, x2, parametric = x1 + z, data = d)))
  copy <- formulaOf(quote(bartc(y, z, x2, parametric = x1 + copy, data = d)))
  expect_false(any(grepl("left out", own[[1L]])))
  expect_match(copy[[1L]], leftOut("'copy'"), fixed = TRUE, all = FALSE)
  expect_equal(copy[[2L]], own[[2L]])
})

test_that("new rows need no column that was left out, and may have it", {
  d <- cbind(amongData, copy = amongData$z)
  X <- as.matrix(d[c("x1", "x2", "copy")])
  fits <- lapply(
    alist(
      bartc(y, z, x1 + x2 + copy, data = d, keepTrees = TRUE),
      bartc(d$y, d$z, X, keepTrees = TRUE)
    ),
    function(expr) suppressWarnings(amongFit(expr))
  )
  for (fit in fits) {
    for (rows in list(d, d[c("x1", "x2")], X, X[, 1:2])) {
      expect_equal(
        predict(fit, rows, type = "mu.1"),
        extract(fit, "mu.1", "all"),
        ignore_attr = TRUE
      )
    }
    again <- suppressWarnings(refit(fit, commonSup.rule = "sd"))
    expect_equal(fitted(again, "mu.1", "all"), fitted(fit, "mu.1", "all"))
  }
})

test_that("a matrix is as fast to read with many columns: each is compared with one", {
  compared <- 0L
  same <- bartCause:::sameColumn
  counts <- vapply(
    c(20L, 40L),
    function(p) {
      compared <<- 0L
      X <- matrix(rnorm(80L * p), 80L, dimnames = list(NULL, paste0("v", 1:p)))
      testthat::with_mocked_bindings(
        amongFit(quote(bartc(amongData$y, amongData$z, X))),
        sameColumn = function(a, b) {
          compared <<- compared + 1L
          same(a, b)
        },
        .package = "bartCause"
      )
      compared
    },
    0L
  )
  expect_true(counts[2L] <= 2L * counts[1L] + 40L)
})

test_that("a term with the treatment that ends in [ ] changes with it", {
  d <- amongData
  y <- d$y
  z <- d$z
  x1 <- d$x1
  x2 <- d$x2
  byHand <- quote(bartc(y, z, x2 + x1 + I(z * x1)))
  expect_equal(
    givenOf(suppressMessages(amongFit(
      quote(bartc(y, z, x2 + cbind(x1, z * x1)[, 1:2], method.trt = "none"))
    )))[1:3],
    givenOf(amongFit(
      quote(bartc(y, z, x2 + x1 + I(z * x1), method.trt = "none"))
    ))[1:3]
  )
  ## and the scores are without it
  expect_equal(
    suppressMessages(amongFit(
      quote(bartc(y, z, x2 + cbind(x1, z * x1)[, 1:2]))
    ))$p.score,
    amongFit(quote(bartc(y, z, x2)))$p.score
  )
})

test_that("a formula that names the treatment as a wrapper does has it", {
  d <- amongData
  wrapped <- function(resp, trt, conf, dat) {
    amongFit(quote(bartc(resp, trt, conf, data = dat)))
  }
  fit <- suppressMessages(wrapped(d$y, d$z, ~ x2 + I(trt * x1), d))
  byHand <- suppressMessages(amongFit(
    quote(bartc(d$y, d$z, ~ x2 + I(z * x1), data = d))
  ))
  expect_equal(givenOf(fit), givenOf(byHand))
})

test_that("the caller's z is the treatment where that is written d$z", {
  d <- amongData
  y <- d$y
  z <- d$z
  x1 <- d$x1
  x2 <- d$x2
  byHand <- quote(bartc(y, z, ~ x1 + I(z * x2), offset.rsp = 2 * z))
  expect_equal(
    givenOf(suppressMessages(amongFit(
      quote(bartc(d$y, d$z, ~ x1 + I(z * x2), offset.rsp = 2 * z))
    ))),
    givenOf(suppressMessages(amongFit(byHand)))
  )
  ## but not one that has other values
  z <- d$x2
  expect_equal(
    givenOf(amongFit(quote(bartc(d$y, d$z, ~ x1 + I(z * x2))))),
    givenOf(amongFit(quote(bartc(d$y, d$z, ~ x1 + I(x2 * x2)))))
  )
})

test_that("the rows that a treatment is taken from are no part of it", {
  d <- amongData
  rows <- c(5:nrow(d), 1:4)
  x <- as.matrix(d[c("x1", "x2")])
  moved <- d[rows, ]
  byHand <- givenOf(amongFit(quote(
    bartc(moved$y, moved$z, moved[c("x1", "x2")])
  )))
  for (call in list(
    quote(bartc(d$y[rows], d$z[rows], x[rows, ])),
    quote(bartc(d[rows, "y"], d[rows, "z"], d[rows, c("x1", "x2")])),
    quote(bartc(d[rows, ]$y, d[rows, ]$z, d[rows, c("x1", "x2")]))
  )) {
    expect_equal(givenOf(expect_silent(amongFit(call))), byHand)
  }
  ## but one that says which label a row has is
  label <- c("no", "yes")
  z <- d$z
  coded <- quote(bartc(
    y,
    factor(label[z + 1], levels = label),
    x1 + I(z * x2),
    data = d
  ))
  expect_equal(
    unname(givenOf(suppressMessages(amongFit(coded)))),
    unname(givenOf(suppressMessages(amongFit(
      quote(bartc(y, z, x1 + I(z * x2), data = d))
    ))))
  )
})

test_that("columns made from another table's treatment stop", {
  d <- amongData
  for (confounders in alist(
    model.matrix(~ x1 * z, d)[, -1],
    with(d, cbind(x1, zx = z * x1))[, 1:2],
    transform(d, zx = z * x1)[c("x1", "zx")],
    within(d, zx <- z * x1)[c("x1", "zx")]
  )) {
    expect_error(
      amongFit(bquote(bartc(y, z, .(confounders), data = d))),
      "has 'z' in it but is the same at both treatments"
    )
  }
  expect_equal(
    givenOf(amongFit(quote(bartc(
      y,
      z,
      subset(d, select = -c(y, z)),
      data = d
    )))),
    givenOf(amongFit(quote(bartc(y, z, . - y, data = d))))
  )
})

test_that("confounders taken from the data by a call are its columns", {
  E <- amongData[c("y", "z", "x1", "x2")]
  ok <- E$x2 < 1
  new <- E[1:6, c("x1", "x2")]
  clean <- quote(bartc(y, z, x1 + x2, data = E))
  isTreatment <- leftOut("'z'")
  ## as dplyr has it
  select <- function(x, ...) {
    at <- as.list(stats::setNames(seq_along(x), names(x)))
    x[unlist(eval(substitute(list(...)), at))]
  }
  forms <- list(
    list(quote(subset(E, select = -c(y, z)))),
    list(quote(select(E, -y, -z))),
    list(quote(select(E, "x1", "x2"))),
    list(quote(within(E, rm(y, z)))),
    list(quote(transform(E, y = NULL, z = NULL))),
    list(quote(E[!(names(E) %in% c("y", "z"))])),
    list(quote(E[, -(1:2)])),
    list(quote(as.matrix(E[c("x1", "x2")]))),
    list(quote(with(E, cbind(x1, x2)))),
    list(quote(model.matrix(z ~ x1 + x2, E)[, -1])),
    list(quote(model.matrix(~ . - y - z, E)[, -1])),
    list(quote(model.matrix(~ x1 + x2 + z, E)[, -1]), isTreatment),
    list(quote(cbind(E[c("x1", "x2")], arm = E$z)), leftOut("'arm'")),
    list(quote(E[c("x1", "x2", "z")]), isTreatment)
  )
  for (form in forms) {
    for (call in list(
      bquote(bartc(E$y, E$z, .(form[[1L]]), keepTrees = TRUE)),
      bquote(bartc(y, z, .(form[[1L]]), data = E, keepTrees = TRUE))
    )) {
      info <- deparse1(call)
      if (!is.null(call$data) && identical(form[[1L]][[1L]], quote(cbind))) {
        next
      }
      byHand <- clean
      byHand$keepTrees <- TRUE
      byHand <- amongFit(byHand)
      fit <- warned(amongFit(call))
      expect_identical(fit$said, as.character(unlist(form[-1L])), info = info)
      expect_equal(givenOf(fit$value), givenOf(byHand), info = info)
      expect_equal(
        predict(fit$value, new, type = "icate"),
        predict(byHand, new, type = "icate"),
        info = info
      )
    }
  }
  fit <- quote(bartc(E$y[ok], E$z[ok], model.matrix(~ x1 + x2, E)[ok, -1]))
  byHand <- quote(bartc(y, z, x1 + x2, data = E[ok, ]))
  expect_equal(givenOf(amongFit(fit)), givenOf(amongFit(byHand)))

  ## an earlier treatment of the same units, and one that is of other rows
  before <- data.frame(z = rep(0:1, 40L), x2 = E$x2)
  groups <- data.frame(z = c(0, 1, 1, 0))
  g <- rep(1:4, 20L)
  fits <- lapply(
    list(
      quote(bartc(E$y, E$z, data.frame(a = E$x1, b = before$z * before$x2))),
      quote(bartc(E$y, E$z, cbind(a = E$x1, b = groups$z[g])))
    ),
    function(call) amongFit(call)
  )
  b <- before$z * E$x2
  expect_equal(
    givenOf(fits[[1L]]),
    givenOf(amongFit(quote(bartc(E$y, E$z, data.frame(a = E$x1, b = b)))))
  )
  b <- groups$z[g]
  expect_equal(
    givenOf(fits[[2L]]),
    givenOf(amongFit(quote(bartc(E$y, E$z, data.frame(a = E$x1, b = b)))))
  )
})

test_that("rows picked by the treatment are those of its confounders", {
  E <- amongData[c("y", "z", "x1", "x2")]
  ## a third arm, and a missing treatment
  E$arm <- replace(c("A", "B")[E$z + 1], c(4, 9, 30), "C")
  M <- E
  M$z[c(3, 8, 21)] <- NA
  forms <- list(
    list(quote(M), quote(z), quote(!is.na(M$z))),
    list(quote(M), quote(z), quote(complete.cases(M))),
    list(quote(M), quote(z), quote(M$z %in% 0:1)),
    list(quote(E), quote(arm), quote(E$arm != "C"))
  )
  for (form in forms) {
    of <- list(d = form[[1L]], z = form[[2L]], i = form[[3L]])
    of$treatment <- call("factor", call("[", call("$", of$d, of$z), of$i))
    fit <- function(confounders) {
      of$x <- confounders
      amongFit(do.call(
        bquote,
        list(quote(bartc(.(d)$y[.(i)], .(treatment), .(x))), of)
      ))
    }
    info <- deparse1(of$i)
    ok <- eval(of$i)
    x1 <- E$x1[ok]
    x2 <- E$x2[ok]
    expect_silent(
      picked <- fit(bquote(.(d)[.(i), c("x1", "x2")], of))
    )
    byHand <- fit(quote(data.frame(x1, x2)))
    expect_equal(givenOf(picked), givenOf(byHand), info = info)
    ## and a product with it stops as before
    products <- bquote(
      model.matrix(~ x1 * .(z), .(d))[, -1][.(i)[!is.na(.(d)$z)], ],
      of
    )
    expect_error(
      suppressWarnings(fit(products)),
      "is the same at both treatments",
      info = info
    )
  }
})

test_that("a call that computes a column from the treatment stops", {
  E <- amongData[c("y", "z", "x1", "x2")]
  ok <- E$x2 < 1
  products <- alist(
    model.matrix(~ x1 * z, E)[, -1],
    with(E, cbind(x1, zx = z * x1))[, 1:2],
    transform(E, v = z * x1)[c("x1", "v")],
    within(E, v <- z * x1)[c("x1", "v")],
    ## the same where every row has the other treatment, and not where some have
    cbind(x1 = E$x1, r = resid(lm(x2 ~ z, E))),
    model.matrix(y ~ .^2, E)[, -1]
  )
  calls <- c(
    lapply(products, function(e) bquote(bartc(E$y, E$z, .(e)))),
    lapply(products[1:5], function(e) bquote(bartc(y, z, .(e), data = E))),
    lapply(products[1:5], function(e) bquote(bartc(E$y, E$z == 1, .(e)))),
    alist(
      bartc(E$y[ok], E$z[ok], model.matrix(~ x1 * z, E)[ok, -1]),
      bartc(E[ok, ]$y, E[ok, ]$z, model.matrix(~ x1 * z, E)[ok, -1])
    )
  )
  for (call in calls) {
    expect_error(
      suppressWarnings(amongFit(call)),
      "has 'z' in it but is the same at both treatments; use the column 'z' itself",
      fixed = TRUE,
      info = deparse1(call)
    )
  }
})

test_that("a matrix with a column without a name is without the treatment", {
  y <- amongData$y
  z <- amongData$z
  x1 <- amongData$x1
  x2 <- amongData$x2
  expect_left_out(
    quote(bartc(y, z, cbind(x1, z, x2^2))),
    leftOut("'z'"),
    quote(bartc(y, z, cbind(x1, x2^2)))
  )
})

test_that("a power of one variable is that variable, as in lm", {
  expect_equal(
    givenOf(amongFit(quote(bartc(y, z, x1 + x1^2 + x2^2, data = amongData)))),
    givenOf(amongFit(quote(bartc(y, z, x1 + x2, data = amongData))))
  )
})

test_that("groups that read the treatment as data$z are not in the scores", {
  d <- amongData
  hasStan4bart <- requireNamespace("stan4bart", quietly = TRUE)
  for (use.ranef in c(if (hasStan4bart) TRUE, FALSE)) {
    fits <- lapply(alist(paste(d$z, g), paste(z, g)), function(groups) {
      expect_message(
        fit <- amongFit(bquote(bartc(
          y,
          z,
          x1,
          data = d,
          group.by = .(groups),
          use.ranef = .(use.ranef)
        ))),
        "does not have 'g'"
      )
      fit
    })
    expect_equal(fits[[1L]]$p.score, fits[[2L]]$p.score)
    ## a column of another table that has the treatment's name is a group
    other <- data.frame(z = d$g)
    fits <- lapply(
      alist(bartc(d$y, d$z, d["x1"]), bartc(y, z, x1, data = d)),
      function(call) {
        call$use.ranef <- use.ranef
        lapply(alist(other$z, d$g), function(groups) {
          call$group.by <- groups
          expect_silent(fit <- amongFit(call))
          fit$p.score
        })
      }
    )
    for (scores in fits) {
      expect_equal(scores[[1L]], scores[[2L]])
      expect_equal(scores[[1L]], fits[[2L]][[1L]])
    }
  }
  skip_if_not_installed("stan4bart", "0.0-14")
  fits <- lapply(alist(paste(d$z, g), paste(z, g)), function(groups) {
    call <- bquote(bartc(y, z, x1, data = d, group.by = .(groups)))
    suppressMessages(amongFit(call))
  })
  ## as a column made beforehand is, where each clinic lies in one arm
  d$clinic <- paste(d$z, d$g)
  expect_silent(
    fit <- amongFit(quote(bartc(y, z, x1, data = d, group.by = clinic)))
  )
  expect_false(isTRUE(all.equal(fit$p.score, fits[[1L]]$p.score)))
})

test_that("groups in the confounders and groups that are the treatment stop", {
  d <- amongData
  expect_error(
    amongFit(quote(bartc(y, z, x1 + (1 | g), data = d))),
    "'confounders' cannot have groups.*'parametric'.*'group.by'"
  )
  for (group in alist(z, factor(1 - z), ifelse(z == 1, "a", "b"))) {
    for (fixed in list(TRUE, FALSE)) {
      expect_error(
        amongFit(bquote(bartc(
          y,
          z,
          x1,
          data = d,
          group.by = .(group),
          use.ranef = .(fixed)
        ))),
        "'group.by' has one group for the treated and one for the untreated"
      )
    }
  }
  expect_error(
    amongFit(quote(bartc(
      y,
      z,
      x1 + paste(z, g),
      data = d,
      group.by = paste(z, g),
      use.ranef = FALSE
    ))),
    "'paste(z, g)' is 'group.by' and a term as well",
    fixed = TRUE
  )
})

test_that("what the confounders cannot have is named before a model is fit", {
  d <- amongData
  refused <- function(expr, text) {
    expect_error(
      testthat::with_mocked_bindings(
        amongFit(expr),
        fitPropensity = function(...) stop("the scores were fit"),
        .package = "bartCause"
      ),
      text,
      fixed = TRUE,
      info = deparse1(expr)
    )
  }
  refused(
    quote(bartc(y, z, x1 + z:x2, data = d)),
    "'z:x2' is read as an interaction; name each variable, as in x1 + x2"
  )
  refused(
    quote(bartc(y, z, x1 + x2^z, data = d)),
    "'x2^z' is read as an interaction; write I(x2^z) if it is arithmetic, or name"
  )
  refused(
    quote(bartc(y, z, 0.5 * x1 + x2, data = d)),
    "'0.5 * x1' is read as an interaction; write I(0.5 * x1) if it is arithmetic"
  )
  refused(
    quote(bartc(y, z, x1 + cut(z * x1, 3), data = d)),
    "Work out before the call what it takes from the other rows"
  )
  ## a treatment of another table is not computed from the data's column of its name
  other <- d
  d$z <- d$x2 + 1
  expect_silent(amongFit(quote(bartc(y, other$z, x1 + z, data = d))))
})

test_that("a data frame written out beside 'data' is its columns", {
  d <- amongData
  byHand <- quote(bartc(y, z, x1 + x2, data = d))
  for (expr in alist(
    bartc(y, z, d[c("x1", "x2")], data = d),
    bartc(y, z, data.frame(x1, x2), data = d),
    bartc(y, z, subset(d, select = c(x1, x2)), data = d)
  )) {
    expect_left_out(expr, character(), byHand)
  }
})

test_that("get() in a term is read where the term was written, as lm does", {
  d <- amongData
  k <- 3
  byHand <- quote(bartc(y, z, x1 + I(3 * x2), data = d, keepTrees = TRUE))
  for (term in alist(
    I(get("k") * x2),
    I(get0("k", ifnotfound = 0) * x2)
  )) {
    fit <- suppressWarnings(amongFit(
      bquote(bartc(y, z, x1 + .(term), data = d, keepTrees = TRUE))
    ))
    expect_equal(givenOf(fit), givenOf(amongFit(byHand)))
    expect_error(
      predict(fit, d[1:3, ], type = "mu.1"),
      "can't be used with new rows"
    )
  }
})

test_that("update and step work on the propensity fit of a call with 'data'", {
  d <- amongData
  fit <- amongFit(quote(bartc(y, z, x1 + x2, data = d, method.trt = "glm")))
  smaller <- update(fit$fit.trt, . ~ . - x2)
  expect_equal(coef(smaller), coef(glm(z ~ x1, binomial, d)))
  expect_s3_class(step(fit$fit.trt, trace = 0), "glm")
  ## the rows that a subset left are the fit's own
  fit <- amongFit(quote(
    bartc(y, z, x1 + x2, data = d, subset = x2 > 0, method.trt = "glm")
  ))
  expect_false(identical(getCall(fit$fit.trt)$data, quote(d)))
})

test_that("a lone cbind with the treatment in it is told to be written as terms", {
  d <- amongData
  expect_error(
    amongFit(quote(bartc(y, z, cbind(x1, x2, z * x1), data = d))),
    "as 'cbind(x1, x2, z * x1)' does; write its columns as terms, x1 + x2 + I(z * x1)",
    fixed = TRUE
  )
})

test_that("a fit with groups loads stan4bart before it is read", {
  skip_if_not_installed("stan4bart")
  d <- amongData
  fit <- suppressMessages(amongFit(quote(
    bartc(y, z, x1, data = d, group.by = g, bart_args = list(keepTrees = TRUE))
  )))
  for (read in alist(
    extract(fit, "sigma"),
    fit$fit.rsp,
    fit[["fit.trt"]],
    predict(fit, d, type = "mu")
  )) {
    isLoaded <- FALSE
    testthat::with_mocked_bindings(
      eval(read),
      requireStan4bart = function() isLoaded <<- TRUE,
      .package = "bartCause"
    )
    expect_true(isLoaded, info = deparse1(read))
  }
})

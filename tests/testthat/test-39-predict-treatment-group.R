context(
  "predict at a treatment written as an expression, a logical treatment, and the groups of newdata"
)

set.seed(39)
ptN <- 80L
ptData <- data.frame(
  x1 = rnorm(ptN),
  x2 = rnorm(ptN),
  g = factor(rep_len(letters[1:4], ptN))
)
ptData$z <- rbinom(ptN, 1L, pnorm(0.5 * ptData$x1))
ptData$y <- ptData$x1 + ptData$z + as.integer(ptData$g) / 4 + rnorm(ptN, 0, 0.5)
ptData$zPositive <- ptData$z > 0
ptNew <- ptData[1:12, c("x1", "x2", "z", "g")]

ptFit <- function(treatment, ..., confounders = quote(x1)) {
  eval(
    as.call(c(
      list(
        quote(bartc),
        quote(y),
        treatment,
        confounders,
        data = quote(ptData)
      ),
      list(...),
      list(
        n.samples = 20L,
        n.burn = 10L,
        n.trees = 10L,
        n.chains = 1L,
        n.threads = 1L,
        seed = 3L,
        verbose = FALSE,
        keepTrees = TRUE
      )
    )),
    parent.frame()
  )
}

test_that("predict sets a treatment written as an expression in the design, not from the columns it names", {
  fit <- ptFit(quote(z > 0))
  columnFit <- ptFit(quote(zPositive))
  for (type in c("mu.0", "mu.1", "icate")) {
    expect_equal(
      unname(predict(fit, ptNew, type = type)),
      unname(predict(columnFit, ptNew, type = type)),
      info = type
    )
  }
  expect_equal(
    predict(fit, ptNew, type = "mu.1") - predict(fit, ptNew, type = "mu.0"),
    predict(fit, ptNew, type = "icate")
  )
  ## the variables of the expression are not needed to predict at a treatment
  expect_equal(
    predict(fit, ptNew[, c("x1", "x2")], type = "mu.0"),
    predict(fit, ptNew, type = "mu.0")
  )
})

test_that("predict at a treatment fit as a logical gives it FALSE and TRUE on the stan4bart routes", {
  skip_if_not_installed("stan4bart", "0.0-14")
  for (route in list(list(parametric = quote(x2)), list(group.by = quote(g)))) {
    for (treatment in c("zPositive", "z > 0")) {
      info <- paste(names(route), treatment)
      fit <- do.call(ptFit, c(list(str2lang(treatment)), route), quote = TRUE)
      mu.0 <- predict(fit, ptNew, group.by = ptNew$g, type = "mu.0")
      mu.1 <- predict(fit, ptNew, group.by = ptNew$g, type = "mu.1")
      expect_equal(
        mu.1 - mu.0,
        predict(fit, ptNew, group.by = ptNew$g, type = "icate"),
        info = info
      )
      expect_equal(
        dim(predict(fit, ptNew, group.by = ptNew$g, type = "ite")),
        dim(mu.0),
        info = info
      )
      ## the rows' own predictions are those at the treatment they got
      mu <- predict(
        fit,
        cbind(ptNew, zPositive = ptNew$z > 0),
        group.by = ptNew$g,
        type = "mu"
      )
      expect_equal(
        as.vector(mu),
        as.vector(ifelse(rep(ptNew$z > 0, each = nrow(mu)), mu.1, mu.0)),
        info = info
      )
    }
  }
})

test_that("predict reads the groups of the new rows from newdata, or refuses naming group.by", {
  skip_if_not_installed("stan4bart", "0.0-14")
  for (use.ranef in c(TRUE, FALSE)) {
    info <- paste("use.ranef", use.ranef)
    fit <- ptFit(quote(z), group.by = quote(g), use.ranef = use.ranef)
    expect_equal(
      predict(fit, ptNew),
      predict(fit, ptNew, group.by = ptNew$g),
      info = info
    )
    expect_equal(
      predict(fit, ptNew, type = "mu.0"),
      predict(fit, ptNew, group.by = ptNew$g, type = "mu.0"),
      info = info
    )
    expect_error(
      predict(fit, ptNew[, c("x1", "x2", "z")]),
      "the fit is grouped by group.by = g, which newdata does not hold",
      fixed = TRUE,
      info = info
    )
  }
})

test_that("the grouping factor's column as a fixed effect is found whatever its name, in both models", {
  ptData[["my g"]] <- ptData$g
  plain <- ptFit(quote(z), group.by = quote(g), use.ranef = FALSE)
  named <- ptFit(quote(z), group.by = quote(`my g`), use.ranef = FALSE)
  ptBare <- ptNew[, c("x1", "z")]
  for (type in c("mu", "mu.0", "p.score")) {
    expect_equal(
      predict(named, ptBare, group.by = ptNew$g, type = type),
      predict(plain, ptBare, group.by = ptNew$g, type = type),
      info = type
    )
  }
})

test_that("a character column under factors = \"indicators\" predicts as its factor does, whatever the number of its values", {
  values <- list(
    one = rep("k", ptN),
    two = rep_len(c("k", "m"), ptN),
    four = as.character(ptData$g)
  )
  rows <- seq_len(nrow(ptNew))
  for (name in names(values)) {
    ptData$ch <- values[[name]]
    ptData$fa <- factor(ptData$ch)
    for (role in c("group.by", "confounder")) {
      predictions <- lapply(c("ch", "fa"), function(column) {
        # the response fit is built from a data object, which ignores factors
        fit <- withCallingHandlers(
          if (role == "group.by") {
            ptFit(
              quote(z),
              group.by = as.name(column),
              use.ranef = FALSE,
              factors = "indicators"
            )
          } else {
            ptFit(
              quote(z),
              group.by = quote(g),
              use.ranef = FALSE,
              factors = "indicators",
              confounders = call("+", quote(x1), as.name(column))
            )
          },
          warning = function(w) {
            if (
              conditionMessage(w) ==
                paste0(
                  "if data supplied as dbartsData, remaining arguments are ",
                  "ignored: 'factors'"
                )
            ) {
              invokeRestart("muffleWarning")
            }
          }
        )
        newData <- if (role == "group.by") {
          ptNew[, c("x1", "z")]
        } else {
          cbind(ptNew[, c("x1", "z")], ptData[rows, column, drop = FALSE])
        }
        groups <- if (role == "group.by") ptData[[column]][rows] else ptNew$g
        lapply(
          c(mu = "mu", mu.0 = "mu.0", p.score = "p.score"),
          function(type) {
            predict(fit, newData, group.by = groups, type = type)
          }
        )
      })
      info <- paste(name, role)
      expect_true(all(is.finite(unlist(predictions[[1L]]))), info = info)
      expect_equal(predictions[[1L]], predictions[[2L]], info = info)
    }
  }
})

test_that("a treatment written as an expression is a column of its own beside a factor confounder, on the dbarts route", {
  fit <- eval(quote(bartc(
    y,
    z > 0,
    x1 + g,
    data = ptData,
    n.samples = 20L,
    n.burn = 10L,
    n.trees = 10L,
    n.chains = 1L,
    n.threads = 1L,
    seed = 3L,
    verbose = FALSE,
    keepTrees = TRUE
  )))
  columnFit <- eval(quote(bartc(
    y,
    zPositive,
    x1 + g,
    data = ptData,
    n.samples = 20L,
    n.burn = 10L,
    n.trees = 10L,
    n.chains = 1L,
    n.threads = 1L,
    seed = 3L,
    verbose = FALSE,
    keepTrees = TRUE
  )))
  expect_equal(fit$name.trt, "z...0")
  expect_equal(fit$mu.hat.obs, columnFit$mu.hat.obs)
  expect_equal(
    unname(predict(fit, ptNew, type = "mu")),
    unname(predict(columnFit, cbind(ptNew, zPositive = ptNew$z > 0)))
  )
  for (type in c("mu.0", "mu.1", "icate", "ite", "y.0", "y.1")) {
    set.seed(1)
    prediction <- predict(fit, ptNew, type = type)
    set.seed(1)
    expect_equal(
      unname(prediction),
      unname(predict(columnFit, ptNew, type = type)),
      info = type
    )
  }
})

test_that("predict finds the new rows' groups where it is called when newdata does not hold them", {
  fit <- ptFit(quote(z), group.by = quote(g), use.ranef = FALSE)
  rows <- ptNew[, c("x1", "x2", "z")]
  predictWithGroups <- function(groups) {
    g <- groups
    predict(fit, rows)
  }
  expect_equal(
    predictWithGroups(ptNew$g),
    predict(fit, rows, group.by = ptNew$g)
  )
})

test_that("predict on a grouped fit that keeps no call names keepCall where it needs the call", {
  fit <- ptFit(
    quote(z),
    group.by = quote(g),
    use.ranef = FALSE,
    keepCall = FALSE
  )
  expect_error(
    predict(fit, ptNew),
    "the fit keeps no call (keepCall = FALSE)",
    fixed = TRUE
  )
  expect_error(
    predict(fit, ptNew, group.by = ptNew$g),
    "which it does not keep (keepCall = FALSE)",
    fixed = TRUE
  )
  expect_equal(
    predict(fit, ptNew[, c("x1", "x2", "z")], group.by = ptNew$g),
    predict(ptFit(quote(z), group.by = quote(g), use.ranef = FALSE), ptNew)
  )
})

test_that("a treatment written as an expression is named for it without data too, so predict evaluates it", {
  set.seed(7)
  x1 <- rnorm(ptN)
  z <- rbinom(ptN, 3L, pnorm(0.3 * x1))
  y <- x1 + (z > 1) + rnorm(ptN, 0, 0.5)
  noData <- bartc(
    y,
    z > 1,
    x1,
    n.samples = 20L,
    n.burn = 10L,
    n.trees = 10L,
    n.chains = 1L,
    n.threads = 1L,
    seed = 3L,
    verbose = FALSE,
    keepTrees = TRUE
  )
  withData <- bartc(
    y,
    z > 1,
    x1,
    data = data.frame(x1, z, y),
    n.samples = 20L,
    n.burn = 10L,
    n.trees = 10L,
    n.chains = 1L,
    n.threads = 1L,
    seed = 3L,
    verbose = FALSE,
    keepTrees = TRUE
  )
  expect_equal(noData$name.trt, "z...1")
  expect_equal(withData$name.trt, "z...1")
  ## newdata gives the variable z, here not 0/1, and predict computes z > 1
  ## from it: the same as the fit's own column given directly. The two fits
  ## differ in their design's column order, so their draws are not compared
  newZ <- c(0, 1, 2, 3, 2, 0)
  for (fit in list(noData, withData)) {
    confounder <- setdiff(
      colnames(fit$data.rsp@x),
      c(fit$name.trt, fit$name.p.score)
    )
    rows <- setNames(data.frame(x1[1:6], newZ), c(confounder, "z"))
    columns <- setNames(
      data.frame(x1[1:6], newZ > 1),
      c(confounder, fit$name.trt)
    )
    expect_equal(
      predict(fit, rows, type = "mu"),
      predict(fit, columns, type = "mu")
    )
    expect_false(isTRUE(all.equal(
      predict(fit, rows, type = "mu"),
      predict(
        fit,
        setNames(data.frame(x1[1:6], newZ), c(confounder, fit$name.trt)),
        type = "mu"
      )
    )))
  }
})

test_that("a treatment wrapped in I() fits as the treatment it wraps, with the same draws, on every route", {
  routes <- list(
    bart = list(),
    glm = list(method.trt = "glm"),
    none = list(method.trt = "none")
  )
  if (
    requireNamespace("stan4bart", quietly = TRUE) &&
      packageVersion("stan4bart") >= "0.0-14"
  ) {
    routes <- c(
      routes,
      list(
        parametric = list(parametric = quote(x2)),
        ranef = list(group.by = quote(g), use.ranef = TRUE)
      )
    )
  }
  for (route in names(routes)) {
    plain <- do.call(
      ptFit,
      c(list(quote(z > 0)), routes[[route]]),
      quote = TRUE
    )
    wrapped <- do.call(
      ptFit,
      c(list(quote(I(z > 0))), routes[[route]]),
      quote = TRUE
    )
    expect_equal(wrapped$name.trt, plain$name.trt, info = route)
    expect_identical(
      unname(wrapped$mu.hat.obs),
      unname(plain$mu.hat.obs),
      info = route
    )
    expect_identical(
      unname(wrapped$mu.hat.cf),
      unname(plain$mu.hat.cf),
      info = route
    )
    expect_identical(
      summary(wrapped)$estimates,
      summary(plain)$estimates,
      info = route
    )
    expect_equal(
      unname(predict(wrapped, ptNew, type = "mu")),
      unname(predict(plain, ptNew, type = "mu")),
      info = route
    )
  }
  ## an I() of a treatment that is not binary is still refused
  expect_error(ptFit(quote(I(x1))), "treatment must be binary")
  expect_error(ptFit(quote(I(z + 1))), "treatment must be binary")
})

test_that("I() around a two-level factor treatment is the factor, its draws and its refusals the same", {
  ptData$zf <- factor(ptData$z, labels = c("a", "b"))
  for (route in list(
    list(),
    list(method.trt = "glm"),
    list(method.trt = "none"),
    list(group.by = quote(g), use.ranef = FALSE)
  )) {
    plain <- do.call(ptFit, c(list(quote(zf)), route), quote = TRUE)
    wrapped <- do.call(ptFit, c(list(quote(I(zf))), route), quote = TRUE)
    info <- paste(names(route), collapse = ",")
    expect_identical(wrapped$p.score, plain$p.score, info = info)
    expect_identical(
      unname(wrapped$mu.hat.obs),
      unname(plain$mu.hat.obs),
      info = info
    )
    expect_identical(
      summary(wrapped)$estimates,
      summary(plain)$estimates,
      info = info
    )
    expect_equal(wrapped$name.trt, "zf", info = info)
  }
  ## the propensity scores are probabilities, as the factor's are
  expect_true(all(wrapped$p.score > 0 & wrapped$p.score < 1))
})

test_that("predict on a fit made without data gives the treatment the class the fit stored it as", {
  skip_if_not_installed("stan4bart", "0.0-14")
  x1 <- ptData$x1
  x2 <- ptData$x2
  z <- ptData$z
  y <- ptData$y
  fit <- bartc(
    y,
    z > 0,
    x1,
    parametric = x2,
    n.samples = 20L,
    n.burn = 10L,
    n.trees = 10L,
    n.chains = 1L,
    n.threads = 1L,
    seed = 3L,
    verbose = FALSE,
    bart_args = list(keepTrees = TRUE)
  )
  expect_true(is.numeric(fit$fit.rsp$frame[[fit$name.trt]]))
  rows <- c(which(z == 1)[1:3], which(z == 0)[1:3])
  fromExpression <- data.frame(z = z[rows], V1 = x2[rows], V1_bart = x1[rows])
  asColumn <- data.frame(
    z...0 = as.numeric(z[rows] > 0),
    V1 = x2[rows],
    V1_bart = x1[rows]
  )
  for (type in c("mu", "y")) {
    set.seed(1)
    expected <- predict(fit, asColumn, type = type)
    set.seed(1)
    expect_equal(
      predict(fit, fromExpression, type = type),
      expected,
      info = type
    )
    asColumn$z...0 <- z[rows] > 0
    set.seed(1)
    expect_equal(predict(fit, asColumn, type = type), expected, info = type)
    asColumn$z...0 <- as.numeric(z[rows] > 0)
  }
  ## the treatment model's columns are named in its refusal
  expect_error(
    predict(fit, data.frame(x1 = x1[1:4]), type = "p.score"),
    "newdata lacks the columns 'V1', 'V1_bart' of the treatment model",
    fixed = TRUE
  )
})

test_that("predict on a stan4bart fit made without data names the columns newdata lacks", {
  skip_if_not_installed("stan4bart", "0.0-14")
  x1 <- ptData$x1
  x2 <- ptData$x2
  z <- ptData$z
  y <- ptData$y
  fit <- bartc(
    y,
    z,
    x1,
    parametric = x2,
    n.samples = 20L,
    n.burn = 10L,
    n.trees = 10L,
    n.chains = 1L,
    n.threads = 1L,
    seed = 3L,
    verbose = FALSE,
    bart_args = list(keepTrees = TRUE)
  )
  expect_equal(names(fit$data.rsp), c("y", "z", "ps", "V1", "V1_bart"))
  expect_error(
    predict(fit, data.frame(V1 = x1[1:4], x2 = x2[1:4], z = z[1:4])),
    "newdata lacks the column 'V1_bart' of the response model",
    fixed = TRUE
  )
  ## named as the fit names them, the rows predict
  expect_equal(
    dim(predict(fit, data.frame(V1 = x2[1:4], V1_bart = x1[1:4], z = z[1:4]))),
    c(20L, 4L)
  )
  ## a variable of the lacking name outside newdata is not read
  V1_bart <- x1[1:4]
  expect_error(
    predict(fit, data.frame(V1 = x2[1:4], z = z[1:4])),
    "lacks the column 'V1_bart'",
    fixed = TRUE
  )
})

test_that("a two-level factor treatment fits as its 0/1 coding on every route, and predict codes newdata's by its levels", {
  ptData$zf <- factor(ptData$z, labels = c("control", "treated"))
  outside <- I(ptData$zf)
  routes <- list(
    list(),
    list(method.trt = "glm"),
    list(group.by = quote(g), use.ranef = FALSE)
  )
  if (
    requireNamespace("stan4bart", quietly = TRUE) &&
      packageVersion("stan4bart") >= "0.0-14"
  ) {
    routes <- c(
      routes,
      list(
        list(group.by = quote(g)),
        list(parametric = quote(x2)),
        list(parametric = quote(x2), method.trt = "none")
      )
    )
  }
  newFactor <- ptNew
  newFactor$zf <- ptData$zf[1:12]
  newLabels <- newFactor
  newLabels$zf <- as.character(newLabels$zf)
  for (route in routes) {
    info <- paste(names(route), collapse = ",")
    numeric <- do.call(ptFit, c(list(quote(z)), route), quote = TRUE)
    for (treatment in list(quote(zf), quote(I(zf)), quote(outside))) {
      fit <- do.call(ptFit, c(list(treatment), route), quote = TRUE)
      expect_identical(fit$p.score, numeric$p.score, info = info)
      expect_identical(
        unname(fit$mu.hat.obs),
        unname(numeric$mu.hat.obs),
        info = info
      )
      expect_identical(
        unname(fit$mu.hat.cf),
        unname(numeric$mu.hat.cf),
        info = info
      )
      expect_identical(
        summary(fit)$estimates,
        summary(numeric)$estimates,
        info = info
      )
    }
    fit <- do.call(ptFit, c(list(quote(zf)), route), quote = TRUE)
    expect_equal(fit$name.trt, "zf", info = info)
    expect_equal(fit$levels.trt, c("control", "treated"), info = info)
    for (type in c("mu", "y", "icate")) {
      set.seed(1)
      expected <- predict(numeric, ptNew, type = type)
      set.seed(1)
      expect_equal(
        unname(predict(fit, newFactor, type = type)),
        unname(expected),
        info = paste(info, type)
      )
      set.seed(1)
      expect_equal(
        unname(predict(fit, newLabels, type = type)),
        unname(expected),
        info = paste(info, type)
      )
    }
  }
  newLabels$zf[1L] <- "placebo"
  expect_error(
    predict(fit, newLabels),
    "other than the levels it was fit with, 'control' and 'treated'",
    fixed = TRUE
  )
  expect_error(
    predict(fit, newLabels, type = "y"),
    "other than the levels it was fit with",
    fixed = TRUE
  )
  ## the types that set the treatment are not refused
  for (type in c("mu.0", "mu.1", "icate")) {
    set.seed(1)
    expected <- predict(fit, newFactor, type = type)
    set.seed(1)
    expect_equal(predict(fit, newLabels, type = type), expected, info = type)
  }
})

test_that("a factor treatment's levels with no modeled row are dropped, and the second in use is treated", {
  ptData$zf <- factor(
    ptData$z,
    levels = c(0, 1, 2),
    labels = c("control", "treated", "other")
  )
  numeric <- ptFit(quote(z))
  expect_silent(fit <- ptFit(quote(zf)))
  expect_identical(fit$levels.trt, c("control", "treated"))
  expect_identical(fit$p.score, numeric$p.score)
  expect_identical(unname(fit$mu.hat.obs), unname(numeric$mu.hat.obs))
  expect_identical(summary(fit)$estimates, summary(numeric)$estimates)
  ## the order of the levels in use is kept, whatever the order of the others
  ptData$zr <- factor(
    ptData$z,
    levels = c(1, 2, 0),
    labels = c("treated", "other", "control")
  )
  ptData$zInverse <- 1 - ptData$z
  fit <- ptFit(quote(zr))
  inverse <- ptFit(quote(zInverse))
  expect_identical(fit$levels.trt, c("treated", "control"))
  expect_identical(fit$p.score, inverse$p.score)
  expect_identical(unname(fit$mu.hat.cf), unname(inverse$mu.hat.cf))
  ## a level that only rows left out hold
  ptData$zf[1L] <- "other"
  fit <- ptFit(quote(zf), subset = quote(-1L))
  expect_identical(fit$levels.trt, c("control", "treated"))
  expect_identical(fit$p.score, ptFit(quote(z), subset = quote(-1L))$p.score)
  ## a level in use that is not two is still refused
  expect_error(
    ptFit(quote(zf)),
    "treatment must be binary and not missing: 0/1 or logical, or a factor of two levels$"
  )
  ptData$zf[1L] <- "treated"
  expect_error(
    ptFit(quote(zf), subset = quote(z == 1)),
    "or a factor of two levels$"
  )
})

test_that("a subset of a three-arm trial fits, on the bart, bcf and stan4bart routes, as the two arms' 0/1 coding", {
  ptData$arm <- factor(
    ifelse(ptData$g == "d", "low", ifelse(ptData$z == 1, "treated", "control")),
    levels = c("low", "control", "treated")
  )
  routes <- list(
    list(),
    list(method.trt = "glm"),
    list(method.trt = "none"),
    list(method.rsp = "bcf")
  )
  if (
    requireNamespace("stan4bart", quietly = TRUE) &&
      packageVersion("stan4bart") >= "0.0-14"
  ) {
    routes <- c(
      routes,
      list(
        list(group.by = quote(g)),
        list(parametric = quote(x2)),
        list(parametric = quote(x2), method.trt = "none")
      )
    )
  }
  for (route in routes) {
    info <- paste(
      names(route),
      unlist(lapply(route, function(x) if (is.character(x)) x else "")),
      collapse = ","
    )
    expected <- do.call(
      ptFit,
      c(list(quote(z), subset = quote(g != "d")), route),
      quote = TRUE
    )
    expect_silent(
      fit <- do.call(
        ptFit,
        c(list(quote(arm), subset = quote(arm != "low")), route),
        quote = TRUE
      )
    )
    expect_identical(fit$levels.trt, c("control", "treated"), info = info)
    expect_identical(fit$name.trt, "arm", info = info)
    expect_identical(fit$p.score, expected$p.score, info = info)
    expect_identical(
      unname(fit$mu.hat.obs),
      unname(expected$mu.hat.obs),
      info = info
    )
    expect_identical(
      unname(fit$mu.hat.cf),
      unname(expected$mu.hat.cf),
      info = info
    )
    expect_identical(
      summary(fit)$estimates,
      summary(expected)$estimates,
      info = info
    )
  }
  ## newdata at the arm left out is not read as an untreated row
  fit <- ptFit(quote(arm), subset = quote(arm != "low"))
  newArms <- ptData[1:6, c("x1", "x2", "arm")]
  expect_equal(
    dim(predict(fit, newArms[newArms$arm != "low", ], type = "mu")),
    c(20L, sum(newArms$arm != "low"))
  )
  expect_error(
    predict(fit, newArms, type = "mu"),
    "other than the levels it was fit with, 'control' and 'treated'",
    fixed = TRUE
  )
  expect_error(
    predict(fit, newArms, type = "y"),
    "other than the levels it was fit with",
    fixed = TRUE
  )
  ## without data, and through a wrapper's dots
  wrapper <- function(...) {
    bartc(
      ...,
      n.samples = 20L,
      n.burn = 10L,
      n.trees = 10L,
      n.chains = 1L,
      n.threads = 1L,
      seed = 3L,
      verbose = FALSE
    )
  }
  y <- ptData$y
  x1 <- ptData$x1
  arm <- ptData$arm
  fitNoData <- bartc(
    y,
    arm,
    x1,
    subset = arm != "low",
    n.samples = 20L,
    n.burn = 10L,
    n.trees = 10L,
    n.chains = 1L,
    n.threads = 1L,
    seed = 3L,
    verbose = FALSE
  )
  z <- ptData$z
  g <- ptData$g
  expected <- bartc(
    y,
    z,
    x1,
    subset = g != "d",
    n.samples = 20L,
    n.burn = 10L,
    n.trees = 10L,
    n.chains = 1L,
    n.threads = 1L,
    seed = 3L,
    verbose = FALSE
  )
  expect_identical(fitNoData$levels.trt, c("control", "treated"))
  expect_identical(fitNoData$p.score, expected$p.score)
  expect_identical(unname(fitNoData$mu.hat.obs), unname(expected$mu.hat.obs))
  fitDots <- wrapper(y, arm, x1, subset = arm != "low")
  expect_identical(fitDots$levels.trt, c("control", "treated"))
  expect_identical(fitDots$name.trt, fitNoData$name.trt)
  expect_identical(fitDots$p.score, fitNoData$p.score)
  expect_identical(unname(fitDots$mu.hat.obs), unname(fitNoData$mu.hat.obs))
})

test_that("a subset that reads the treatment's labels is read before the treatment is coded", {
  ptData$arm <- factor(ifelse(ptData$z == 1, "b", "a"), levels = c("a", "b"))
  keep <- ptData$arm == "a" | ptData$x1 > 0
  expect_true(sum(keep) < nrow(ptData) && sum(keep) > nrow(ptData) / 2)
  for (route in list(list(), list(method.trt = "glm"))) {
    info <- paste(names(route), collapse = ",")
    fit <- do.call(
      ptFit,
      c(list(quote(arm), subset = quote(arm == "a" | x1 > 0)), route),
      quote = TRUE
    )
    expected <- do.call(
      ptFit,
      c(list(quote(z), subset = quote(keep)), route),
      quote = TRUE
    )
    expect_equal(length(fit$trt), sum(keep), info = info)
    expect_identical(fit$trt, expected$trt, info = info)
    expect_identical(fit$p.score, expected$p.score, info = info)
    expect_identical(
      unname(fit$mu.hat.obs),
      unname(expected$mu.hat.obs),
      info = info
    )
  }
})

test_that("bcf fits a two-level factor treatment as its 0/1 coding", {
  ptData$zf <- factor(ptData$z, labels = c("control", "treated"))
  numeric <- ptFit(quote(z), method.rsp = "bcf")
  fit <- ptFit(quote(zf), method.rsp = "bcf")
  expect_equal(fit$name.trt, "zf")
  expect_equal(fit$levels.trt, c("control", "treated"))
  expect_identical(fit$trt, numeric$trt)
  expect_identical(fit$p.score, numeric$p.score)
  expect_identical(unname(fit$mu.hat.obs), unname(numeric$mu.hat.obs))
  expect_identical(unname(fit$mu.hat.cf), unname(numeric$mu.hat.cf))
  expect_identical(summary(fit)$estimates, summary(numeric)$estimates)
  expect_identical(extract(fit, "icate"), extract(numeric, "icate"))
})

test_that("without data a two-level factor treatment fits as its 0/1 coding too", {
  y <- ptData$y
  x1 <- ptData$x1
  x2 <- ptData$x2
  z <- ptData$z
  zf <- factor(z, labels = c("control", "treated"))
  noData <- function(treatment, ...) {
    eval(as.call(c(
      list(quote(bartc), quote(y), treatment, quote(x1)),
      list(...),
      list(
        n.samples = 20L,
        n.burn = 10L,
        n.trees = 10L,
        n.chains = 1L,
        n.threads = 1L,
        seed = 3L,
        verbose = FALSE
      )
    )))
  }
  routes <- list(list())
  if (
    requireNamespace("stan4bart", quietly = TRUE) &&
      packageVersion("stan4bart") >= "0.0-14"
  ) {
    routes <- c(routes, list(list(parametric = quote(x2))))
  }
  for (route in routes) {
    numeric <- do.call(noData, c(list(quote(z)), route), quote = TRUE)
    fit <- do.call(noData, c(list(quote(zf)), route), quote = TRUE)
    info <- paste(names(route), collapse = ",")
    expect_identical(fit$p.score, numeric$p.score, info = info)
    expect_identical(
      unname(fit$mu.hat.obs),
      unname(numeric$mu.hat.obs),
      info = info
    )
    expect_equal(fit$levels.trt, c("control", "treated"), info = info)
  }
})

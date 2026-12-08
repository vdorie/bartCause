context("predict at a treatment written as an expression, a logical treatment, and the groups of newdata")

set.seed(39)
ptN <- 80L
ptData <- data.frame(x1 = rnorm(ptN), x2 = rnorm(ptN), g = factor(rep_len(letters[1:4], ptN)))
ptData$z <- rbinom(ptN, 1L, pnorm(0.5 * ptData$x1))
ptData$y <- ptData$x1 + ptData$z + as.integer(ptData$g) / 4 + rnorm(ptN, 0, 0.5)
ptData$zPositive <- ptData$z > 0
ptNew <- ptData[1:12, c("x1", "x2", "z", "g")]

ptFit <- function(treatment, ...)
  eval(as.call(c(list(quote(bartc), quote(y), treatment, quote(x1), data = quote(ptData)), list(...),
                 list(n.samples = 20L, n.burn = 10L, n.trees = 10L, n.chains = 1L, n.threads = 1L, seed = 3L,
                      verbose = FALSE, keepTrees = TRUE))),
       parent.frame())

test_that("predict sets a treatment written as an expression in the design, not from the columns it names", {
  fit <- ptFit(quote(z > 0))
  columnFit <- ptFit(quote(zPositive))
  for (type in c("mu.0", "mu.1", "icate"))
    expect_equal(unname(predict(fit, ptNew, type = type)), unname(predict(columnFit, ptNew, type = type)), info = type)
  expect_equal(predict(fit, ptNew, type = "mu.1") - predict(fit, ptNew, type = "mu.0"),
               predict(fit, ptNew, type = "icate"))
  ## the variables of the expression are not needed to predict at a treatment
  expect_equal(predict(fit, ptNew[, c("x1", "x2")], type = "mu.0"), predict(fit, ptNew, type = "mu.0"))
})

test_that("predict at a treatment fit as a logical gives it FALSE and TRUE on the stan4bart routes", {
  skip_if_not_installed("stan4bart", "0.0-14")
  for (route in list(list(parametric = quote(x2)), list(group.by = quote(g)))) for (treatment in c("zPositive", "z > 0")) {
    info <- paste(names(route), treatment)
    fit <- do.call(ptFit, c(list(str2lang(treatment)), route), quote = TRUE)
    mu.0 <- predict(fit, ptNew, group.by = ptNew$g, type = "mu.0")
    mu.1 <- predict(fit, ptNew, group.by = ptNew$g, type = "mu.1")
    expect_equal(mu.1 - mu.0, predict(fit, ptNew, group.by = ptNew$g, type = "icate"), info = info)
    expect_equal(dim(predict(fit, ptNew, group.by = ptNew$g, type = "ite")), dim(mu.0), info = info)
    ## the rows' own predictions are those at the treatment they got
    mu <- predict(fit, cbind(ptNew, zPositive = ptNew$z > 0), group.by = ptNew$g, type = "mu")
    expect_equal(as.vector(mu), as.vector(ifelse(rep(ptNew$z > 0, each = nrow(mu)), mu.1, mu.0)), info = info)
  }
})

test_that("predict reads the groups of the new rows from newdata, or refuses naming group.by", {
  skip_if_not_installed("stan4bart", "0.0-14")
  for (use.ranef in c(TRUE, FALSE)) {
    info <- paste("use.ranef", use.ranef)
    fit <- ptFit(quote(z), group.by = quote(g), use.ranef = use.ranef)
    expect_equal(predict(fit, ptNew), predict(fit, ptNew, group.by = ptNew$g), info = info)
    expect_equal(predict(fit, ptNew, type = "mu.0"), predict(fit, ptNew, group.by = ptNew$g, type = "mu.0"), info = info)
    expect_error(predict(fit, ptNew[, c("x1", "x2", "z")]),
                 "the fit is grouped by group.by = g, which newdata does not hold", fixed = TRUE, info = info)
  }
})

test_that("a treatment written as an expression is a column of its own beside a factor confounder, on the dbarts route", {
  fit <- eval(quote(bartc(y, z > 0, x1 + g, data = ptData, n.samples = 20L, n.burn = 10L, n.trees = 10L, n.chains = 1L,
                          n.threads = 1L, seed = 3L, verbose = FALSE, keepTrees = TRUE)))
  columnFit <- eval(quote(bartc(y, zPositive, x1 + g, data = ptData, n.samples = 20L, n.burn = 10L, n.trees = 10L,
                                n.chains = 1L, n.threads = 1L, seed = 3L, verbose = FALSE, keepTrees = TRUE)))
  expect_equal(fit$name.trt, "z...0")
  expect_equal(fit$mu.hat.obs, columnFit$mu.hat.obs)
  expect_equal(unname(predict(fit, ptNew, type = "mu")), unname(predict(columnFit, cbind(ptNew, zPositive = ptNew$z > 0))))
  for (type in c("mu.0", "mu.1", "icate", "ite", "y.0", "y.1")) {
    set.seed(1)
    prediction <- predict(fit, ptNew, type = type)
    set.seed(1)
    expect_equal(unname(prediction), unname(predict(columnFit, ptNew, type = type)), info = type)
  }
})

test_that("predict finds the new rows' groups where it is called when newdata does not hold them", {
  fit <- ptFit(quote(z), group.by = quote(g), use.ranef = FALSE)
  rows <- ptNew[, c("x1", "x2", "z")]
  predictWithGroups <- function(groups) {
    g <- groups
    predict(fit, rows)
  }
  expect_equal(predictWithGroups(ptNew$g), predict(fit, rows, group.by = ptNew$g))
})

test_that("predict on a grouped fit that keeps no call names keepCall where it needs the call", {
  fit <- ptFit(quote(z), group.by = quote(g), use.ranef = FALSE, keepCall = FALSE)
  expect_error(predict(fit, ptNew), "the fit keeps no call (keepCall = FALSE)", fixed = TRUE)
  expect_error(predict(fit, ptNew, group.by = ptNew$g), "which it does not keep (keepCall = FALSE)", fixed = TRUE)
  expect_equal(predict(fit, ptNew[, c("x1", "x2", "z")], group.by = ptNew$g),
               predict(ptFit(quote(z), group.by = quote(g), use.ranef = FALSE), ptNew))
})

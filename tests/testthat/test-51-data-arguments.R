context("arguments that say how dbarts reads the data")

set.seed(51)
argN <- 60L
argData <- data.frame(
  x = rnorm(argN),
  f = factor(rep_len(letters[1:6], argN)),
  z = rep_len(0:1, argN)
)
argData$ch <- as.character(argData$f)
argData$y <- argData$x + argData$z + (argData$f == "b") + rnorm(argN)
argData$gap <- argData$x
argData$gap[1:3] <- NA
argData$some <- argData$y
argData$some[4:6] <- NA
argData$amount <- ifelse(argData$x > -0.7, exp(argData$y / 4), 0)
argSmall <- list(
  n.samples = 6L,
  n.burn = 4L,
  n.chains = 1L,
  n.threads = 1L,
  seed = 1L,
  verbose = FALSE
)
argFit <- function(expr, env = parent.frame()) {
  eval(as.call(c(as.list(expr), argSmall)), env)
}
argWarnings <- function(expr) {
  given <- character()
  withCallingHandlers(expr, warning = function(w) {
    given <<- c(given, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  given
}
indicators <- paste0("f.", letters[1:6])
columnsOf <- function(data) colnames(data@x)
scoreColumns <- function(fit) rev(dimnames(fit$fit.trt$varcount))[[1L]]

test_that("factors reaches the response and the treatment model alike", {
  how <- "indicators"
  viaDots <- function(...) bartc(y, z, x + f, data = argData, ...)
  viaArgument <- function(way, ...) {
    bartc(y, z, x + f, data = argData, factors = way, ...)
  }
  onVectors <- function(way, ...) {
    bartc(argData$y, argData$z, argData[c("x", "f")], factors = way, ...)
  }
  for (expr in expression(
    bartc(y, z, x + f, data = argData, factors = "indicators"),
    bartc(y, z, x + f, data = argData, factors = how),
    bartc(some, z, x + f, data = argData, factors = how),
    bartc(y, z, x + f, data = argData, factors = how, subset = x > -1),
    bartc(y, z, x + f, data = argData, factors = how, method.rsp = "bcf"),
    bartc(y, z, x + f, data = argData, factors = how, method.rsp = "p.weight"),
    viaDots(factors = "indicators"),
    viaArgument(how),
    onVectors(how)
  )) {
    info <- deparse(expr)[1L]
    expect_warning(fit <- argFit(expr), NA)
    expect_true(all(indicators %in% columnsOf(fit$data.rsp)), info = info)
    expect_true(all(indicators %in% scoreColumns(fit)), info = info)
  }
})

test_that("factors in an args list is that model's alone", {
  rsp <- argFit(quote(
    bartc(y, z, x + f, data = argData, args.rsp = list(factors = "indicators"))
  ))
  expect_true(all(indicators %in% columnsOf(rsp$data.rsp)))
  expect_identical(scoreColumns(rsp), c("x", "f"))
  trt <- argFit(quote(
    bartc(y, z, x + f, data = argData, args.trt = list(factors = "indicators"))
  ))
  expect_true("f" %in% columnsOf(trt$data.rsp))
  expect_true(all(indicators %in% scoreColumns(trt)))
})

test_that("the default and factors = NULL or \"categorical\" are one fit", {
  effect <- function(...) {
    expr <- quote(bartc(y, z, x + f, data = argData))
    extract(argFit(as.call(c(as.list(expr), list(...)))), "icate")
  }
  plain <- effect()
  expect_warning(categorical <- effect(factors = "categorical"), NA)
  expect_warning(none <- effect(factors = NULL), NA)
  expect_identical(categorical, plain)
  expect_identical(none, plain)
  expect_error(effect(factors = "neither"), "categorical")
})

test_that("a fit with a factor's indicators is that of the columns written out, and predicts", {
  written <- argData
  for (level in levels(argData$f)) {
    written[[paste0("f.", level)]] <- as.double(argData$f == level)
  }
  fit <- argFit(quote(bartc(
    y,
    z,
    x + f,
    data = argData,
    method.trt = "none",
    factors = "indicators",
    keepTrees = TRUE
  )))
  direct <- argFit(quote(bartc(
    y,
    z,
    x + f.a + f.b + f.c + f.d + f.e + f.f,
    data = written,
    method.trt = "none"
  )))
  expect_equal(
    extract(fit, "icate"),
    extract(direct, "icate"),
    tolerance = 1e-6
  )
  expect_equal(
    unname(predict(fit, argData, type = "mu")),
    unname(extract(fit, "mu.obs")),
    tolerance = 1e-6
  )
})

test_that("a hurdle fit with an offset for each part reads factors", {
  expect_warning(
    fit <- argFit(quote(bartc(
      amount,
      z,
      x + f,
      data = argData,
      method.trt = "none",
      family = "hurdle.lognormal",
      factors = "indicators",
      args.rsp = list(offset = list(zero = 0.1, positive = 0.2))
    ))),
    NA
  )
  expect_true(all(indicators %in% columnsOf(fit$data.rsp)))
  expect_true(
    all(indicators %in% rev(dimnames(fit$fit.rsp$positive$varcount))[[1L]])
  )
})

test_that("bcf reads factors, with a rare level and with moderators", {
  previous <- options(dbarts.sparseIndicators = "auto")
  on.exit(options(previous))
  for (expr in expression(
    bcf(y ~ x + f, argData, treatment = z, factors = "indicators"),
    bcf(y ~ x + ch, argData, treatment = z, factors = "indicators")
  )) {
    expect_warning(fit <- argFit(expr), NA)
    expect_length(columnsOf(fit$data), 8L)
  }
  expect_identical(getOption("dbarts.sparseIndicators"), "auto")
  fit <- argFit(quote(bcf(
    y ~ x + f,
    argData,
    treatment = z,
    factors = "indicators",
    moderators = c("x", "f.b")
  )))
  used <- colSums(fit$varcount$tau)
  expect_true(all(used[setdiff(names(used), c("x", "f.b"))] == 0))
  expect_true("f.b" %in% names(used))
})

test_that("a variable named test is not taken for the other treatment's rows", {
  effect <- function() {
    argFit(quote(bartc(y, z, x + f, data = argData, method.trt = "none")))
  }
  withVariable <- function(test) {
    argFit(quote(bartc(y, z, x + f, data = argData, method.trt = "none")))
  }
  plain <- extract(effect(), "icate")
  expect_identical(extract(withVariable(argData), "icate"), plain)
  expect_identical(extract(withVariable("a"), "icate"), plain)
})

test_that("an argument that would change the rows is said to be unused in bartc's terms", {
  na <- paste0(
    "'na.action' (a BART fit keeps a row missing a confounder; ",
    "leave rows out with 'subset')"
  )
  testRows <- paste0(
    "'test' (the response model's test rows are the data's own; ",
    "use 'predict' for new rows)"
  )
  for (expr in expression(
    bartc(
      y,
      z,
      gap + f,
      data = argData,
      method.trt = "none",
      na.action = na.omit
    ),
    bartc(
      y,
      z,
      gap + f,
      data = argData,
      method.trt = "none",
      method.rsp = "bcf",
      na.action = na.omit
    ),
    bcf(y ~ gap + f, argData, treatment = z, na.action = na.omit)
  )) {
    expect_identical(
      argWarnings(argFit(expr)),
      paste("arguments not used:", na),
      info = deparse(expr)[1L]
    )
  }
  expect_identical(
    argWarnings(argFit(quote(
      bartc(y, z, x + f, data = argData, method.trt = "none", test = argData)
    ))),
    paste("arguments not used:", testRows)
  )
})

test_that("a BART propensity model keeps a row missing a confounder, and na.fail stops", {
  report <- paste0(
    "arguments not used: 'na.action' (a BART fit keeps a row missing a ",
    "confounder; leave rows out with 'subset')"
  )
  gapFit <- function(...) {
    expr <- quote(bartc(y, z, gap + f, data = argData))
    argFit(as.call(c(as.list(expr), eval(substitute(alist(...))))))
  }
  scores <- function(fit) fitted(fit, "p.score")
  expect_warning(plain <- gapFit(), NA)
  for (given in list(quote(na.omit), quote(stats::na.exclude), "na.omit")) {
    expect_identical(
      argWarnings(
        inDots <- eval(bquote(gapFit(na.action = .(given))))
      ),
      report
    )
    expect_identical(
      argWarnings(
        inList <- eval(bquote(
          gapFit(args.trt = list(na.action = .(given)))
        ))
      ),
      report
    )
    expect_identical(scores(inDots), scores(plain))
    expect_identical(scores(inList), scores(plain))
  }
  expect_error(gapFit(na.action = na.fail), "missing values")
  expect_error(gapFit(args.trt = list(na.action = na.fail)), "missing values")
  expect_warning(
    whole <- argFit(quote(bartc(
      y,
      z,
      x + f,
      data = argData,
      args.trt = list(na.action = na.fail)
    ))),
    NA
  )
  expect_length(scores(whole), argN)
})

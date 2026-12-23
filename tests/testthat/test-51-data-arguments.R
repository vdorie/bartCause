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

test_that("test is said to be unused in bartc's terms", {
  expect_identical(
    argWarnings(argFit(quote(
      bartc(y, z, x + f, data = argData, method.trt = "none", test = argData)
    ))),
    paste0(
      "arguments not used: 'test' (the response model's test rows are the ",
      "data's own; use 'predict' for new rows)"
    )
  )
})

test_that("no model leaves out a row for na.action, which is said, and na.fail stops", {
  skip_if_not_installed("stan4bart")
  skip_if_not_installed("lme4")
  report <- paste0(
    "arguments not used: 'na.action' (no row is left out for a missing ",
    "value; leave rows out with 'subset')"
  )
  argData$g <- factor(rep_len(1:4, argN))
  gaps <- as.matrix(argData["gap"])
  y <- argData$y
  z <- argData$z
  viaDots <- function(...) bartc(y, z, gap + f, data = argData, ...)
  ofGap <- function(...) bartc(y, z, gap, data = argData, ...)
  ofWhole <- function(...) bartc(y, z, x, data = argData, ...)
  bothModels <- alist(
    bart = ofGap(),
    binary = bartc(y > 0, z, gap, data = argData),
    subset = ofGap(subset = x > -1),
    forwarded = viaDots(),
    vectors = bartc(y, z, gaps),
    fixed = ofGap(group.by = g, use.ranef = FALSE),
    grouped = ofGap(group.by = g),
    p.weight = ofGap(method.rsp = "p.weight"),
    grouped.p.weight = ofGap(method.rsp = "p.weight", group.by = g),
    tmle = ofGap(method.rsp = "tmle"),
    ofBCF = ofGap(method.rsp = "bcf"),
    crossvalidated = ofGap(crossvalidate = "trt")
  )
  responseAlone <- alist(
    bart = ofGap(method.trt = "none"),
    grouped = ofGap(method.trt = "none", group.by = g),
    parametric = bartc(
      y,
      z,
      gap,
      parametric = x,
      data = argData,
      method.trt = "none"
    ),
    ofBCF = ofGap(method.trt = "none", method.rsp = "bcf"),
    bcf = bcf(y ~ gap, argData, treatment = z),
    bcfOfMatrix = bcf(gaps, y, treatment = z),
    hurdle = bartc(
      amount,
      z,
      gap,
      data = argData,
      method.trt = "none",
      family = "hurdle.lognormal"
    )
  )
  ## glm refuses a missing confounder itself
  whole <- alist(
    glm = ofWhole(method.trt = "glm"),
    glmer = ofWhole(method.trt = "glm", group.by = g)
  )
  adding <- function(expr, ...) as.call(c(as.list(expr), ...))
  quietly <- function(expr) suppressMessages(argFit(expr))
  check <- function(expr, given, info) {
    plain <- suppressWarnings(quietly(expr))
    warned <- argWarnings(fit <- quietly(adding(expr, given)))
    expect_identical(
      grep("arguments not used", warned, value = TRUE),
      report,
      info = info
    )
    expect_false(any(grepl("recycl|multiple of", warned)), info = info)
    expect_identical(
      extract(fit, "icate"),
      extract(plain, "icate"),
      info = info
    )
    expect_identical(fit$p.score, plain$p.score, info = info)
  }
  routes <- c(bothModels, responseAlone, whole)
  for (name in names(routes)) {
    check(routes[[name]], alist(na.action = na.omit), name)
  }
  for (name in names(c(bothModels, whole))) {
    inList <- alist(args.trt = list(na.action = na.omit))
    check(c(bothModels, whole)[[name]], inList, paste(name, "args.trt"))
  }
  for (name in setdiff(names(responseAlone), c("bcf", "bcfOfMatrix"))) {
    inList <- alist(args.rsp = list(na.action = "na.exclude"))
    check(responseAlone[[name]], inList, paste(name, "args.rsp"))
  }

  for (name in names(c(bothModels, responseAlone))) {
    expr <- c(bothModels, responseAlone)[[name]]
    pattern <- if (name == "subset") {
      "'gap' is missing in"
    } else if (name %in% c("vectors", "bcfOfMatrix")) {
      "'gaps' is missing in 3 rows"
    } else {
      "'gap' is missing in 3 rows"
    }
    expect_error(
      argFit(adding(expr, alist(na.action = na.fail))),
      pattern,
      info = name
    )
    if (name %in% names(bothModels)) {
      inList <- alist(args.trt = list(na.action = "na.fail"))
      expect_error(argFit(adding(expr, inList)), pattern, info = name)
    }
  }
  ## a missing outcome is one of the response model alone, and a '.' of all
  some <- quote(bartc(some, z, ., data = argData[c("some", "z", "x")]))
  expect_error(
    argFit(adding(some, alist(na.action = na.fail))),
    "'some' is missing in 3 rows"
  )
  expect_warning(
    argFit(adding(some, alist(args.trt = list(na.action = na.fail)))),
    NA
  )
  expect_error(
    argFit(quote(bartc(
      y,
      z,
      .,
      data = argData[c("y", "z", "gap")],
      na.action = na.fail
    ))),
    "'gap' is missing in 3 rows"
  )
  expect_error(
    argFit(quote(bcf(some ~ x, argData, treatment = z, na.action = na.fail))),
    "'some' is missing in 3 rows"
  )
  argData$h <- replace(argData$g, 1:2, NA)
  for (expr in alist(
    ofWhole(group.by = h, na.action = na.fail),
    ofWhole(parametric = (1 | h), na.action = na.fail)
  )) {
    expect_warning(
      expect_error(argFit(expr), "'h' is missing in 2 rows"),
      NA
    )
  }
  ## and nothing is missing on the rows that 'subset' keeps, or at all
  for (expr in alist(
    ofWhole(na.action = na.fail),
    ofWhole(group.by = g, na.action = na.fail),
    ofWhole(method.trt = "glm", na.action = na.fail),
    ofGap(subset = !is.na(gap), na.action = na.fail),
    ofGap(na.action = NULL),
    bcf(
      gaps[-(1:3), , drop = FALSE],
      y[-(1:3)],
      treatment = z[-(1:3)],
      na.action = na.fail
    )
  )) {
    expect_false(
      any(grepl("na.action", argWarnings(argFit(expr)))),
      info = deparse(expr)[1L]
    )
  }
})

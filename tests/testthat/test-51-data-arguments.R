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

test_that("a bcf fit of a factor of many rare levels is that with them dense", {
  skip_if_not_installed("Matrix")
  previous <- options(dbarts.sparseIndicators = "auto")
  on.exit(options(previous))
  ## two rows a level, so every indicator column is rare enough to be sparse
  many <- data.frame(
    x = rnorm(210L),
    f = factor(rep_len(sprintf("l%03d", 1:105), 210L)),
    z = rep_len(c(0, 0, 1, 1, 1), 210L)
  )
  many$y <- many$x + many$z + rnorm(210L)
  isSparse <- function(data) {
    ofDbarts <- function(name) getFromNamespace(name, "dbarts")
    ofDbarts("predictorSourceIsSparse")(ofDbarts("dataPredictors")(data))
  }
  stored <- function(storage, expr) {
    options(dbarts.sparseIndicators = storage)
    fit <- argFit(expr)
    expect_identical(getOption("dbarts.sparseIndicators"), storage)
    fit
  }
  newRows <- many[1:7, ]
  for (expr in expression(
    bcf(
      y ~ x + f,
      many,
      treatment = z,
      factors = "indicators",
      keepTrees = TRUE
    ),
    bartc(
      y,
      z,
      x + f,
      data = many,
      method.rsp = "bcf",
      factors = "indicators",
      keepTrees = TRUE
    ),
    bartc(
      many$y,
      many$z,
      many[c("x", "f")],
      method.rsp = "bcf",
      factors = "indicators",
      keepTrees = TRUE
    )
  )) {
    info <- deparse(expr)[1L]
    isBCF <- identical(expr[[1L]], quote(bcf))
    fit <- stored("auto", expr)
    dense <- stored("dense", expr)
    data <- if (isBCF) "data" else "data.rsp"
    expect_true(isSparse(fit[[data]]), info = info)
    expect_false(isSparse(dense[[data]]), info = info)
    ## sparse and dense storage can add the same rows in another order, so the
    ## draws agree only up to rounding
    for (type in if (isBCF) c("mu", "tau") else c("mu.0", "icate")) {
      expect_equal(
        extract(fit, type),
        extract(dense, type),
        tolerance = 1e-8,
        info = info
      )
    }
    for (type in if (isBCF) "icate" else c("icate", "p.score")) {
      expect_equal(
        predict(fit, newRows, type = type),
        predict(dense, newRows, type = type),
        tolerance = 1e-8,
        info = info
      )
    }
  }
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

test_that("no model leaves out a row by itself, which is said, and na.fail stops", {
  skip_if_not_installed("stan4bart")
  skip_if_not_installed("lme4")
  alone <- paste0(
    "arguments not used: 'na.action' (it is not applied to one model alone; ",
    "to apply it to the whole analysis, give 'na.action' to 'bartc' itself)"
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
  check <- function(expr, given, info, report = alone) {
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
    check(routes[[name]], alist(na.action = na.pass), name, character())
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

## data with a gap in each variable, each in rows of its own
naData <- function() {
  data <- argData[c("x", "f", "z", "y", "amount")]
  data$x2 <- rev(data$x)
  data$g <- factor(rep_len(1:4, argN))
  data$w <- 1 + data$x2^2
  data$o <- data$x / 10
  data$s <- 0.5 + data$x2 / 20
  data$x[1:3] <- NA
  data$f[4:5] <- NA
  data$g[6] <- NA
  data$w[7] <- NA
  data$o[8] <- NA
  data$y[9:10] <- NA
  data$amount[9:10] <- NA
  data$z[11] <- NA
  data$s[12] <- NA
  data$unused <- NA
  row.names(data) <- paste0("id", seq_len(argN))
  data
}
naRows <- function(data, variables) which(!complete.cases(data[variables]))
naDraws <- function(fit) {
  list(
    extract(fit, "mu.obs", "all"),
    extract(fit, "mu.cf", "all"),
    fit$p.score,
    fit$est,
    fit$trt,
    fit$group.by,
    fit$commonSup.sub,
    fit$weights,
    fit$weights.rsp
  )
}
naQuietly <- function(expr, env = parent.frame()) {
  force(env)
  suppressMessages(suppressWarnings(argFit(expr, env)))
}

test_that("na.omit fits the rows that are complete, as removing the others by hand does", {
  data <- naData()
  base <- c("y", "z", "x", "f")
  routes <- alist(
    bart = bartc(y, z, x + f),
    outcome = bartc(y, z, x2, method.trt = "none"),
    confounder = bartc(amount, z, x2 + log(3 + x), method.trt = "none"),
    glm = bartc(y, z, x + f, method.trt = "glm", weights = w),
    weights = bartc(y, z, x + f, weights = w, estimand = "att"),
    weights.rsp = bartc(y, z, x + f, weights.rsp = w),
    offset.rsp = bartc(y, z, x + f, offset.rsp = o),
    offset.trt = bartc(y, z, x + f, offset.trt = o),
    inList = bartc(y, z, x + f, args.trt = list(offset = o)),
    ofTreatment = bartc(y, z, x + f, offset.rsp = z + o),
    equations = bartc(y, z, x, args.trt = list(confounders = f)),
    group = bartc(
      y,
      z,
      x + f,
      group.by = g,
      use.ranef = FALSE,
      group.effects = TRUE
    ),
    p.weight = bartc(
      y,
      z,
      x + f,
      method.rsp = "p.weight",
      commonSup.rule = "sd"
    ),
    ofBCF = bartc(y, z, x + f, method.rsp = "bcf"),
    crossvalidated = bartc(y, z, x + f, crossvalidate = "trt"),
    binary = bartc(y > 0, z, x + f),
    hurdle = bartc(
      amount,
      z,
      x + f,
      method.trt = "none",
      family = "hurdle.lognormal"
    ),
    factor = bartc(y, factor(z), x + f)
  )
  variables <- list(
    outcome = c("y", "z", "x2"),
    confounder = c("amount", "z", "x2", "x"),
    glm = c(base, "w"),
    weights = c(base, "w"),
    weights.rsp = c(base, "w"),
    offset.rsp = c(base, "o"),
    offset.trt = c(base, "o"),
    inList = c(base, "o"),
    ofTreatment = c(base, "o"),
    group = c(base, "g")
  )
  if (requireNamespace("stan4bart", quietly = TRUE)) {
    routes$varying <- quote(bartc(y, z, x + f, group.by = g))
    routes$parametric <- quote(bartc(y, z, x, parametric = f + (1 | g)))
    variables$varying <- variables$parametric <- c(base, "g")
  }
  for (name in names(routes)) {
    read <- if (is.null(variables[[name]])) base else variables[[name]]
    gone <- naRows(data, read)
    given <- function(...) naQuietly(as.call(c(as.list(routes[[name]]), ...)))
    fit <- given(alist(data = data, na.action = na.omit))
    byHand <- data[-gone, ]
    expect_identical(
      naDraws(fit),
      naDraws(given(alist(data = byHand))),
      info = name
    )
    expect_identical(
      naDraws(fit),
      naDraws(given(alist(data = data, subset = complete.cases(data[read])))),
      info = name
    )
    expect_identical(
      fit$na.action,
      structure(gone, names = row.names(data)[gone], class = "omit"),
      info = name
    )
  }
})

test_that("na.omit reads '.', vectors, a matrix and given scores", {
  data <- naData()
  read <- c("y", "z", "x", "f")
  gone <- naRows(data, read)
  some <- data[read]
  byHand <- some[-gone, ]
  expect_identical(
    naDraws(naQuietly(quote(bartc(y, z, ., data = some, na.action = na.omit)))),
    naDraws(naQuietly(quote(bartc(y, z, ., data = byHand))))
  )

  x <- as.matrix(data[c("x", "x2")])
  gone <- naRows(data, c("y", "z", "x"))
  whole <- list(y = data$y[-gone], z = data$z[-gone], x = x[-gone, ])
  values <- function(fit) lapply(naDraws(fit)[1:4], as.vector)
  byHand <- values(naQuietly(quote(bartc(whole$y, whole$z, whole$x))))
  for (confounders in alist(x, data[c("x", "x2")])) {
    fit <- naQuietly(bquote(
      bartc(data$y, data$z, .(confounders), na.action = "na.omit")
    ))
    expect_identical(values(fit), byHand)
  }

  ## scores count where a model or an average reads them
  gone <- naRows(data, c("y", "z", "x", "s"))
  byHand <- data[-gone, ]
  fit <- naQuietly(quote(
    bartc(y, z, x, data = data, method.trt = data$s, na.action = na.omit)
  ))
  expect_identical(
    naDraws(fit),
    naDraws(naQuietly(quote(
      bartc(y, z, x, data = byHand, method.trt = byHand$s)
    )))
  )
  ## and those that a fit without the same rows keeps can be given back
  again <- naQuietly(quote(
    bartc(
      y,
      z,
      x + s,
      data = data,
      method.trt = fit$p.score,
      na.action = na.omit
    )
  ))
  expect_identical(again$p.score, fit$p.score)
  expect_error(
    naQuietly(quote(
      bartc(y, z, x, data = data, method.trt = 1:7 / 8, na.action = na.omit)
    )),
    "'method.trt' must have one score for each row"
  )
})

test_that("a variable that no model reads leaves out no row, nor does R's option", {
  data <- naData()
  gone <- naRows(data, c("y", "z", "x"))
  for (expr in alist(
    bartc(y, z, x, data = data),
    bartc(y, z, x, data = data, method.trt = "none", offset.trt = s),
    bartc(
      y,
      z,
      x,
      data = data,
      method.trt = data$s,
      p.scoreAsCovariate = FALSE
    ),
    bartc(data$y, data$z, data$x, parametric = data$x2)
  )) {
    if ("parametric" %in% names(expr)) {
      skip_if_not_installed("stan4bart")
    }
    expr$na.action <- quote(na.omit)
    expect_identical(as.vector(naQuietly(expr)$na.action), gone)
  }

  old <- options(na.action = "na.omit")
  on.exit(options(old))
  whole <- data[!is.na(data$z), ]
  fit <- naQuietly(quote(bartc(y, z, x, data = whole)))
  expect_identical(length(fit$trt), argN - 1L)
  expect_null(fit$na.action)
  ## one with nothing to leave out changes nothing
  given <- naQuietly(quote(bartc(y, z, x, data = argData, na.action = na.omit)))
  plain <- naQuietly(quote(bartc(y, z, x, data = argData)))
  expect_identical(naDraws(given), naDraws(plain))
  expect_null(given$na.action)
})

test_that("na.exclude gives fitted a place for each row, as bart and glm do", {
  data <- naData()
  gone <- naRows(data, c("y", "z", "x"))
  excluded <- quote(bartc(y, z, x, data = data, na.action = na.exclude))
  omitted <- quote(bartc(y, z, x, data = data, na.action = na.omit))
  for (estimand in c("ate", "att")) {
    excluded$estimand <- omitted$estimand <- estimand
    padded <- naQuietly(excluded)
    fit <- naQuietly(omitted)
    expect_identical(naDraws(padded), naDraws(fit))
    ## the draws are of the rows fit, as those of bart are
    expect_identical(extract(padded, "icate"), extract(fit, "icate"))
    expect_identical(fitted(padded, "cate"), fitted(fit, "cate"))
    for (type in c("icate", "mu.0", "y.cf", "p.score", "p.weights")) {
      value <- fitted(padded, type, "all")
      expect_identical(length(value), argN, info = type)
      expect_identical(as.vector(which(is.na(value))), gone, info = type)
      expect_identical(value[-gone], fitted(fit, type, "all"), info = type)
      value <- fitted(padded, type)
      rows <- if (estimand == "att") which(data$z == 1) else seq_len(argN)
      expect_identical(length(value), length(rows), info = type)
      expect_identical(
        as.vector(value[rows %not_in% gone]),
        as.vector(fitted(fit, type)),
        info = type
      )
      expect_true(all(is.na(value[rows %in% gone])), info = type)
    }
  }

  ## the places are those of the rows that 'subset' keeps, in its order
  rows <- c(60:20, 11:1)
  excluded$subset <- quote(rows)
  excluded$estimand <- NULL
  padded <- naQuietly(excluded)
  ofGLM <- glm(y ~ z + x, data = data, subset = rows, na.action = na.exclude)
  expect_identical(padded$na.action, ofGLM$na.action)
  expect_identical(
    is.na(as.vector(fitted(padded, "icate"))),
    is.na(as.vector(fitted(ofGLM)))
  )

  ## a refit keeps them, and the plots read the rows fit
  padded$commonSup.rule <- "sd"
  padded <- refit(padded, commonSup.rule = "sd")
  expect_identical(length(fitted(padded, "icate")), length(rows))
  pdf(NULL)
  on.exit(dev.off())
  expect_warning(plot_indiv(padded), NA)
  expect_warning(plot_support(padded, xvar = "x", yvar = "icate"), NA)
  expect_warning(
    plot_support(padded, xvar = fitted(padded, "icate"), yvar = "p.score"),
    NA
  )
})

test_that("the summary and the print say how many rows are left out", {
  data <- naData()
  gone <- naRows(data, c("y", "z", "x"))
  fit <- naQuietly(quote(bartc(y, z, x, data = data, na.action = na.omit)))
  shown <- capture.output(print(summary(fit)))
  expect_true(
    paste("Estimates fit from", argN - length(gone), "total observations") %in%
      shown
  )
  left <- paste0(
    "  (",
    length(gone),
    " observations deleted due to missingness)"
  )
  expect_true(left %in% shown)
  shown <- capture.output(print(naQuietly(quote(
    bcf(y ~ x, data, treatment = z, na.action = na.omit)
  ))))
  expect_true(left %in% shown)
  whole <- naQuietly(quote(bartc(y, z, x, data = argData)))
  expect_false(any(grepl("deleted", capture.output(print(summary(whole))))))
})

test_that("bcf leaves out the rows that miss a value of what it reads", {
  data <- naData()
  surfaces <- function(fit) {
    unclass(fit)[c("mu.hat.obs", "mu.hat.cf", "glue", "sigma", "y", "trt")]
  }
  routes <- alist(
    plain = bcf(y ~ x, treatment = z),
    dot = bcf(y ~ . - g, treatment = z),
    all = bcf(y ~ x, treatment = z, p.score = s, weights = w, offset = o)
  )
  variables <- list(
    plain = c("y", "x", "z"),
    dot = c("x", "f", "z", "y", "g"),
    all = c("y", "x", "z", "s", "w", "o")
  )
  data$unused <- data$amount <- NULL
  for (name in names(routes)) {
    from <- if (name == "dot") data[variables$dot] else data
    gone <- naRows(from, variables[[name]])
    byHand <- from[-gone, ]
    given <- function(...) naQuietly(as.call(c(as.list(routes[[name]]), ...)))
    fit <- given(alist(data = from, na.action = na.exclude))
    plain <- given(alist(data = byHand))
    expect_identical(surfaces(fit), surfaces(plain), info = name)
    expect_identical(length(fitted(fit, "icate")), argN, info = name)
    expect_identical(which(is.na(residuals(fit))), gone, info = name)
    expect_identical(residuals(fit)[-gone], residuals(plain), info = name)
    expect_identical(fitted(fit, "glue"), fitted(plain, "glue"), info = name)
    expect_identical(
      length(residuals(given(alist(data = from, na.action = na.omit)))),
      argN - length(gone),
      info = name
    )
  }
  x <- as.matrix(data["x"])
  gone <- naRows(data, c("y", "x", "z"))
  fit <- naQuietly(quote(
    bcf(x, data$y, treatment = data$z, na.action = na.omit)
  ))
  expect_identical(as.vector(fit$na.action), gone)
})

test_that("na.action can be another function that leaves rows out", {
  data <- naData()
  data$z[11] <- 0
  complete <- function(d) d[complete.cases(d), , drop = FALSE]
  fit <- naQuietly(quote(bartc(y, z, x, data = data, na.action = complete)))
  expect_identical(as.vector(fit$na.action), naRows(data, c("y", "z", "x")))
  expect_identical(length(fitted(fit, "icate")), argN - length(fit$na.action))
  ## dbarts's own leaves out a row missing its outcome alone, and pads it
  fit <- naQuietly(quote(
    bartc(y, z, x, data = data, na.action = dbarts::na.keepPredictors)
  ))
  expect_identical(as.vector(fit$na.action), naRows(data, "y"))
  expect_identical(length(fitted(fit, "icate")), argN)
  for (what in alist("no.such", 3)) {
    expect_error(
      naQuietly(bquote(bartc(y, z, x, data = data, na.action = .(what)))),
      "no function of that name|must be a function, the name of one, or NULL"
    )
  }
})

## fills in medians and most frequent levels and writes to every column, as
## randomForest's na.roughfix does
naFill <- function(d) {
  d[] <- lapply(d, function(x) {
    if (is.factor(x)) {
      x[is.na(x)] <- names(which.max(table(x)))
    } else {
      x[is.na(x)] <- median(x, na.rm = TRUE)
    }
    x
  })
  d
}

test_that("a function that fills in values fits what filling them in by hand does", {
  skip_if_not_installed("stan4bart")
  skip_if_not_installed("lme4")
  data <- naData()
  data$z[11] <- 0
  data$unused <- NULL
  byHand <- naFill(data)
  confounder <- data$x
  held <- quote(x + x2)
  matrixOf <- function(d) as.matrix(d[c("x", "x2")])
  ofData <- alist(
    bart = bartc(y, z, x + f),
    dot = bartc(y, z, .),
    dotAndMore = bartc(y, z, . + I(x2^2)),
    dotAndWeights = bartc(y, z, ., weights = 2 * w),
    held = bartc(y, z, held),
    glm = bartc(y, z, x + f, method.trt = "glm", weights = w, offset.trt = o),
    none = bartc(y, z, x + f, method.trt = "none"),
    weights.rsp = bartc(y, z, x, weights = w, weights.rsp = w, offset.rsp = o),
    inList = bartc(y, z, x, args.trt = list(confounders = x2 + f, offset = o)),
    fixed = bartc(y, z, x, group.by = g, use.ranef = FALSE),
    grouped = bartc(y, z, x, group.by = g),
    grouped.glm = bartc(y, z, x, group.by = g, method.trt = "glm"),
    parametric = bartc(y, z, x, parametric = x2 + (1 | g)),
    p.weight = bartc(y, z, x + f, method.rsp = "p.weight"),
    tmle = bartc(y, z, x + f, method.rsp = "tmle"),
    ofBCF = bartc(y, z, x + f, method.rsp = "bcf"),
    expression = bartc(y, z == 1, x + x2),
    bcf = bcf(y ~ x + f, treatment = z, weights = w, offset = o, p.score = s),
    ofTreatment = bartc(y, z, x, weights = 1 + z, offset.rsp = 2 * z),
    bcfOfTreatment = bcf(y ~ x, treatment = z, offset = 2 * z, weights = 1 + z),
    bcfExpression = bcf(y ~ x, treatment = z == 1)
  )
  draws <- function(fit) {
    if (inherits(fit, "bartcFit")) {
      return(naDraws(fit))
    }
    unclass(fit)[c("mu.hat.obs", "mu.hat.cf", "glue", "sigma", "y", "trt")]
  }
  for (name in names(ofData)) {
    given <- function(...) naQuietly(as.call(c(as.list(ofData[[name]]), ...)))
    fit <- given(alist(data = data, na.action = naFill))
    plain <- given(alist(data = byHand))
    expect_identical(draws(fit), draws(plain), info = name)
    expect_identical(fit$name.trt, plain$name.trt, info = name)
    expect_null(fit$na.action, info = name)
  }

  ## vectors, columns and matrices, which 'onHand' reads in the filled data
  inFrame <- alist(
    vectors = bartc(data$y, data$z, data$x),
    matrix = bartc(data$y, data$z, matrixOf(data)),
    frame = bartc(data$y, data$z, data[c("x", "f")], weights = data$w),
    expression = bartc(data$y, data$z == 1, data$x),
    scores = bartc(y, z, x, data = data, method.trt = data$s),
    grouped = bartc(data$y, data$z, data$x, group.by = data$g),
    parametric = bartc(data$y, data$z, data$x, parametric = data$x2),
    bcf = bcf(matrixOf(data), data$y, treatment = data$z)
  )
  values <- function(fit) lapply(draws(fit), as.vector)
  for (name in names(inFrame)) {
    expr <- inFrame[[name]]
    onHand <- do.call(substitute, list(expr, list(data = quote(byHand))))
    expr$na.action <- "naFill"
    fit <- naQuietly(expr)
    plain <- naQuietly(onHand)
    expect_identical(values(fit), values(plain), info = name)
    expect_identical(
      sub("^data", "byHand", fit$name.trt),
      plain$name.trt,
      info = name
    )
  }
  ## a variable beside the data, and one that came through a function's '...'
  onHand <- byHand
  onHand$confounder <- naFill(data)$x
  some <- c("y", "z", "x2")
  viaDots <- function(...) bartc(y, z, ..., na.action = naFill)
  for (expr in alist(
    bartc(y, z, x2 + confounder, data = data[some], na.action = naFill),
    viaDots(x2 + confounder, data = data[some])
  )) {
    expect_identical(
      values(naQuietly(expr)),
      values(naQuietly(quote(bartc(y, z, x2 + confounder, data = onHand))))
    )
  }

  ## it reads the rows of 'subset' alone
  inSubset <- 3:argN
  onHand <- naFill(data[inSubset, ])
  expect_identical(
    naDraws(naQuietly(quote(
      bartc(y, z, x, data = data, subset = inSubset, na.action = naFill)
    ))),
    naDraws(naQuietly(quote(bartc(y, z, x, data = onHand))))
  )
})

test_that("na.action is applied once, to every variable the analysis uses", {
  data <- naData()
  data$z[11] <- 0
  seen <- list()
  action <- function(d) {
    seen[[length(seen) + 1L]] <<- d
    naFill(d)
  }
  naQuietly(quote(bartc(
    y,
    z,
    log(4 + x) + f,
    data = data,
    subset = 1:50,
    weights = w,
    offset.rsp = o,
    group.by = g,
    use.ranef = FALSE,
    na.action = action
  )))
  naQuietly(quote(bcf(y ~ x, data, treatment = z, na.action = action)))
  expect_identical(length(seen), 2L)
  expect_identical(
    sort(names(seen[[1L]])),
    sort(c("y", "z", "log(4 + x)", "f", "g", "(weights)", "(offset.rsp)"))
  )
  expect_identical(nrow(seen[[1L]]), 50L)
  expect_identical(names(seen[[2L]]), c("y", "z", "x"))
})

test_that("predict after a function that rewrites columns reads new rows as ever", {
  ## no value is missing, so the fits are the same
  data <- argData[c("y", "z", "x")]
  data$x2 <- rev(data$x)
  data$k <- rep_len(1:3, argN)
  data$o <- data$x / 10
  rewritten <- function(d) {
    d$k <- d$k + 0
    d
  }
  newdata <- data[5:12, ]
  inFunction <- function(...) {
    added <- 5
    bartc(y, z, log(added + x) + k, ...)
  }
  for (expr in alist(
    inFunction(),
    bartc(y, z, poly(x, 2) + log(4 + x2) + k),
    bartc(y, z, scale(x) + k, method.trt = "glm", offset.trt = o / 2),
    bartc(y, z, x + k, offset.rsp = 2 * z + o),
    bartc(y, z == 1, . + I(x2^2))
  )) {
    expr$data <- quote(data)
    expr$keepTrees <- TRUE
    plain <- naQuietly(expr)
    expr$na.action <- quote(rewritten)
    fit <- naQuietly(expr)
    label <- deparse(expr$confounders)
    expect_identical(naDraws(fit), naDraws(plain), info = label)
    for (type in c("icate", "mu", "p.score")) {
      expect_equal(
        predict(fit, newdata, type = type),
        predict(plain, newdata, type = type),
        info = label
      )
    }
  }
  ## values filled in of an expression are a column, of new rows as of the data
  data$x3 <- abs(data$x)
  data$x3[c(4, 9)] <- NA
  byHand <- data
  byHand$l <- log(byHand$x3)
  byHand$l[c(4, 9)] <- 0
  fillLog <- function(d) {
    d[["log(x3)"]][is.na(d[["log(x3)"]])] <- 0
    d
  }
  small <- list(keepTrees = TRUE, method.trt = "none")
  fit <- naQuietly(as.call(c(
    as.list(quote(
      bartc(y, z, log(x3) + x2, data = data, na.action = fillLog)
    )),
    small
  )))
  expected <- naQuietly(as.call(c(
    as.list(quote(bartc(y, z, l + x2, data = byHand))),
    small
  )))
  expect_equal(
    predict(fit, data[12:19, ], type = "icate"),
    predict(expected, byHand[12:19, ], type = "icate")
  )
  ## and no variable of its own for a '.'
  names <- lapply(
    alist(fit = data, byHand = byHand[names(data)]),
    function(on) {
      call <- quote(bartc(y, z, x + log(x3), args.trt = list(confounders = .)))
      call$data <- on
      if (identical(on, quote(data))) {
        call$na.action <- quote(fillLog)
      }
      counts <- naQuietly(call)$fit.trt$varcount
      dimnames(counts)[[length(dim(counts))]]
    }
  )
  expect_identical(names[[1L]], names[[2L]])
})

test_that("a treatment that na.action fills in gives a warning that counts rows", {
  data <- naData()[c("y", "z", "x", "f")]
  data$z[c(11, 20)] <- NA
  withMode <- function(d) {
    d$z[is.na(d$z)] <- 1
    d$x[is.na(d$x)] <- 0
    d$y[is.na(d$y)] <- 0
    d
  }
  warned <- function(expr) {
    grep("na.action", argWarnings(suppressMessages(argFit(expr))), value = TRUE)
  }
  said <- function(rows) {
    paste0(
      "'na.action' filled in 'z', the treatment, for ",
      rows,
      "; the effects are estimated as if those treatments had been observed"
    )
  }
  exprs <- alist(
    bartc(y, z, x, data = data, na.action = withMode),
    bcf(y ~ x, data, treatment = z, na.action = withMode)
  )
  for (expr in exprs) {
    expect_identical(warned(expr), said("2 rows"))
    expr$subset <- quote(-20)
    expect_identical(warned(expr), said("1 row"))
    expr$na.action <- quote(na.omit)
    expect_identical(warned(expr), character())
  }
  between <- function(d) {
    d <- withMode(d)
    d$z[11] <- 0.5
    d
  }
  expect_error(
    naQuietly(quote(bartc(y, z, x, data = data, na.action = between))),
    "treatment"
  )
  expect_error(
    naQuietly(quote(bcf(y ~ x, data, treatment = z, na.action = between))),
    "binary treatment"
  )
})

test_that("na.action can fill in values and leave rows out or missing", {
  data <- naData()[c("y", "z", "x", "f")]
  data$z[11] <- 0
  fillX <- function(d) {
    d$x[is.na(d$x)] <- 0
    d
  }
  ## a missing outcome that it leaves is predicted, as by default
  fit <- naQuietly(quote(bartc(y, z, x, data = data, na.action = fillX)))
  onHand <- fillX(data)
  expect_identical(
    naDraws(fit),
    naDraws(naQuietly(quote(bartc(y, z, x, data = onHand))))
  )
  expect_identical(length(fitted(fit, "icate")), argN)

  thenOut <- function(d) na.exclude(fillX(d))
  fit <- naQuietly(quote(bartc(y, z, x, data = data, na.action = thenOut)))
  gone <- naRows(data, "y")
  onHand <- fillX(data)[-gone, ]
  expect_identical(as.vector(fit$na.action), gone)
  expect_identical(unname(which(is.na(fitted(fit, "icate")))), gone)
  expect_identical(
    naDraws(fit),
    naDraws(naQuietly(quote(bartc(y, z, x, data = onHand))))
  )
})

test_that("each form of a call is fit as on data prepared by hand", {
  skip_if_not_installed("stan4bart")
  skip_if_not_installed("lme4")
  data <- naData()
  data$z[20] <- NA
  data$unused <- data$amount <- NULL
  data$one <- as.numeric(data$z == 1)
  ## what a call reads, each a column that 'byHand' changes as the function does
  given <- alist(
    formula = bartc(y, z, x + f, data = D),
    vectors = bartc(D$y, D$z, D$x),
    matrix = bartc(D$y, D$z, as.matrix(D[c("x", "x2")])),
    beside = bartc(y, z, x2, data = D, weights = D$w, group.by = D$g),
    dot = bartc(y, z, ., data = D[c("y", "z", "x", "f", "x2")]),
    parametric = bartc(y, z, x, parametric = x2 + (1 | g), data = D),
    ofTreatment = bartc(y, z, x, parametric = x2 + I(2 * z), data = D),
    weights = bartc(y, z, x, data = D, weights = w, weights.rsp = 1 / w),
    byTreatment = bartc(y, z, x, data = D, weights = ifelse(z == 1, 1, w)),
    dollarWeights = bartc(y, z, x, data = D, weights = 1 + D$z * D$w),
    weightedVectors = bartc(D$y, D$z, D$x, weights = 1 + D$z),
    alsoConfounder = bartc(y, z, w, data = D, weights = w),
    offsets = bartc(y, z, x, data = D, offset.rsp = o, offset.trt = D$o),
    offsetOfTreatment = bartc(y, z, x, data = D, offset.rsp = 2 * z),
    offsetAndMore = bartc(y, z, x + o, data = D, offset.rsp = 2 * z + o),
    dollarOffset = bartc(y, z, x, data = D, offset.rsp = 2 * D$z + o),
    offsetAtBoth = bartc(y, z, x, data = D, offset.rsp = (1 + z) * o),
    scores = bartc(y, z, x, data = D, method.trt = D$s, weights = w),
    p.weight = bartc(
      D$y,
      D$z,
      D["x"],
      method.trt = D$s,
      method.rsp = "p.weight"
    ),
    glm = bartc(y, z, x + f, data = D, method.trt = "glm", weights = w),
    bcf = bcf(y ~ x + f, D, treatment = z, weights = 1 + z, offset = 2 * z),
    bcfScore = bcf(y ~ x, D, treatment = z, p.score = 0.3 + 0.2 * z),
    bcfVectors = bcf(as.matrix(D["x"]), D$y, treatment = D$z, weights = D$w)
  )
  rows <- function(columns) naRows(data, columns)
  reads <- lapply(given, function(expr) {
    named <- all.names(expr)
    strings <- function(e) {
      if (is.call(e)) {
        unlist(lapply(as.list(e)[-1L], strings))
      } else if (is.character(e)) {
        e
      }
    }
    intersect(c(named, strings(expr)), names(data))
  })
  fill <- function(d) {
    d[] <- lapply(d, function(x) {
      x[is.na(x)] <- if (is.factor(x)) levels(x)[1L] else 1
      x
    })
    d
  }
  draws <- function(fit) {
    if (inherits(fit, "bartcFit")) {
      return(lapply(naDraws(fit), as.vector))
    }
    lapply(unclass(fit)[c("mu.hat.obs", "mu.hat.cf", "y", "trt")], as.vector)
  }
  fitOn <- function(expr, D, ...) {
    draws(naQuietly(as.call(c(as.list(expr), ...))))
  }
  ## a filled value of an expression is not that of the filled variables, so
  ## those are filled where only one form of the variable is read
  offsetsAtOther <- "offsetAtBoth"
  ownValues <- c(
    "weights",
    "offsetAndMore",
    "byTreatment",
    "ofTreatment",
    "dollarWeights",
    "weightedVectors",
    "offsetOfTreatment",
    "dollarOffset",
    "bcf",
    "bcfScore"
  )
  ofFilled <- c("offsetAndMore", "offsetOfTreatment", "ofTreatment")
  for (name in names(given)) {
    expr <- given[[name]]
    gone <- rows(reads[[name]])
    byHand <- data[-gone, ]
    for (action in list(na.omit, na.exclude)) {
      expect_identical(
        fitOn(expr, data, na.action = action),
        fitOn(expr, byHand),
        info = name
      )
    }
    ## one that fills in a variable alone, and leaves out what is still missing;
    ## a weight that reads the treatment has its own value, still missing, and
    ## what is computed at both treatments has none
    readsZ <- name %in% setdiff(ownValues, c("weights", ofFilled))
    for (variable in c("x", "z")) {
      fillOne <- function(d) {
        isOne <- grepl(paste0("(^|[^a-z(])", variable, "$"), names(d))
        d[isOne] <- fill(d[isOne])
        na.omit(d)
      }
      D <- data
      D[[variable]] <- fill(data[variable])[[1L]]
      out <- naRows(D, reads[[name]])
      if (variable == "z" && readsZ) {
        out <- union(out, naRows(data, "z"))
      }
      expect_identical(
        fitOn(expr, data, na.action = fillOne),
        fitOn(expr, D[-out, ]),
        info = paste(name, variable)
      )
    }
    for (others in list(
      function(d) d[rev(seq_len(nrow(d))), ],
      function(d) rbind(d, d[1:2, ])
    )) {
      expect_equal(
        fitOn(expr, data, na.action = function(d) others(na.omit(d))),
        fitOn(expr, others(byHand)),
        info = name
      )
    }
    D <- data
    if (name %in% offsetsAtOther) {
      ## where a variable it reads stays missing
      expect_error(
        fitOn(expr, data, na.action = function(d) {
          d[names(d) != "o"] <- fill(d[names(d) != "o"])
          d
        }),
        "'offset.rsp' is missing at row 8;",
        info = name
      )
    }
    ## what is written with the treatment is computed from what was filled in
    if (name %not_in% setdiff(ownValues, ofFilled)) {
      expect_identical(
        fitOn(expr, data, na.action = fill),
        fitOn(expr, fill(data)),
        info = name
      )
    }
  }
})

test_that("weights and offsets are what na.action returns for them", {
  data <- naData()[c("y", "z", "x", "x2", "o", "w", "s")]
  data$y[9:10] <- 0
  data$z[11] <- 0
  data$s[12] <- NA
  fillAs <- function(value) {
    force(value)
    function(d) {
      d$x[is.na(d$x)] <- 0
      for (name in grep("^\\(", names(d))) {
        d[[name]][is.na(d[[name]])] <- value
      }
      d
    }
  }
  onHand <- data
  onHand$x[is.na(onHand$x)] <- 0
  filled <- function(x) replace(x, is.na(x), 3)
  same <- function(expr, byHand, plain = FALSE) {
    fit <- naQuietly(as.call(c(
      as.list(expr),
      alist(data = data, na.action = fillAs(3))
    )))
    byHand <- naQuietly(as.call(c(as.list(byHand), alist(data = onHand))))
    if (inherits(fit, "bartcFit")) {
      expect_equal(
        lapply(naDraws(fit), as.vector),
        lapply(naDraws(byHand), as.vector)
      )
    } else {
      expect_equal(unclass(fit)$mu.hat.cf, unclass(byHand)$mu.hat.cf)
    }
  }
  ## inverse probability weights
  onHand$ipw <- with(data, filled(ifelse(z == 1, 1 / s, 1 / (1 - s))))
  onHand$twice <- filled(1 + data$z * data$w)
  onHand$held <- filled(data$o)
  onHand$own <- filled(data$w)
  same(
    quote(bartc(y, z, x, weights = ifelse(z == 1, 1 / s, 1 / (1 - s)))),
    quote(bartc(y, z, x, weights = ipw))
  )
  same(
    quote(bartc(y, z, x, weights.rsp = 1 + data$z * data$w, offset.rsp = o)),
    quote(bartc(y, z, x, weights.rsp = twice, offset.rsp = held))
  )
  same(
    quote(bartc(y, z, x, args.trt = list(offset = o), offset.rsp = 2 * z)),
    quote(bartc(y, z, x, args.trt = list(offset = held), offset.rsp = 2 * z))
  )
  same(
    quote(bcf(y ~ x, treatment = z, weights = w, offset = o)),
    quote(bcf(y ~ x, treatment = z, weights = own, offset = held))
  )
})

test_that("an offset that uses the treatment is of the rows na.action returns", {
  data <- naData()[c("y", "z", "x", "w", "o", "g")]
  data$z[11] <- 0
  data$w[c(8, 15, 33)] <- NA
  filled <- naFill
  ## whole where not every fit below reads them
  data[c("o", "g")] <- filled(data[c("o", "g")])
  put <- function(d) {
    d <- na.omit(d)
    names <- row.names(d)
    d <- d[order(d$x), ]
    row.names(d) <- names
    d
  }
  lost <- function(d) {
    d <- na.omit(d)
    d <- d[order(d$x), ]
    d$x <- exp(d$x)
    row.names(d) <- NULL
    d
  }
  ## a function is shown what the offset reads, also where another argument
  ## is that variable
  routes <- alist(
    alone = bartc(y, z, x, data = on, offset.rsp = 3 * z * w),
    weights = bartc(y, z, x, data = on, offset.rsp = 3 * z * w, weights = w),
    weights.rsp = bartc(
      y,
      z,
      x,
      data = on,
      offset.rsp = 3 * z * w,
      weights.rsp = w
    ),
    offset.trt = bartc(y, z, x, data = on, offset.rsp = z * o, offset.trt = o),
    group = bartc(
      y,
      z,
      x,
      data = on,
      offset.rsp = z * as.integer(g),
      group.by = g,
      use.ranef = FALSE
    ),
    bcf = bcf(y ~ x, on, treatment = z, offset = 3 * z * w),
    bcfWeights = bcf(y ~ x, on, treatment = z, offset = 3 * z * w, weights = w),
    bcfScore = bcf(
      y ~ x,
      on,
      treatment = z,
      offset = z * w,
      p.score = w / 10,
      weights = w
    )
  )
  ## read through a part of something, and as one number for every row
  routes$part <- quote(
    bartc(y, z, x, data = on, offset.rsp = cbind(3 * z * w, z)[, 1])
  )
  routes$one <- quote(bartc(y, z, x, data = on, offset.rsp = 3 * max(z)))
  drawsOf <- function(fit) {
    lapply(c("mu.obs", "mu.cf"), function(type) as.vector(extract(fit, type)))
  }
  fitOf <- function(expr, on, ...) {
    drawsOf(naQuietly(as.call(c(as.list(expr), list(...)))))
  }
  for (route in names(routes)) {
    expr <- routes[[route]]
    ## the function is given the columns the analysis reads
    read <- intersect(names(data), all.vars(expr))
    for (action in if (route == "bcfScore") list(lost) else list(put, lost)) {
      expect_equal(
        fitOf(expr, data, na.action = action),
        fitOf(expr, action(data[read])),
        info = route
      )
    }
  }
  ## one that is the treatment is that at both, and has to be a number there
  asOffset <- quote(bartc(y, z, x, data = on, offset.rsp = z))
  recoded <- function(d, how) {
    d$z <- how(d$z)
    d
  }
  whole <- na.omit(data[c("y", "z", "x")])
  expect_equal(
    fitOf(asOffset, whole, na.action = function(d) {
      recoded(d, function(z) 1 - z)
    }),
    fitOf(asOffset, recoded(whole, function(z) 1 - z))
  )
  expect_error(
    fitOf(asOffset, whole, na.action = function(d) recoded(d, factor)),
    "'offset.rsp' must be one number"
  )
  ## the outcome is observed, also where it reads the treatment
  outcome <- transform(data[c("y", "z", "x")], y = y - z)
  expect_equal(
    fitOf(
      quote(bcf(I(y - z) ~ x, on, treatment = z)),
      data,
      na.action = filled
    ),
    fitOf(quote(bcf(y ~ x, on, treatment = z)), filled(outcome))
  )
  ## what it is shown is each variable once, without the offset itself or an
  ## argument of a function written in it; na.omit reads the offset alone
  shown <- NULL
  invisible(fitOf(
    quote(bartc(
      y,
      z,
      x,
      data = on,
      offset.rsp = x * vapply(z, function(w) 3 * w, 0)
    )),
    data,
    na.action = function(d) {
      shown <<- names(d)
      na.omit(d)
    }
  ))
  expect_identical(shown, c("y", "z", "x"))
  isWhole <- complete.cases(data)
  fewerW <- replace(data, "w", list(replace(data$w, which(isWhole)[1:2], NA)))
  asOne <- quote(
    bartc(y, z, x, data = on, offset.rsp = z * ifelse(is.na(w), 1, w))
  )
  expect_equal(
    fitOf(asOne, fewerW, na.action = na.omit),
    fitOf(asOne, fewerW[complete.cases(fewerW[c("y", "z", "x")]), ])
  )
  ## the median of the offsets is not the offset of a median, which it is
  expect_equal(
    fitOf(routes$alone, data, na.action = filled),
    fitOf(routes$alone, filled(data))
  )
  ## beside 'subset', which the rows returned have been cut by
  expect_equal(
    fitOf(routes$alone, data, na.action = filled, subset = 71:12),
    fitOf(routes$alone, filled(data[71:12, ]))
  )
  ## and which reads the data as they were given
  opposite <- function(d) {
    d$x <- -d$x
    d
  }
  whole <- na.omit(data)
  isKept <- whole$x > 0
  expect_equal(
    fitOf(
      quote(bartc(y, z, x, data = on, subset = x > 0)),
      whole,
      na.action = opposite
    ),
    fitOf(quote(bartc(y, z, x, data = on)), opposite(whole), subset = isKept)
  )
  ## a function of the user's is run on the rows returned and believed, one that
  ## reads as many values elsewhere as the data has rows too
  whole <- na.omit(data)
  row.names(whole) <- seq_len(nrow(whole))
  held <- whole$w
  ofHeld <- function(z) 3 * z * held
  ofMean <- function(z) 3 * z * mean(held)
  switched <- function(d) {
    d$z[4] <- 1 - d$z[4]
    d
  }
  sorted <- function(d) d[order(d$x), ]
  nameless <- function(d) {
    row.names(d) <- NULL
    d
  }
  reads <- quote(bartc(y, z, x, data = on, offset.rsp = ofHeld(z)))
  expect_equal(
    fitOf(reads, whole, na.action = sorted),
    fitOf(routes$alone, sorted(whole))
  )
  expect_equal(
    fitOf(reads, whole, na.action = switched),
    fitOf(routes$alone, switched(whole))
  )
  few <- function(d) sorted(switched(d))[1:20, ]
  expect_error(
    suppressWarnings(fitOf(reads, whole, na.action = few)),
    "'offset.rsp' must be one number or have one value for each row \\(20\\)"
  )
  reads$offset.rsp <- quote(ofMean(z))
  for (action in list(few, function(d) nameless(sorted(d)))) {
    expect_equal(
      fitOf(reads, whole, na.action = action),
      fitOf(reads, action(whole))
    )
  }
  ## a variable of the caller's is shown, and goes with the rows
  reads$offset.rsp <- quote(3 * z * held)
  expect_equal(
    fitOf(reads, whole, na.action = function(d) nameless(sorted(d))),
    fitOf(routes$alone, nameless(sorted(whole)))
  )
  ## but for rounding
  expect_equal(
    fitOf(routes$alone, whole, na.action = function(d) signif(d, 9)),
    fitOf(routes$alone, whole),
    tolerance = 1e-4
  )
  ## where the function changed nothing that an offset or a confounder reads, it
  ## is that of the data's rows, whatever else it reads there
  data$x2 <- data$o^2
  ofColumn <- alist(
    bartc(y, z, x, data = on, offset.rsp = 3 * z * (o - mean(o))),
    bartc(y, z, x, data = on, offset.rsp = 3 * (z - max(z)) * o),
    bartc(y, z, x, data = on, offset.rsp = z * rank(o)),
    bartc(y, z, x, data = on, offset.rsp = ofOrder(z)),
    bcf(y ~ x, on, treatment = z, offset = 3 * z * (o - mean(o))),
    bartc(y, z, x + I(z * x2^2), data = on)
  )
  ofOrder <- function(z) 3 * z * seq_along(z)
  data$w <- NULL
  complete <- function(d) d[complete.cases(d), ]
  dropAndSort <- function(d) {
    d <- complete(d)
    d[order(d$x), ]
  }
  dropAndFill <- function(d) {
    d <- d[!is.na(d$y) & !is.na(d$z), ]
    d$x[is.na(d$x)] <- 0.25
    d
  }
  dropAndRescale <- function(d) {
    d <- complete(d)
    d$x <- 4 * d$x
    d
  }
  for (expr in ofColumn) {
    omitted <- fitOf(expr, data, na.action = na.omit)
    expect_equal(fitOf(expr, data, na.action = dropAndRescale), omitted)
    at <- match(row.names(dropAndSort(data)), row.names(data))
    expect_equal(
      fitOf(expr, data, na.action = dropAndSort),
      fitOf(expr, data, subset = at)
    )
    byHand <- data
    byHand$x[is.na(byHand$x)] <- 0.25
    expect_equal(
      fitOf(expr, data, na.action = dropAndFill),
      fitOf(expr, byHand, subset = which(!is.na(data$y) & !is.na(data$z)))
    )
  }
  counted <- na.omit(data)
  ## copies of a row that 'subset' made each keep the value returned for them
  onlyX <- quote(bartc(y, z, x, data = on))
  apart <- function(d) {
    d$x <- d$x + seq_len(nrow(d)) / 10
    d
  }
  copies <- c(1:20, 5:25, 30:40)
  expect_equal(
    fitOf(onlyX, counted, na.action = apart, subset = copies),
    fitOf(onlyX, apart(counted[copies, ]))
  )
  ## a caller's variable that only a function written out in the offset reads
  ## is cut to the rows, also where the offset is computed again
  ofRow <- quote(bartc(
    y,
    z,
    x,
    data = on,
    offset.rsp = vapply(seq_along(z), function(i) z[i] * beside[i], 0)
  ))
  beside <- counted$o
  gone <- replace(counted, "z", list(replace(counted$z, 7L, NA)))
  treated <- function(d) replace(d, is.na(d), 1L)[12:3, ]
  expect_equal(
    fitOf(ofRow, gone, na.action = treated),
    {
      beside <- beside[12:3]
      fitOf(ofRow, treated(gone))
    }
  )
  ## one read by a function written out in the offset goes with the rows
  inFunction <- quote(bartc(
    y,
    z,
    x,
    data = on,
    offset.rsp = mapply(function(t, i) 3 * t * held[i], z, seq_along(z))
  ))
  expect_equal(
    fitOf(inFunction, whole, na.action = sorted),
    fitOf(routes$alone, sorted(whole))
  )
  ## but not a table, beside what depends on the other rows too
  looked <- table <- quote(
    bartc(y, z, x, data = on, offset.rsp = z * (perId[id] - mean(o)))
  )
  looked$offset.rsp <- quote(z * (v - mean(o)))
  whole$id <- rev(seq_len(nrow(whole)))
  perId <- rnorm(nrow(whole))
  whole$v <- perId[whole$id]
  expect_equal(
    fitOf(table, whole, na.action = sorted),
    fitOf(looked, whole, na.action = sorted)
  )
  expect_error(
    fitOf(inFunction, whole, na.action = lost),
    "cannot tell which rows 'na.action' returned",
    fixed = TRUE
  )
  ## what it reads of the data alone needs no rows
  centered <- quote(bartc(y, z, x, data = on, offset.rsp = z * (o - mean(o))))
  doubled <- function(d) {
    d <- lost(d)
    d$o <- 2 * d$o
    d
  }
  expect_equal(
    fitOf(centered, counted, na.action = doubled),
    fitOf(centered, doubled(counted))
  )
  ## a treatment that is an expression, filled in
  expect_equal(
    fitOf(
      quote(bartc(y, z == 1, x, data = on, offset.rsp = 2 * (z == 1))),
      naData(),
      na.action = function(d) {
        d[["z == 1"]][is.na(d[["z == 1"]])] <- TRUE
        filled(d)
      }
    ),
    fitOf(
      quote(bartc(y, z, x, data = on, offset.rsp = 2 * z)),
      transform(filled(naData()), z = is.na(naData()$z) | naData()$z %in% 1)
    )
  )
})

test_that("na.action finds rows by the names they have in the data", {
  data <- argData[c("y", "z", "x")]
  matrixOf <- function(d) as.matrix(d["x"])
  without <- function(d) d[!rownames(d) %in% c("5", "9"), ]
  forms <- alist(
    bartc(y, z, x, data = D),
    bartc(D$y, D$z, D$x),
    bcf(y ~ x, D, treatment = z),
    bcf(matrixOf(D), D$y, treatment = D$z)
  )
  values <- function(fit) {
    if (inherits(fit, "bartcFit")) {
      lapply(naDraws(fit), as.vector)
    } else {
      as.vector(fit$mu.hat.cf)
    }
  }
  numbers <- list(NULL, 4:argN)
  for (expr in forms) {
    for (rows in numbers) {
      D <- data
      byName <- expr
      byName$na.action <- quote(without)
      byName$subset <- rows
      fit <- naQuietly(byName)
      expect_identical(names(fit$na.action), c("5", "9"))
      D <- data[setdiff(if (is.null(rows)) seq_len(argN) else rows, c(5, 9)), ]
      expect_identical(values(fit), values(naQuietly(expr)))
    }
  }
  ## names of the user's own
  row.names(data) <- paste0("id", seq_len(argN))
  without <- function(d) d[rownames(d) != "id7", ]
  D <- data
  for (expr in forms[c(1L, 3L)]) {
    expr$na.action <- quote(without)
    expect_identical(c(naQuietly(expr)$na.action), c(id7 = 7L))
  }
})

test_that("a value filled in for one variable is none of another made of it", {
  data <- naData()[c("y", "z", "x")]
  data$z[11] <- 0
  fillX <- function(d) {
    d$x[is.na(d$x)] <- 0
    d
  }
  onHand <- fillX(data)
  onHand$logged <- log(4 + data$x)
  expect_true(anyNA(onHand$logged))
  expect_identical(
    lapply(
      naDraws(naQuietly(quote(
        bartc(y, z, x + log(4 + x), data = data, na.action = fillX)
      ))),
      as.vector
    ),
    lapply(
      naDraws(naQuietly(quote(bartc(y, z, x + logged, data = onHand)))),
      as.vector
    )
  )
  expect_error(
    naQuietly(quote(
      bartc(y, z, x, data = data, weights = 4 + x, na.action = fillX)
    )),
    "'weights' is missing at row"
  )
})

test_that("what is written with the treatment is computed from what na.action returns", {
  data <- na.omit(naData()[c("y", "z", "x", "x2", "w")])
  row.names(data) <- NULL
  drawsOf <- function(expr, on, ...) {
    fit <- naQuietly(as.call(c(as.list(expr), list(...))))
    values <- lapply(c("mu.obs", "mu.cf"), function(type) {
      as.vector(extract(fit, type))
    })
    c(values, as.vector(fit$p.score))
  }
  actions <- list(
    rounded = function(d) {
      isNumber <- names(d) %in% c("x", "x2", "w")
      d[isNumber] <- lapply(d[isNumber], round, 1L)
      d
    },
    scaled = function(d) {
      d$w <- 2 * d$w
      d
    },
    capped = function(d) {
      d$w <- pmin(d$w, 2)
      d[order(d$x), ]
    },
    nameless = function(d) {
      d$w <- d$w + 1
      d <- d[d$w > 2.2, ]
      row.names(d) <- NULL
      d
    }
  )
  routes <- alist(
    offset = bartc(y, z, x, data = on, offset.rsp = 3 * z * w),
    centered = bartc(y, z, x, data = on, offset.rsp = z * (w - mean(w))),
    log = bartc(y, z, x + w, data = on, offset.rsp = z * log(w)),
    confounder = bartc(y, z, x + I(w * z), data = on, method.trt = "none"),
    glm = bartc(y, z, x + w + I(x2 * z), data = on, method.trt = "glm"),
    equality = bartc(y, z == 1, x + w, data = on, offset.rsp = w * (z == 1)),
    bcf = bcf(y ~ x + w, on, treatment = z, offset = z * w)
  )
  for (route in names(routes)) {
    expr <- routes[[route]]
    read <- intersect(names(data), all.vars(expr))
    for (action in names(actions)) {
      expect_equal(
        drawsOf(expr, data, na.action = actions[[action]]),
        drawsOf(expr, actions[[action]](data[read])),
        info = paste(route, action)
      )
    }
  }
  ## the offset reads the w returned, though a confounder is log(w) too
  expect_equal(
    drawsOf(
      quote(bartc(y, z, x + log(w), data = on, offset.rsp = z * log(w))),
      data,
      na.action = actions$scaled
    ),
    drawsOf(
      quote(bartc(y, z, x + v, data = on, offset.rsp = z * log(w))),
      transform(data, v = log(w), w = 2 * w)
    )
  )
  ## a part of an object is shown as it is written
  held <- list(w = data$w)
  expect_equal(
    drawsOf(
      quote(bartc(y, z, x, data = on, offset.rsp = z * held$w)),
      data,
      na.action = function(d) {
        d[["held$w"]] <- round(d[["held$w"]], 1L)
        d
      }
    ),
    drawsOf(
      quote(bartc(y, z, x, data = on, offset.rsp = z * w)),
      transform(data, w = round(w, 1L))
    )
  )
  ## the offset is no column, and a row that has none stops the call
  expect_error(
    drawsOf(routes$offset, data, na.action = function(d) {
      d[!is.na(d[["(offset.rsp)"]]), ]
    }),
    "leaves out every row"
  )
  data$w[5] <- -1
  expect_error(
    drawsOf(routes$log, data, na.action = function(d) na.omit(d)),
    "'offset.rsp' is missing at row"
  )
})

test_that("na.action is given the values of a sparse confounder", {
  skip_if_not_installed("Matrix")
  data <- argData
  x <- Matrix::Matrix(cbind(a = data$x, b = rev(data$x)), sparse = TRUE)
  data$y[5:6] <- NA
  fit <- naQuietly(quote(
    bcf(x, data$y, treatment = data$z, na.action = na.omit)
  ))
  whole <- x[-(5:6), ]
  byHand <- data[-(5:6), ]
  plain <- naQuietly(quote(bcf(whole, byHand$y, treatment = byHand$z)))
  expect_identical(fit$mu.hat.cf, plain$mu.hat.cf)
  ## a value that is missing leaves its row out, read without the others
  gaps <- x
  gaps[7:8, "b"] <- NA
  byHand <- data[-(5:8), ]
  whole <- x[-(5:8), ]
  expect_identical(
    naQuietly(quote(
      bcf(gaps, data$y, treatment = data$z, na.action = na.omit)
    ))$mu.hat.cf,
    naQuietly(quote(bcf(whole, byHand$y, treatment = byHand$z)))$mu.hat.cf
  )

  ## its own function sees and changes every value, of a matrix and a column
  data <- argData
  row.names(data) <- NULL
  counts <- data.frame(a = pmax(data$x, 0), b = rep_len(c(0, 0, 0, 1.26), argN))
  data$a <- counts$a
  sparse <- data
  sparse$a <- methods::as(data$a, "sparseVector")
  asSparse <- function(d) {
    methods::as(as.matrix(d), "CsparseMatrix")
  }
  surfaces <- function(fit) {
    lapply(c("mu.obs", "mu.cf"), function(type) {
      as.vector(extract(fit, type))
    })
  }
  seen <- NULL
  numbers <- function(d) names(d) %in% c("a", "b", "x", "m.a", "m.b")
  rounded <- function(d) {
    seen <<- d
    d[numbers(d)] <- lapply(d[numbers(d)], round, 1L)
    d
  }
  actions <- list(
    rounded,
    function(d) rounded(d)[order(d$y), ],
    function(d) rounded(d)[1:35, ],
    function(d) {
      d <- rounded(d)[60:20, ]
      row.names(d) <- NULL
      d
    }
  )
  for (action in actions) {
    byHand <- action(data[c("y", "z", "a", "x")])
    for (expr in alist(
      bartc(y, z, a + x, data = on),
      bartc(y, z, a + x, data = on, offset.rsp = z * x),
      bcf(y ~ a + x, on, treatment = z)
    )) {
      on <- sparse
      fit <- naQuietly(as.call(c(as.list(expr), na.action = action)))
      expect_identical(as.vector(seen$a), data$a)
      on <- byHand
      on$a <- methods::as(byHand$a, "sparseVector")
      expect_equal(surfaces(fit), surfaces(naQuietly(expr)))
    }
    y <- data$y
    z <- data$z
    m <- asSparse(counts)
    fit <- naQuietly(quote(bcf(m, y, treatment = z, na.action = action)))
    expect_identical(unname(as.list(seen[3:4])), unname(as.list(counts)))
    kept <- action(data.frame(y = y, z = z, counts))
    m <- asSparse(kept[c("a", "b")])
    y <- kept$y
    z <- kept$z
    expect_equal(
      surfaces(fit),
      surfaces(naQuietly(quote(bcf(m, y, treatment = z))))
    )
  }
})

test_that("an na.action whose result cannot be used stops and says why", {
  data <- naData()[c("y", "z", "x", "f")]
  data$z[11] <- 0
  returns <- list(
    "left out 'x'" = function(d) d[names(d) != "x"],
    "added 'new'" = function(d) cbind(d, new = 1),
    "left out 'x' and added 'X'" = function(d) {
      names(d)[names(d) == "x"] <- "X"
      d
    },
    "of class \"matrix\"" = function(d) as.matrix(d),
    "of class \"NULL\"" = function(d) NULL,
    "leaves out every row" = function(d) d[0L, ]
  )
  for (i in seq_along(returns)) {
    said <- names(returns)[i]
    action <- returns[[i]]
    for (expr in alist(
      bartc(y, z, x, data = data, na.action = action),
      bcf(y ~ x, data, treatment = z, na.action = action)
    )) {
      expect_error(naQuietly(expr), said, fixed = TRUE)
    }
  }
})

test_that("na.omit stops where it leaves no row or one treatment group", {
  data <- naData()
  everyRow <- "leaves out every row: .*'unused' is missing in 60 rows"
  oneGroup <- "leaves only rows where 'z' is 1, and an effect needs both"
  expect_error(
    naQuietly(quote(bartc(y, z, unused, data = data, na.action = na.omit))),
    everyRow
  )
  expect_error(
    naQuietly(quote(bcf(y ~ unused, data, treatment = z, na.action = na.omit))),
    everyRow
  )
  data$x[which(data$z == 0)] <- NA
  expect_error(
    naQuietly(quote(bartc(y, z, x, data = data, na.action = na.omit))),
    oneGroup
  )
  expect_error(
    naQuietly(quote(bcf(y ~ x, data, treatment = z, na.action = na.omit))),
    oneGroup
  )
})

test_that("bcf's response model reads a missing outcome on the rows fit alone", {
  expect_error(
    naQuietly(quote(
      bartc(
        some,
        z,
        x,
        data = argData,
        method.rsp = "bcf",
        subset = !is.na(some)
      )
    )),
    NA
  )
})

test_that("na.action reads every variable, also where two print alike", {
  data <- naData()
  data$z[11] <- 0
  gone <- naRows(data, c("y", "z", "x"))
  whole <- data[-gone, ]
  values <- function(fit) lapply(naDraws(fit)[1:5], as.vector)

  ## values, which do.call puts in the call, have no names to tell them apart
  given <- function(data, fn = bartc, ...) {
    do.call(fn, c(list(data$y, data$z, data$x, ...), argSmall))
  }
  for (variable in c("x", "z", "y")) {
    one <- argData
    one[[variable]][1:3] <- NA
    fit <- suppressMessages(given(one, na.action = na.omit))
    expect_identical(as.vector(fit$na.action), 1:3, info = variable)
    expect_identical(
      values(fit),
      values(suppressMessages(given(argData[-(1:3), ]))),
      info = variable
    )
  }
  fit <- suppressMessages(given(data, na.action = na.omit))
  expect_identical(values(fit), values(suppressMessages(given(whole))))
  expect_error(
    given(data[-(9:10), ], na.action = na.fail),
    "'confounders' is missing in 3 rows"
  )
  onBCF <- function(data, ...) {
    x <- as.matrix(data["x"])
    fit <- do.call(bcf, c(list(x, data$y, treatment = data$z, ...), argSmall))
    unclass(fit)[c("mu.hat.obs", "mu.hat.cf", "sigma", "y", "trt")]
  }
  expect_identical(onBCF(data, na.action = na.omit), onBCF(whole))

  ## a message cuts a long expression short
  long <- paste0(strrep("long.name.of.a.confounder.", 3L), c("one", "two"))
  data[long] <- data[c("x2", "x")]
  whole[long] <- whole[c("x2", "x")]
  long <- lapply(long, as.name)
  sum <- call("+", call("abs", long[[1L]]), call("abs", long[[2L]]))
  formula <- call("~", quote(y), sum)
  for (expr in list(
    bquote(bartc(y, z, .(sum))),
    bquote(bcf(.(formula), treatment = z))
  )) {
    fitOn <- function(...) naQuietly(as.call(c(as.list(expr), ...)))
    fit <- fitOn(alist(data = data, na.action = na.omit))
    expect_identical(as.vector(fit$na.action), gone)
    expect_identical(
      as.vector(extract(fit, "mu.cf")),
      as.vector(extract(fitOn(alist(data = whole)), "mu.cf"))
    )
    expect_error(
      fitOn(alist(data = data, subset = !is.na(y), na.action = na.fail)),
      "na.fail allows no missing value, and .* is missing in 3 rows"
    )
  }
})

test_that("a treatment that is a matrix of one column is fit as its vector", {
  data <- naData()
  gone <- naRows(data, c("y", "z", "x"))
  whole <- data[-gone, ]
  values <- function(fit) lapply(naDraws(fit)[1:5], as.vector)
  for (method in c("bart", "bcf")) {
    fit <- naQuietly(quote(
      bartc(
        y,
        cbind(z),
        x,
        data = data,
        method.rsp = method,
        na.action = na.omit
      )
    ))
    byHand <- naQuietly(quote(
      bartc(y, z, x, data = whole, method.rsp = method)
    ))
    expect_identical(as.vector(fit$na.action), gone, info = method)
    expect_identical(values(fit), values(byHand), info = method)
  }
  byHand <- naQuietly(quote(
    bartc(whole$y, whole$z, whole$x, estimand = "att")
  ))
  for (treatment in alist(cbind(data$z), data["z"])) {
    fit <- naQuietly(bquote(
      bartc(
        data$y,
        .(treatment),
        data$x,
        estimand = "att",
        na.action = na.exclude
      )
    ))
    expect_identical(values(fit), values(byHand))
    expect_identical(fit$trt.excluded, as.numeric(data$z[gone]))
    expect_identical(length(fitted(fit, "icate")), sum(data$z, na.rm = TRUE))
  }
  expect_error(
    naQuietly(quote(
      bartc(whole$y, cbind(whole$z), whole$x2 / whole$w, na.action = na.fail)
    )),
    "is missing in 1 row"
  )
})

test_that("a response of more than one column is refused as it is without na.omit", {
  skip_if_not_installed("survival")
  data <- naData()
  data$time <- exp(data$x2)
  for (expr in alist(
    bartc(survival::Surv(time, z), z, x2, data = data),
    bartc(cbind(y, x2), z, x2, data = data)
  )) {
    expr$na.action <- quote(na.omit)
    expect_error(
      naQuietly(expr),
      "bartc takes a response of one column, and .* has 2 columns"
    )
  }
})

test_that("a confounder that is not in 'data' is cut to the rows modeled", {
  data <- argData[c("y", "z", "f")]
  whole <- argData
  beside <- argData$x
  gaps <- argData$gap
  rows <- c(60:20, 11:1)
  missing <- data
  missing$y[4:6] <- NA
  wholeMissing <- whole
  wholeMissing$y[4:6] <- NA
  values <- function(fit) lapply(naDraws(fit)[1:5], as.vector)
  pairs <- list(
    alist(
      bartc(y, z, beside, data = data, subset = rows),
      bartc(y, z, x, data = whole[rows, ])
    ),
    alist(
      bartc(y, z, beside, data = data, subset = argN:1, method.trt = "none"),
      bartc(y, z, x, data = whole[argN:1, ], method.trt = "none")
    ),
    alist(
      bartc(y, z, gaps, data = data, na.action = na.omit),
      bartc(y, z, x, data = whole[-(1:3), ])
    ),
    alist(
      bartc(y, z, beside, data = missing),
      bartc(y, z, x, data = wholeMissing)
    )
  )
  if (requireNamespace("stan4bart", quietly = TRUE)) {
    pairs <- c(
      pairs,
      list(alist(
        bartc(y, z, beside, data = missing, group.by = f),
        bartc(y, z, x, data = wholeMissing, group.by = f)
      ))
    )
  }
  for (pair in pairs) {
    expect_identical(
      values(naQuietly(pair[[1L]])),
      values(naQuietly(pair[[2L]])),
      info = deparse(pair[[1L]])[1L]
    )
  }
})

test_that("na.action is called once, and the rows it returns are the ones analyzed", {
  data <- naData()[c("y", "z", "x", "x2", "w", "o")]
  data$z[11] <- 0
  unnamed <- function(d) {
    row.names(d) <- NULL
    d
  }
  changes <- list(
    sorted = function(d) na.omit(d)[order(na.omit(d)$x), ],
    "sorted, unnamed" = function(d) unnamed(na.omit(d)[order(na.omit(d)$x), ]),
    repeated = function(d) na.omit(d)[c(1L, 1:30, 7L), ],
    "repeated, unnamed" = function(d) unnamed(na.omit(d)[c(1L, 1:30, 7L), ]),
    twice = function(d) rbind(na.omit(d), na.omit(d)),
    half = function(d) na.omit(d)[c(30:16, 5:1), ],
    ## each value but the outcome's that of the row above
    lagged = function(d) {
      d[-1L] <- lapply(d[-1L], function(x) c(NA, x[-length(x)]))
      na.omit(d)
    },
    "changed, unnamed" = function(d) {
      d <- unnamed(na.omit(d))
      d$x <- 2 * d$x + 1
      d[order(d$x), ]
    },
    remade = function(d) {
      d <- na.omit(d)[order(na.omit(d)$x2), ]
      as.data.frame(lapply(d, `+`, 0), optional = TRUE)
    },
    ## names put back on sorted rows are believed
    "put back" = function(d) {
      d <- na.omit(d)
      names <- row.names(d)
      d <- d[order(d$x), ]
      row.names(d) <- names
      d
    },
    reordered = function(d) na.omit(d)[rev(names(d))]
  )
  calls <- 0L
  matrixOf <- function(d) cbind(x = d$x, x2 = d$x2)
  ## with an offset that reads the treatment, whose value at the other one is
  ## of the same row
  routes <- alist(
    data = bartc(y, z, x + x2, data = on, offset.rsp = z * o, weights = w),
    none = bartc(on$y, on$z, matrixOf(on), offset.rsp = on$z * on$o),
    glm = bartc(
      y,
      z,
      x + x2,
      data = on,
      method.trt = "glm",
      offset.trt = o
    ),
    bcf = bcf(y ~ x + x2, on, treatment = z, weights = w, offset = z * o),
    "bcf of a matrix" = bcf(matrixOf(on), on$y, treatment = on$z)
  )
  for (route in names(routes)) {
    expr <- routes[[route]]
    fitOf <- function(on, ...) {
      naQuietly(as.call(c(as.list(expr), list(...))))
    }
    drawsOf <- function(fit) {
      c(
        lapply(c("mu.obs", "mu.cf"), function(type) {
          as.vector(extract(fit, type))
        }),
        list(as.vector(fit$trt))
      )
    }
    for (name in names(changes)) {
      info <- paste(route, name)
      change <- changes[[name]]
      calls <- 0L
      fit <- fitOf(data, na.action = function(d) {
        calls <<- calls + 1L
        change(d)
      })
      expect_identical(calls, 1L, info = info)
      ## the analysis reads these columns alone
      read <- if (route %in% c("data", "bcf")) {
        names(data)
      } else if (route == "glm") {
        c("y", "z", "x", "x2", "o")
      } else {
        c("y", "z", "x", "x2", if (route == "none") "o")
      }
      expect_equal(
        drawsOf(fit),
        drawsOf(fitOf(change(data[read]))),
        info = info
      )
    }
  }
  ## rows that nothing tells are numbered, not named as a matrix's were
  x <- matrixOf(data)
  rownames(x) <- paste0("r", seq_len(nrow(x)))
  fit <- naQuietly(quote(
    bartc(data$y, data$z, x, na.action = changes[["sorted, unnamed"]])
  ))
  effects <- colnames(extract(fit, "icate", sample = "all"))
  expect_identical(effects, as.character(seq_along(effects)))
  ## a function is called as lm calls it, and sees no variable of the package's
  from <- NULL
  naQuietly(quote(bartc(y, z, x, data = data, na.action = function(d) {
    from <<- parent.frame()
    na.omit(d)
  })))
  expect_identical(from, globalenv())
  ## a repeated row counts again in the average, as subset has it
  whole <- na.omit(data)
  row.names(whole) <- NULL
  twice <- c(1L, 1L, 2:40)
  both <- function(expr) {
    list(
      naQuietly(as.call(c(as.list(expr), na.action = function(d) d[twice, ]))),
      naQuietly(as.call(c(as.list(expr), subset = quote(twice))))
    )
  }
  fits <- both(quote(bartc(y, z, x, data = whole)))
  expect_identical(fits[[1L]]$p.score, fits[[2L]]$p.score)
  ## a probit fit scores the two copies of the row apart in the last digit, and
  ## subset has one score for both, so the draws are compared without it
  fits <- both(quote(bartc(y, z, x, data = whole, method.trt = "none")))
  repeated <- fits[[1L]]
  bySubset <- fits[[2L]]
  expect_identical(naDraws(repeated), naDraws(bySubset))
  expect_identical(
    summary(repeated)$estimates,
    summary(bySubset)$estimates
  )
})

test_that("na.action(fit) is the function's own record, or made from the row names", {
  data <- naData()[c("y", "z", "x")]
  data$z[11] <- 0
  gone <- naRows(data, names(data))
  recordOf <- function(action, of = quote(bartc(y, z, x, data = data))) {
    naQuietly(as.call(c(as.list(of), na.action = action)))$na.action
  }
  complete <- function(d) d[complete.cases(d), ]
  unnamed <- function(d) {
    d <- complete(d)
    row.names(d) <- NULL
    d
  }
  asOmit <- recordOf(na.omit)
  expect_identical(as.vector(asOmit), gone)
  left <- match(row.names(complete(data))[1:40], row.names(data))
  left <- setdiff(seq_len(nrow(data)), left)
  left <- structure(left, names = row.names(data)[left], class = "omit")
  for (of in alist(
    bartc(y, z, x, data = data),
    bcf(y ~ x, data, treatment = z)
  )) {
    expect_identical(recordOf(complete, of), asOmit)
    expect_identical(recordOf(function(d) complete(d)[40:1, ], of)[], left[])
    expect_null(recordOf(unnamed, of))
    expect_null(recordOf(function(d) complete(d)[c(1L, 1:40), ], of))
  }
  ## na.exclude's pads fitted, in the order of the rows, as lm does
  row.names(data) <- paste0("r", seq_len(nrow(data)))
  data$x[58] <- NA
  backwards <- function(d) {
    d <- na.exclude(d)
    d[rev(seq_len(nrow(d))), ]
  }
  fit <- naQuietly(quote(bartc(y, z, x, data = data, na.action = backwards)))
  ofLm <- lm(y ~ z + x, data, na.action = backwards)
  padded <- fitted(fit, "mu.obs", sample = "all")
  expect_identical(is.na(as.vector(padded)), is.na(unname(residuals(ofLm))))
  ## where it then left out others, the names say which
  shorter <- function(d) na.exclude(d)[1:40, ]
  fit <- naQuietly(quote(bartc(y, z, x, data = data, na.action = shorter)))
  expect_length(fitted(fit, "mu.obs", sample = "all"), nrow(data))
  ## its record pads also where the names were lost
  renumbered <- function(d) {
    d <- na.exclude(d)
    row.names(d) <- NULL
    d
  }
  fit <- naQuietly(quote(bartc(y, z, x, data = data, na.action = renumbered)))
  expect_length(fitted(fit, "mu.obs", sample = "all"), nrow(data))
  ## with neither, nothing says which, so there is no place for the others
  nameless <- function(d) {
    d <- shorter(d)
    row.names(d) <- NULL
    d
  }
  fit <- naQuietly(quote(bartc(y, z, x, data = data, na.action = nameless)))
  expect_length(fitted(fit, "mu.obs", sample = "all"), 40L)
})

test_that("the rows an na.action returned are told by dbarts' rule", {
  data <- naData()[c("y", "z", "x")]
  data$z[11] <- 0
  n <- nrow(data)
  scores <- seq(0.2, 0.8, length.out = n)
  complete <- function(d) d[complete.cases(d), ]
  unnamed <- function(d) {
    row.names(d) <- NULL
    d
  }
  asText <- function(d) {
    row.names(d) <- as.character(seq_len(nrow(d)))
    d
  }
  backwards <- function(d) d[rev(seq_len(nrow(d))), ]
  double <- function(d) {
    d$x <- 2 * d$x
    d
  }
  recorded <- function(d, rows) {
    structure(d, na.action = structure(rows, class = "omit"))
  }
  gone <- naRows(data, names(data))
  kept <- setdiff(seq_len(n), gone)
  wrong <- seq_along(gone) + 20L
  ## The names say which. A new count of the rows names none of these data's; then
  ## it is the rows whose values were kept, and where neither says, they are not
  ## told.
  ## dbarts and stan4bart test the same functions.
  placed <- list(
    "complete" = list(complete, kept),
    "recorded, unnamed" = list(function(d) unnamed(na.omit(d)), kept),
    "recorded, as text" = list(function(d) asText(na.omit(d)), kept),
    "own record, unnamed" = list(
      function(d) recorded(unnamed(complete(d)), rev(gone)),
      kept
    ),
    "wrong record, named" = list(
      function(d) recorded(complete(d), wrong),
      kept
    ),
    "recorded, more gone" = list(function(d) na.omit(d)[5:40, ], kept[5:40]),
    "recorded, backwards" = list(
      function(d) backwards(na.omit(d)),
      rev(kept)
    ),
    "recorded, changed" = list(function(d) double(na.omit(d)), kept),
    "as text" = list(function(d) asText(complete(d)), NULL),
    "recorded, backwards, as text" = list(
      function(d) asText(backwards(na.omit(d))),
      NULL
    ),
    "recorded, backwards, unnamed" = list(
      function(d) unnamed(backwards(na.omit(d))),
      NULL
    ),
    "wrong record, unnamed" = list(
      function(d) recorded(unnamed(complete(d)), wrong),
      NULL
    ),
    "sorted, as text" = list(
      function(d) asText(complete(d)[order(complete(d)$x), ]),
      NULL
    ),
    "repeated" = list(function(d) complete(d)[c(1L, 1:40), ], NULL)
  )
  for (name in names(placed)) {
    action <- placed[[name]][[1L]]
    rows <- placed[[name]][[2L]]
    ## scores that the fit does not use are not shown, so their rows are needed
    fitOf <- function() {
      naQuietly(quote(bartc(
        y,
        z,
        x,
        data = data,
        method.trt = scores,
        p.scoreAsCovariate = FALSE,
        na.action = action
      )))
    }
    if (is.null(rows)) {
      expect_error(
        fitOf(),
        "cannot tell which rows 'na.action' returned",
        fixed = TRUE,
        info = name
      )
    } else {
      fit <- fitOf()
      left <- setdiff(seq_len(n), rows)
      expect_equal(as.vector(fit$p.score), scores[rows], info = name)
      expect_identical(
        fit$na.action,
        structure(left, names = row.names(data)[left], class = "omit"),
        info = name
      )
    }
  }
})

test_that("rows left out at the end of the data are told by their names", {
  data <- na.omit(naData()[c("y", "z", "x")])
  row.names(data) <- NULL
  n <- nrow(data)
  scores <- seq(0.2, 0.8, length.out = n)
  data$x[n - 0:2] <- NA
  fitOf <- function(action) {
    naQuietly(quote(bartc(
      y,
      z,
      x,
      data = data,
      method.trt = scores,
      p.scoreAsCovariate = FALSE,
      na.action = action
    )))
  }
  double <- function(d) {
    d$x <- 2 * d$x
    d
  }
  ## the names kept run from 1, as a new count of the rows would
  for (drops in list(function(d) d[complete.cases(d), ], na.omit)) {
    fit <- fitOf(function(d) double(drops(d)))
    expect_equal(as.vector(fit$p.score), scores[seq_len(n - 3L)])
  }
})

test_that("a confounder is sparse again where that takes less memory", {
  skip_if_not_installed("Matrix")
  again <- function(value, was) {
    isS4(bartCause:::sparseAgain(value, was, seq_len(12L)))
  }
  number <- methods::as(c(1, numeric(11L)), "sparseVector")
  level <- factor(rep_len(c("a", "b"), 12L))
  few <- dbarts::sparseFactor(level, reference = "a")
  for (n in 0:12) {
    expect_identical(again(rep(1:0, c(n, 12L - n)), number), n < 8L)
    value <- factor(rep(c("b", "a"), c(n, 12L - n)), levels(level))
    expect_identical(again(value, few), n < 6L)
  }
})

test_that("given scores and a sparse matrix go with the rows, or stop", {
  data <- naData()[c("y", "z", "x")]
  data <- na.omit(data)
  row.names(data) <- NULL
  scores <- seq(0.2, 0.8, length.out = nrow(data))
  sorted <- function(d) d[order(d$x), ]
  lost <- function(d) {
    d <- sorted(d)
    row.names(d) <- NULL
    d
  }
  at <- order(data$x)
  for (action in list(sorted, lost)) {
    fit <- naQuietly(bquote(
      bartc(y, z, x, data = data, method.trt = scores, na.action = .(action))
    ))
    expect_equal(as.vector(fit$p.score), scores[at])
  }
  ## those that the fit does not use are not shown, and go by the names
  unused <- quote(bartc(
    y,
    z,
    x,
    data = data,
    method.trt = scores,
    p.scoreAsCovariate = FALSE,
    na.action = sorted
  ))
  expect_equal(as.vector(naQuietly(unused)$p.score), scores[at])
  unused$na.action <- quote(lost)
  expect_error(
    naQuietly(unused),
    "cannot tell which rows 'na.action' returned; it should keep the row names",
    fixed = TRUE
  )
  skip_if_not_installed("Matrix")
  x <- methods::as(
    Matrix::Matrix(
      cbind(a = data$x * (data$x > 0), b = seq_len(nrow(data))),
      sparse = TRUE
    ),
    "CsparseMatrix"
  )
  onMatrix <- function(x, data, action = NULL, rows = NULL) {
    fit <- naQuietly(quote(
      bcf(x, data$y, treatment = data$z, na.action = action, subset = rows)
    ))
    list(fit$mu.hat.obs, fit$mu.hat.cf)
  }
  some <- 40:6
  ofSome <- some[order(data$y[some])]
  expect_equal(
    onMatrix(x, data, function(d) d[order(d[[1L]]), ], some),
    onMatrix(x[ofSome, ], data[ofSome, ])
  )
  expect_equal(
    onMatrix(x, data, function(d) d[at, ]),
    onMatrix(x[at, ], data[at, ])
  )
  expect_equal(
    onMatrix(x, data, function(d) {
      d <- d[rev(at), ]
      row.names(d) <- NULL
      d
    }),
    onMatrix(x[rev(at), ], data[rev(at), ])
  )
})

test_that("na.action and subset together leave the rows that both keep, in order", {
  data <- naData()
  rows <- c(60:20, 11:1)
  kept <- rows[rows %not_in% naRows(data, c("y", "z", "x"))]
  whole <- data[kept, ]
  surfaces <- function(fit) {
    fit <- unclass(fit)[c("mu.hat.obs", "mu.hat.cf", "sigma", "y", "trt")]
    lapply(fit, as.vector)
  }
  values <- function(fit) lapply(naDraws(fit)[1:5], as.vector)
  x <- as.matrix(data[c("x", "x2")])
  wholeX <- x[kept, ]

  fit <- naQuietly(quote(
    bcf(
      y ~ x,
      data,
      treatment = z,
      weights = 1 + x2^2,
      subset = rows,
      na.action = na.exclude
    )
  ))
  byHand <- naQuietly(quote(
    bcf(y ~ x, whole, treatment = z, weights = 1 + x2^2)
  ))
  expect_identical(surfaces(fit), surfaces(byHand))
  expect_identical(
    as.vector(residuals(fit)[rows %in% kept]),
    as.vector(residuals(byHand))
  )
  expect_identical(length(residuals(fit)), length(rows))
  expect_identical(
    surfaces(naQuietly(quote(
      bcf(x, data$y, treatment = data$z, subset = rows, na.action = na.omit)
    ))),
    surfaces(naQuietly(quote(bcf(wholeX, whole$y, treatment = whole$z))))
  )
  expect_identical(
    values(naQuietly(quote(
      bartc(data$y, data$z, x, subset = rows, na.action = na.omit)
    ))),
    values(naQuietly(quote(bartc(whole$y, whole$z, wholeX))))
  )

  data$z[11] <- 1
  kept <- rows[rows %not_in% naRows(data, c("y", "z", "x"))]
  whole <- data[kept, ]
  for (estimand in c("att", "atc")) {
    fit <- naQuietly(quote(
      bartc(
        y,
        z,
        x,
        data = data,
        subset = rows,
        estimand = estimand,
        na.action = na.exclude
      )
    ))
    byHand <- naQuietly(quote(
      bartc(y, z, x, data = whole, estimand = estimand)
    ))
    expect_identical(values(fit), values(byHand))
    group <- rows[data$z[rows] == (estimand == "att")]
    effects <- fitted(fit, "icate")
    expect_identical(is.na(as.vector(effects)), group %not_in% kept)
    expect_identical(
      as.vector(effects[group %in% kept]),
      as.vector(fitted(byHand, "icate"))
    )
  }
})

test_that("weights that args.trt gives a glm count for na.omit", {
  data <- naData()
  whole <- data[-naRows(data, c("y", "z", "x", "w")), ]
  routes <- alist(
    bartc(y, z, x, method.trt = "glm", args.trt = list(weights = w)),
    bartc(y, z, x, method.trt = "glm", args.trt = held)
  )
  for (route in routes) {
    held <- list(weights = data$w)
    fit <- naQuietly(as.call(c(
      as.list(route),
      alist(data = data, na.action = na.omit)
    )))
    held <- list(weights = whole$w)
    byHand <- naQuietly(as.call(c(as.list(route), alist(data = whole))))
    expect_identical(naDraws(fit), naDraws(byHand))
  }
})

test_that("plot_support takes a vector with a place for each row na.exclude left out", {
  data <- naData()
  data$z[11] <- 1
  whole <- data[-naRows(data, c("y", "z", "x")), ]
  plotted <- function(data, estimand, onX, ofGroup) {
    fit <- naQuietly(quote(
      bartc(
        y,
        z,
        x + x2,
        data = data,
        estimand = estimand,
        commonSup.rule = "sd",
        na.action = na.exclude
      )
    ))
    given <- data$x2 + 10
    if (ofGroup) {
      given <- given[data$z == 1]
    }
    if (onX) {
      plot_support(fit, xvar = given, yvar = "x2")
    } else {
      plot_support(fit, xvar = "x2", yvar = given)
    }
    ## the points as they were drawn, the first call to draw any
    drawn <- lapply(recordPlot()[[1L]], function(call) call[[2L]])
    drawn <- Filter(
      function(args) length(args) > 1L && is.list(args[[2L]]),
      drawn
    )
    as.vector(drawn[[1L]][[2L]][[if (onX) "x" else "y"]])
  }
  pdf(NULL)
  on.exit(dev.off())
  dev.control("enable")
  for (estimand in c("ate", "att")) {
    expected <- whole$x2 + 10
    if (estimand == "att") {
      expected <- expected[whole$z == 1]
    }
    for (onX in c(TRUE, FALSE)) {
      for (ofGroup in unique(c(FALSE, estimand == "att"))) {
        expect_equal(plotted(data, estimand, onX, ofGroup), expected)
        expect_equal(plotted(whole, estimand, onX, ofGroup), expected)
      }
    }
  }
})

test_that("a variable of the caller's keeps its values whatever its name", {
  whole <- argData[c("y", "z", "x", "f")]
  whole$x2 <- rev(whole$x)
  whole$w <- 1 + whole$x2^2
  values <- function(fit) lapply(naDraws(fit)[1:5], as.vector)
  ## the fit of 'route', which reads 'v' beside a data frame without it, where
  ## 'v' goes by 'name'
  fitAs <- function(route, name, value, data) {
    env <- new.env(parent = environment())
    env$small <- data
    env[[name]] <- value
    route <- do.call(substitute, list(route, list(v = as.name(name))))
    naQuietly(route, env)
  }
  routes <- alist(
    x = bartc(y, z, v + x2, data = small),
    x = bartc(y, z, v + x2, data = small, method.trt = "glm"),
    x = bartc(y, z, abs(v) + x2, data = small, method.rsp = "bcf"),
    z = bartc(y, v, x + x2, data = small),
    z = bartc(y, v, x + x2, data = small, method.rsp = "bcf"),
    y = bartc(v, z, x + x2, data = small),
    f = bartc(y, z, x, data = small, group.by = v, use.ranef = FALSE),
    w = bartc(y, z, x, data = small, weights.rsp = v),
    w = bartc(y, z, x, data = small, offset.rsp = v),
    w = bartc(y, z, x, data = small, weights = v, method.rsp = "p.weight")
  )
  if (requireNamespace("stan4bart", quietly = TRUE)) {
    routes <- c(
      routes,
      alist(
        f = bartc(y, z, x, data = small, group.by = v),
        x = bartc(y, z, x2, data = small, parametric = v)
      )
    )
  }
  for (i in seq_along(routes)) {
    column <- names(routes)[i]
    small <- whole[setdiff(names(whole), column)]
    info <- deparse(routes[[i]])[1L]
    expected <- values(fitAs(routes[[i]], "other", whole[[column]], small))
    for (name in c("ps", "data", "pop.weights")) {
      fit <- fitAs(routes[[i]], name, whole[[column]], small)
      expect_identical(values(fit), expected, info = paste(name, info))
      ## the score keeps its name where nothing else has it
      if (column == "x") {
        expect_identical(
          fit$name.p.score,
          if (name == "ps") "psps" else "ps",
          info = info
        )
      }
    }
  }

  ## and without data, by an equation held in a variable, and as an element
  small <- whole[c("y", "z", "x2")]
  ps <- other <- whole$x
  held <- quote(ps + x2)
  data <- list(x = whole$x)
  expected <- values(naQuietly(quote(bartc(y, z, other + x2, data = small))))
  for (expr in alist(
    bartc(y, z, held, data = small),
    bartc(y, z, "ps + x2", data = small),
    bartc(y, z, data$x + x2, data = small)
  )) {
    expect_identical(values(naQuietly(expr)), expected)
  }
  expect_identical(
    values(naQuietly(quote(bartc(whole$y, whole$z, ps)))),
    values(naQuietly(quote(bartc(whole$y, whole$z, other))))
  )
  if (requireNamespace("stan4bart", quietly = TRUE)) {
    ## the group's own column is named g where nothing else is
    g <- whole$x
    group <- whole$f
    held <- quote(g + x2)
    expect_identical(
      values(naQuietly(quote(
        bartc(y, z, held, data = small, group.by = group)
      ))),
      values(naQuietly(quote(
        bartc(y, z, other + x2, data = small, group.by = group)
      )))
    )
  }
  z <- other <- whole$w
  small <- whole[c("y", "x")]
  surfaces <- function(expr) {
    unclass(naQuietly(expr))[c("mu.hat.obs", "mu.hat.cf")]
  }
  expect_identical(
    surfaces(quote(bcf(y ~ x, small, treatment = whole$z, weights = z))),
    surfaces(quote(bcf(y ~ x, small, treatment = whole$z, weights = other)))
  )
})

test_that("a treatment can be an expression of any length, for every method", {
  data <- argData
  data$a.long.name.for.the.treatment <- data$z
  long <- quote(
    a.long.name.for.the.treatment +
      0 * abs(a.long.name.for.the.treatment) +
      0 * a.long.name.for.the.treatment^2
  )
  expect_true(length(deparse(long)) > 1L)
  ## the treatment is kept in the type it was written in
  values <- function(fit) {
    lapply(naDraws(fit)[1:5], function(x) as.numeric(unlist(x)))
  }
  methods <- alist(
    bart = bartc(y, z, x, data = data),
    none = bartc(y, z, x, data = data, method.trt = "none"),
    glm = bartc(y, z, x, data = data, method.trt = "glm"),
    p.weight = bartc(y, z, x, data = data, method.rsp = "p.weight"),
    bcf = bartc(y, z, x, data = data, method.rsp = "bcf")
  )
  if (requireNamespace("stan4bart", quietly = TRUE)) {
    methods$varying <- quote(bartc(y, z, x, data = data, group.by = f))
  }
  for (name in names(methods)) {
    expected <- values(naQuietly(methods[[name]]))
    for (treatment in list(long, quote(z * 1), quote(z == 1))) {
      expr <- methods[[name]]
      expr[[3L]] <- treatment
      expect_identical(
        values(naQuietly(expr)),
        expected,
        info = paste(name, deparse(treatment)[1L])
      )
    }
  }
  expr <- methods$bart
  expr[[3L]] <- long
  expr$keepTrees <- TRUE
  fit <- naQuietly(expr)
  expect_equal(
    as.vector(predict(fit, data, type = "mu", combineChains = TRUE)),
    as.vector(extract(fit, "mu.obs", "all"))
  )
})

test_that("'.' leaves out the response and the treatment however they are written", {
  whole <- argData[1:50, c("y", "z", "x", "f")]
  beside <- whole$y
  small <- whole[c("z", "x", "f")]
  values <- function(fit) lapply(naDraws(fit)[1:5], as.vector)
  written <- alist(
    argData[1:50, c("y", "z", "x", "f")],
    argData[
      argData$x > -100 & argData$x < 100 & seq_len(nrow(argData)) <= 50,
      c("y", "z", "x", "f")
    ]
  )
  for (method in c("bart", "glm")) {
    ## 'small' has no response for '.' to take in
    expected <- values(naQuietly(quote(
      bartc(beside, z, ., data = small, method.trt = method)
    )))
    for (data in c(alist(whole), written)) {
      fit <- naQuietly(bquote(
        bartc(y, z, ., data = .(data), method.trt = method)
      ))
      expect_identical(values(fit), expected, info = method)
    }
    ## an expression's variables are the response's and the treatment's
    for (pair in list(
      alist(
        bartc(exp(y / 4), z, ., data = whole),
        bartc(exp(beside / 4), z, ., data = small)
      ),
      alist(
        bartc(y - z, z, ., data = whole),
        bartc(beside - z, z, ., data = small)
      ),
      alist(
        bartc(y, z == 1, ., data = whole),
        bartc(beside, z == 1, x + f, data = small)
      ),
      alist(
        bartc(y, factor(z), ., data = whole),
        bartc(beside, factor(z), x + f, data = small)
      )
    )) {
      pair <- lapply(pair, function(expr) {
        expr$method.trt <- method
        values(naQuietly(expr))
      })
      expect_identical(pair[[1L]], pair[[2L]], info = method)
    }
    ## 'subset' can read the response
    gaps <- whole
    gaps$y[1:3] <- NA
    expect_identical(
      values(naQuietly(quote(
        bartc(y, z, ., data = gaps, subset = !is.na(y), method.trt = method)
      ))),
      values(naQuietly(quote(
        bartc(y, z, ., data = whole[-(1:3), ], method.trt = method)
      ))),
      info = method
    )
  }
})

test_that("every place that takes a '.' leaves out what the treatment and the response are made of", {
  whole <- argData[c("y", "z", "x", "f")]
  whole$g <- rep_len(1:4, argN)
  whole$x[2L] <- NA
  whole$z[5L] <- NA
  whole <- whole[c("y", "z", "x", "g")]
  kept <- whole[-c(2L, 5L), ]
  values <- function(fit) {
    if (inherits(fit, "bartBCF")) {
      return(lapply(unclass(fit)[c("mu.hat.obs", "mu.hat.cf")], as.vector))
    }
    lapply(naDraws(fit)[1:5], function(x) as.numeric(unlist(x)))
  }
  ## each with '.', and with what it stands for in 'DOT'
  doors <- alist(
    bartc(exp(y), TRT, DOT, data = kept),
    bartc(exp(y), TRT, DOT, data = kept, method.trt = "glm"),
    bartc(exp(y), TRT, DOT, data = kept, method.rsp = "p.weight"),
    bartc(exp(y), TRT, DOT, data = kept, method.rsp = "bcf"),
    bartc(exp(y), TRT, x, data = kept, args.rsp = list(confounders = DOT)),
    bartc(exp(y), TRT, x, data = kept, args.trt = list(confounders = DOT)),
    bartc(exp(y), TRT, DOT, data = whole, na.action = na.omit),
    bcf(exp(y) ~ DOT, kept, treatment = TRT),
    bcf(exp(y) ~ DOT, as.list(kept), treatment = TRT),
    bcf(exp(y) ~ DOT, whole, treatment = TRT, na.action = na.omit)
  )
  if (requireNamespace("stan4bart", quietly = TRUE)) {
    doors <- c(
      doors,
      alist(
        bartc(exp(y), TRT, DOT, data = kept, group.by = g),
        bartc(exp(y), TRT, x, data = kept, parametric = DOT),
        bartc(exp(y), TRT, x, data = kept, parametric = DOT + (1 | g)),
        bartc(exp(y), TRT, x, data = kept, args.rsp = list(parametric = DOT))
      )
    )
  }
  treatments <- alist(z == 1, factor(z), kept$z, kept["z"], whole[["z"]])
  for (door in doors) {
    data <- if (is.symbol(door$data)) door$data else quote(kept)
    if (identical(door[[1L]], quote(bcf))) {
      data <- if (is.symbol(door[[3L]])) door[[3L]] else quote(kept)
    }
    for (treatment in treatments) {
      ## one taken out of a data frame has the rows of the data that is fit
      frame <- intersect(all.vars(treatment), c("kept", "whole"))
      if (length(frame) > 0L && !identical(as.name(frame), data)) {
        next
      }
      if (
        identical(door[[1L]], quote(bcf)) &&
          identical(treatment, quote(factor(z)))
      ) {
        next
      }
      write <- function(dot) {
        do.call(substitute, list(door, list(TRT = treatment, DOT = dot)))
      }
      expect_identical(
        values(naQuietly(write(quote(.)))),
        values(naQuietly(write(quote(x + g)))),
        info = deparse1(write(quote(.)))
      )
    }
  }

  ## one that is named beside the '.' stays, and another object's is not it
  other <- list(x = kept$z)
  for (pair in list(
    alist(
      bartc(y, z == 1, . + z, data = kept),
      bartc(y, z == 1, x + g + z, data = kept)
    ),
    alist(
      bartc(y, other$x, . - z, data = kept),
      bartc(y, other$x, x + g, data = kept)
    ),
    alist(
      bcf(y ~ . + z, kept, treatment = z == 1),
      bcf(y ~ x + g + z, kept, treatment = z == 1)
    )
  )) {
    expect_identical(
      values(naQuietly(pair[[1L]])),
      values(naQuietly(pair[[2L]])),
      info = deparse1(pair[[1L]])
    )
  }
})

test_that("'.' can stand for thousands of columns", {
  n <- 20L
  p <- 5000L
  x <- matrix(rnorm(n * p), n)
  data <- as.data.frame(x)
  data$y <- rnorm(n)
  data$z <- rep_len(0:1, n)
  for (expr in alist(
    bartc(y, z, ., data = data, method.trt = "none"),
    bartc(y, z == 1, ., data = data, method.trt = "none"),
    bcf(y ~ ., data, treatment = z),
    bartc(data$y, data$z, x, method.trt = "none")
  )) {
    fit <- naQuietly(expr)
    design <- if (is.null(fit$data.rsp)) fit$data else fit$data.rsp
    expect_identical(ncol(design@x), p + 1L, info = deparse1(expr))
  }
})

test_that("a treatment can have a name that needs backticks, or be a data frame", {
  data <- argData[c("y", "z", "x")]
  data$g <- rep_len(1:4, argN)
  odd <- data
  names(odd)[1:3] <- c("the y", "the z", "an x")
  values <- function(fit) lapply(naDraws(fit)[1:5], as.vector)
  methods <- alist(
    bart = bartc(y, z, x, data = data),
    bcf = bartc(y, z, x, data = data, method.rsp = "bcf")
  )
  if (requireNamespace("stan4bart", quietly = TRUE)) {
    methods$group <- quote(bartc(y, z, x, data = data, group.by = g))
    if (requireNamespace("lme4", quietly = TRUE)) {
      methods$glmer <- quote(
        bartc(y, z, x, data = data, group.by = g, method.trt = "glm")
      )
    }
  }
  names <- alist(y = `the y`, z = `the z`, x = `an x`, data = odd)
  for (method in names(methods)) {
    expr <- methods[[method]]
    expected <- values(naQuietly(expr))
    expect_identical(
      values(naQuietly(do.call(substitute, list(expr, names)))),
      expected,
      info = method
    )
    expr[[3L]] <- quote(data["z"])
    expect_identical(values(naQuietly(expr)), expected, info = method)
    if (method %in% c("bart", "group")) {
      expr <- do.call(substitute, list(methods[[method]], names))
      expr$keepTrees <- TRUE
      fit <- naQuietly(expr)
      expect_equal(
        as.vector(predict(fit, odd, type = "mu", combineChains = TRUE)),
        as.vector(extract(fit, "mu.obs", "all")),
        info = method
      )
    }
  }
  surfaces <- function(expr) {
    unclass(naQuietly(expr))[c("mu.hat.obs", "mu.hat.cf")]
  }
  expected <- surfaces(quote(bcf(y ~ x, data, treatment = z)))
  expect_identical(
    surfaces(quote(bcf(`the y` ~ `an x`, odd, treatment = `the z`))),
    expected
  )
  expect_identical(
    surfaces(quote(bcf(y ~ x, data, treatment = data["z"]))),
    expected
  )
})

test_that("a fit made by stan4bart keeps the names of the data's columns", {
  skip_if_not_installed("stan4bart")
  plain <- argData[c("y", "z", "x", "some")]
  plain$w <- 1 + abs(plain$x)
  plain$g <- factor(rep_len(1:4, argN))
  plain$h <- replace(plain$g, 1:2, NA)
  odd <- plain
  names(odd) <- c("the y", "the z", "an x", "some y", "a w", "a g", "a h")
  symbols <- lapply(structure(names(odd), names = names(plain)), as.name)
  routes <- alist(
    group = bartc(y, z, x, group.by = g),
    untreated = bartc(y, z, x, group.by = g, method.trt = "none"),
    parametric = bartc(y, z, x, parametric = w),
    both = bartc(y, z, x + I(x^2), parametric = w + (1 | g)),
    weights = bartc(y, z, x, group.by = g, weights.rsp = w, offset.rsp = w),
    subset = bartc(y, z, x, group.by = g, subset = x > -1),
    outcome = bartc(some, z, x, group.by = g),
    missing = bartc(y, z, x, group.by = h)
  )
  for (name in names(routes)) {
    fits <- lapply(list(quote(plain), quote(odd)), function(data) {
      expr <- routes[[name]]
      if (identical(data, quote(odd))) {
        expr <- do.call(substitute, list(expr, symbols))
      }
      expr$data <- data
      expr$keepTrees <- TRUE
      naQuietly(expr)
    })
    expect_identical(fits[[2L]]$name.trt, "the z", info = name)
    expect_false("the.z" %in% names(fits[[2L]]$data.rsp), info = name)
    expect_true(
      all(c("an x", "the z") %in% names(fits[[2L]]$data.rsp)),
      info = name
    )
    ## none but the groups' own copy is recorded
    expect_identical(
      as.vector(fits[[2L]]$groupColumns),
      if (name == "missing") "a h",
      info = name
    )
    given <- lapply(fits, function(fit) lapply(naDraws(fit), as.vector))
    expect_identical(given[[2L]], given[[1L]], info = name)
    expect_equal(
      as.vector(predict(fits[[2L]], odd[7:20, ], type = "icate")),
      as.vector(predict(fits[[1L]], plain[7:20, ], type = "icate")),
      info = name
    )
  }
  ## an outcome written with a string is a column made for the fit
  fit <- naQuietly(quote(bartc(
    odd[["the y"]],
    `the z`,
    `an x`,
    data = odd,
    group.by = `a g`
  )))
  expect_identical(fit$name.trt, "the z")
})

test_that("n.cuts can have one value for each of the caller's predictors", {
  data <- argData[c("y", "z", "x")]
  data$x2 <- rev(data$x)
  data$x3 <- data$x^2
  data$s <- 0.5 + data$x2 / 20
  data$g <- factor(rep_len(1:4, argN))
  onHand <- function(...) data[c("x", "x2", "x3")]
  draws <- function(fit) {
    if (inherits(fit, "bartcFit")) {
      return(naDraws(fit))
    }
    unclass(fit)[c("mu.hat.obs", "mu.hat.cf", "sigma")]
  }
  routes <- alist(
    bart = bartc(y, z, x + x2 + x3, data = data),
    values = bartc(data$y, data$z, onHand()),
    glm = bartc(y, z, x + x2 + x3, data = data, method.trt = "glm"),
    none = bartc(y, z, x + x2 + x3, data = data, method.trt = "none"),
    ofBCF = bartc(y, z, x + x2 + x3, data = data, method.rsp = "bcf"),
    crossvalidated = bartc(
      y,
      z,
      x + x2 + x3,
      data = data,
      crossvalidate = TRUE
    ),
    bcf = bcf(y ~ x + x2 + x3, data, treatment = z),
    bcfOfScore = bcf(y ~ x + x2 + x3, data, treatment = z, p.score = s)
  )
  inOrder <- c(3L, 40L, 7L)
  byName <- c(x3 = 7, x = 3, x2 = 40)
  for (name in names(routes)) {
    fitWith <- function(counts) {
      expr <- routes[[name]]
      expr$n.cuts <- counts
      draws(naQuietly(expr))
    }
    ## the added columns take the default
    stated <- fitWith(c(byName, .default = 100))
    expect_identical(fitWith(inOrder), stated, info = name)
    expect_identical(fitWith(byName), stated, info = name)
    expect_false(identical(fitWith(100L), stated), info = name)
    expect_error(fitWith(c(3L, 40L)), "'n.cuts' has 2 values", info = name)
  }

  ## a count for a column that the response model alone has, in the call, is left
  ## out of the propensity model
  cutsOf <- function(expr) {
    expr[c("keepTrees", "n.samples", "n.burn", "n.chains", "n.threads")] <-
      list(TRUE, 3L, 2L, 1L, 1L)
    fit <- suppressMessages(eval(expr))
    lapply(
      list(trt = fit$fit.trt, rsp = fit$fit.rsp),
      function(fit) fit$fit$data@n.cuts
    )
  }
  cuts <- cutsOf(quote(bartc(
    y,
    z,
    x + x2 + x3,
    data = data,
    n.cuts = c(z = 1L, ps = 9L, x2 = 40L, .default = 7L),
    verbose = FALSE
  )))
  expect_equal(cuts$trt, c(7L, 40L, 7L))
  expect_equal(cuts$rsp, c(7L, 40L, 7L, 9L, 1L))
  ## a confounder of the score's name has its count there
  cuts <- cutsOf(quote(bartc(
    y,
    z,
    x + ps,
    data = transform(data, ps = x2),
    n.cuts = c(ps = 9L, .default = 7L),
    verbose = FALSE
  )))
  expect_equal(cuts$trt, c(7L, 9L))
  ## a name that no model has stops, as does one where args.rsp has its own
  expect_error(
    naQuietly(quote(bartc(
      y,
      z,
      x + x2,
      data = data,
      n.cuts = c(x3 = 9L, .default = 7L)
    ))),
    "unrecognized variable name 'x3'"
  )
  expect_error(
    naQuietly(quote(bartc(
      y,
      z,
      x + x2,
      data = data,
      n.cuts = c(z = 9L, .default = 7L),
      args.rsp = list(n.cuts = 5L)
    ))),
    "unrecognized variable name 'z'"
  )
  ## the response model says which columns have none
  expect_error(
    naQuietly(quote(bartc(y, z, x + x2, data = data, n.cuts = c(z = 9L)))),
    "missing values for columns 'x', 'x2'"
  )

  ## a group that is no random effect is a predictor, after the confounders
  grouped <- function(counts) {
    naDraws(naQuietly(bquote(bartc(
      y,
      z,
      x + x2 + x3,
      data = data,
      group.by = g,
      use.ranef = FALSE,
      n.cuts = .(counts)
    ))))
  }
  expect_identical(
    grouped(c(inOrder, 100L)),
    grouped(c(byName, .default = 100))
  )
  expect_error(grouped(inOrder), "predictors is 4, with 'group.by' the last")
  ## one that counts the added columns too is refused
  for (expr in routes[c("glm", "none", "bcf")]) {
    expr$n.cuts <- rep(5L, if (identical(expr$method.trt, "glm")) 5L else 4L)
    expect_error(naQuietly(expr), "number of predictors is 3;")
  }
})

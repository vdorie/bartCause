## Where a setting is taken from, and what is said of a call that cannot be fit

setData <- local({
  set.seed(59)
  n <- 80L
  data <- data.frame(
    x1 = rnorm(n),
    x2 = rnorm(n),
    z = rep_len(c(0, 0, 1, 1, 1), n),
    g = rep_len(1:4, n),
    h = factor(rep_len(c("p", "q", "q"), n))
  )
  data$arm <- factor(c("a", "b")[1 + data$z])
  data$y <- data$x1 + data$z + rnorm(n, sd = 0.5)
  data
})
setFit <- function(expr, env = parent.frame()) {
  counts <- alist(
    n.samples = 6L,
    n.burn = 4L,
    n.chains = 1L,
    n.threads = 1L,
    seed = 9L,
    verbose = FALSE
  )
  expr[names(counts)] <- counts
  suppressMessages(eval(expr, env))
}
setDraws <- function(fit) {
  list(extract(fit, "icate"), if (!is.null(fit$fit.trt)) fit$p.score)
}

test_that("a setting of the trees reaches those of a fit with groups, from each place", {
  skip_if_not_installed("stan4bart")

  settings <- alist(
    monotone = c(x1 = 1, z = 1),
    monotone = monotone(c(x1 = "increasing"), prior = "leaf"),
    interactions = interactions(max.order = 1L),
    blocks = blocks(list(c("x1", "ps"), c("x2", "z"))),
    leaf.prior = normal(chi(3, Inf)),
    useQuantiles = TRUE,
    storage = "single",
    k = chi(3, Inf)
  )
  plain <- setFit(quote(
    bartc(y, z, x1 + x2, data = setData, group.by = g, n.trees = 7L)
  ))
  for (i in seq_along(settings)) {
    name <- names(settings)[i]
    info <- deparse1(settings[[i]])
    call <- quote(bartc(y, z, x1 + x2, data = setData, group.by = g))
    ofRsp <- ofBartArgs <- call
    ofRsp$n.trees <- 7L
    ofRsp$args.rsp <- as.call(c(quote(list), settings[i]))
    ofBartArgs$args.rsp <- call(
      "list",
      bart_args = as.call(c(quote(list), n.trees = 7L, settings[i]))
    )
    ofBartArgs$args.trt <- quote(list(n.trees = 7L))
    expect_silent(fit <- setFit(ofRsp))
    expect_equal(setDraws(fit), setDraws(setFit(ofBartArgs)), info = info)
    ## single storage rounds the fits, which these few trees show little of
    if (name != "storage") {
      expect_false(isTRUE(all.equal(setDraws(fit), setDraws(plain))), info)
    }
    ## the call's is the propensity model's as well, less what it has no column
    ## for; a partition and single storage are not for that model
    if (name %in% c("blocks", "storage")) {
      next
    }
    inCall <- ofRsp
    inCall$args.rsp <- NULL
    inCall[[name]] <- settings[[i]]
    inBoth <- ofRsp
    inBoth$args.trt <- inBoth$args.rsp
    if (i == 1L) {
      inBoth$args.trt <- quote(list(monotone = c(x1 = 1)))
    }
    expect_equal(
      setDraws(setFit(inCall)),
      setDraws(setFit(inBoth)),
      info = info
    )
    ## and a function's dots have it from where it was written
    forward <- function(...) bartc(y, z, x1 + x2, data = setData, ...)
    dots <- as.call(c(
      quote(forward),
      as.list(inCall)[c("group.by", "n.trees", name)]
    ))
    expect_silent(fit <- setFit(dots))
    expect_equal(setDraws(fit), setDraws(setFit(inCall)), info = info)
  }
})

test_that("a constraint on the treatment in the call is the outcome's alone", {
  for (constraint in alist(c(z = 1), monotone(c(x1 = 1, z = 1)))) {
    inCall <- setFit(bquote(
      bartc(y, z, x1 + x2, data = setData, monotone = .(constraint))
    ))
    without <- if (constraint[[1L]] == "c") {
      quote(list())
    } else {
      quote(list(monotone = c(x1 = 1)))
    }
    inLists <- setFit(bquote(bartc(
      y,
      z,
      x1 + x2,
      data = setData,
      args.rsp = list(monotone = .(constraint)),
      args.trt = .(without)
    )))
    expect_equal(setDraws(inCall), setDraws(inLists))
    expect_true(all(extract(inCall, "icate") >= 0))
  }
})

test_that("groups of columns that the scores' model has not all of say where they go", {
  call <- quote(bartc(y, z, x1 + x2, data = setData))
  said <- function(name, setting) {
    paste0(
      "the propensity score model has no '",
      name,
      "'; give '",
      setting,
      "' in args.rsp"
    )
  }
  call$blocks <- quote(blocks(list(c("x1", "x2"), c("ps", "z"))))
  expect_error(setFit(call), said("ps", "blocks"), fixed = TRUE)
  call$blocks <- quote(blocks(list(c("x1", "z"), c("ps", "x2"))))
  expect_error(setFit(call), said("z", "blocks"), fixed = TRUE)
  call$blocks <- NULL
  call$interactions <- quote(interactions(forbid = list(c("x1", "z"))))
  expect_error(setFit(call), said("z", "interactions"), fixed = TRUE)
  ## a name that neither model has is an unknown name
  call$interactions <- quote(interactions(forbid = list(c("x1", "x9"))))
  expect_error(setFit(call), "unrecognized variable name 'x9'", fixed = TRUE)
})

test_that("'bart_args' governs, and is read where it was written", {
  skip_if_not_installed("stan4bart")

  expect_warning(
    fit <- setFit(quote(bartc(
      y,
      z,
      x1 + x2,
      data = setData,
      group.by = g,
      monotone = c(x1 = 1),
      bart_args = list(monotone = c(x2 = 1))
    ))),
    "'monotone' (bart_args gives 'monotone', which governs)",
    fixed = TRUE
  )
  alone <- setFit(quote(bartc(
    y,
    z,
    x1 + x2,
    data = setData,
    group.by = g,
    bart_args = list(monotone = c(x2 = 1))
  )))
  expect_equal(setDraws(fit), setDraws(alone))
  ## a setting that is no argument of dbarts::bart has only that place
  expect_warning(
    setFit(quote(bartc(
      y,
      z,
      x1 + x2,
      data = setData,
      group.by = g,
      treeShift = TRUE
    ))),
    "'treeShift' (for a model fit by stan4bart, put it in bart_args)",
    fixed = TRUE
  )
  ## with vectors and no data, a variable of a function's own
  fitWith <- function() {
    size <- 3
    y <- setData$y
    z <- setData$z
    x <- as.matrix(setData[c("x1", "x2")])
    g <- setData$g
    setFit(quote(
      bartc(y, z, x, group.by = g, bart_args = list(k = chi(size, Inf)))
    ))
  }
  expected <- setFit(quote(bartc(
    setData$y,
    setData$z,
    as.matrix(setData[c("x1", "x2")]),
    group.by = setData$g,
    k = chi(3, Inf)
  )))
  expect_equal(setDraws(fitWith()), setDraws(expected))
})

test_that("an argument that another response method reads is said to be unused", {
  call <- quote(bartc(y, z, x1 + x2, data = setData))
  plain <- setDraws(setFit(call))
  given <- alist(
    n.trees.treatment = 5L,
    treatment.base = 0.5,
    treatment.power = 3,
    sd.moderate = 0.1,
    sd.control = 0.1
  )
  for (name in names(given)) {
    said <- paste0(
      "arguments not used: '",
      name,
      "' (only method.rsp = \"bcf\" reads it)"
    )
    inCall <- inList <- call
    inCall[name] <- given[name]
    inList$args.rsp <- as.call(c(quote(list), given[name]))
    for (expr in list(inCall, inList)) {
      expect_warning(fit <- setFit(expr), said, fixed = TRUE)
      expect_equal(setDraws(fit), plain, info = name)
    }
  }
  given <- call
  given$method.rsp <- "bcf"
  given$sd.moderate <- 0.1
  expect_silent(setFit(given))
  given <- call
  given$p.scoreBounds <- c(0.1, 0.9)
  expect_warning(
    setFit(given),
    "only method.rsp = \"tmle\" or \"p.weight\" reads it",
    fixed = TRUE
  )
  given <- call
  given$args.trt <- quote(list(posteriorOfTMLE = FALSE))
  given$method.rsp <- "tmle"
  expect_warning(
    setFit(given),
    "'posteriorOfTMLE' (the propensity model does not read it; give it in the call or in args.rsp)",
    fixed = TRUE
  )
})

test_that("rows of one treatment alone stop, whatever the treatment is", {
  said <- "in every row that is fit, and an effect needs both treatments"
  for (method in c("bart", "none")) {
    ofFactor <- bquote(bartc(
      y,
      arm,
      x1,
      data = setData,
      subset = arm == "a",
      method.trt = .(method)
    ))
    ofNumbers <- ofFactor
    ofNumbers[[3L]] <- quote(z)
    expect_error(setFit(ofFactor), paste("the treatment is 'a'", said))
    expect_error(setFit(ofNumbers), paste("the treatment is 0", said))
  }
})

test_that("tmle's groups each need both treatments", {
  said <- "needs both treatments in every group, but "
  call <- quote(bartc(
    y,
    z,
    x1 + x2,
    data = setData,
    method.rsp = "tmle",
    group.effects = TRUE,
    use.ranef = FALSE,
    group.by = paste(z, g)
  ))
  expect_error(setFit(call), paste0(said, "no group has both"))
  call$group.by <- quote(ifelse(g == 2 & z == 1, "t", g))
  expect_error(setFit(call), paste0(said, "group '2' lacks one"))
  ## the rows that are fit are the ones that count
  inUse <- call
  inUse$subset <- quote(g != 2 | z == 1)
  inUse$group.by <- quote(ifelse(g == 2, 1, g))
  expect_error(setFit(inUse), NA)
  inUse$group.by <- quote(g)
  expect_error(setFit(inUse), paste0(said, "group '2' lacks one"))
  call$method.rsp <- "bart"
  expect_length(summary(setFit(call))$estimates$estimate, 6L)
})

test_that("groups given as numbers are groups without a varying intercept", {
  for (method in c("bart", "glm")) {
    call <- bquote(bartc(
      y,
      z,
      x1 + x2,
      data = setData,
      method.trt = .(method),
      use.ranef = FALSE,
      group.effects = TRUE,
      keepTrees = TRUE
    ))
    numbers <- factors <- call
    numbers$group.by <- quote(g)
    factors$group.by <- quote(factor(g))
    numbers <- setFit(numbers)
    factors <- setFit(factors)
    expect_equal(setDraws(numbers), setDraws(factors))
    expect_equal(summary(numbers)$estimates, summary(factors)$estimates)
    new <- setData[7:1, ]
    expected <- predict(factors, new, type = "icate")
    expect_equal(predict(numbers, new, type = "icate"), expected)
    expect_equal(
      predict(numbers, new, group.by = new$g, type = "icate"),
      expected
    )
  }
  ## and without data
  x <- as.matrix(setData[c("x1", "x2")])
  g <- setData$g
  expect_equal(
    setDraws(setFit(quote(
      bartc(setData$y, setData$z, x, group.by = g, use.ranef = FALSE)
    ))),
    setDraws(setFit(quote(
      bartc(setData$y, setData$z, x, group.by = factor(g), use.ranef = FALSE)
    )))
  )
})

test_that("groups that no row of the fit has are none", {
  data <- transform(setData, f = factor(g), missing = replace(x1, g == 2, NA))
  for (group in expression(g, f, factor(g))) {
    for (method in c("bart", "p.weight", "tmle", "bcf")) {
      call <- bquote(bartc(
        y,
        z,
        x1 + x2,
        data = data,
        subset = g > 1,
        group.by = .(group),
        use.ranef = FALSE,
        group.effects = TRUE,
        method.rsp = .(method)
      ))
      if (method == "tmle") {
        skip_if_not_installed("tmle", "2.0.0")
      }
      estimates <- summary(setFit(call))$estimates
      expect_false(anyNA(estimates), info = method)
      expect_equal(
        setdiff(rownames(estimates), "total"),
        c("2", "3", "4"),
        info = method
      )
    }
    call <- bquote(bartc(
      y,
      z,
      missing + x2,
      data = data,
      na.action = na.omit,
      group.by = .(group),
      use.ranef = FALSE,
      group.effects = TRUE
    ))
    expect_equal(levels(setFit(call)$group.by), c("1", "3", "4"))
  }
})

test_that("each model reads numbers as groups by its own 'group.by' and 'use.ranef'", {
  data <- transform(setData, u = 3 * (g > 2) + 5, f = factor(g))
  data$v <- factor(data$u)
  ownGroups <- function(name) call("list", group.by = name, use.ranef = FALSE)
  pairs <- list(
    list(
      list(args.trt = ownGroups(quote(u))),
      list(args.trt = ownGroups(quote(v)))
    ),
    list(
      list(args.rsp = ownGroups(quote(u))),
      list(args.rsp = ownGroups(quote(v)))
    ),
    list(
      alist(group.by = g, use.ranef = FALSE, args.trt = list(group.by = g)),
      alist(group.by = f, use.ranef = FALSE)
    ),
    list(
      alist(group.by = g, args.trt = list(use.ranef = FALSE)),
      alist(group.by = f, args.trt = list(use.ranef = FALSE))
    ),
    list(
      alist(group.by = g, args.rsp = list(use.ranef = FALSE)),
      alist(group.by = f, args.rsp = list(use.ranef = FALSE))
    )
  )
  for (i in seq_along(pairs)) {
    if (i > 3L) {
      skip_if_not_installed("stan4bart")
    }
    for (method in c("bart", "glm")) {
      if (i > 3L && method == "glm") {
        skip_if_not_installed("lme4")
      }
      fits <- lapply(pairs[[i]], function(arguments) {
        call <- bquote(bartc(
          y,
          z,
          x1 + x2,
          data = data,
          method.trt = .(method)
        ))
        call[names(arguments)] <- arguments
        call$keepTrees <- TRUE
        setFit(call)
      })
      info <- paste(i, method)
      expect_equal(setDraws(fits[[1L]]), setDraws(fits[[2L]]), info = info)
      for (type in c("icate", "p.score")) {
        expect_equal(
          predict(fits[[1L]], data[7:1, ], type = type),
          predict(fits[[2L]], data[7:1, ], type = type),
          info = info
        )
      }
      expect_equal(
        unname(as.vector(predict(fits[[1L]], data, type = "mu.1"))),
        unname(as.vector(extract(fits[[1L]], "mu.1"))),
        info = info
      )
    }
  }
})

test_that("predict does not take the call's groups for those of a list held by name", {
  data <- transform(setData, u = 5 - g)
  fit <- function(list) {
    setFit(bquote(bartc(
      y,
      z,
      x1 + x2,
      data = data,
      group.by = g,
      use.ranef = FALSE,
      args.trt = .(list),
      keepTrees = TRUE
    )))
  }
  held <- list(group.by = data$u)
  byName <- list(group.by = quote(u))
  written <- fit(quote(list(group.by = u)))
  expect_equal(fitted(fit(held), "p.score"), fitted(written, "p.score"))
  expect_error(
    predict(fit(held), data, type = "p.score"),
    "args.trt gave the model its groups as values",
    fixed = TRUE
  )
  expect_equal(
    predict(fit(byName), data[7:1, ], type = "p.score"),
    predict(written, data[7:1, ], type = "p.score")
  )
  ## a name can be added to the new rows, and no other writing of values can
  said <- function(list, rows = data) {
    tryCatch(
      predict(fit(list), rows, type = "p.score"),
      error = conditionMessage
    )
  }
  others <- data$u
  expect_match(said(quote(list(group.by = others))), "add 'others' to newdata")
  expect_match(
    said(quote(list(group.by = factor(u))), data[c("x1", "x2", "g")]),
    "add 'u' to newdata"
  )
  expect_match(
    said(quote(list(group.by = data$u))),
    "group.by = data$u, which newdata does not say; add the groups to 'data' as a column and fit again",
    fixed = TRUE
  )
  outcome <- setFit(quote(bartc(
    y,
    z,
    x1 + x2,
    data = data,
    use.ranef = FALSE,
    args.rsp = held,
    keepTrees = TRUE
  )))
  expect_error(
    predict(outcome, data),
    "args.rsp gave the model its groups as values",
    fixed = TRUE
  )
})

test_that("numbers that are groups keep the name of their column", {
  data <- transform(setData, h = factor(g))
  same <- function(numbers, factors) {
    fits <- lapply(list(numbers, factors), function(call) {
      call$data <- quote(data)
      call$use.ranef <- FALSE
      call$keepTrees <- TRUE
      setFit(call)
    })
    expect_equal(setDraws(fits[[1L]]), setDraws(fits[[2L]]))
    expect_equal(
      predict(fits[[1L]], data[7:1, ], type = "mu"),
      predict(fits[[2L]], data[7:1, ], type = "mu")
    )
    colnames(fits[[1L]]$data.rsp@x)
  }
  expect_true(
    "g" %in%
      same(
        quote(bartc(
          y,
          z,
          x1 + x2,
          group.by = g,
          split.probs = c(g = 3, .default = 1)
        )),
        quote(bartc(
          y,
          z,
          x1 + x2,
          group.by = h,
          split.probs = c(h = 3, .default = 1)
        ))
      )
  )
  same(
    quote(bartc(
      y,
      z,
      x1 + x2,
      group.by = g,
      interactions = interactions(forbid = list(c("x1", "g")))
    )),
    quote(bartc(
      y,
      z,
      x1 + x2,
      group.by = h,
      interactions = interactions(forbid = list(c("x1", "h")))
    ))
  )
  ## what else reads the numbers has them
  same(
    quote(bartc(
      y,
      z,
      x1 + x2,
      group.by = g,
      subset = g > 1,
      weights = g,
      offset.rsp = g / 4,
      offset.trt = g / 8
    )),
    quote(bartc(
      y,
      z,
      x1 + x2,
      group.by = h,
      subset = g > 1,
      weights = g,
      offset.rsp = g / 4,
      offset.trt = g / 8
    ))
  )
  ## and a confounder is a number, beside the groups
  columns <- same(
    quote(bartc(
      y,
      z,
      x1 + g,
      group.by = g,
      split.probs = c(g = 3, .default = 1)
    )),
    quote(bartc(
      y,
      z,
      x1 + g,
      group.by = h,
      split.probs = c(g = 3, .default = 1)
    ))
  )
  expect_true(all(c("g", "factor(g)") %in% columns))
  same(
    quote(bartc(y, z, x1 + round(g / 2), group.by = round(g / 2))),
    quote(bartc(y, z, x1 + round(g / 2), group.by = factor(round(g / 2))))
  )
  ## the factor among the confounders is the group's column, written once
  columns <- same(
    quote(bartc(y, z, x1 + factor(g), group.by = g)),
    quote(bartc(y, z, x1 + factor(g), group.by = factor(g)))
  )
  expect_equal(sum(columns == "factor(g)"), 1L)
  expect_false("g" %in% columns)
  held <- ~ x1 + factor(g)
  same(
    quote(bartc(y, z, held, group.by = g, method.trt = "glm")),
    quote(bartc(y, z, x1 + h, group.by = h, method.trt = "glm"))
  )
  ## groups made from the treatment are others at the other treatment
  same(
    quote(bartc(y, z, x1 + x2, group.by = ifelse(z == 1, g, 1))),
    quote(bartc(y, z, x1 + x2, group.by = factor(ifelse(z == 1, g, 1))))
  )
})

test_that("factor(g) as a confounder or in 'parametric' is the group g, on every route", {
  effects <- function(call) {
    call[c("data", "group.by")] <- list(quote(setData), quote(g))
    extract(setFit(call), "icate")
  }
  same <- function(call) {
    byHand <- call
    byHand$group.by <- quote(factor(g))
    byHand$data <- quote(setData)
    expect_equal(effects(call), extract(setFit(byHand), "icate"))
  }
  same(quote(bartc(
    y,
    z,
    x1 + factor(g),
    use.ranef = FALSE,
    method.rsp = "bcf"
  )))
  same(quote(bartc(
    y,
    z,
    x1 + factor(g),
    use.ranef = FALSE,
    method.trt = "none"
  )))

  skip_if_not_installed("stan4bart")
  same(quote(bartc(y, z, x1, factor(g), use.ranef = FALSE)))
  same(quote(bartc(y, z, x1 + factor(g), x2, use.ranef = FALSE)))
  same(quote(bartc(y, z, x1 + factor(g), args.trt = list(use.ranef = FALSE))))
  same(quote(bartc(y, z, x1 + factor(g), args.rsp = list(use.ranef = FALSE))))
})

test_that("predict reads the groups that args.trt gave the propensity model", {
  for (use.ranef in c(TRUE, FALSE)) {
    if (use.ranef && !requireNamespace("stan4bart", quietly = TRUE)) {
      next
    }
    fit <- setFit(bquote(bartc(
      y,
      z,
      x1 + x2,
      data = setData,
      group.by = factor(g),
      use.ranef = .(use.ranef),
      args.trt = list(group.by = h),
      keepTrees = TRUE
    )))
    expect_equal(
      unname(colMeans(predict(fit, setData, type = "p.score"))),
      unname(fit$p.score)
    )
    expect_error(
      predict(fit, setData[names(setData) != "h"], type = "p.score"),
      "args.trt gave the model group.by = h, which newdata does not have",
      fixed = TRUE
    )
  }
})

test_that("a matrix of confounders can have columns without a name", {
  y <- setData$y
  z <- setData$z
  x1 <- setData$x1
  x2 <- setData$x2
  g <- setData$g == 2
  for (pair in list(
    alist(cbind(x1, x1^2), cbind(x1, V2 = x1^2)),
    alist(cbind(x1^2, x1), cbind(V1 = x1^2, x1)),
    alist(cbind(x1, x2 * g), cbind(x1, V2 = x2 * g)),
    alist(cbind(V2 = x1, x2^2), cbind(V2 = x1, V2_ = x2^2))
  )) {
    fits <- lapply(pair, function(confounders) {
      setFit(bquote(bartc(y, z, .(confounders), keepTrees = TRUE)))
    })
    expect_equal(setDraws(fits[[1L]]), setDraws(fits[[2L]]))
    expect_equal(names(fits[[1L]]$data.rsp), names(fits[[2L]]$data.rsp))
  }
})

test_that("predict takes a list of columns, as 'data' is one", {
  fit <- setFit(quote(bartc(y, z, x1 + x2, data = setData, keepTrees = TRUE)))
  new <- setData[7:1, ]
  row.names(new) <- NULL
  for (type in c("mu", "icate", "p.score")) {
    expect_equal(
      predict(fit, as.list(new), type = type),
      predict(fit, new, type = type)
    )
  }
  expect_equal(
    predict(fit, list(x1 = new$x1, x2 = 0), type = "icate"),
    predict(fit, transform(new, x2 = 0), type = "icate")
  )
})

test_that("refit of a tmle fit refuses a bad n.threads", {
  skip_if_not_installed("tmle")
  fit <- setFit(quote(bartc(
    y,
    z,
    x1 + x2,
    data = setData,
    method.rsp = "tmle",
    method.trt = "glm"
  )))
  for (bad in list(NA, 2.5, "a", c(1L, 2L))) {
    expect_error(
      refit(fit, n.threads = bad),
      "'n.threads'",
      label = deparse(bad)
    )
  }
})

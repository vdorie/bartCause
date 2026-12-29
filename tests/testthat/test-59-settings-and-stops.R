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

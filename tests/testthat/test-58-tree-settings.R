context("split.probs and n.cuts reach the trees of a stan4bart fit")

skip_if_not_installed("stan4bart")

set.seed(58)
treesN <- 80L
treesData <- data.frame(
  x1 = rnorm(treesN),
  x2 = rexp(treesN),
  f = factor(c("rare", sample(letters[1:3], treesN - 1L, TRUE))),
  g = factor(sample(1:4, treesN, TRUE)),
  z = rbinom(treesN, 1L, 0.5)
)
treesData$y <- treesData$x1 + treesData$z + rnorm(treesN)
treesData$y.na <- replace(treesData$y, c(3L, 9L), NA)

small <- list(
  n.samples = 6L,
  n.burn = 6L,
  n.chains = 1L,
  n.threads = 1L,
  verbose = FALSE,
  seed = 1L
)
## a small fit of the call of bartc written in '...'
treesFit <- function(...) {
  call <- as.call(c(
    quote(bartCause::bartc),
    match.call(expand.dots = FALSE)$...
  ))
  call[names(small)] <- small
  eval(call, parent.frame())
}
drawsOf <- function(fit) {
  list(
    extract(fit, "mu.obs", "all"),
    extract(fit, "mu.cf", "all"),
    fit$p.score
  )
}
bartArgsOf <- function(fit) {
  lapply(list(rsp = fit$fit.rsp, trt = fit$fit.trt), function(fit) {
    eval(fit$call$bart_args)
  })
}
warningsOf <- function(expr) {
  warned <- character()
  withCallingHandlers(expr, warning = function(w) {
    warned <<- c(warned, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  warned
}

test_that("the draws are those that bart_args gives", {
  expect_same <- function(call, response, treatment = response) {
    call <- as.call(c(
      quote(treesFit),
      alist(y, z, x1 + x2 + f, data = treesData, group.by = g),
      as.list(call)[-1L]
    ))
    byHand <- as.call(c(
      quote(treesFit),
      alist(y, z, x1 + x2 + f, data = treesData, group.by = g),
      list(
        args.rsp = call("list", bart_args = response),
        args.trt = call("list", bart_args = treatment)
      )
    ))
    expect_warning(fit <- eval(call), NA)
    draws <- drawsOf(fit)
    expect_identical(draws, drawsOf(eval(byHand)))
    expect_false(identical(draws, default))
  }
  default <- drawsOf(
    treesFit(y, z, x1 + x2 + f, data = treesData, group.by = g)
  )
  expect_same(
    quote(list(split.probs = c(x1 = 20, .default = 1))),
    quote(list(split.probs = c(x1 = 20, .default = 1)))
  )
  expect_same(
    quote(list(split.probs = dart(rho = num.vars / 2))),
    quote(list(split.probs = dart(rho = num.vars / 2)))
  )
  expect_same(quote(list(n.cuts = 5L)), quote(list(n.cuts = 5L)))
  expect_same(
    quote(list(n.cuts = c(5, 6, 2))),
    quote(list(n.cuts = c(5, 6, 2, 100, 100))),
    quote(list(n.cuts = c(5, 6, 2)))
  )
  ## values by name in bart_args, which both models have
  expect_same(
    quote(list(bart_args = list(n.cuts = c(z = 3, x2 = 4, .default = 9)))),
    quote(list(n.cuts = c(9, 4, 9, 9, 3))),
    quote(list(n.cuts = c(9, 4, 9)))
  )
  ## values for the treatment and the score are left out of the treatment model
  expect_same(
    quote(list(
      split.probs = c(z = 5, ps = 2, .default = 1),
      n.cuts = c(ps = 20, x2 = 4, .default = 9),
      k = chi(1.25, Inf),
      n.trees = 9L
    )),
    quote(list(
      split.probs = c(z = 5, ps = 2, .default = 1),
      n.cuts = c(9, 4, 9, 20, 9),
      k = chi(1.25, Inf),
      n.trees = 9L
    )),
    quote(list(
      split.probs = c(1, 1, 1),
      n.cuts = c(9, 4, 9),
      k = chi(1.25, Inf),
      n.trees = 9L
    ))
  )
  ## the example of the help
  expect_same(
    quote(list(
      treatment.split.prob = 0.25,
      split.probs = c(x1 = 2, .default = 1)
    )),
    quote(list(split.probs = c(0.3, 0.15, 0.15, 0.15, 0.25))),
    quote(list(split.probs = c(x1 = 2, .default = 1)))
  )
})

test_that("the values go to the columns that the trees have", {
  args <- bartArgsOf(treesFit(
    y.na,
    z,
    poly(x1, 2) + log(x2) + f,
    data = treesData,
    subset = f != "rare",
    parametric = x2 + (1 | g),
    treatment.split.prob = 0.4,
    split.probs = c(`poly(x1, 2)` = 2, .default = 1),
    n.cuts = c(`log(x2)` = 7, .default = 50)
  ))
  ## 0.6 over 2 + 2 + 1 + 1 + 1 for the columns other than the treatment
  each <- c(
    `poly(x1, 2).1` = 2,
    `poly(x1, 2).2` = 2,
    `log(x2)` = 1,
    f = 1,
    z = 14 / 3,
    ps = 1
  )
  expect_equal(args$rsp$split.probs, each * 0.6 / 7)
  cuts <- c(`log(x2)` = 7, .default = 50)
  expect_equal(args$rsp$n.cuts, cuts)
  expect_equal(args$trt$n.cuts, cuts)
})

test_that("what the trees cannot use is refused as without a group", {
  for (ranef in c(TRUE, FALSE)) {
    refused <- function(..., pattern) {
      expect_error(
        eval(substitute(treesFit(
          y,
          z,
          x1 + x2,
          data = treesData,
          group.by = g,
          use.ranef = ranef,
          ...
        ))),
        pattern,
        fixed = TRUE
      )
    }
    refused(
      split.probs = c(x9 = 2, .default = 1),
      pattern = "unrecognized variable name 'x9'"
    )
    refused(
      n.cuts = c(x9 = 2, .default = 1),
      pattern = "unrecognized variable name 'x9'"
    )
    refused(n.cuts = 1:7, pattern = "'n.cuts' has 7 values, but the number")
    refused(n.cuts = NULL, pattern = "'n.cuts' cannot be NULL")
    refused(power = NULL, pattern = "'power' cannot be NULL")
    refused(base = NULL, pattern = "'base' cannot be NULL")
    refused(n.trees = NULL, pattern = "'n.trees' cannot be NULL")
    refused(
      args.rsp = list(split.probs = NA_real_),
      pattern = "'split.probs' must be non-negative and finite"
    )
    refused(
      treatment.split.prob = 0.3,
      args.rsp = list(split.probs = c(x1 = NA, .default = 1)),
      pattern = "cannot assign split probabilities: missing values"
    )
    refused(
      treatment.split.prob = 0.3,
      split.probs = c(z = 2, .default = 1),
      pattern = "'split.probs' has a value for the treatment ('z')"
    )
    refused(
      treatment.split.prob = 0.3,
      split.probs = dart(),
      pattern = "cannot be used with split.probs = dart()"
    )
  }
})

test_that("bart_args governs, and what no fit uses is named", {
  governed <- function(...) {
    warningsOf(
      fit <<- treesFit(y, z, x1 + x2, data = treesData, group.by = g, ...)
    )
  }
  fit <- NULL
  expect_match(
    governed(
      power = 1,
      split.probs = c(x1 = 2, .default = 1),
      n.cuts = 5L,
      bart_args = list(power = 3, split.probs = c(x2 = 3, .default = 1))
    ),
    "not used: 'power' \\(bart_args gives.*'split.probs' \\(bart_args gives"
  )
  expect_equal(
    bartArgsOf(fit)$rsp,
    list(
      power = 3,
      split.probs = c(x2 = 3, .default = 1),
      n.cuts = 5L
    )
  )
  ## the propensity model uses the call's
  expect_length(
    governed(power = 1, args.rsp = list(bart_args = list(power = 3))),
    0L
  )
  expect_equal(
    bartArgsOf(fit),
    list(rsp = list(power = 3), trt = list(power = 1))
  )
  ## the same value in both is used as asked
  expect_length(governed(power = 3, bart_args = list(power = 3)), 0L)
  probs <- c(z = 3, .default = 1)
  expect_length(
    governed(split.probs = probs, bart_args = list(split.probs = probs)),
    0L
  )
  expect_length(
    governed(
      power = 1,
      args.rsp = list(bart_args = list(power = 1)),
      args.trt = list(bart_args = list(power = 3))
    ),
    0L
  )
})

test_that("a bart_args that is not written out has the call's settings added", {
  given <- list(n.trees = 9L, k = "chi(1.25, Inf)")
  fit <- treesFit(
    y,
    z,
    x1 + x2,
    data = treesData,
    group.by = g,
    bart_args = given,
    power = 1,
    n.cuts = 5L
  )
  expect_equal(
    bartArgsOf(fit)$trt,
    list(n.trees = 9L, k = "chi(1.25, Inf)", power = 1, n.cuts = 5L)
  )
  ## a prior written with a variable of the function that calls the wrapper
  wrapper <- function(...) {
    bartCause::bartc(
      y,
      z,
      x1 + x2,
      data = treesData,
      group.by = g,
      n.samples = 6L,
      n.burn = 6L,
      n.chains = 1L,
      n.threads = 1L,
      verbose = FALSE,
      seed = 1L,
      ...
    )
  }
  caller <- function(scale, prob) {
    wrapper(
      bart_args = list(leaf.prior = normal(scale)),
      power = 1,
      split.probs = c(x1 = prob, .default = 1)
    )
  }
  expect_identical(
    drawsOf(caller(3, 4)),
    drawsOf(treesFit(
      y,
      z,
      x1 + x2,
      data = treesData,
      group.by = g,
      bart_args = list(
        leaf.prior = normal(3),
        power = 1,
        split.probs = c(x1 = 4, .default = 1)
      )
    ))
  )
})

test_that("a confounder named z is not the treatment", {
  x <- cbind(x1 = treesData$x1, z = treesData$x2)
  y <- treesData$y
  z <- treesData$z
  g <- treesData$g
  ## the treatment is zz where a confounder is z
  calls <- alist(
    bart = treesFit(y, z, x, treatment.split.prob = 0.4, keepTrees = TRUE),
    stan4bart = treesFit(y, z, x, treatment.split.prob = 0.4, group.by = g)
  )
  for (name in names(calls)) {
    call <- calls[[name]]
    call$split.probs <- c(z = 4, .default = 1)
    fit <- eval(call)
    probs <- if (name == "bart") {
      fit$fit.rsp$fit$model@tree.prior@splitProbabilities
    } else {
      bartArgsOf(fit)$rsp$split.probs
    }
    expect_equal(unname(probs), c(0.4, 0.1, 0.4, 0.1), info = name)
    call$split.probs <- c(zz = 4, .default = 1)
    expect_error(
      eval(call),
      "has a value for the treatment \\('zz'\\)",
      info = name
    )
  }
})

test_that("a fit predicts, is refit and updated, and its call has the values", {
  fit <- treesFit(
    y,
    z,
    x1 + f,
    data = treesData,
    group.by = g,
    split.probs = c(x1 = 2, .default = 1),
    n.cuts = c(5, 3),
    keepTrees = TRUE
  )
  expect_equal(
    fit$fit.rsp$call$bart_args[["n.cuts"]],
    c(5, 3, 100, 100)
  )
  expect_equal(
    as.vector(predict(fit, treesData, type = "icate")),
    as.vector(extract(fit, "icate", "all"))
  )
  again <- refit(fit, commonSup.rule = "sd")
  expect_equal(extract(again, "mu.obs", "all"), extract(fit, "mu.obs", "all"))
  updated <- update(fit, n.cuts = 4L)
  expect_equal(bartArgsOf(updated)$trt$n.cuts, 4L)
})

test_that("a stan4bart that cannot be used is named with the version needed", {
  require <- bartCause:::requireStan4bart
  expect_null(require())
  ## one that does not load
  environment(require) <- list2env(
    list(requireNamespace = function(...) FALSE),
    parent = environment(require)
  )
  expect_error(
    require(),
    "need the package 'stan4bart', version 0.0-14 or later; version .* is installed but cannot be used; install it again$"
  )
})

test_that("a NULL for split.probs, k or keepTrees leaves it out", {
  fitWith <- function(...) {
    treesFit(y, z, x1 + x2, data = treesData, group.by = g, ...)
  }
  default <- drawsOf(fitWith())
  none <- NULL
  expect_identical(drawsOf(fitWith(split.probs = NULL)), default)
  expect_identical(drawsOf(fitWith(k = NULL)), default)
  expect_identical(drawsOf(fitWith(keepTrees = NULL)), default)
  expect_identical(drawsOf(fitWith(keepTrees = none)), default)

  bartArgs <- list(
    split.probs = c(x1 = 4, .default = 1),
    k = 3,
    keepTrees = TRUE
  )
  expect_length(
    warningsOf(
      fit <- fitWith(
        split.probs = NULL,
        k = none,
        keepTrees = NULL,
        bart_args = bartArgs
      )
    ),
    0L
  )
  expect_identical(drawsOf(fit), drawsOf(fitWith(bart_args = bartArgs)))
})

test_that("a prior in bart_args is read where it is written, in dbarts' words", {
  s <- list(sd = 3, df = 1.25)
  of <- list(a = 3, b = 0.1)
  a <- "b"
  num.vars <- 17
  chi <- 2
  big <- matrix(0, 1e5, 4L)
  wrapper <- function(..., s, of, a, big) {
    bartCause::bartc(
      y,
      z,
      x1 + x2,
      data = treesData,
      group.by = g,
      n.samples = 6L,
      n.burn = 6L,
      n.chains = 1L,
      n.threads = 1L,
      verbose = FALSE,
      seed = 1L,
      ...
    )
  }
  written <- alist(
    list(leaf.prior = normal(s$sd)),
    list(k = chi(s$df, Inf)),
    list(leaf.prior = normal(of$a)),
    list(split.probs = dart(rho = num.vars / 2)),
    list(leaf.prior = normal(ncol(big) - 1))
  )
  for (bart_args in written) {
    info <- deparse1(bart_args)
    whole <- bart_args
    whole$n.cuts <- 5L
    byHand <- drawsOf(eval(bquote(treesFit(
      y,
      z,
      x1 + x2,
      data = treesData,
      group.by = g,
      bart_args = .(whole)
    ))))
    fit <- eval(bquote(treesFit(
      y,
      z,
      x1 + x2,
      data = treesData,
      group.by = g,
      n.cuts = 5L,
      bart_args = .(bart_args)
    )))
    expect_identical(drawsOf(fit), byHand, info = info)
    expect_true(object.size(fit$fit.rsp$call) < 50000, info = info)
    fit <- eval(bquote(wrapper(n.cuts = 5L, bart_args = .(bart_args))))
    expect_identical(drawsOf(fit), byHand, info = info)
  }
})

test_that("a setting of the trees that only bart_args takes is said to go there", {
  expect_match(
    warningsOf(treesFit(
      y,
      z,
      x1 + x2,
      data = treesData,
      group.by = g,
      monotone = c(x1 = "increasing"),
      useQuantiles = TRUE,
      foo = 1
    )),
    "'monotone', 'useQuantiles' \\(.*put it in bart_args\\).*'foo' \\(not an argument of stan4bart\\)"
  )
})

context("arguments of bartCause 1.0-10 that dbarts 1.0-0 spells another way")

source(
  system.file("common", "linearData.R", package = "bartCause"),
  local = TRUE
)

x <- testData$x
y <- testData$y
z <- testData$z
y.binary <- as.integer(y > median(y))

## the call is built with the arguments' values in place: an argument given
## through a wrapper's '...' would reach bartc as '..1', which bartc's own
## argument handling does not resolve; a list for args.rsp or args.trt, and an
## expression for family, are passed quoted
smallFit <- function(response = y, ...) {
  given <- list(...)
  defaults <- list(
    n.chains = 1L,
    n.threads = 1L,
    n.burn = 3L,
    n.samples = 6L,
    n.trees = 10L,
    keepTrees = TRUE,
    verbose = FALSE
  )
  eval(as.call(c(
    list(quote(bartCause::bartc), response, quote(z), quote(x)),
    defaults[!(names(defaults) %in% names(given))],
    given
  )))
}

## the fit and the warnings of a call
fitAndWarn <- function(...) {
  warned <- character()
  fit <- withCallingHandlers(smallFit(...), warning = function(w) {
    warned <<- c(warned, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  list(fit = fit, warned = warned)
}

treePrior <- function(fit) {
  model <- fit$fit$model
  c(power = model@tree.prior@power, base = model@tree.prior@base)
}
residPrior <- function(fit) {
  model <- fit$fit$model
  c(df = model@resid.prior@df, quantile = model@resid.prior@quantile)
}

test_that("power, base, sigdf and sigquant reach the response fit as 1.0-10 took them", {
  default <- smallFit(method.trt = "none")
  expect_equal(treePrior(default$fit.rsp), c(power = 2, base = 0.95))
  expect_equal(residPrior(default$fit.rsp), c(df = 3, quantile = 0.9))

  fit <- smallFit(
    method.trt = "none",
    power = 1.5,
    base = 0.7,
    sigdf = 7,
    sigquant = 0.5
  )
  expect_equal(treePrior(fit$fit.rsp), c(power = 1.5, base = 0.7))
  expect_equal(residPrior(fit$fit.rsp), c(df = 7, quantile = 0.5))

  fit <- smallFit(
    method.trt = "none",
    args.rsp = quote(list(power = 1.5, base = 0.7, sigdf = 7, sigquant = 0.5))
  )
  expect_equal(treePrior(fit$fit.rsp), c(power = 1.5, base = 0.7))
  expect_equal(residPrior(fit$fit.rsp), c(df = 7, quantile = 0.5))

  ## each is taken alone, the other at 0.9-x's default
  expect_equal(
    treePrior(smallFit(method.trt = "none", base = 0.7)$fit.rsp),
    c(power = 2, base = 0.7)
  )
  expect_equal(
    residPrior(smallFit(method.trt = "none", sigdf = 7)$fit.rsp),
    c(df = 7, quantile = 0.9)
  )
  expect_equal(
    residPrior(smallFit(method.trt = "none", sigquant = 0.5)$fit.rsp),
    c(df = 3, quantile = 0.5)
  )

  ## and through crossvalidation, which refits the same call with xbart
  fit <- smallFit(
    method.trt = "none",
    crossvalidate = TRUE,
    power = 1.5,
    sigdf = 7
  )
  expect_equal(treePrior(fit$fit.rsp)[["power"]], 1.5)
  expect_equal(residPrior(fit$fit.rsp)[["df"]], 7)
})

test_that("crossvalidation tunes k under the power, base and split.probs it was given", {
  seen <- new.env()
  seen$power <- seen$base <- numeric()
  record <- function(power, base) {
    seen$power <- c(seen$power, power)
    seen$base <- c(seen$base, base)
  }
  trace(
    dbarts::xbart,
    print = FALSE,
    where = asNamespace("dbarts"),
    tracer = bquote(.(record)(power, base))
  )
  on.exit(untrace(dbarts::xbart, where = asNamespace("dbarts")))
  fit <- smallFit(
    method.trt = "none",
    crossvalidate = TRUE,
    power = 1.5,
    base = 0.7
  )
  expect_true(length(seen$power) > 0L)
  expect_true(all(seen$power == 1.5))
  expect_true(all(seen$base == 0.7))
  expect_equal(treePrior(fit$fit.rsp), c(power = 1.5, base = 0.7))
})

test_that("power and base reach the propensity fit through args.trt", {
  fit <- smallFit(
    args.trt = quote(list(power = 1.2, base = 0.5)),
    power = 1.5,
    base = 0.7
  )
  expect_equal(treePrior(fit$fit.trt), c(power = 1.2, base = 0.5))
  expect_equal(treePrior(fit$fit.rsp), c(power = 1.5, base = 0.7))

  ## from the dots, both fits take them
  fit <- smallFit(power = 1.5, base = 0.7)
  expect_equal(treePrior(fit$fit.trt), c(power = 1.5, base = 0.7))
})

test_that("a retired name and its successor together are refused, naming both", {
  expect_error(
    smallFit(
      method.trt = "none",
      family = quote(gaussian(sigma = fixed(1))),
      sigdf = 4
    ),
    "'sigdf' and 'family' cannot both be given"
  )
  ## both in one list reach the fit together
  expect_error(
    smallFit(
      method.trt = "none",
      args.rsp = quote(list(seed = 3L, rngSeed = 4L))
    ),
    "'rngSeed' and 'seed' cannot both be given"
  )
})

test_that("tree.prior is refused with the plain arguments it translates to", {
  expect_error(
    smallFit(method.trt = "none", tree.prior = quote(cgm(2, 0.9))),
    "'tree.prior' is not an argument of 'bartc': write the tree prior as plain arguments, power = 2, base = 0.9",
    fixed = TRUE
  )
  expect_error(
    smallFit(
      method.trt = "none",
      tree.prior = quote(dbarts::dbartsPriors$dart(power = 3, a = 1))
    ),
    "write the tree prior as plain arguments, power = 3, split.probs = dart(a = 1)",
    fixed = TRUE
  )
  expect_error(
    smallFit(
      method.trt = "none",
      tree.prior = quote(cgm(power = 3)),
      power = 1.5
    ),
    "'tree.prior' is not an argument of 'bartc'"
  )
  expect_error(
    smallFit(method.trt = "none", tree.prior = quote(other)),
    "write the tree prior as plain arguments, power, base and split.probs",
    fixed = TRUE
  )
})

test_that("tree.prior = NULL is told to be left out, as dbarts::bart tells it", {
  expect_error(
    smallFit(method.trt = "none", tree.prior = NULL),
    "'tree.prior' is not an argument of 'bartc': leave it out",
    fixed = TRUE
  )
})

test_that("a tree.prior forwarded through a wrapper's dots is read as written", {
  wrapper <- function(...) {
    bartCause::bartc(
      y,
      z,
      x,
      n.chains = 1L,
      n.threads = 1L,
      n.burn = 3L,
      n.samples = 6L,
      n.trees = 10L,
      verbose = FALSE,
      ...
    )
  }
  expect_error(
    wrapper(tree.prior = NULL),
    "'tree.prior' is not an argument of 'bartc': leave it out",
    fixed = TRUE
  )
  expect_error(
    wrapper(tree.prior = cgm(power = 3)),
    "plain arguments, power = 3",
    fixed = TRUE
  )
})

test_that("a tree.prior in args.rsp or args.trt is refused as at the top level, whatever the route", {
  for (list in c("args.rsp", "args.trt")) {
    for (method.trt in c("bart", "glm")) {
      args <- function(value) {
        a <- list(bquote(list(tree.prior = .(value))))
        names(a) <- list
        c(list(method.trt = method.trt), a)
      }
      expect_error(
        do.call(
          smallFit,
          args(quote(cgm(power = 3, base = 0.5))),
          quote = TRUE
        ),
        "'tree.prior' is not an argument of 'bartc': write the tree prior as plain arguments, power = 3, base = 0.5",
        fixed = TRUE,
        info = paste(list, method.trt)
      )
      expect_error(
        do.call(smallFit, args(NULL), quote = TRUE),
        "'tree.prior' is not an argument of 'bartc': leave it out",
        fixed = TRUE,
        info = paste(list, method.trt)
      )
    }
  }
  ## a list held in a variable, and the bcf route
  held <- list(tree.prior = quote(cgm(power = 3)))
  expect_error(
    smallFit(args.rsp = held),
    "plain arguments, power = 3",
    fixed = TRUE
  )
  expect_error(
    smallFit(method.rsp = "bcf", args.rsp = quote(list(tree.prior = NULL))),
    "leave it out",
    fixed = TRUE
  )
})

test_that("a call's argument reaches no fit when a list takes its place, and is named once", {
  rsp20 <- quote(list(n.trees = 20L))
  ## a glm propensity model reads no tree count
  fitted <- fitAndWarn(method.trt = "glm", n.trees = 50L, args.rsp = rsp20)
  expect_equal(
    fitted$warned,
    "arguments not used: 'n.trees' (args.rsp gives 'n.trees', which governs in the response fit)"
  )
  expect_equal(fitted$fit$fit.rsp$fit$control@n.trees, 20L)
  expect_equal(
    fitAndWarn(method.trt = "none", n.trees = 50L, args.rsp = rsp20)$warned,
    "arguments not used: 'n.trees' (args.rsp gives 'n.trees', which governs in the response fit)"
  )
  ## a BART propensity model whose own list also takes it
  expect_equal(
    fitAndWarn(
      n.trees = 50L,
      args.rsp = rsp20,
      args.trt = quote(list(n.trees = 30L))
    )$warned,
    paste0(
      "arguments not used: 'n.trees' (args.rsp gives 'n.trees', which governs in the response fit); ",
      "'n.trees' (args.trt gives 'n.trees', which governs in the propensity fit)"
    )
  )
  ## where the propensity fit reads it, or no list takes it, nothing is said
  expect_equal(fitAndWarn(n.trees = 50L, args.rsp = rsp20)$warned, character())
  expect_equal(
    fitAndWarn(n.trees = 50L, args.trt = quote(list(n.trees = 30L)))$warned,
    character()
  )
  expect_equal(
    fitAndWarn(method.trt = "glm", n.trees = 50L)$warned,
    character()
  )
  ## a family in the call is the response fit's alone, which args.rsp takes the place of: no
  ## propensity fit reads it, a glm one included
  expect_equal(
    fitAndWarn(
      method.trt = "glm",
      family = quote(binomial(link = "probit")),
      args.rsp = quote(list(family = dbarts::dbartsFamilies$gaussian()))
    )$warned,
    "arguments not used: 'family' (args.rsp gives 'family', which governs in the response fit)"
  )
})

test_that("an args.trt entry a glm propensity model does not read is named", {
  expect_equal(
    fitAndWarn(method.trt = "glm", args.trt = quote(list(foo = 1)))$warned,
    "arguments not used: 'foo' (not an argument of the glm propensity model)"
  )
  expect_equal(
    fitAndWarn(
      method.trt = "glm",
      args.trt = quote(list(n.trees = 30L))
    )$warned,
    "arguments not used: 'n.trees' (not an argument of the glm propensity model)"
  )
  expect_equal(
    fitAndWarn(
      method.trt = "glm",
      args.trt = quote(list(family = binomial(link = "probit")))
    )$warned,
    character()
  )
})

test_that("an argument no fit takes is named in one warning for the call, whichever route", {
  for (method.trt in c("bart", "glm", "none")) {
    warned <- fitAndWarn(method.trt = method.trt, foo = 1)$warned
    expect_equal(length(warned), 1L, info = method.trt)
    expect_equal(
      warned,
      "arguments not used: 'foo' (not an argument of dbarts::bart or dbartsControl)",
      info = method.trt
    )
  }
  warned <- fitAndWarn(method.rsp = "bcf", bases = 1)$warned
  expect_equal(length(warned), 1L)
  expect_match(warned, "'bases'")
  ## two reasons for one argument stay two parts of the one warning
  warned <- fitAndWarn(foo = 1, seed = 3L, rngSeed = 4L)$warned
  expect_equal(length(warned), 1L)
  expect_match(warned, "'foo'", fixed = TRUE)
  expect_match(warned, "'rngSeed'", fixed = TRUE)
})

test_that("a retired name beside its successor in args.rsp or args.trt is overridden by the list entry, and named", {
  listOf <- function(...) {
    str2lang(sprintf("list(%s)", paste0(c(...), collapse = ", ")))
  }

  ## the list governs, as it does for any other argument, and the argument it overrides is named
  both <- fitAndWarn(
    method.trt = "none",
    sigdf = 4,
    args.rsp = listOf(
      "family = dbarts::dbartsFamilies$gaussian(sigma = dbarts::dbartsPriors$fixed(1))"
    )
  )
  expect_equal(
    both$warned,
    "arguments not used: 'sigdf' (args.rsp gives 'family', which governs in the response fit)"
  )

  ## the other fit still uses the argument, and the reason says which fit governs
  both <- fitAndWarn(args.trt = listOf("seed = 3L"), rngSeed = 4L)
  expect_match(
    both$warned,
    "args.trt gives 'seed', which governs in the propensity fit",
    all = FALSE
  )

  ## nothing is said where nothing is overridden
  expect_equal(
    fitAndWarn(
      method.trt = "none",
      power = 1.5,
      args.rsp = quote(list(base = 0.7))
    )$warned,
    character()
  )

  ## each set of retired names has its successor, in either direction
  drop <- bartCause:::dropOverriddenSpellings
  call <- quote(f(
    a = 1,
    power = 1,
    base = 2,
    split.probs = 3,
    sigdf = 4,
    sigquant = 5,
    rngSeed = 6
  ))
  expect_equal(
    names(drop(call, "family")),
    c("", "a", "power", "base", "split.probs", "rngSeed")
  )
  expect_equal(
    names(drop(call, "seed")),
    c("", "a", "power", "base", "split.probs", "sigdf", "sigquant")
  )
  expect_equal(names(drop(call, "base")), names(call))
  expect_equal(
    names(drop(quote(f(sigdf = 1, family = 2)), "sigquant")),
    c("", "sigdf")
  )
  expect_equal(
    names(drop(quote(f(sigdf = 1, family = 2)), "n.trees")),
    c("", "sigdf", "family")
  )
  expect_equal(
    attr(drop(quote(f(sigdf = 1, family = 2)), "family"), "overridden"),
    c(sigdf = "the list gives 'family', which governs")
  )
})

test_that("bartc's own seed governs where rngSeed is also given, as in 1.0-10", {
  draws <- function(...) smallFit(method.trt = "none", ...)$mu.hat.obs
  expect_warning(
    both <- draws(seed = 3L, rngSeed = 4L),
    "arguments not used: 'rngSeed' \\(seed gives each fit its own seed, which governs\\)"
  )
  expect_equal(both, draws(seed = 3L))
  expect_false(isTRUE(all.equal(
    both,
    suppressWarnings(draws(seed = 5L, rngSeed = 4L))
  )))

  ## also when the rngSeed is in args.rsp or args.trt
  expect_warning(
    inList <- draws(seed = 3L, args.rsp = quote(list(rngSeed = 4L))),
    "'rngSeed'"
  )
  expect_equal(inList, draws(seed = 3L))
  expect_warning(
    smallFit(seed = 3L, args.trt = quote(list(rngSeed = 4L))),
    "'rngSeed'"
  )

  ## the propensity model drops it from its call as well, and it is named once
  expect_equal(
    fitAndWarn(seed = 3L, rngSeed = 4L)$warned,
    "arguments not used: 'rngSeed' (seed gives each fit its own seed, which governs)"
  )
})

test_that("rngSeed is the seed of the fit", {
  draws <- function(...) smallFit(method.trt = "none", ...)$mu.hat.obs
  expect_equal(draws(rngSeed = 3L), draws(rngSeed = 3L))
  expect_false(isTRUE(all.equal(draws(rngSeed = 3L), draws(rngSeed = 4L))))
})

test_that("an argument that does not reach the sampler is named in one warning", {
  expect_warning(
    smallFit(method.trt = "none", foo = 1, bar = 2),
    "arguments not used: 'foo', 'bar' \\(not an argument of dbarts::bart or dbartsControl\\)"
  )
  expect_warning(
    smallFit(method.trt = "none", rngKind = "default"),
    "'rngKind' \\(dbarts 1.0-0 has no choice of random number generator\\)"
  )
  expect_warning(
    smallFit(method.trt = "none", foo = 1, rngKind = "default"),
    "'rngKind' \\(dbarts 1.0-0.*; 'foo' \\(not an argument"
  )

  ## the propensity model says the same of the arguments it is given
  expect_warning(
    smallFit(args.trt = quote(list(foo = 1))),
    "'foo' \\(not an argument of dbarts::bart or dbartsControl\\)"
  )

  ## a binary response has no residual scale to give a prior
  expect_warning(
    smallFit(y.binary, method.trt = "none", sigdf = 4),
    "'sigdf' \\(a binary response has no residual scale"
  )

  ## nothing the caller is entitled to give is reported
  expect_warning(
    smallFit(
      power = 1.5,
      base = 0.7,
      sigdf = 7,
      sigquant = 0.5,
      rngSeed = 3L,
      args.trt = quote(list(power = 1.2))
    ),
    NA
  )
  expect_warning(smallFit(), NA)
})

test_that("an argument of dbartsControl is not reported as unused by the propensity fit", {
  ## proposal.probs, which dbarts takes through bart's '...', was named as unused
  ## for the propensity model alone
  warned <- character()
  withCallingHandlers(
    smallFit(
      proposal.probs = c(birth_death = 0.6, swap = 0, change = 0.4, birth = 0.5)
    ),
    warning = function(w) {
      warned <<- c(warned, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_false(any(grepl("arguments not used", warned, fixed = TRUE)))

  ## one that neither takes is still named
  expect_warning(
    smallFit(method.rsp = "p.weight", foo = 1),
    "arguments not used: 'foo'"
  )
})

test_that("sigdf and sigquant are named as unused where stan4bart fits the response", {
  skip_if_not_installed("stan4bart")

  test.df <- data.frame(y, z, x, g = factor(rep_len(letters[1:4], length(y))))
  fit <- function(...) {
    eval(as.call(c(
      list(
        quote(bartCause::bartc),
        quote(y),
        quote(z),
        quote(X1 + X2 + X3),
        data = quote(test.df),
        group.by = quote(g),
        method.trt = "none",
        n.chains = 1L,
        n.threads = 1L,
        n.burn = 3L,
        n.samples = 6L,
        n.trees = 10L,
        verbose = FALSE
      ),
      list(...)
    )))
  }

  expect_warning(
    fit(sigdf = 7, sigquant = 0.5),
    "arguments not used: 'sigdf', 'sigquant' \\(the parametric component draws the residual standard deviation"
  )
  expect_warning(fit(foo = 1), "'foo' \\(not an argument of stan4bart\\)")
  expect_warning(fit(power = 1.5, base = 0.7, n.trees = 10L, k = 2), NA)
  expect_warning(fit(), NA)
})

test_that("arguments for the response method are not reported by the propensity fit", {
  expect_warning(
    bartc(
      y,
      z,
      x,
      method.rsp = "tmle",
      method.trt = "bart",
      maxIter = 2L,
      n.chains = 1L,
      n.threads = 1L,
      n.burn = 3L,
      n.samples = 6L,
      n.trees = 10L,
      verbose = FALSE
    ),
    NA
  )
  expect_warning(
    bartc(
      y,
      z,
      x,
      method.rsp = "p.weight",
      method.trt = "bart",
      p.scoreBounds = c(0.05, 0.95),
      n.chains = 1L,
      n.threads = 1L,
      n.burn = 3L,
      n.samples = 6L,
      n.trees = 10L,
      verbose = FALSE
    ),
    NA
  )

  skip_if_not_installed("stan4bart")
  test.df <- data.frame(y, z, x, g = factor(rep_len(letters[1:4], length(y))))
  expect_warning(
    bartc(
      y,
      z,
      X1 + X2 + X3,
      data = test.df,
      group.by = g,
      method.rsp = "p.weight",
      method.trt = "bart",
      p.scoreBounds = c(0.05, 0.95),
      chains = 1L,
      iter = 8L,
      warmup = 4L,
      bart_args = list(n.trees = 7L),
      verbose = FALSE
    ),
    NA
  )
})

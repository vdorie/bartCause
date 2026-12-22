context(
  "a fit that stops on a value not finite, and a k search whose first fit diverged"
)

test_that("bartc raises dbarts' error for a sweep that left a value not finite with its own call", {
  n <- nrow(formData)
  ## an offset too large for k to be drawn stops the fit, here the propensity
  ## model's
  caught <- tryCatch(
    bartCause::bartc(
      y,
      z,
      x1 + x2,
      data = formData,
      args.trt = list(offset = rep(1e200, n)),
      n.samples = 10L,
      n.burn = 10L,
      n.chains = 1L,
      n.threads = 1L,
      n.trees = 10L,
      verbose = FALSE,
      seed = 3L
    ),
    error = identity
  )
  expect_s3_class(caught, "dbartsNonFiniteSweepError")
  expect_match(conditionMessage(caught), "the fit stopped at chain 1, sweep")
  shown <- conditionCall(caught)
  expect_identical(as.character(shown[[1L]])[3L], "bartc")
  expect_identical(shown[["seed"]], 3L)
  expect_false(any(grepl("dbarts::bart", deparse(shown), fixed = TRUE)))
})

test_that("bcf raises the error for a sweep that left a value not finite with its own call", {
  n <- nrow(formData)
  caught <- tryCatch(
    suppressWarnings(bartCause::bcf(
      y ~ x1 + x2,
      data = formData,
      treatment = z,
      offset = rep(1e200, n),
      sd.control = 1,
      n.samples = 10L,
      n.burn = 10L,
      n.chains = 1L,
      n.threads = 1L,
      n.trees = 10L,
      verbose = FALSE,
      seed = 3L
    )),
    error = identity
  )
  expect_s3_class(caught, "dbartsNonFiniteSweepError")
  shown <- conditionCall(caught)
  expect_identical(as.character(shown[[1L]])[3L], "bcf")
  expect_identical(shown[["seed"]], 3L)
})

test_that("an error that is not for a sweep keeps its call, and the one that is has the call given", {
  inner <- quote(dbarts::bart(a))
  sweep <- function() {
    stop(structure(
      class = c("dbartsNonFiniteSweepError", "error", "condition"),
      list(message = "stopped", call = inner, chain = 2L, sweep = 5L)
    ))
  }
  caught <- tryCatch(
    bartCause:::withBartcCall(sweep(), quote(bartc(y, z, x))),
    error = identity
  )
  expect_s3_class(caught, "dbartsNonFiniteSweepError")
  expect_identical(conditionCall(caught), quote(bartc(y, z, x)))
  expect_identical(caught$chain, 2L)
  expect_identical(caught$sweep, 5L)
  other <- tryCatch(
    bartCause:::withBartcCall(stop("elsewhere"), quote(bartc(y, z, x))),
    error = identity
  )
  expect_false(identical(conditionCall(other), quote(bartc(y, z, x))))
})

test_that("the range of k to search is read from the draws of the first fit when all are finite", {
  initial <- bartCause:::initialKRange
  ## finite draws give the range widened to 2.5 times its width, above 0.1
  expect_equal(initial(c(2, 3, 4)), c(0.5, 5.5))
  expect_equal(initial(c(1, 1.1)), c(0.925, 1.175))
  expect_equal(initial(c(0.2, 0.6)), c(0.1, 0.9))
  ## a draw that is not finite is k growing without bound, and the draws
  ## before it, huge themselves, are no range to search: it is a fixed range
  runup <- c(7.59e+143, 6.5e+145, 2.77e+147, 9.11e+148, 1.45e+150, 2.22e+153)
  for (k in list(
    c(Inf, 2, NaN, 3, 4, Inf),
    c(runup, rep(Inf, 4L)),
    c(1.2, 1.5, 2, runup, rep(Inf, 4L)),
    c(Inf, Inf),
    NaN,
    c(Inf, NaN, NA),
    numeric()
  )) {
    expect_identical(initial(k), c(0.5, 8))
  }
})

test_that("a k search whose first fit diverged warns of nothing and searches the fixed range", {
  set.seed(1)
  d <- data.frame(x = rnorm(60L))
  d$y <- d$x + rnorm(60L)
  runup <- c(7.59e+143, 6.5e+145, 2.77e+147, 9.11e+148, 1.45e+150, 2.22e+153)
  stubbed <- function(k) {
    function(...) {
      warning(warningCondition(
        "k grew without bound, so the trees add nothing to the fit.",
        class = c("dbartsKDivergenceWarning", "dbartsWarning")
      ))
      list(k = k)
    }
  }
  other <- function(...) {
    warning("a warning of another kind")
    list(k = c(Inf, 2, 3))
  }
  bartCall <- call(
    "stub",
    y ~ x,
    data = quote(d),
    n.trees = 10L,
    n.samples = 50L,
    n.burn = 50L,
    verbose = FALSE
  )
  for (k in list(c(Inf, Inf, Inf), c(runup, rep(Inf, 4L)))) {
    bartCall[[1L]] <- stubbed(k)
    seen <- list()
    searched <- withCallingHandlers(
      bartCause:::optimizeBARTCall(bartCall, environment()),
      warning = function(w) {
        seen[[length(seen) + 1L]] <<- w
        invokeRestart("muffleWarning")
      }
    )
    expect_length(seen, 0L)
    expect_true(is.finite(searched[["k"]]))
    ## not the 0.1 that a search of the run-up's range picks
    expect_true(searched[["k"]] >= 0.5 && searched[["k"]] <= 8)
  }
  ## a warning of another kind is not the search's to hide
  bartCall[[1L]] <- other
  expect_warning(
    searched <- bartCause:::optimizeBARTCall(bartCall, environment()),
    "a warning of another kind",
    fixed = TRUE
  )
  expect_true(is.finite(searched[["k"]]))
})

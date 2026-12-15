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
      offset = rep(1e200, n),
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

test_that("the range of k to search is read from the finite draws of the first fit", {
  initial <- bartCause:::initialKRange
  ## finite draws give the range widened to 2.5 times its width, above 0.1
  expect_equal(initial(c(2, 3, 4)), c(0.5, 5.5))
  expect_equal(initial(c(1, 1.1)), c(0.925, 1.175))
  expect_equal(initial(c(0.2, 0.6)), c(0.1, 0.9))
  ## a draw that is not finite is left out of it
  expect_equal(initial(c(Inf, 2, NaN, 3, 4, Inf)), c(0.5, 5.5))
  ## with none finite it is a fixed range, rather than NaN and Inf
  for (k in list(c(Inf, Inf), NaN, c(Inf, NaN, NA), numeric())) {
    expect_identical(initial(k), c(0.5, 8))
  }
})

test_that("a k search whose first fit diverged warns of nothing and searches a finite range", {
  set.seed(1)
  d <- data.frame(x = rnorm(60L))
  d$y <- d$x + rnorm(60L)
  diverged <- function(...) {
    warning(warningCondition(
      "k grew without bound, so the trees add nothing to the fit.",
      class = c("dbartsKDivergenceWarning", "dbartsWarning")
    ))
    list(k = c(Inf, Inf, Inf))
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
  bartCall[[1L]] <- diverged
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
  expect_true(searched[["k"]] >= 0.5 && searched[["k"]] <= 8)
  ## a warning of another kind is not the search's to hide
  bartCall[[1L]] <- other
  expect_warning(
    searched <- bartCause:::optimizeBARTCall(bartCall, environment()),
    "a warning of another kind",
    fixed = TRUE
  )
  expect_true(is.finite(searched[["k"]]))
})

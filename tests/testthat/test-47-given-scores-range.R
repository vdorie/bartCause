context("given propensity scores outside 0 to 1")

scoreFit <- function(scores, ...) {
  fit(method.trt = scores, seed = 3L, ...)
}

test_that("given propensity scores outside 0 to 1 are refused, naming the range found", {
  n <- nrow(formData)
  scores <- rep(0.5, n)
  low <- replace(scores, 3L, -0.25)
  high <- replace(scores, 4L, 1.5)
  both <- replace(low, 4L, 1.5)
  expect_error(
    scoreFit(low),
    "method.trt gives propensity scores from -0.25 to 0.5, but scores must be between 0 and 1",
    fixed = TRUE
  )
  expect_error(scoreFit(high), "from 0.5 to 1.5,", fixed = TRUE)
  expect_error(scoreFit(both), "from -0.25 to 1.5,", fixed = TRUE)
  expect_error(scoreFit(replace(scores, 1L, Inf)), "to Inf,", fixed = TRUE)
  ## a bound broken by a little is not printed as the bound
  just <- expect_error(
    scoreFit(replace(scores, 1L, 1 + 1e-12)),
    "but scores must be between 0 and 1"
  )
  expect_false(grepl("to 1,", conditionMessage(just), fixed = TRUE))
  expect_match(conditionMessage(just), "to 1.000000000001,", fixed = TRUE)
  expect_match(
    conditionMessage(expect_error(
      scoreFit(replace(scores, 1L, -1e-12)),
      "method.trt gives propensity scores from -1e-12 to 0.5"
    )),
    "from -1e-12 to",
    fixed = TRUE
  )
  ## draws are read as a whole, and by every response method
  expect_error(scoreFit(cbind(scores, high)), "from 0.5 to 1.5,", fixed = TRUE)
  expect_error(
    scoreFit(low, method.rsp = "p.weight"),
    "from -0.25 to 0.5,",
    fixed = TRUE
  )
  ## 0 and 1 are taken, as the estimators bound them
  edge <- replace(replace(scores, 1L, 0), 2L, 1)
  expect_true(is(scoreFit(edge), "bartcFit"))
  expect_true(is(scoreFit(edge, method.rsp = "p.weight"), "bartcFit"))
  expect_true(is(scoreFit(scores), "bartcFit"))
  ## a missing score is left as it was: it is not a range
  expect_true(is(scoreFit(replace(scores, 1L, NA)), "bartcFit"))
})

context("a data frame as parametric")

test_that("a data frame in the fourth place is 'parametric' beside vectors of any type", {
  skip_if_not_installed("stan4bart")

  y <- formData$y
  z <- formData$z
  w <- data.frame(w = formData$x2)
  labels <- rep_len(c("a", "b", "c"), length(y))
  fitOf <- function(confounders, ...) {
    fit <- bartc(
      y,
      z,
      confounders,
      ...,
      n.samples = 5L,
      n.burn = 5L,
      n.chains = 1L,
      n.threads = 1L,
      n.trees = 5L,
      seed = 1L,
      verbose = FALSE
    )
    extract(fit, "icate")
  }
  for (confounders in list(factor(labels), labels, labels == "a")) {
    expect_equal(fitOf(confounders, w), fitOf(confounders, parametric = w))
  }
  ## and beside a formula of variables
  x1 <- formData$x1
  x2 <- formData$x2
  expect_equal(fitOf(~ x1 + x2, w), fitOf(data.frame(x1, x2), parametric = w))
})

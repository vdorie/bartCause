context("data given by position")

test_that("data given by position is refused with the name to pass it by", {
  expect_error(
    bartc(y, z, x1 + x2, formData),
    "the fourth argument of bartc is 'parametric', which was given a data frame; 'data' must be passed by name, data = formData",
    fixed = TRUE
  )
  expect_error(
    bartc(y, z, x1 + x2, formData, group.by = country),
    "the fourth argument of bartc is 'parametric'",
    fixed = TRUE
  )
  expect_error(
    bartc(y, z, x1 + x2, formData[formData$x1 > 0, ]),
    "data = formData[formData$x1 > 0, ]",
    fixed = TRUE
  )

  ## by name it is data
  expect_true(inherits(fit(), "bartcFit"))

  ## a data frame is a parametric component of its own where the call is made of vectors
  x <- as.matrix(formData[c("x1", "x2")])
  w <- data.frame(w = formData$x2)
  message <- tryCatch(
    {
      bartc(
        formData$y,
        formData$z,
        x,
        w,
        n.samples = 10L,
        n.burn = 10L,
        n.chains = 1L,
        n.threads = 1L,
        n.trees = 10L,
        verbose = FALSE
      )
      ""
    },
    error = function(e) conditionMessage(e)
  )
  expect_false(grepl("fourth argument", message, fixed = TRUE))
})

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
  ## what names columns of the data is no vector
  for (confounders in alist(~ x1 + x2, "x1 + x2")) {
    expect_error(
      eval(bquote(bartc(y, z, .(confounders), formData))),
      "'data' must be passed by name, data = formData",
      fixed = TRUE
    )
  }
})

context("rows with missing values on each route")

set.seed(37)
mvN <- 60L
mvData <- data.frame(
  x1 = rnorm(mvN),
  x2 = rnorm(mvN),
  g = factor(rep_len(letters[1:4], mvN))
)
mvData$z <- rbinom(mvN, 1L, pnorm(0.5 * mvData$x1))
mvData$y <- mvData$x1 + mvData$z + as.integer(mvData$g) / 4 + rnorm(mvN, 0, 0.5)
mvMissing <- c(2L, 9L, 31L)
mvWith <- function(column) {
  d <- mvData
  d[[column]][mvMissing] <- NA
  d
}
mvSmall <- list(
  n.samples = 10L,
  n.burn = 5L,
  n.trees = 8L,
  n.chains = 1L,
  n.threads = 1L,
  seed = 1L,
  verbose = FALSE
)
## the call is evaluated where mvFit is called, so its quoted arguments name
## that frame's variables
mvFit <- function(...) {
  eval(
    as.call(c(list(quote(bartc), quote(y), quote(z)), list(...), mvSmall)),
    parent.frame()
  )
}

test_that("method.trt = \"glm\" refuses a missing value before any fit, naming the variable", {
  d <- mvWith("x1")
  dg <- mvWith("g")
  expect_error(
    mvFit(quote(x1 + x2), data = quote(d), method.trt = "glm"),
    "method.trt = \"glm\" cannot use a row with a missing value, and 'x1' is missing in 3 rows; leave them out with subset, or use method.trt = \"bart\"",
    fixed = TRUE
  )
  ## a grouping factor entered as a fixed effect is a variable of the glm
  expect_error(
    mvFit(
      quote(x1 + x2),
      data = quote(dg),
      group.by = quote(g),
      use.ranef = FALSE,
      method.trt = "glm"
    ),
    "'g' is missing in 3 rows",
    fixed = TRUE
  )
  ## counted over the rows subset keeps; a missing value in subset drops its
  ## row, as the fit's frame does
  expect_error(
    mvFit(
      quote(x1 + x2),
      data = quote(d),
      subset = quote(c(1:4, NA, 6:60)),
      method.trt = "glm"
    ),
    "'x1' is missing in 3 rows",
    fixed = TRUE
  )
  expect_error(
    mvFit(
      quote(x1 + x2),
      data = quote(d),
      subset = quote(c(1:8, NA, 10:60)),
      method.trt = "glm"
    ),
    "'x1' is missing in 2 rows",
    fixed = TRUE
  )
  ## the rows left out with subset fit, on the rows kept
  fit <- mvFit(
    quote(x1 + x2),
    data = quote(d),
    subset = quote(-mvMissing),
    method.trt = "glm"
  )
  expect_equal(length(fitted(fit, "p.score")), mvN - length(mvMissing))
  fit <- mvFit(
    quote(x1 + x2),
    data = quote(d),
    subset = quote(!is.na(x1)),
    method.trt = "glm"
  )
  expect_equal(length(fitted(fit, "p.score")), mvN - length(mvMissing))
  expect_false(anyNA(summary(fit)$estimates))
  ## method.trt = "bart" keeps the rows
  fit <- mvFit(quote(x1 + x2), data = quote(d))
  expect_equal(length(fitted(fit, "p.score")), mvN)
  expect_false(anyNA(fitted(fit, "p.score")))
  ## a term is named as it was written
  expect_error(
    mvFit(quote(log(abs(x1)) + x2), data = quote(d), method.trt = "glm"),
    "and 'log(abs(x1))' is missing in 3 rows",
    fixed = TRUE
  )
})

test_that("method.trt = \"glm\" fits a parametric equation as glm terms", {
  skip_if_not_installed("stan4bart")
  fit <- mvFit(
    quote(x1),
    parametric = quote(x2),
    data = quote(mvData),
    method.trt = "glm"
  )
  expect_is(fit$fit.trt, "glm")
  expect_equal(names(coef(fit$fit.trt)), c("(Intercept)", "x2", "x1"))
  expect_equal(length(fit$p.score), mvN)
  ## vectors without data
  y <- mvData$y
  x1 <- mvData$x1
  x2 <- mvData$x2
  z <- mvData$z
  fit <- mvFit(quote(x1), parametric = quote(x2), method.trt = "glm")
  expect_is(fit$fit.trt, "glm")
  expect_equal(length(coef(fit$fit.trt)), 3L)
})

test_that("a missing covariate of a parametric equation is refused before any fit, naming it", {
  d <- mvWith("x2")
  message <- paste0(
    "a 'parametric' equation cannot use a row with a missing value, and 'x2' is missing in 3 rows; ",
    "leave those rows out with subset, or move the variable to the confounders"
  )
  expect_error(
    mvFit(quote(x1), parametric = quote(x2), data = quote(d)),
    message,
    fixed = TRUE
  )
  expect_error(
    mvFit(quote(x1), parametric = quote(x2), data = quote(d)),
    "'x2' is missing in 3 rows",
    fixed = TRUE
  )
  expect_error(
    mvFit(
      quote(x1),
      parametric = quote(x2),
      data = quote(d),
      method.trt = "none"
    ),
    message,
    fixed = TRUE
  )
  expect_error(
    mvFit(
      quote(x1),
      parametric = quote(x2),
      data = quote(d),
      method.trt = "glm"
    ),
    message,
    fixed = TRUE
  )
  ## a string, and a vector outside data
  expect_error(
    mvFit(quote(x1), parametric = "x2", data = quote(d)),
    "'x2' is missing in 3 rows",
    fixed = TRUE
  )
  x1 <- mvData$x1
  x2 <- d$x2
  y <- mvData$y
  z <- mvData$z
  expect_error(
    mvFit(quote(x1), parametric = quote(x2)),
    "'x2' is missing in 3 rows",
    fixed = TRUE
  )
  ## a row subset leaves out is not counted
  expect_error(
    mvFit(
      quote(x1),
      parametric = quote(x2),
      data = quote(d),
      subset = quote(-2L)
    ),
    "'x2' is missing in 2 rows",
    fixed = TRUE
  )
})

test_that("the variables of a parametric equation are its covariates and its grouping factors", {
  expect_equal(
    bartCause:::parametricVariables(quote(x2 + (1 | g))),
    list(covariates = "x2", groups = "g")
  )
  expect_equal(
    bartCause:::parametricVariables(quote((w | g) + log(v))),
    list(covariates = c("w", "v"), groups = "g")
  )
  expect_equal(
    bartCause:::parametricVariables(quote(x2)),
    list(covariates = "x2", groups = character())
  )
})

test_that("the stan4bart routes keep a row missing a confounder, its estimates on every row", {
  skip_if_not_installed("stan4bart", "0.0-14")
  d <- mvWith("x1")
  for (route in list(
    list(group.by = quote(g)),
    list(parametric = quote(x2)),
    list(group.by = quote(g), method.trt = "none")
  )) {
    info <- paste(names(route), collapse = ", ")
    fit <- do.call(
      mvFit,
      c(list(quote(x1 + x2), data = quote(d)), route),
      quote = TRUE
    )
    expect_equal(length(fitted(fit, "mu.obs")), mvN, info = info)
    expect_false(anyNA(fitted(fit, "mu.obs")), info = info)
    expect_false(anyNA(summary(fit)$estimates), info = info)
    if (!identical(route$method.trt, "none")) {
      expect_false(anyNA(fitted(fit, "p.score")), info = info)
    }
  }
})

test_that("a parametric equation with method.trt = \"glm\" fits", {
  skip_if_not_installed("stan4bart")
  fit <- mvFit(
    quote(x1),
    parametric = quote(x2),
    data = quote(mvData),
    method.trt = "glm"
  )
  expect_is(fit$fit.trt, "glm")
  expect_equal(length(fitted(fit, "p.score")), mvN)
  expect_false(anyNA(summary(fit)$estimates))
})

test_that("a missing group that is a fixed effect beside a parametric equation is refused, naming it", {
  dg <- mvWith("g")
  message <- paste0(
    "a 'parametric' equation cannot use a row with a missing value, and group.by is missing in 3 rows; ",
    "leave those rows out with subset, or move the variable to the confounders, ",
    "or pass use.ranef = TRUE for group.by"
  )
  expect_error(
    mvFit(
      quote(x1),
      data = quote(dg),
      group.by = quote(g),
      use.ranef = FALSE,
      parametric = quote(x2)
    ),
    message,
    fixed = TRUE
  )
  error <- tryCatch(
    mvFit(
      quote(x1),
      data = quote(dg),
      group.by = quote(g),
      use.ranef = FALSE,
      parametric = quote(x2)
    ),
    error = conditionMessage
  )
  expect_identical(error, message)
  ## counted over the rows subset keeps; a missing value in subset drops its row
  expect_error(
    mvFit(
      quote(x1),
      data = quote(dg),
      group.by = quote(g),
      use.ranef = FALSE,
      parametric = quote(x2),
      subset = quote(c(1:4, NA, 6:60))
    ),
    message,
    fixed = TRUE
  )
  ## method.trt = "glm" fits the group by glmer, which needs it
  expect_error(
    mvFit(
      quote(x1 + x2),
      data = quote(dg),
      group.by = quote(g),
      method.trt = "glm"
    ),
    paste0(
      "method.trt = \"glm\" cannot use a row with a missing value, and 'g' is missing in 3 rows; ",
      "leave them out with subset, or use method.trt = \"bart\""
    ),
    fixed = TRUE
  )
  ## a fixed effect of a dbarts fit keeps the rows
  fit <- mvFit(
    quote(x1 + x2),
    data = quote(dg),
    group.by = quote(g),
    use.ranef = FALSE
  )
  expect_equal(length(fitted(fit, "mu.obs")), mvN)
  expect_false(anyNA(summary(fit)$estimates))
})

test_that("a glmer propensity fit given a missing group at predict refuses it in plain words", {
  skip_if_not_installed("stan4bart")
  fit <- mvFit(
    quote(x1 + x2),
    data = quote(mvData),
    group.by = quote(g),
    method.trt = "glm",
    keepTrees = TRUE
  )
  newdata <- mvData[1:5, ]
  newdata$g[c(2L, 4L)] <- NA
  one <- newdata
  one$g[4L] <- one$g[1L]
  for (type in c("p.score", "mu")) {
    expect_error(
      predict(fit, newdata, type = type),
      paste0(
        "method.trt = \"glm\" cannot use a row with a missing group, and group.by is missing in 2 rows ",
        "of newdata; leave such rows out, or fit with method.trt = \"bart\""
      ),
      fixed = TRUE
    )
    expect_error(
      predict(fit, one, type = type),
      "group.by is missing in 1 row of newdata",
      fixed = TRUE
    )
  }
  ## complete rows predict
  expect_equal(length(predict(fit, mvData[1:5, ], type = "p.score")), 5L)
})

test_that("a missing value in a logical subset drops its row on every route, as in lm", {
  skip_if_not_installed("stan4bart", "0.0-14")
  withMissing <- rep_len(TRUE, mvN)
  withMissing[c(5L, 9L)] <- NA
  withMissing[20L] <- FALSE
  kept <- withMissing %in% TRUE
  for (route in list(
    list(),
    list(group.by = quote(g)),
    list(parametric = quote(x2))
  )) {
    info <- paste(names(route), collapse = "")
    fit <- do.call(
      mvFit,
      c(
        list(quote(x1), data = quote(mvData), subset = quote(withMissing)),
        route
      ),
      quote = TRUE
    )
    expect_equal(length(fit$trt), sum(kept), info = info)
    expect_equal(
      summary(fit)$estimates,
      summary(do.call(
        mvFit,
        c(list(quote(x1), data = quote(mvData), subset = quote(kept)), route),
        quote = TRUE
      ))$estimates,
      info = info
    )
  }
})

test_that("a common support rule reads the rows subset keeps on the dbarts route", {
  kept <- which(mvData$x2 > -1)
  fit <- mvFit(
    quote(x1 + x2),
    data = quote(mvData),
    subset = quote(x2 > -1),
    commonSup.rule = "sd"
  )
  expect_equal(length(fit$missingRows), length(kept))
  expect_equal(length(fit$commonSup.sub), length(kept))
  expect_false(anyNA(summary(fit)$estimates))
  rowsKept <- mvData[kept, ]
  expect_equal(
    summary(fit)$estimates,
    summary(mvFit(
      quote(x1 + x2),
      data = quote(rowsKept),
      commonSup.rule = "sd"
    ))$estimates
  )
})

test_that("plot_support's principal components are those of the complete rows, a row missing a predictor left out", {
  d <- mvWith("x1")
  fit <- mvFit(quote(x1 + x2), data = quote(d), commonSup.rule = "sd")
  seen <- new.env()
  record <- function(x) seen$x <- x
  trace(
    "plot",
    print = FALSE,
    where = asNamespace("bartCause"),
    tracer = bquote(.(record)(x))
  )
  on.exit(untrace("plot", where = asNamespace("bartCause")))
  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  plot_support(fit, xvar = "pca.1", yvar = "icate")
  expect_equal(which(is.na(seen$x)), mvMissing)
  expect_true(all(is.finite(seen$x[-mvMissing])))
})

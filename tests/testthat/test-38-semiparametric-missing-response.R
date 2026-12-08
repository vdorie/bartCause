context("missing responses on the stan4bart routes")

set.seed(38)
smN <- 120L
smData <- data.frame(x1 = rnorm(smN), x2 = rnorm(smN), g = factor(sample(letters[1:6], smN, TRUE)))
smData$z <- rbinom(smN, 1L, pnorm(0.5 * smData$x1))
smData$y <- smData$x1 + smData$z + as.integer(smData$g) / 4 + rnorm(smN, 0, 0.5)
smMissing <- c(3L, 17L, 40L, 41L, 88L, smN)
smData$y[smMissing] <- NA

smFit <- function(...)
  eval(as.call(c(list(quote(bartc), quote(y), quote(z), quote(x1 + x2), data = quote(smData)), list(...),
                 list(n.samples = 20L, n.burn = 10L, n.trees = 10L, n.chains = 2L, n.threads = 1L, seed = 2L,
                      verbose = FALSE, keepTrees = TRUE))),
       parent.frame())

## the draws of a row with a missing response are predictive at both
## treatments, and those of an observed row are its response at the treatment
## it got, as on the dbarts route
expectMissingRowsDrawn <- function(fit, info) {
  expect_equal(which(fit$missingRows), smMissing, info = info)
  expect_equal(length(fitted(fit, "mu.obs")), smN, info = info)
  expect_false(anyNA(fitted(fit, "mu.obs")), info = info)
  expect_false(anyNA(fitted(fit, "mu.cf")), info = info)
  expect_false(anyNA(summary(fit)$estimates), info = info)
  y.0 <- extract(fit, "y.0", sample = "all")
  y.1 <- extract(fit, "y.1", sample = "all")
  ite <- extract(fit, "ite", sample = "all")
  expect_true(all(apply(y.0[, smMissing], 2L, sd) > 0), info = info)
  expect_true(all(apply(y.1[, smMissing], 2L, sd) > 0), info = info)
  expect_true(all(apply(ite[, smMissing], 2L, sd) > 0), info = info)
  treated  <- setdiff(which(smData$z > 0), smMissing)
  controls <- setdiff(which(smData$z <= 0), smMissing)
  expect_equal(unname(y.1[1L, treated]),  smData$y[treated], info = info)
  expect_equal(unname(y.0[1L, controls]), smData$y[controls], info = info)
  expect_false(anyNA(extract(fit, "sate")), info = info)
}

test_that("group.by with use.ranef = TRUE predicts a missing response at both treatments", {
  skip_if_not_installed("stan4bart", "0.0-14")
  fit <- smFit(group.by = quote(g))
  expect_is(fit$fit.rsp, "stan4bartFit")
  expectMissingRowsDrawn(fit, "group.by")

  ## the rows' expected outcomes are the fit's own predictions at their
  ## predictors, with the treatment they got and with it flipped
  newdata <- smData
  newdata[[fit$name.p.score]] <- fitted(fit, "p.score")
  flipped <- newdata
  flipped$z <- 1 - flipped$z
  expect_equal(unname(fitted(fit, "mu.obs")[smMissing]),
               unname(rowMeans(predict(fit$fit.rsp, newdata[smMissing, ], type = "ev"))), tolerance = 1e-8)
  expect_equal(unname(fitted(fit, "mu.cf")),
               unname(rowMeans(predict(fit$fit.rsp, flipped, type = "ev"))), tolerance = 1e-8)

  ## the dbarts route, with the grouping factor a fixed effect, handles the rows alike
  expectMissingRowsDrawn(smFit(group.by = quote(g), use.ranef = FALSE), "use.ranef = FALSE")
})

test_that("a parametric equation predicts a missing response, with chains combined or not", {
  skip_if_not_installed("stan4bart", "0.0-14")
  expectMissingRowsDrawn(smFit(parametric = quote(x2)), "parametric")
  fit <- smFit(group.by = quote(g), combineChains = TRUE)
  expect_equal(length(dim(fit$mu.hat.obs)), 2L)
  expectMissingRowsDrawn(fit, "combineChains")
})

test_that("a missing response is counted among the rows subset keeps", {
  skip_if_not_installed("stan4bart", "0.0-14")
  kept <- setdiff(seq_len(smN), smMissing[1:3])
  fit <- smFit(group.by = quote(g), subset = quote(kept))
  expect_equal(length(fit$missingRows), length(kept))
  expect_equal(which(fit$missingRows), match(smMissing[4:6], kept))
  expect_false(anyNA(fitted(fit, "mu.obs")))
  expect_false(anyNA(summary(fit)$estimates))
})

test_that("plot_support reads every row of a stan4bart fit with missing responses", {
  skip_if_not_installed("stan4bart", "0.0-14")
  fit <- smFit(group.by = quote(g), commonSup.rule = "sd")
  pdf(NULL)
  on.exit(dev.off())
  expect_error(plot_support(fit, xvar = "x1", yvar = "y"), NA)
  expect_error(plot_support(fit, xvar = "pca.1", yvar = "icate"), NA)
})

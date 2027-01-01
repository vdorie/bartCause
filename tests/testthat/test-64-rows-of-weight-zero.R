context("rows of weight 0 in the estimates by propensity score")

set.seed(64)
n <- 80L
zeroData <- data.frame(x1 = rnorm(n), x2 = runif(n))
zeroData$z <- rep(0:1, n / 2L)
zeroData$y <- zeroData$x1 + zeroData$z + rnorm(n, sd = 0.5)
zeroData$count <- rpois(n, exp(0.3 * zeroData$x1 + 0.5 * zeroData$z))
zeroData$w <- replace(runif(n, 0.5, 2), c(1:6, 31:34), 0)
zeroData$is.in <- as.numeric(zeroData$w > 0)
zeroData$g <- rep(c("a", "b"), each = n / 2L)
zeroData$keep <- seq_len(n) %% 8L != 0L
## what a user has at the rows of weight 0
zeroData$y.other <- replace(zeroData$y, zeroData$w == 0, 999)
zeroData$count.other <- replace(zeroData$count, zeroData$w == 0, 999L)

## 'expr' without the warning that tmle leaves weights out, which is not tested here
withoutWeightsWarning <- function(expr) {
  withCallingHandlers(expr, warning = function(w) {
    if (grepl("leaves them out", conditionMessage(w), fixed = TRUE)) {
      invokeRestart("muffleWarning")
    }
  })
}

zeroFit <- function(...) {
  call <- match.call(expand.dots = TRUE)
  call[[1L]] <- quote(bartCause::bartc)
  settings <- alist(
    treatment = z,
    confounders = x1 + x2,
    data = zeroData,
    method.trt = "glm",
    seed = 3L,
    n.samples = 5L,
    n.burn = 5L,
    n.trees = 7L,
    n.chains = 2L,
    n.threads = 1L,
    verbose = FALSE
  )
  isNew <- names(settings) %not_in% names(call)
  call[names(settings)[isNew]] <- settings[isNew]
  from <- parent.frame()
  withoutWeightsWarning(suppressMessages(eval(call, from)))
}
`%not_in%` <- function(x, table) !(x %in% table)

## the estimates of a fit, of its refit, and its summaries
answersOf <- function(fit) {
  list(
    fit$est,
    withoutWeightsWarning(refit(fit, n.threads = 1L))$est,
    summary(fit)$estimates,
    if (length(dim(fit$est)) > 1L || is.list(fit$est)) {
      summary(fit, pate.style = "var.exp")$estimates
    }
  )
}

methods <- c("p.weight", if (requireNamespace("tmle", quietly = TRUE)) "tmle")

test_that("an estimate does not depend on the response of a row of weight 0", {
  for (method in methods) {
    for (estimand in c("ate", "att", "atc")) {
      ofReal <- zeroFit(
        y,
        weights = w,
        weights.rsp = w,
        method.rsp = method,
        estimand = estimand
      )
      ofOther <- zeroFit(
        y.other,
        weights = w,
        weights.rsp = w,
        method.rsp = method,
        estimand = estimand
      )
      expect_equal(
        answersOf(ofOther),
        answersOf(ofReal),
        label = paste(method, estimand)
      )
      expect_true(all(ofReal$est[,, "est"] > 0.3), label = method)
    }
    expect_equal(
      answersOf(zeroFit(
        y.other,
        weights = is.in,
        weights.rsp = is.in,
        subset = keep,
        group.by = g,
        use.ranef = FALSE,
        group.effects = TRUE,
        method.rsp = method
      )),
      answersOf(zeroFit(
        y,
        weights = is.in,
        weights.rsp = is.in,
        subset = keep,
        group.by = g,
        use.ranef = FALSE,
        group.effects = TRUE,
        method.rsp = method
      )),
      label = paste(method, "in groups")
    )
  }
  if ("tmle" %in% methods) {
    expect_equal(
      answersOf(zeroFit(
        y.other,
        weights = w,
        weights.rsp = w,
        method.rsp = "tmle",
        posteriorOfTMLE = FALSE
      )),
      answersOf(zeroFit(
        y,
        weights = w,
        weights.rsp = w,
        method.rsp = "tmle",
        posteriorOfTMLE = FALSE
      ))
    )
  }
})

test_that("a response that weights.rsp leaves out of the fit alone is not read", {
  for (method in methods) {
    ofReal <- zeroFit(
      count,
      weights.rsp = is.in,
      family = "nbinom",
      method.rsp = method
    )
    ofOther <- zeroFit(
      count.other,
      weights.rsp = is.in,
      family = "nbinom",
      method.rsp = method
    )
    expect_equal(ofOther$est, ofReal$est, label = method)
    expect_equal(refit(ofOther, n.threads = 1L)$est, ofReal$est, label = method)
  }
})

test_that("rows of population weight 0 are in no part of an estimate", {
  ## the estimate by hand, from the draws of the other rows alone
  isIn <- zeroData$w > 0
  for (estimand in c("ate", "att", "atc")) {
    fit <- zeroFit(
      y,
      weights = w,
      method.rsp = "p.weight",
      estimand = estimand,
      n.chains = 1L
    )
    mu <- function(type) {
      suppressWarnings(t(extract(fit, type, sample = "all")))[isIn, ]
    }
    byHand <- bartCause:::getPWeightEstimates(
      zeroData$y[isIn],
      zeroData$z[isIn],
      zeroData$w[isIn],
      estimand,
      mu("mu.0"),
      mu("mu.1"),
      fit$p.score[isIn],
      c(.005, .995),
      c(0.025, 0.975),
      scoresEstimated = TRUE
    )
    expect_equal(unname(fit$est), unname(byHand), label = estimand)
  }

  ## the spread of the effects in the population is over its rows, n of them
  icate <- extract(fit, "icate", sample = "all")[, isIn & zeroData$z == 0]
  w <- zeroData$w[isIn & zeroData$z == 0]
  share <- w / sum(w)
  within <- apply(icate, 1L, function(e) {
    sum(share^2 * (e - sum(share * e))^2)
  }) *
    (length(w) / (length(w) - 1))
  expect_equal(
    summary(fit, pate.style = "var.exp")$estimates$sd,
    sqrt(var(fit$est[, "est"]) + mean(within))
  )
})

test_that("tmle stops where the weights leave one treatment alone", {
  skip_if_not_installed("tmle")
  zeroData$one.arm <- ifelse(zeroData$z == 1, zeroData$w, 0)
  expect_error(
    zeroFit(y, weights = one.arm, method.rsp = "tmle"),
    "cannot target the ate when the population weights are 0 on every control row",
    fixed = TRUE
  )
  zeroData$one.arm <- ifelse(zeroData$z == 1 | zeroData$g == "a", 1, 0)
  call <- quote(zeroFit(
    y,
    weights = one.arm,
    method.rsp = "tmle",
    group.by = g,
    use.ranef = FALSE,
    group.effects = TRUE
  ))
  expect_error(
    eval(call),
    "group 'b' lacks one among the rows of positive weight",
    fixed = TRUE
  )
  ## a group whose rows averaged over have no weight is NA
  call$estimand <- "atc"
  expect_true(all(is.na(eval(call)$est$b)))
  call$estimand <- "ate"
  zeroData$one.arm <- ifelse(zeroData$g == "a", 1, 0)
  est <- eval(call)$est
  expect_true(all(is.na(est$b)))
  expect_true(all(is.finite(est$a)))
})

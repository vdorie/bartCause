context("population weights and the response fit's weights")

set.seed(23)
n <- 120L
pwData <- data.frame(x1 = rnorm(n), x2 = runif(n))
pwData$z <- rbinom(n, 1L, plogis(pwData$x1))
pwData$y <- pwData$x1 + pwData$z * (1 + 2 * (pwData$x2 > 0.5)) + rnorm(n)
pwData$w <- ifelse(pwData$x2 > 0.5, 4, 1) * runif(n, 0.8, 1.2)
pwData$cnt <- rep(1:3, length.out = n)

## a bartc call on pwData with the arguments as written, evaluated in the
## caller's frame as a user's call is: the weights expressions are read
## within data first
pwFit <- function(..., data) {
  call <- match.call()
  call <- as.call(c(
    list(quote(bartCause::bartc), quote(y), quote(z), quote(x1 + x2)),
    as.list(call)[-1L]
  ))
  if (is.null(call[["data"]])) {
    call[["data"]] <- quote(pwData)
  }
  defaults <- list(
    verbose = FALSE,
    seed = 7,
    n.samples = 20L,
    n.burn = 10L,
    n.trees = 10L,
    n.chains = 2L,
    n.threads = 1L
  )
  for (name in names(defaults)) {
    if (is.null(call[[name]])) call[[name]] <- defaults[[name]]
  }
  suppressMessages(eval(call, parent.frame()))
}

## the weighted mean of the individual effects over 'rows', per draw
weightedCATE <- function(fit, w, rows = rep(TRUE, length(fit$trt))) {
  icate <- extract(fit, "icate", sample = "all")
  if (is.null(w)) {
    w <- rep(1, ncol(icate))
  }
  as.vector(icate[, rows, drop = FALSE] %*% (w[rows] / sum(w[rows])))
}

## the cut of the "sd" common support rule that removes about 'share' of 'rows',
## read from the draws of a fit made without the rule, so that a refit or the
## same call under the rule removes some rows and keeps some at any seed
cutRemoving <- function(fit, rows, share = 0.5) {
  most <- tapply(fit$sd.obs, fit$trt > 0, max)
  above <- (fit$sd.cf - most[as.character(fit$trt > 0)]) / sd(fit$sd.obs)
  unname(quantile(above[rows], 1 - share))
}

test_that("population weights set the average, and the response model is fit without them", {
  fit <- pwFit(weights = w)
  expect_length(fit$data.rsp@weights, 0L)
  expect_equal(fit$weights, pwData$w)
  expect_null(fit$weights.rsp)
  ## extract() lays its draws out chain by chain within a sample
  expect_equal(sort(extract(fit, "cate")), sort(weightedCATE(fit, pwData$w)))
  expect_equal(fitted(fit, "cate"), mean(weightedCATE(fit, pwData$w)))
  ## weights.rsp = NULL is the same call
  fitNull <- pwFit(weights = w, weights.rsp = NULL)
  expect_equal(fitNull$mu.hat.cf, fit$mu.hat.cf)
  expect_equal(summary(fitNull)$estimates, summary(fit)$estimates)
  ## the weights' variables, or their logarithm, are confounders written by the caller
  expect_is(
    suppressMessages(bartc(
      y,
      z,
      x1 + x2 + log(w),
      data = pwData,
      weights = w,
      verbose = FALSE,
      n.samples = 5L,
      n.burn = 5L,
      n.trees = 5L,
      n.chains = 1L,
      n.threads = 1L
    )),
    "bartcFit"
  )
})

test_that("weights.rsp alone weights the response fit and leaves the average equal", {
  fit <- pwFit(weights.rsp = w)
  expect_equal(fit$data.rsp@weights, pwData$w)
  expect_null(fit$weights)
  expect_equal(fit$weights.rsp, pwData$w)
  expect_equal(fitted(fit, "cate"), mean(weightedCATE(fit, NULL)))
  expect_null(summary(fit)$n.eff)
})

test_that("both vectors: the fit takes weights.rsp whole, the average the population weights", {
  p <- rep(c(1, 2), length.out = n)
  fit <- pwFit(weights = w, weights.rsp = w * p)
  expect_equal(fit$data.rsp@weights, pwData$w * p)
  expect_equal(fitted(fit, "cate"), mean(weightedCATE(fit, pwData$w)))
  ## counts of identical rows, read as counts by the fit and as shares by the average
  fit <- pwFit(weights = cnt, weights.rsp = cnt, weights.type = "frequency")
  expect_identical(fit$fit.rsp$weights.type, "frequency")
  expect_equal(fitted(fit, "cate"), mean(weightedCATE(fit, pwData$cnt)))
  ## the reading may ride args.rsp
  fit <- pwFit(
    weights = cnt,
    weights.rsp = cnt,
    args.rsp = list(weights.type = "frequency")
  )
  expect_identical(fit$fit.rsp$weights.type, "frequency")
})

test_that("weights are read within data, then in the caller's frame, and cut to subset", {
  keep <- pwData$x1 > -1
  fit <- pwFit(weights = w, subset = keep)
  expect_equal(fit$weights, pwData$w[keep])
  expect_equal(fitted(fit, "cate"), mean(weightedCATE(fit, pwData$w[keep])))

  callerWeights <- pwData$w * 2
  fit <- pwFit(
    weights = callerWeights,
    weights.rsp = callerWeights,
    subset = keep
  )
  expect_equal(fit$weights, callerWeights[keep])
  expect_equal(fit$data.rsp@weights, callerWeights[keep])

  ## no data: vectors
  fit <- suppressMessages(bartc(
    pwData$y,
    pwData$z,
    as.matrix(pwData[c("x1", "x2")]),
    weights = pwData$w,
    weights.rsp = pwData$cnt,
    subset = keep,
    verbose = FALSE,
    seed = 7,
    n.samples = 10L,
    n.burn = 5L,
    n.trees = 5L,
    n.chains = 1L,
    n.threads = 1L
  ))
  expect_equal(fit$weights, pwData$w[keep])
  expect_equal(fit$weights.rsp, pwData$cnt[keep])
  expect_equal(fit$data.rsp@weights, pwData$cnt[keep])
})

test_that("a weights-only call keeps today's estimand weights", {
  ## before the split the response fit held the weights and the averages read
  ## them back from it; with no missing response those were the same numbers
  fit <- pwFit(weights = w)
  pre <- pwFit(weights = w, weights.rsp = w)
  expect_equal(fit$weights, pre$data.rsp@weights)
  old <- pre
  old[c("weights", "weights.rsp")] <- NULL
  expect_equal(fitted(old, "cate"), fitted(pre, "cate"))
})

test_that("a fit saved before the weights were stored reads them from its response fit", {
  pre <- pwFit(weights = w, weights.rsp = w)
  old <- pre
  old[c("weights", "weights.rsp")] <- NULL
  for (target in c("pate", "sate", "cate")) {
    expect_equal(
      summary(old, target = target)$estimates,
      summary(pre, target = target)$estimates,
      label = target
    )
  }
  expect_equal(extract(old, "y.cf"), extract(pre, "y.cf"))
})

test_that("NULL weights are absent, as written or as a variable's value", {
  unweighted <- pwFit()
  noWeights <- NULL
  for (fit in list(
    pwFit(weights = NULL),
    pwFit(weights = noWeights),
    pwFit(weights = NULL, weights.rsp = NULL),
    pwFit(weights = NULL, method.trt = "glm")
  )) {
    expect_null(fit$weights)
    expect_null(fit$weights.rsp)
    expect_equal(length(fit$data.rsp@weights), 0L)
  }
  expect_equal(
    extract(pwFit(weights = NULL), "pate"),
    extract(unweighted, "pate")
  )
})

test_that("population weights are refused by name", {
  ## nothing is fit before the refusal
  local_mocked_bindings(
    fitPropensity = function(...) stop("the treatment model was fit"),
    .package = "bartCause"
  )
  refuse <- function(..., pattern) {
    call <- match.call()
    call[["pattern"]] <- NULL
    call <- as.call(c(
      list(
        quote(bartCause::bartc),
        quote(y),
        quote(z),
        quote(x1 + x2),
        data = quote(pwData)
      ),
      as.list(call)[-1L],
      list(verbose = FALSE)
    ))
    expect_error(eval(call, parent.frame()), pattern)
  }
  refuse(
    weights = w[-1L],
    pattern = "'weights' must have one value for each row \\(120\\), but its length is 119"
  )
  refuse(
    weights = as.character(w),
    pattern = "'weights' must be a numeric vector.*weights\\(design\\)"
  )
  refuse(
    weights = ifelse(x1 > 1.5, NA, w),
    pattern = "'weights' is missing at rows? [0-9]"
  )
  refuse(
    weights = ifelse(x1 > 1.5, -1, w),
    pattern = "'weights' must be finite and non-negative"
  )
  refuse(
    weights = ifelse(x1 > 1.5, Inf, w),
    pattern = "'weights' must be finite and non-negative"
  )
  refuse(
    weights = 0 * w,
    pattern = "'weights' must be positive for at least one of the rows modeled"
  )
  refuse(
    weights.rsp = w[-1L],
    pattern = "'weights.rsp' must have one value for each row"
  )
  ## a missing weight outside of the subset is not read
  expect_error(
    bartc(
      y,
      z,
      x1 + x2,
      data = pwData,
      weights = ifelse(x1 > 1.5, NA, w),
      subset = x1 <= 1.5,
      verbose = FALSE
    ),
    "the treatment model was fit"
  )

  ## the response fit's reading and weights come by weights.rsp
  refuse(
    weights = w,
    weights.type = "frequency",
    pattern = "weights.type says how the response fit reads weights.rsp"
  )
  refuse(
    weights = w,
    args.rsp = list(weights.type = "precision"),
    pattern = "weights.type says how"
  )
  refuse(
    weights = w,
    args.rsp = list(weights = w),
    pattern = "args.rsp gives 'weights'"
  )
  ## a 0/1 response's probit has no weighted form
  binary <- pwData
  binary$y <- as.numeric(binary$y > 1)
  expect_error(
    bartc(y, z, x1 + x2, data = binary, weights.rsp = w, verbose = FALSE),
    "a 0/1 response is fit as a binary model, which takes weights.rsp of 0 or 1 only"
  )
})

test_that("a row out of a continuous response fit cannot be in the average", {
  out <- rep(c(0, 1, 1), length.out = n)
  expect_error(
    pwFit(weights.rsp = out),
    "have weights.rsp 0 but a positive population weight"
  )
  ## refused before any model is fit, in the singular for one row
  local({
    local_mocked_bindings(
      fitPropensity = function(...) stop("the treatment model was fit"),
      fitOutcome = function(...) stop("the response model was fit"),
      .package = "bartCause"
    )
    expect_error(
      pwFit(weights.rsp = ifelse(seq_len(n) == 7L, 0, cnt)),
      "^row 7 has weights.rsp 0 but a positive population weight"
    )
    expect_error(
      pwFit(weights = w, weights.rsp = out),
      "rows 1, 4, 7, 10, 13 and 35 more have weights.rsp 0"
    )
  })
  expect_error(
    pwFit(weights = w, weights.rsp = out),
    "rows 1, 4, 7, 10, 13 and 35 more have weights.rsp 0"
  )
  ## with a population weight of 0 the row informs nothing and is drawn as NA
  fit <- pwFit(weights = w * out, weights.rsp = out)
  y.cf <- extract(fit, "y.cf")
  expect_true(all(is.na(y.cf[, out == 0])))
  expect_false(anyNA(y.cf[, out == 1]))
  expect_true(is.finite(fitted(fit, "pate")))
  expect_true(all(is.finite(unlist(summary(fit, target = "sate")$estimates))))
  ## the reverse informs the fit and not the average
  fit <- pwFit(weights = w * out, weights.rsp = w)
  expect_equal(fitted(fit, "cate"), mean(weightedCATE(fit, pwData$w * out)))
  ## a binary response's 0/1 weights are membership, its counterfactual drawn from p
  binary <- pwData
  binary$y <- as.numeric(binary$y > 1)
  fit <- pwFit(weights.rsp = out, data = binary)
  expect_false(anyNA(extract(fit, "y.cf")))
})

test_that("the ATT and ATC average over their own rows' weights", {
  ## the synthesis's probe: weights 5 on x > 0, the weighted fit of bartCause main
  set.seed(1)
  m <- 300
  x <- rnorm(m)
  z <- rbinom(m, 1, plogis(x))
  y <- x + z * (1 + 2 * (x > 0)) + rnorm(m)
  w <- ifelse(x > 0, 5, 1)
  d <- data.frame(y, z, x, w)
  f <- suppressMessages(bartc(
    y,
    z,
    x,
    data = d,
    weights = w,
    weights.rsp = w,
    estimand = "att",
    n.samples = 200,
    n.burn = 100,
    n.chains = 2,
    n.threads = 1,
    verbose = FALSE,
    seed = 1
  ))
  ic <- extract(f, "icate", sample = "all")
  hand <- mean(ic[, z == 1] %*% (w[z == 1] / sum(w[z == 1])))
  expect_equal(mean(extract(f, "cate")), hand)
  expect_equal(fitted(f, "cate"), hand)
  expect_equal(summary(f, target = "cate")$estimates$estimate, hand)
  expect_equal(summary(f, target = "pate")$estimates$estimate, hand)
  ## the data's own weighted effect on the treated; weights normalized over
  ## every row would give 1.22 times the estimate
  ate <- 1 + 2 * (x > 0)
  expect_equal(hand, sum((w * ate)[z == 1]) / sum(w[z == 1]), tolerance = 0.1)
  expect_gt(mean(w[z == 1]) / mean(w), 1.2)

  fit <- pwFit(weights = w, estimand = "atc")
  expect_equal(
    fitted(fit, "cate"),
    mean(weightedCATE(fit, pwData$w, pwData$z == 0))
  )
})

test_that("summary's conditional average reads the weights", {
  fit <- pwFit(weights = w)
  cate <- weightedCATE(fit, pwData$w)
  est <- summary(fit, target = "cate")$estimates
  expect_equal(est$estimate, mean(cate))
  expect_equal(est$sd, sd(cate))
  expect_false(isTRUE(all.equal(est$estimate, mean(weightedCATE(fit, NULL)))))
})

test_that("common support cuts the weights with the rows", {
  uncut <- pwFit(weights = w, estimand = "att")
  cut <- cutRemoving(uncut, pwData$z == 1)
  fit <- pwFit(
    weights = w,
    estimand = "att",
    commonSup.rule = "sd",
    commonSup.cut = cut
  )
  expect_true(any(!fit$commonSup.sub & pwData$z == 1))
  rows <- fit$commonSup.sub & pwData$z == 1
  cate <- weightedCATE(fit, pwData$w, rows)
  expect_warning(est <- summary(fit, target = "cate")$estimates, NA)
  expect_equal(est$estimate, mean(cate))
  expect_equal(fitted(fit, "cate"), mean(cate))
  ## the summary names the share of the treated rows' weight the cut removes
  treated <- pwData$z == 1
  share <- sum(pwData$w[treated & !fit$commonSup.sub]) / sum(pwData$w[treated])
  expect_equal(summary(fit)$weight.cut, share)
  expect_output(
    print(summary(fit)),
    "of the population weight; the estimate describes"
  )
  ## refit reaches the same
  refitted <- refit(uncut, commonSup.rule = "sd", commonSup.cut = cut)
  expect_equal(fitted(refitted, "cate"), mean(cate))
})

test_that("missing responses keep their weights and rows", {
  mdata <- pwData
  mdata$y[c(3L, 50L, 77L)] <- NA
  fit <- pwFit(weights = w, data = mdata)
  expect_equal(fit$weights, mdata$w)
  expect_equal(fitted(fit, "cate"), mean(weightedCATE(fit, mdata$w)))
  for (target in c("pate", "sate", "cate")) {
    expect_warning(
      expect_true(all(is.finite(unlist(
        summary(fit, target = target)$estimates
      )))),
      NA
    )
  }
  ## a missing response is drawn from its posterior predictive
  ite <- extract(fit, "ite")
  expect_equal(dim(ite), c(40L, n))
  expect_false(anyNA(ite))
  expect_false(anyNA(extract(fit, "sate")))
  y.1 <- extract(fit, "y.1", sample = "all")
  observed <- !is.na(mdata$y) & mdata$z == 1
  expect_equal(unname(y.1[1L, observed]), mdata$y[observed])
})

test_that("a one-chain weighted fit extracts", {
  fit <- suppressMessages(bartc(
    y,
    z,
    x1 + x2,
    data = pwData,
    weights = w,
    verbose = FALSE,
    seed = 7,
    n.samples = 20L,
    n.burn = 10L,
    n.trees = 10L,
    n.chains = 1L,
    n.threads = 1L
  ))
  expect_equal(dim(extract(fit, "pate", combineChains = FALSE)), c(1L, 20L))
  expect_equal(extract(fit, "cate"), weightedCATE(fit, pwData$w))
})

test_that("group estimates read the weights, and their total each group's share of them", {
  grp <- factor(rep(c("a", "b", "c"), c(20L, 40L, 60L)))
  gdata <- cbind(pwData, grp = grp)
  fit <- pwFit(
    weights = w,
    data = gdata,
    group.by = grp,
    group.effects = TRUE,
    use.ranef = FALSE
  )
  for (target in c("cate", "pate")) {
    est <- summary(fit, target = target)$estimates
    for (level in levels(grp)) {
      expect_equal(
        est[level, "estimate"],
        mean(weightedCATE(fit, gdata$w, grp == level)),
        label = paste(target, level)
      )
    }
    expect_equal(
      est["total", "estimate"],
      mean(weightedCATE(fit, gdata$w)),
      label = target
    )
  }
  ## interval ends combine the groups' draws by weight share; extract() lays
  ## its draws out chain by chain within a sample
  est <- summary(fit, target = "cate", ci.style = "quant")$estimates
  expect_equal(
    unlist(est["total", c("ci.lower", "ci.upper")]),
    setNames(
      quantile(weightedCATE(fit, gdata$w), c(0.025, 0.975)),
      c("ci.lower", "ci.upper")
    )
  )
})

test_that("a group of no population weight is NA, the others and the total estimated", {
  grp <- factor(rep(c("a", "b", "c"), c(20L, 40L, 60L)))
  gdata <- cbind(pwData, grp = grp)
  gdata$w0 <- ifelse(grp == "a", 0, gdata$w)
  fit <- pwFit(
    weights = w0,
    data = gdata,
    group.by = grp,
    group.effects = TRUE,
    use.ranef = FALSE
  )
  expect_true(all(is.na(extract(fit, "cate")[["a"]])))
  expect_true(is.na(fitted(fit, "cate")[["a"]]))
  for (target in c("pate", "sate", "cate")) {
    est <- summary(fit, target = target)$estimates
    expect_true(
      all(is.na(est["a", c("estimate", "sd", "ci.lower", "ci.upper")])),
      label = target
    )
    expect_equal(est["a", "n"], 20)
    expect_true(
      all(is.finite(unlist(est[c("b", "c", "total"), ]))),
      label = target
    )
  }
  est <- summary(fit, target = "cate", ci.style = "quant")$estimates
  expect_equal(
    est["b", "estimate"],
    mean(weightedCATE(fit, gdata$w0, grp == "b"))
  )
  expect_equal(est["total", "estimate"], mean(weightedCATE(fit, gdata$w0)))
  expect_equal(
    unlist(est["total", c("ci.lower", "ci.upper")]),
    setNames(
      quantile(weightedCATE(fit, gdata$w0), c(0.025, 0.975)),
      c("ci.lower", "ci.upper")
    )
  )
  ## the estimand's whole weight 0 is refused, before the fit
  gdata$wt <- ifelse(gdata$z == 1, 0, gdata$w)
  expect_error(
    pwFit(
      weights = wt,
      data = gdata,
      estimand = "att",
      group.by = grp,
      group.effects = TRUE,
      use.ranef = FALSE
    ),
    "the population weights are 0 on every row the estimate averages over"
  )
})

test_that("p.weight and tmle give a group of no population weight NA, as summary does", {
  grp <- factor(rep(c("a", "b", "c"), c(20L, 40L, 60L)))
  gdata <- cbind(pwData, grp = grp)
  gdata$w0 <- ifelse(grp == "a", 0, gdata$w)
  gdata$wt <- ifelse(gdata$z == 1, 0, gdata$w)
  handed <- list()
  stub <- function(Y, A, W, Q, g1W, obsWeights = NULL, ...) {
    handed[[length(handed) + 1L]] <<- obsWeights
    est <- list(psi = mean(Y), var.psi = 1)
    list(estimates = list(ATE = est, ATT = est, ATC = est))
  }
  local_mocked_bindings(
    getTMLEFunction = function(...) stub,
    .package = "bartCause"
  )
  for (method in c("p.weight", "tmle")) {
    fit <- pwFit(
      weights = w0,
      data = gdata,
      method.rsp = method,
      group.by = grp,
      group.effects = TRUE,
      use.ranef = FALSE,
      n.chains = 1L
    )
    ## refit recomputes the estimates; it warns that mu.0 and mu.1 are not
    ## these methods' estimates
    for (f in list(
      fit,
      suppressWarnings(refit(
        fit,
        commonSup.rule = "sd",
        commonSup.cut = 10,
        n.threads = 1L
      ))
    )) {
      draws <- extract(f, "pate")
      ## NA, not the NaN of a sum of no weight
      expect_true(
        all(is.na(draws[["a"]]) & !is.nan(draws[["a"]])),
        label = method
      )
      expect_true(all(is.finite(unlist(draws[c("b", "c")]))), label = method)
      expect_identical(
        unname(fitted(f, "pate")[["a"]]),
        NA_real_,
        label = method
      )
      est <- summary(f)$estimates
      expect_true(
        all(is.na(est["a", c("estimate", "sd", "ci.lower", "ci.upper")])),
        label = method
      )
      expect_equal(
        est[c("b", "c"), "estimate"],
        unname(fitted(f, "pate")[c("b", "c")]),
        label = method
      )
    }
    ## the estimand's whole weight 0 stays an error
    expect_error(
      pwFit(
        weights = wt,
        data = gdata,
        method.rsp = method,
        estimand = "att",
        group.by = grp,
        group.effects = TRUE,
        use.ranef = FALSE,
        n.chains = 1L
      ),
      "the population weights are 0 on every row the estimate averages over",
      label = method
    )
    expect_error(
      pwFit(
        weights = wt,
        data = gdata,
        method.rsp = method,
        estimand = "att",
        n.chains = 1L
      ),
      "the population weights are 0 on every row the estimate averages over",
      label = method
    )
    ## and in refit, which reads the weights the fit stored
    expect_warning(
      fit <- pwFit(
        weights = w,
        data = gdata,
        method.rsp = method,
        estimand = "att",
        n.chains = 1L
      ),
      if (method == "tmle") "leaves them out" else NA
    )
    fit$weights <- gdata$wt
    expect_error(
      suppressWarnings(refit(fit, commonSup.rule = "sd", commonSup.cut = 10)),
      "the population weights are 0 on every row the estimate averages over",
      label = method
    )
  }
  expect_false(any(vapply(handed, function(w) !(sum(w) > 0), NA)))
})

test_that("a glm treatment model is fit at the weights' mean of 1", {
  fit1 <- pwFit(weights = w, method.trt = "glm")
  expect_warning(fit2 <- pwFit(weights = w * 1e4, method.trt = "glm"), NA)
  expect_equal(coef(fit2$fit.trt), coef(fit1$fit.trt))
  expect_equal(
    fit1$fit.trt$prior.weights,
    setNames(pwData$w / mean(pwData$w), rownames(pwData))
  )
  ## a BART treatment model is fit without them, and says so only where the
  ## estimator reads the scores
  small <- function(...) {
    bartc(
      y,
      z,
      x1 + x2,
      data = pwData,
      weights = w,
      ...,
      verbose = FALSE,
      n.samples = 5L,
      n.burn = 5L,
      n.trees = 5L,
      n.chains = 1L,
      n.threads = 1L
    )
  }
  expect_message(
    small(method.rsp = "p.weight"),
    "propensity score model is fit unweighted"
  )
  expect_message(small(), NA)
})

test_that("no estimate or interval depends on the population weights' scale", {
  fit1 <- pwFit(weights = w)
  fit2 <- pwFit(weights = w * 1000)
  for (target in c("pate", "sate", "cate")) {
    expect_equal(
      summary(fit2, target = target)$estimates,
      summary(fit1, target = target)$estimates,
      label = target
    )
  }
  expect_equal(summary(fit2)$n.eff, summary(fit1)$n.eff)
  fit1 <- pwFit(weights = w, weights.rsp = cnt)
  fit2 <- pwFit(weights = w * 1000, weights.rsp = cnt)
  for (target in c("pate", "sate", "cate")) {
    expect_equal(
      summary(fit2, target = target)$estimates,
      summary(fit1, target = target)$estimates,
      label = target
    )
  }
})

test_that("interval noise terms follow the population weights and the response fit", {
  sigma2 <- function(fit) mean(extract(fit, "sigma")^2)
  ## unweighted fit: Kish's sum of squared shares
  fit <- pwFit(weights = w)
  a <- pwData$w / sum(pwData$w)
  cate <- weightedCATE(fit, pwData$w)
  expect_equal(
    summary(fit, target = "pate", pate.style = "ppd")$estimates$sd,
    sqrt(var(cate) + 2 * sigma2(fit) * sum(a^2))
  )
  mu.cf <- extract(fit, "mu.cf", "all")
  scate <- as.vector(
    (rep(pwData$y, each = nrow(mu.cf)) - mu.cf) %*%
      (a * ifelse(pwData$z == 1, 1, -1))
  )
  expect_equal(
    summary(fit, target = "sate")$estimates$sd,
    sqrt(var(scate) + sigma2(fit) * sum(a^2))
  )
  ## precision weights: each row's noise at sigma^2 / w
  fit <- pwFit(weights = w, weights.rsp = w)
  cate <- weightedCATE(fit, pwData$w)
  expect_equal(
    summary(fit, target = "pate", pate.style = "ppd")$estimates$sd,
    sqrt(var(cate) + 2 * sigma2(fit) * sum(a^2 / pwData$w))
  )
  ## no weights: 1 / n, as before
  fit <- pwFit()
  expect_equal(
    summary(fit, target = "pate", pate.style = "ppd")$estimates$sd,
    sqrt(var(weightedCATE(fit, NULL)) + 2 * sigma2(fit) / n)
  )
  ## a 0/1 response: p (1 - p) in place of sigma^2
  binary <- pwData
  binary$y <- as.numeric(binary$y > 1)
  fit <- pwFit(weights = w, data = binary)
  p.obs <- extract(fit, "mu.obs", "all")
  p.cf <- extract(fit, "mu.cf", "all")
  noise <- mean((p.obs * (1 - p.obs) + p.cf * (1 - p.cf)) %*% a^2)
  expect_equal(
    summary(fit, target = "pate", pate.style = "ppd")$estimates$sd,
    sqrt(var(weightedCATE(fit, pwData$w)) + noise)
  )
})

test_that("under missing responses only the SATE adds the noise of the observed draw", {
  sigma2 <- function(fit) mean(extract(fit, "sigma")^2)
  mdata <- pwData
  miss <- c(3L, 18L, 50L, 77L, 101L)
  mdata$y[miss] <- NA
  missing <- is.na(mdata$y)
  sgn <- ifelse(mdata$z == 1, 1, -1)
  sateDraws <- function(fit, a) {
    mu.cf <- extract(fit, "mu.cf", "all")
    iscate <- (rep(mdata$y, each = nrow(mu.cf)) - mu.cf) *
      rep(sgn, each = nrow(mu.cf))
    iscate[, missing] <- extract(fit, "icate", "all")[, missing]
    as.vector(iscate %*% a)
  }
  ## no weights: the PATE's term is 1 / n, as in 1.0-10, and the SATE's adds
  ## m / n^2 for the m missing rows
  fit <- pwFit(data = mdata)
  a <- rep(1 / n, n)
  expect_equal(
    summary(fit, target = "pate", pate.style = "ppd")$estimates$sd,
    sqrt(var(weightedCATE(fit, NULL)) + 2 * sigma2(fit) / n)
  )
  expect_equal(
    summary(fit, target = "sate")$estimates$sd,
    sqrt(var(sateDraws(fit, a)) + sigma2(fit) * (1 / n + sum(missing) / n^2))
  )
  ## population weights and precision weights.rsp
  fit <- pwFit(weights = w, weights.rsp = cnt, data = mdata)
  a <- mdata$w / sum(mdata$w)
  expect_equal(
    summary(fit, target = "pate", pate.style = "ppd")$estimates$sd,
    sqrt(
      var(weightedCATE(fit, mdata$w)) + 2 * sigma2(fit) * sum(a^2 / mdata$cnt)
    )
  )
  expect_equal(
    summary(fit, target = "sate")$estimates$sd,
    sqrt(
      var(sateDraws(fit, a)) +
        sigma2(fit) *
          (sum(a^2 / mdata$cnt) + sum(a[missing]^2 / mdata$cnt[missing]))
    )
  )
})

test_that("a counterfactual is drawn with its noise as the response fit has it", {
  noiseSD <- function(fit) {
    apply(extract(fit, "y.cf") - extract(fit, "mu.cf"), 2L, sd) /
      sqrt(mean(extract(fit, "sigma")^2))
  }
  big <- c(1, 16)[1L + (seq_len(n) > n / 2)]
  bigData <- cbind(pwData, big = big)
  fit <- suppressMessages(bartc(
    y,
    z,
    x1 + x2,
    data = bigData,
    weights.rsp = big,
    verbose = FALSE,
    seed = 7,
    n.samples = 400L,
    n.burn = 10L,
    n.trees = 10L,
    n.chains = 1L,
    n.threads = 1L
  ))
  ratio <- mean(noiseSD(fit)[big == 1]) / mean(noiseSD(fit)[big == 16])
  expect_equal(ratio, 4, tolerance = 0.1)
  ## counts: one unit at sigma
  fit <- suppressMessages(bartc(
    y,
    z,
    x1 + x2,
    data = bigData,
    weights.rsp = big,
    weights.type = "frequency",
    verbose = FALSE,
    seed = 7,
    n.samples = 400L,
    n.burn = 10L,
    n.trees = 10L,
    n.chains = 1L,
    n.threads = 1L
  ))
  ratio <- mean(noiseSD(fit)[big == 1]) / mean(noiseSD(fit)[big == 16])
  expect_equal(ratio, 1, tolerance = 0.1)
  ## new rows are drawn at sigma, as before
  fit <- suppressMessages(bartc(
    y,
    z,
    x1 + x2,
    data = bigData,
    weights.rsp = big,
    method.trt = "none",
    keepTrees = TRUE,
    verbose = FALSE,
    seed = 7,
    n.samples = 400L,
    n.burn = 10L,
    n.trees = 10L,
    n.chains = 1L,
    n.threads = 1L
  ))
  newData <- bigData[big == 16, ]
  noise <- predict(fit, newData, type = "y") -
    predict(fit, newData, type = "mu")
  expect_equal(
    mean(apply(noise, 2L, sd)) / sqrt(mean(extract(fit, "sigma")^2)),
    1,
    tolerance = 0.1
  )
})

test_that("summary prints the weights' effective sample size", {
  fit <- pwFit(weights = w)
  expect_equal(summary(fit)$n.eff, sum(pwData$w)^2 / sum(pwData$w^2))
  ## over the rows the estimand averages, those a common support rule cut out
  cut <- cutRemoving(pwFit(weights = w, estimand = "att"), pwData$z == 1)
  fit <- pwFit(
    weights = w,
    estimand = "att",
    commonSup.rule = "sd",
    commonSup.cut = cut
  )
  rows <- pwData$z == 1 & fit$commonSup.sub
  expect_true(any(pwData$z == 1 & !fit$commonSup.sub))
  expect_equal(
    summary(fit)$n.eff,
    sum(pwData$w[rows])^2 / sum(pwData$w[rows]^2)
  )
  expect_output(
    print(summary(fit)),
    "Effective sample size of the population weights over the rows averaged"
  )
  expect_failure(expect_output(
    print(summary(pwFit())),
    "Effective sample size"
  ))
})

test_that("p.weight and tmle average with the population weights and fit with weights.rsp", {
  ## the propensity-weighted estimate is the scores-and-weights weighted mean
  check <- function(fit, w) {
    mu.0 <- suppressWarnings(aperm(
      extract(fit, "mu.0", sample = "all", combineChains = FALSE),
      c(3L, 1L, 2L)
    ))
    mu.1 <- suppressWarnings(aperm(
      extract(fit, "mu.1", sample = "all", combineChains = FALSE),
      c(3L, 1L, 2L)
    ))
    p.score <- aperm(fit$samples.p.score, c(3L, 1L, 2L))
    manual <- bartCause:::getPWeightEstimates(
      pwData$y,
      fit$trt,
      w,
      "att",
      matrix(mu.0, nrow(mu.0)),
      matrix(mu.1, nrow(mu.1)),
      matrix(p.score, nrow(p.score)),
      c(.005, .995),
      c(0.025, 0.975)
    )
    expect_equal(matrix(fit$est, ncol = 2L), unname(manual))
  }
  fit <- pwFit(weights = w, method.rsp = "p.weight", estimand = "att")
  expect_length(fit$data.rsp@weights, 0L)
  check(fit, pwData$w)
  fit <- pwFit(weights.rsp = w, method.rsp = "p.weight", estimand = "att")
  expect_equal(fit$data.rsp@weights, pwData$w)
  check(fit, NULL)
  fit <- pwFit(
    weights = w,
    weights.rsp = cnt,
    method.rsp = "p.weight",
    estimand = "att"
  )
  expect_equal(fit$data.rsp@weights, pwData$cnt)
  check(fit, pwData$w)

  ## tmle is handed the population weights as obsWeights
  handed <- NULL
  stub <- function(Y, A, W, Q, g1W, obsWeights = NULL, ...) {
    handed <<- obsWeights
    est <- list(psi = 0, var.psi = 1)
    list(estimates = list(ATE = est, ATT = est, ATC = est))
  }
  local_mocked_bindings(
    getTMLEFunction = function(...) stub,
    .package = "bartCause"
  )
  expect_warning(
    tfit <- pwFit(
      weights = w,
      weights.rsp = cnt,
      method.rsp = "tmle",
      estimand = "att"
    ),
    "leaves them out"
  )
  expect_equal(handed, pwData$w)
  expect_equal(tfit$data.rsp@weights, pwData$cnt)
  handed <- NULL
  pwFit(weights.rsp = cnt, method.rsp = "tmle", estimand = "att")
  expect_null(handed)
})

test_that("bcf takes weights.rsp and averages with the population weights", {
  fit <- suppressMessages(bartc(
    y,
    z,
    x1 + x2,
    data = pwData,
    weights = w,
    weights.rsp = cnt,
    method.rsp = "bcf",
    verbose = FALSE,
    seed = 7,
    n.samples = 10L,
    n.burn = 5L,
    n.trees = 5L,
    n.chains = 1L,
    n.threads = 1L
  ))
  expect_equal(fit$data.rsp@weights, pwData$cnt)
  expect_equal(fitted(fit, "cate"), mean(weightedCATE(fit, pwData$w)))
  fit <- suppressMessages(bartc(
    y,
    z,
    x1 + x2,
    data = pwData,
    weights.rsp = cnt,
    weights.type = "frequency",
    method.rsp = "bcf",
    verbose = FALSE,
    seed = 7,
    n.samples = 10L,
    n.burn = 5L,
    n.trees = 5L,
    n.chains = 1L,
    n.threads = 1L
  ))
  expect_identical(fit$fit.rsp$weights.type, "frequency")
})

## nothing is fit before a refusal: a fit that is reached stops the test
noFit <- function(code) {
  local_mocked_bindings(
    fitPropensity = function(...) stop("the treatment model was fit"),
    fitOutcome = function(...) stop("the response model was fit"),
    .package = "bartCause",
    .env = parent.frame()
  )
  code
}

test_that("an estimate that the weights and treatment leave no weight is refused before any fit, for every method", {
  noWeightOnTreated <- ifelse(pwData$z == 1, 0, pwData$w)
  noWeightOnControls <- ifelse(pwData$z == 1, pwData$w, 0)
  message <- "the population weights are 0 on every row the estimate averages over"
  methods <- c(
    "bart",
    "bcf",
    "p.weight",
    if (requireNamespace("tmle", quietly = TRUE)) "tmle"
  )
  for (method in methods) {
    local({
      noFit(NULL)
      expect_error(
        pwFit(
          weights = noWeightOnTreated,
          estimand = "att",
          method.rsp = method
        ),
        message,
        label = method
      )
      expect_error(
        pwFit(
          weights = noWeightOnControls,
          estimand = "atc",
          method.rsp = method
        ),
        message,
        label = method
      )
      expect_error(
        pwFit(
          weights = noWeightOnTreated,
          estimand = "att",
          method.rsp = method,
          method.trt = "glm"
        ),
        message,
        label = method
      )
    })
    ## the other estimand has weight, and tmle, which cannot target it, says so before any fit
    if (method == "tmle") {
      for (estimand in c("att", "atc")) {
        weights <- if (estimand == "atc") {
          noWeightOnTreated
        } else {
          noWeightOnControls
        }
        arm <- if (estimand == "atc") "treated" else "control"
        expect_error(
          pwFit(
            weights = weights,
            estimand = estimand,
            method.rsp = method,
            n.chains = 1L
          ),
          paste0(
            "method.rsp = \"tmle\" cannot target the ",
            estimand,
            " when the population weights are 0 on every ",
            arm,
            " row. Use method.rsp = \"bart\", which can"
          ),
          fixed = TRUE
        )
      }
      expect_is(
        pwFit(
          weights = noWeightOnTreated,
          estimand = "atc",
          method.rsp = "bart",
          n.chains = 1L
        ),
        "bartcFit"
      )
      expect_is(
        pwFit(
          weights = noWeightOnControls,
          estimand = "att",
          method.rsp = "bart",
          n.chains = 1L
        ),
        "bartcFit"
      )
    } else {
      expect_is(
        pwFit(
          weights = noWeightOnTreated,
          estimand = "atc",
          method.rsp = method,
          n.chains = 1L
        ),
        "bartcFit"
      )
    }
  }
  ## the rows modeled are those of the subset
  expect_error(
    pwFit(
      weights = noWeightOnTreated,
      estimand = "att",
      subset = x1 > -1,
      method.rsp = "bart"
    ),
    message
  )
  ## a treatment given as logical
  tdata <- pwData
  tdata$zl <- tdata$z == 1
  expect_error(
    bartc(
      y,
      zl,
      x1 + x2,
      data = tdata,
      weights = noWeightOnTreated,
      estimand = "att",
      verbose = FALSE
    ),
    message
  )
})

test_that("a common support rule that leaves no weight refuses at the end of the fit, before returning", {
  message <- "the population weights are 0 on every row the estimate averages over"
  for (method in c("bart", "bcf", "p.weight")) {
    cut <- cutRemoving(
      pwFit(estimand = "att", method.rsp = method),
      pwData$z == 1
    )
    base <- pwFit(
      estimand = "att",
      commonSup.rule = "sd",
      commonSup.cut = cut,
      method.rsp = method
    )
    cutTreated <- pwData$z == 1 & !base$commonSup.sub
    expect_true(any(cutTreated), label = method)
    onlyCut <- ifelse(cutTreated | pwData$z == 0, 1, 0)
    expect_error(
      pwFit(
        weights = onlyCut,
        estimand = "att",
        commonSup.rule = "sd",
        commonSup.cut = cut,
        method.rsp = method
      ),
      message,
      label = method
    )
  }
  ## a group of no weight is NA, the others and the total reported
  grp <- factor(rep(c("a", "b", "c"), c(20L, 40L, 60L)))
  gdata <- cbind(pwData, grp = grp)
  gdata$w0 <- ifelse(grp == "a", 0, gdata$w)
  fit <- pwFit(
    weights = w0,
    data = gdata,
    group.by = grp,
    group.effects = TRUE,
    use.ranef = FALSE
  )
  expect_true(is.na(summary(fit)$estimates["a", "estimate"]))
  ## every group at 0 is refused
  expect_error(
    pwFit(
      weights = 0 * w,
      data = gdata,
      group.by = grp,
      group.effects = TRUE,
      use.ranef = FALSE
    ),
    "'weights' must be positive for at least one of the rows modeled"
  )
})

test_that("a grouped summary gives each group its own n, effective sample size and share of weight cut", {
  grp <- factor(rep(c("a", "b", "c"), c(20L, 40L, 60L)))
  gdata <- cbind(pwData, grp = grp)
  kish <- function(v) sum(v)^2 / sum(v^2)
  fit <- pwFit(
    weights = w,
    data = gdata,
    group.by = grp,
    group.effects = TRUE,
    use.ranef = FALSE
  )
  est <- summary(fit)$estimates
  for (level in levels(grp)) {
    expect_equal(
      est[level, "n.eff"],
      kish(gdata$w[grp == level]),
      label = level
    )
  }
  expect_equal(est["total", "n.eff"], kish(gdata$w))
  expect_equal(summary(fit)$n.eff, est["total", "n.eff"])
  expect_equal(est$n, c(20, 40, 60, 120))
  out <- capture.output(print(summary(fit)))
  expect_true(any(grepl("n.eff", out)))
  expect_false(any(grepl("Effective sample size", out)))
  ## an unweighted fit has no column
  expect_null(
    summary(pwFit(
      data = gdata,
      group.by = grp,
      group.effects = TRUE,
      use.ranef = FALSE
    ))$estimates$n.eff
  )
  ## a group of no weight is NA
  gdata$w0 <- ifelse(grp == "a", 0, gdata$w)
  fit <- pwFit(
    weights = w0,
    data = gdata,
    group.by = grp,
    group.effects = TRUE,
    use.ranef = FALSE
  )
  expect_true(is.na(summary(fit)$estimates["a", "n.eff"]))
  expect_equal(summary(fit)$estimates["b", "n.eff"], kish(gdata$w[grp == "b"]))

  ## under a common support rule: n counts the rows averaged and is never negative, and the table of rows
  ## cut carries each group's share of its weight cut
  for (estimand in c("ate", "att", "atc")) {
    rows <- switch(
      estimand,
      ate = rep(TRUE, nrow(gdata)),
      att = gdata$z == 1,
      atc = gdata$z == 0
    )
    uncut <- pwFit(
      data = gdata,
      estimand = estimand,
      group.by = grp,
      group.effects = TRUE,
      use.ranef = FALSE
    )
    cut <- cutRemoving(uncut, rows, 0.25)
    fit <- pwFit(
      weights = w,
      data = gdata,
      estimand = estimand,
      group.by = grp,
      group.effects = TRUE,
      use.ranef = FALSE,
      commonSup.rule = "sd",
      commonSup.cut = cut
    )
    expect_warning(s <- summary(fit), NA, label = estimand)
    kept <- rows & fit$commonSup.sub
    expect_true(any(rows & !fit$commonSup.sub), label = estimand)
    for (level in levels(grp)) {
      expect_equal(
        s$estimates[level, "n"],
        sum(kept & grp == level),
        label = paste(estimand, level)
      )
      expect_equal(
        s$estimates[level, "n.eff"],
        kish(gdata$w[kept & grp == level]),
        label = paste(estimand, level)
      )
      expect_equal(
        s$n.cut[level, "weight.cut"],
        sum(gdata$w[rows & !fit$commonSup.sub & grp == level]) /
          sum(gdata$w[rows & grp == level]),
        label = paste(estimand, level)
      )
    }
    expect_equal(s$estimates["total", "n"], sum(kept))
    expect_equal(s$estimates["total", "n.eff"], kish(gdata$w[kept]))
    expect_equal(s$n.eff, kish(gdata$w[kept]))
    expect_true(all(s$estimates$n >= 0))
    expect_equal(
      s$weight.cut,
      sum(gdata$w[rows & !fit$commonSup.sub]) / sum(gdata$w[rows])
    )
    expect_output(print(s), "Estimates fit from")
  }
  ## unweighted: n also counts the rows averaged
  uncut <- pwFit(
    data = gdata,
    estimand = "att",
    group.by = grp,
    group.effects = TRUE,
    use.ranef = FALSE
  )
  fit <- pwFit(
    data = gdata,
    estimand = "att",
    group.by = grp,
    group.effects = TRUE,
    use.ranef = FALSE,
    commonSup.rule = "sd",
    commonSup.cut = cutRemoving(uncut, gdata$z == 1, 0.25)
  )
  expect_true(any(gdata$z == 1 & !fit$commonSup.sub))
  expect_warning(s <- summary(fit), NA)
  expect_equal(
    unname(s$estimates$n),
    c(
      unname(tapply(gdata$z == 1 & fit$commonSup.sub, grp, sum)),
      sum(gdata$z == 1 & fit$commonSup.sub)
    )
  )
})

test_that("a weights.rsp of 0 on a row in the averages is refused before any fit when the family says gaussian", {
  out <- rep(c(0, 1, 1), length.out = n)
  message <- "have weights.rsp 0 but a positive population weight"
  local({
    noFit(NULL)
    expect_error(pwFit(weights.rsp = out, family = "gaussian"), message)
    expect_error(pwFit(weights.rsp = out, family = gaussian()), message)
    expect_error(
      pwFit(weights.rsp = out, family = gaussian(sigma = 1)),
      message
    )
    expect_error(pwFit(weights.rsp = out, family = stats::gaussian()), message)
    fam <- gaussian()
    expect_error(pwFit(weights.rsp = out, family = fam), message)
    expect_error(
      pwFit(weights.rsp = out, args.rsp = list(family = "gaussian")),
      message
    )
    expect_error(pwFit(weights.rsp = out), message)
  })
  ## a family not plainly gaussian keeps the after-fit check, and a binary one is allowed
  binary <- pwData
  binary$y <- as.numeric(binary$y > 1)
  expect_is(
    pwFit(weights.rsp = out, data = binary, family = "probit"),
    "bartcFit"
  )
  spelled <- function() gaussian()
  expect_error(pwFit(weights.rsp = out, family = spelled()), message)
  ## a population weight of 0 on the row is fine
  expect_is(
    pwFit(weights = w * out, weights.rsp = out, family = "gaussian"),
    "bartcFit"
  )
  expect_error(
    pwFit(weights.rsp = out),
    "an NA response and a population weight of 0"
  )
})

test_that("a logical or two-level factor response is read as binary by the weights.rsp checks", {
  out <- rep(c(0, 1, 1), length.out = n)
  half <- ifelse(seq_len(n) == 7L, 0.5, 1)
  for (kind in c("logical", "factor")) {
    bdata <- pwData
    bdata$y <- if (kind == "logical") {
      pwData$y > 1
    } else {
      factor(ifelse(pwData$y > 1, "hi", "lo"))
    }
    ## 0 and 1 weights.rsp are allowed, a fit that probit takes
    expect_is(pwFit(weights.rsp = out, data = bdata), "bartcFit")
    ## a weight between is refused as a 0/1 response's, before any fit
    local({
      noFit(NULL)
      expect_error(
        pwFit(weights.rsp = half, data = bdata),
        "a 0/1 response is fit as a binary model",
        label = kind
      )
    })
  }
  ## a response of two levels written as an expression
  expect_error(
    bartc(
      y > 1,
      z,
      x1 + x2,
      data = pwData,
      weights.rsp = half,
      verbose = FALSE
    ),
    "a 0/1 response is fit as a binary model"
  )
  expect_error(
    bartc(
      y > 1,
      z,
      x1 + x2,
      data = pwData,
      weights.rsp = half,
      verbose = FALSE
    ),
    "family = \"logistic\""
  )
})

test_that("weights given to a BART propensity model through args.trt are named as unweighted for the probit", {
  msgs <- character()
  fit <- withCallingHandlers(
    bartc(
      y,
      z,
      x1 + x2,
      data = pwData,
      args.trt = list(weights = w),
      verbose = FALSE,
      seed = 7,
      n.samples = 10L,
      n.burn = 5L,
      n.trees = 5L,
      n.chains = 1L,
      n.threads = 1L
    ),
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  expect_is(fit, "bartcFit")
  expect_true(any(grepl("probit has no weighted form", msgs)))
  expect_false(any(grepl("treatment-effect estimators", msgs)))
})

test_that("an args.rsp weights of NULL gives nothing, and any other is refused", {
  fit <- pwFit(weights.rsp = w, args.rsp = list(weights = NULL))
  expect_equal(fit$data.rsp@weights, pwData$w)
  expect_equal(fit$weights.rsp, pwData$w)
  fit <- pwFit(weights = w, args.rsp = list(weights = NULL))
  expect_length(fit$data.rsp@weights, 0L)
  noWeights <- list(weights = NULL)
  fit <- pwFit(weights.rsp = w, args.rsp = noWeights)
  expect_equal(fit$data.rsp@weights, pwData$w)
  expect_error(
    pwFit(weights = w, args.rsp = list(weights = w)),
    "args.rsp gives 'weights'"
  )
})

test_that("a grouped weighted fit with no total row prints the whole-sample effective size", {
  grp <- factor(rep(c("a", "b", "c"), c(20L, 40L, 60L)))
  gdata <- cbind(pwData, grp = grp)
  fit <- pwFit(
    weights = w,
    data = gdata,
    method.rsp = "p.weight",
    group.by = grp,
    group.effects = TRUE,
    use.ranef = FALSE,
    n.chains = 1L
  )
  s <- summary(fit)
  expect_false("total" %in% rownames(s$estimates))
  expect_output(
    print(s),
    "Effective sample size of the population weights over the rows averaged"
  )
  fit <- pwFit(
    weights = w,
    data = gdata,
    group.by = grp,
    group.effects = TRUE,
    use.ranef = FALSE
  )
  expect_true("total" %in% rownames(summary(fit)$estimates))
  expect_failure(expect_output(print(summary(fit)), "Effective sample size"))
})

test_that("a name whose value is stats::gaussian says gaussian, as glm reads it", {
  out <- rep(c(0, 1, 1), length.out = n)
  message <- "have weights.rsp 0 but a positive population weight"
  local({
    noFit(NULL)
    expect_error(pwFit(weights.rsp = out, family = gaussian), message)
    expect_error(
      pwFit(weights.rsp = out, args.rsp = list(family = gaussian)),
      message
    )
    fn <- gaussian
    expect_error(pwFit(weights.rsp = out, family = fn), message)
  })
  ## a function that is not stats::gaussian is not read, and the fit decides
  gaussian <- function(...) stats::gaussian(...)
  expect_error(pwFit(weights.rsp = out, family = gaussian), message)
  expect_false(bartCause:::familyIsPlainlyGaussian(
    quote(gaussian),
    environment()
  ))
})

test_that("a two-value character response is refused, a factor or logical one is read as binary by the weights.rsp checks", {
  out <- rep(c(0, 1, 1), length.out = n)
  half <- ifelse(seq_len(n) == 7L, 0.5, 1)
  bdata <- pwData
  bdata$y <- ifelse(pwData$y > 1, "yes", "no")
  ## the refusal comes before the weights are read, whatever they are
  for (weights in list(NULL, out, half)) {
    expect_error(
      if (is.null(weights)) {
        pwFit(data = bdata)
      } else {
        pwFit(weights.rsp = weights, data = bdata)
      },
      paste0(
        "the response must be binary, and a character response does not say which value is the success: ",
        "write factor(y, levels = c(\"yes\", \"no\")) if \"no\" is the success, ",
        "or factor(y, levels = c(\"no\", \"yes\")) if \"yes\" is, or 0/1"
      ),
      fixed = TRUE
    )
  }
  ## a factor or a logical of the same values is binary
  fdata <- bdata
  fdata$y <- factor(bdata$y, levels = c("no", "yes"))
  ldata <- bdata
  ldata$y <- bdata$y == "yes"
  for (kind in list(fdata, ldata)) {
    expect_is(pwFit(weights.rsp = out, data = kind), "bartcFit")
    local({
      noFit(NULL)
      expect_error(
        pwFit(weights.rsp = half, data = kind),
        "a 0/1 response is fit as a binary model"
      )
    })
  }
  ## three values are not binary: they are categories, refused before the
  ## weights are read
  bdata$y[1:2] <- c("maybe", "maybe")
  expect_error(
    pwFit(weights.rsp = out, data = bdata),
    "bartc cannot fit a response of 3 categories"
  )
})

test_that("a two-level factor or logical treatment is binary on every route, a character one is refused", {
  tdata <- pwData
  tdata$zf <- factor(
    ifelse(tdata$z == 1, "treat", "ctl"),
    levels = c("ctl", "treat")
  )
  tdata$zc <- as.character(tdata$zf)
  tdata$zl <- tdata$z == 1
  small <- list(
    verbose = FALSE,
    seed = 7,
    n.samples = 20L,
    n.burn = 10L,
    n.trees = 10L,
    n.chains = 1L,
    n.threads = 1L
  )
  fitWith <- function(treatment, ...) {
    suppressMessages(eval(as.call(c(
      list(
        quote(bartCause::bartc),
        quote(y),
        treatment,
        quote(x1 + x2),
        data = quote(tdata)
      ),
      small,
      list(...)
    ))))
  }
  wrapper <- function(...) {
    bartc(
      y,
      zf,
      x1 + x2,
      data = tdata,
      verbose = FALSE,
      seed = 7,
      n.samples = 20L,
      n.burn = 10L,
      n.trees = 10L,
      n.chains = 1L,
      n.threads = 1L,
      ...
    )
  }
  for (method in c("bart", "glm", "none")) {
    for (kind in c("zf", "zl")) {
      fit <- fitWith(as.name(kind), method.trt = method)
      expect_is(fit, "bartcFit")
      expect_equal(
        unname(as.vector(fit$trt)),
        tdata$z,
        label = paste(kind, method)
      )
    }
    expect_is(wrapper(method.trt = method), "bartcFit")
    ## a character treatment is refused, with the factor() call written from its values
    expect_error(
      fitWith(quote(zc), method.trt = method),
      paste0(
        "does not say which value is treated: write factor(zc, levels = c(\"treat\", \"ctl\")) ",
        "if \"ctl\" is the treated one, or factor(zc, levels = c(\"ctl\", \"treat\")) if \"treat\" is, or 0/1"
      ),
      fixed = TRUE,
      label = method
    )
  }
  ## the literal-vector route
  expect_is(
    suppressMessages(bartc(
      tdata$y,
      tdata$zf,
      tdata[, c("x1", "x2")],
      verbose = FALSE,
      seed = 7,
      n.samples = 20L,
      n.burn = 10L,
      n.trees = 10L,
      n.chains = 1L,
      n.threads = 1L
    )),
    "bartcFit"
  )
  expect_error(
    bartc(
      tdata$y,
      tdata$zc,
      tdata[, c("x1", "x2")],
      method.trt = "glm",
      verbose = FALSE,
      seed = 7,
      n.samples = 20L,
      n.burn = 10L,
      n.trees = 10L,
      n.chains = 1L,
      n.threads = 1L
    ),
    "write factor(tdata$zc, levels = c(",
    fixed = TRUE
  )
  ## three values are refused on each route, through a wrapper as direct
  tdata$z3 <- factor(rep(c("a", "b", "c"), length.out = n))
  for (method in c("bart", "glm")) {
    expect_error(
      fitWith(quote(z3), method.trt = method),
      "treatment must be binary",
      label = method
    )
  }
  expect_error(
    suppressMessages(bartc(
      y,
      z3,
      x1 + x2,
      data = tdata,
      verbose = FALSE,
      n.chains = 1L,
      n.threads = 1L
    )),
    "treatment must be binary"
  )
  ## the weights check before any fit reads them as it reads 0/1
  noWeightOnTreated <- ifelse(pwData$z == 1, 0, pwData$w)
  message <- "the population weights are 0 on every row the estimate averages over"
  local({
    noFit(NULL)
    expect_error(
      fitWith(quote(zf), weights = noWeightOnTreated, estimand = "att"),
      message
    )
  })
})

test_that("a treatment that is not binary, or has a missing value, is refused on every route and call", {
  tdata <- pwData
  tdata$z12 <- tdata$z + 1
  tdata$z3 <- rep(0:2, length.out = n)
  tdata$zna <- tdata$z
  tdata$zna[5L] <- NA
  tdata$zfna <- factor(ifelse(tdata$z == 1, "treat", "ctl"))
  tdata$zfna[5L] <- NA
  tdata$zc <- ifelse(tdata$z == 1, "treat", "ctl")
  small <- list(
    verbose = FALSE,
    seed = 7,
    n.samples = 20L,
    n.burn = 10L,
    n.trees = 10L,
    n.chains = 1L,
    n.threads = 1L
  )
  fitWith <- function(treatment, ...) {
    suppressMessages(eval(as.call(c(
      list(
        quote(bartCause::bartc),
        quote(y),
        treatment,
        quote(x1 + x2),
        data = quote(tdata)
      ),
      small,
      list(...)
    ))))
  }
  wrapper <- function(treatment, ...) fitWith(treatment, ...)
  for (kind in c("z12", "z3", "zna", "zfna")) {
    for (method in c("bart", "glm", "none")) {
      expect_error(
        fitWith(as.name(kind), method.trt = method),
        "treatment must be binary",
        label = paste(kind, method)
      )
      expect_error(
        wrapper(as.name(kind), method.trt = method),
        "treatment must be binary",
        label = paste(kind, method)
      )
    }
  }
  expect_error(
    bartc(y, z12, x1 + x2, data = tdata, method.trt = "none", verbose = FALSE),
    "treatment must be binary"
  )
  wrap <- function(...) {
    bartc(
      y,
      z12,
      x1 + x2,
      data = tdata,
      method.trt = "none",
      verbose = FALSE,
      ...
    )
  }
  expect_error(wrap(n.chains = 1L), "treatment must be binary")
  ## a character treatment is refused whether it is a column or an expression
  for (method in c("bart", "glm", "none")) {
    expect_error(
      fitWith(quote(paste0(zc)), method.trt = method),
      "does not say which value is treated",
      label = method
    )
    expect_error(
      wrapper(quote(zc), method.trt = method),
      "does not say which value is treated",
      label = method
    )
  }
  ## each call is code that parses, and names the arm it makes treated; a value
  ## holding a quote and one holding a backslash are written as such
  tdata$zq <- ifelse(tdata$z == 1, "the \"drug\"", "no\\drug")
  for (method in c("bart", "glm", "none")) {
    message <- tryCatch(
      fitWith(quote(zq), method.trt = method),
      error = conditionMessage
    )
    calls <- regmatches(
      message,
      gregexpr(
        "factor\\(zq, levels = c\\(.*?\\)\\)(?= if)",
        message,
        perl = TRUE
      )
    )[[1L]]
    expect_length(calls, 2L)
    levelsOf <- lapply(calls, function(call) {
      eval(parse(text = call)[[1L]][["levels"]])
    })
    expect_identical(levelsOf[[1L]], c("the \"drug\"", "no\\drug"))
    expect_identical(levelsOf[[2L]], c("no\\drug", "the \"drug\""))
    ## the first call treats the first value sorted, the second the last
    expect_match(
      message,
      "if \"no\\\\drug\" is the treated one",
      fixed = TRUE,
      label = method
    )
    expect_match(
      message,
      ") if \"the \\\"drug\\\"\" is, or 0/1",
      fixed = TRUE,
      label = method
    )
  }
  ## one that a function forwards is written as the caller has it
  noData <- function(...) bartc(..., method.trt = "none", verbose = FALSE)
  message <- tryCatch(
    noData(tdata$y, tdata$zc, tdata[, c("x1", "x2")]),
    error = conditionMessage
  )
  expect_match(
    message,
    "write factor(tdata$zc, levels = c(\"treat\", \"ctl\"))",
    fixed = TRUE
  )
  expect_false(grepl("..", message, fixed = TRUE))
  ## three character values name no pair
  tdata$zc3 <- rep(c("a", "b", "c"), length.out = n)
  expect_error(
    fitWith(quote(zc3), method.trt = "none"),
    "a character treatment has 3 values"
  )
})

test_that("the treatment check reads the rows subset keeps, on every route including given scores", {
  tdata <- pwData
  tdata$zna <- tdata$z
  tdata$zna[5L] <- NA
  tdata$z3 <- rep(0:2, length.out = n)
  tdata$z12 <- tdata$z + 1
  small <- list(
    verbose = FALSE,
    seed = 7,
    n.samples = 20L,
    n.burn = 10L,
    n.trees = 10L,
    n.chains = 1L,
    n.threads = 1L
  )
  fitWith <- function(treatment, ...) {
    suppressMessages(eval(as.call(c(
      list(
        quote(bartCause::bartc),
        quote(y),
        treatment,
        quote(x1 + x2),
        data = quote(tdata)
      ),
      small,
      list(...)
    ))))
  }
  for (method in c("bart", "glm", "none")) {
    fit <- fitWith(quote(zna), subset = quote(!is.na(zna)), method.trt = method)
    expect_is(fit, "bartcFit")
    expect_equal(length(fit$trt), n - 1L, label = method)
    ## rows with a third value, left out, do not refuse
    expect_is(
      fitWith(quote(z3), subset = quote(z3 < 2), method.trt = method),
      "bartcFit"
    )
    expect_error(
      fitWith(quote(zna), method.trt = method),
      "leave such rows out with subset",
      label = method
    )
    expect_error(
      fitWith(quote(z3), subset = quote(z3 < 3), method.trt = method),
      "treatment must be binary",
      label = method
    )
  }
  ## given propensity scores: the treatment is read as on the other routes
  given <- rep(0.5, n)
  expect_error(
    fitWith(quote(z12), method.trt = given),
    "treatment must be binary"
  )
  expect_error(
    fitWith(quote(zna), method.trt = given),
    "leave such rows out with subset"
  )
  expect_is(
    fitWith(quote(zna), subset = quote(!is.na(zna)), method.trt = given[-5L]),
    "bartcFit"
  )
  expect_error(
    fitWith(quote(z12), subset = quote(z12 < 3), method.trt = given),
    "treatment must be binary"
  )
})

test_that("a function that forwards its dots to bartc keeps the call's data", {
  tdata <- pwData
  tdata$zf <- factor(
    ifelse(tdata$z == 1, "treat", "ctl"),
    levels = c("ctl", "treat")
  )
  small <- list(
    verbose = FALSE,
    seed = 7,
    n.samples = 20L,
    n.burn = 10L,
    n.trees = 10L,
    n.chains = 1L,
    n.threads = 1L
  )
  forward <- function(...) bartc(...)
  forwardTwice <- function(...) forward(...)
  for (method in c("bart", "glm", "none")) {
    for (kind in c("z", "zf")) {
      args <- c(
        list(
          quote(y),
          as.name(kind),
          quote(x1 + x2),
          data = quote(tdata),
          method.trt = method
        ),
        small
      )
      direct <- suppressMessages(do.call(bartc, args))
      for (wrapper in list(forward, forwardTwice)) {
        fit <- suppressMessages(do.call(wrapper, args))
        expect_is(fit, "bartcFit")
        expect_equal(fit$trt, direct$trt, label = paste(kind, method))
        expect_equal(fit$est, direct$est, label = paste(kind, method))
      }
    }
  }
})

test_that("a function that forwards its dots without data reads the variables of the frame that wrote them", {
  small <- list(
    verbose = FALSE,
    seed = 7,
    n.samples = 20L,
    n.burn = 10L,
    n.trees = 10L,
    n.chains = 1L,
    n.threads = 1L
  )
  forward <- function(...) bartc(...)
  ## variables of the same names, in the forwarding function's enclosure, that must not be read
  yy <- rev(pwData$y)
  zz <- 1 - pwData$z
  xx <- cbind(rev(pwData$x1), rev(pwData$x2))
  caller <- function(wrapper, method) {
    yy <- pwData$y
    zz <- pwData$z
    xx <- cbind(pwData$x1, pwData$x2)
    do.call(
      wrapper,
      c(list(quote(yy), quote(zz), quote(xx), method.trt = method), small)
    )
  }
  directCaller <- function(method) {
    yy <- pwData$y
    zz <- pwData$z
    xx <- cbind(pwData$x1, pwData$x2)
    do.call(
      bartc,
      c(list(quote(yy), quote(zz), quote(xx), method.trt = method), small)
    )
  }
  for (method in c("bart", "glm", "none")) {
    direct <- suppressMessages(directCaller(method))
    fit <- suppressMessages(caller(forward, method))
    expect_is(fit, "bartcFit")
    expect_equal(fit$est, direct$est, label = method)
    expect_equal(fit$trt, direct$trt, label = method)
  }
})

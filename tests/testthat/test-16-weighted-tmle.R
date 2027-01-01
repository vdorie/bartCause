## tmle::tmle is replaced by a stub that returns the weighted mean of Y as the estimate and
## the weighted mean of A as the standard error, with the obsWeights it was handed. Its answer
## then identifies which rows and which weights reached the tmle call, without the tmle package.
## A response that Delta says is missing counts as its probability of being recorded.
stubTMLE <- function(
  Y,
  A,
  W,
  Q,
  g1W,
  obsWeights = NULL,
  Delta = NULL,
  pDelta1 = NULL,
  ...
) {
  w <- if (is.null(obsWeights)) rep(1, length(Y)) else obsWeights
  if (length(w) != length(Y)) {
    stop("obsWeights of length ", length(w), " for ", length(Y), " rows")
  }
  if (!is.null(Delta)) {
    if (!identical(Delta == 0, is.na(Y))) {
      stop("Delta is not of the responses")
    }
    Y[Delta == 0] <- pDelta1[cbind(seq_along(Y), A + 1)][Delta == 0]
  }
  est <- list(psi = sum(w * Y) / sum(w), var.psi = (sum(w * A) / sum(w))^2)
  list(estimates = list(ATE = est, ATT = est, ATC = est))
}
environment(stubTMLE) <- baseenv()
## the same with no obsWeights argument, as tmle before 2.0.0
stubTMLE1 <- function(Y, A, W, Q, g1W, g.SL.library) stubTMLE(Y, A, W, Q, g1W)
environment(stubTMLE1) <- list2env(
  list(stubTMLE = stubTMLE),
  parent = baseenv()
)

source(system.file("common", "groupedData.R", package = "bartCause"))
wdata <- data.frame(
  y = as.vector(testData$y),
  z = testData$z,
  x1 = testData$x[, 1],
  x2 = testData$x[, 2],
  x3 = testData$x[, 3],
  grp = factor(testData$g)
)
n <- nrow(wdata)
set.seed(101)
wdata$w <- runif(n, 0.5, 1.5)
keep <- rep(c(TRUE, TRUE, FALSE), length.out = n)

fitStub <- function(
  stub,
  data = wdata,
  estimand = "att",
  weighted = TRUE,
  post = TRUE,
  n.threads = 1L,
  cs = "none",
  grouped = FALSE,
  subset = NULL,
  seed = NULL,
  quiet = TRUE,
  extra = list()
) {
  args <- list(
    quote(y),
    quote(z),
    quote(x1 + x2 + x3),
    data = quote(data),
    method.trt = "bart",
    method.rsp = "tmle",
    estimand = estimand,
    commonSup.rule = cs,
    verbose = FALSE,
    n.burn = 3L,
    n.samples = 4L,
    n.trees = 7L,
    n.chains = 2L,
    n.threads = n.threads,
    posteriorOfTMLE = post
  )
  if (weighted) {
    args$weights <- quote(w)
  }
  if (cs == "sd") {
    args$commonSup.cut <- -0.5
  }
  if (grouped) {
    args <- c(
      args,
      list(group.by = quote(grp), group.effects = TRUE, use.ranef = FALSE)
    )
  }
  if (!is.null(subset)) {
    args$subset <- quote(subset)
  }
  local_mocked_bindings(
    getTMLEFunction = function(...) stub,
    .package = "bartCause",
    .env = parent.frame()
  )
  if (is.null(seed)) {
    set.seed(8)
  } else {
    args$seed <- seed
  }
  args <- c(args, extra)
  if (!quiet) {
    return(suppressMessages(do.call(bartc, args)))
  }
  suppressMessages(suppressWarnings(do.call(bartc, args)))
}

## what the stub should have returned for a set of rows of the data, over every draw
expectRows <- function(est, rows, data = wdata, weighted = TRUE, label = NULL) {
  w <- if (weighted) data$w[rows] else rep(1, length(rows))
  want <- c(weighted.mean(data$y[rows], w), weighted.mean(data$z[rows], w))
  got <- if (is.null(dim(est))) {
    rbind(est[c("est", "se")])
  } else if (length(dim(est)) == 3L) {
    cbind(as.vector(est[,, "est"]), as.vector(est[,, "se"]))
  } else {
    est[, c("est", "se"), drop = FALSE]
  }
  expect_true(all(abs(sweep(got, 2L, want)) < 1e-10), label = label)
}
## 'data' with what stubTMLE takes for a missing response, the average over the draws
filled <- function(fit, data) {
  p <- lapply(fit$p.recorded, function(p) {
    if (is.null(dim(p))) p else apply(p, length(dim(p)), mean)
  })
  isMissing <- is.na(data$y)
  data$y[isMissing] <- ifelse(data$z == 1, p$trt, p$ctl)[isMissing]
  data
}
## the rows a fit's estimate covers: the kept rows that common support leaves in
rowsOf <- function(fit, base, group = NULL, data = wdata) {
  rows <- base[fit$commonSup.sub]
  if (!is.null(group)) {
    rows <- rows[data$grp[rows] == group]
  }
  rows
}

test_that("weights reach tmle for the rows of each response fit", {
  all <- seq_len(n)
  for (estimand in c("att", "ate")) {
    for (post in c(TRUE, FALSE)) {
      fit <- fitStub(stubTMLE, estimand = estimand, post = post)
      expectRows(fit$est, all, label = paste("pooled", estimand, post))
    }
  }

  ## common support drops rows
  for (post in c(TRUE, FALSE)) {
    fit <- fitStub(stubTMLE, post = post, cs = "sd")
    expect_true(any(!fit$commonSup.sub))
    expectRows(fit$est, rowsOf(fit, all), label = paste("support", post))
    ## refit() hands tmle the same weights
    rf <- suppressWarnings(refit(
      fit,
      commonSup.rule = "sd",
      commonSup.cut = -0.5,
      n.threads = 1L
    ))
    expectRows(rf$est, rowsOf(rf, all), label = paste("refit", post))
    expectRows(
      suppressWarnings(refit(fit, commonSup.rule = "none", n.threads = 1L))$est,
      all,
      label = paste("refit none", post)
    )
  }

  ## group effects
  for (post in c(TRUE, FALSE)) {
    fit <- fitStub(stubTMLE, post = post, grouped = TRUE)
    for (g in levels(wdata$grp)) {
      expectRows(
        fit$est[[g]],
        rowsOf(fit, all, g),
        label = paste("group", g, post)
      )
    }
  }
})

test_that("weights reach tmle for the rows of subset", {
  base <- which(keep)
  for (post in c(TRUE, FALSE)) {
    fit <- fitStub(stubTMLE, post = post, subset = keep)
    expectRows(fit$est, base, label = paste("subset", post))
  }
  fit <- fitStub(stubTMLE, grouped = TRUE, subset = keep)
  for (g in levels(wdata$grp)) {
    expectRows(
      fit$est[[g]],
      rowsOf(fit, base, g),
      label = paste("subset group", g)
    )
  }
})

test_that("tmle is handed the rows with a missing response, and the chance of a recorded one", {
  mdata <- wdata
  mdata$y[c(3L, 17L, 40L, 77L)] <- NA
  all <- seq_len(n)
  fitMissing <- function(...) fitStub(stubTMLE, data = mdata, ...)
  fit <- fitMissing(post = FALSE)
  expectRows(fit$est, all, data = filled(fit, mdata), label = "missing")
  fit <- fitMissing(post = FALSE, grouped = TRUE)
  for (g in levels(wdata$grp)) {
    expectRows(
      fit$est[[g]],
      rowsOf(fit, all, g, data = mdata),
      data = filled(fit, mdata),
      label = paste("missing group", g)
    )
  }
  ## and each draw with its own; the estimates are linear in them
  fit <- fitMissing()
  expect_equal(dim(fit$p.recorded$trt), dim(fit$samples.p.score))
  data <- filled(fit, mdata)
  expect_equal(mean(fit$est[,, "est"]), weighted.mean(data$y, data$w))
})

test_that("tmle workers are handed the weights", {
  skip_on_cran()
  fit <- fitStub(stubTMLE, n.threads = 2L)
  expectRows(fit$est, seq_len(n), label = "threads")
  fit <- fitStub(stubTMLE, n.threads = 2L, grouped = TRUE)
  for (g in levels(wdata$grp)) {
    expectRows(
      fit$est[[g]],
      rowsOf(fit, seq_len(n), g),
      label = paste("threads group", g)
    )
  }
})

## 'expr' without the warning that tmle leaves weights out, for tests of other things
withoutWeightsWarning <- function(expr) {
  withCallingHandlers(expr, warning = function(w) {
    if (grepl("leaves them out", conditionMessage(w), fixed = TRUE)) {
      invokeRestart("muffleWarning")
    }
  })
}

test_that("refit gives the estimates of the fit where tmle draws random numbers", {
  ## tmle::tmle can fit the treatment mechanism again by cross-validation
  drawingTMLE <- function(Y, ...) {
    est <- list(psi = stats::rnorm(1L), var.psi = 1)
    list(estimates = list(ATE = est, ATT = est, ATC = est))
  }
  environment(drawingTMLE) <- baseenv()
  threads <- c(1L, if (identical(Sys.getenv("NOT_CRAN"), "true")) 2L)
  ofOne <- list()
  for (n.threads in threads) {
    for (post in c(TRUE, FALSE)) {
      ## R warns where a worker is sent the frames of the callers too
      expect_no_warning(withoutWeightsWarning(
        fit <- fitStub(
          drawingTMLE,
          n.threads = n.threads,
          post = post,
          quiet = FALSE
        )
      ))
      label <- paste(n.threads, post)
      ## the numbers do not depend on the threads, nor does what is drawn next
      if (n.threads == 1L) {
        ofOne[[label]] <- fit
      } else {
        one <- ofOne[[paste(1L, post)]]
        expect_identical(fit$est, one$est, label = label)
        expect_identical(fit$seed, one$seed, label = label)
      }
      set.seed(1)
      session <- .GlobalEnv$.Random.seed
      expect_identical(
        withoutWeightsWarning(refit(fit, n.threads = 1L))$est,
        fit$est,
        label = label
      )
      expect_identical(.GlobalEnv$.Random.seed, session, label = label)
      ## one saved without where its estimates started does not follow the session
      fit$seed.est <- NULL
      first <- withoutWeightsWarning(refit(fit, n.threads = 1L))$est
      set.seed(2)
      expect_identical(
        withoutWeightsWarning(refit(fit, n.threads = 1L))$est,
        first,
        label = label
      )
    }
  }
})

test_that("a session with no seed yet keeps its kind of generator", {
  restoreSession <- seedRestorer()
  on.exit(restoreSession())
  threads <- c(1L, if (identical(Sys.getenv("NOT_CRAN"), "true")) 2L)
  for (kind in c("Mersenne-Twister", "Wichmann-Hill")) {
    for (n.threads in threads) {
      label <- paste(kind, n.threads)
      startWithoutSeed <- function() {
        RNGkind(kind)
        rm(".Random.seed", envir = globalenv())
      }
      expectAsAtStart <- function(what) {
        expect_false(
          exists(".Random.seed", globalenv(), inherits = FALSE),
          label = paste(label, what)
        )
        expect_identical(RNGkind()[1L], kind, label = paste(label, what))
      }
      startWithoutSeed()
      fit <- fitStub(stubTMLE, n.threads = n.threads, seed = 8L)
      expectAsAtStart("fit")
      expect_identical(
        withoutWeightsWarning(refit(fit, n.threads = 1L))$est,
        fit$est,
        label = label
      )
      expectAsAtStart("refit")
    }
    withSeedKept({
      RNGkind("L'Ecuyer-CMRG")
      runif(1L)
    })
    expectAsAtStart("other kind")
  }
})

test_that("tmle is called without obsWeights when there are no weights", {
  all <- seq_len(n)
  for (post in c(TRUE, FALSE)) {
    fit <- fitStub(stubTMLE1, weighted = FALSE, post = post)
    expectRows(fit$est, all, weighted = FALSE, label = paste("pooled", post))
    fit <- fitStub(stubTMLE1, weighted = FALSE, post = post, grouped = TRUE)
    for (g in levels(wdata$grp)) {
      expectRows(
        fit$est[[g]],
        rowsOf(fit, all, g),
        weighted = FALSE,
        label = paste("group", g, post)
      )
    }
  }
})

test_that("weighted tmle stops before any model is fit when the tmle package is too old", {
  getTMLEFunction <- bartCause:::getTMLEFunction
  local_mocked_bindings(
    getTMLEFunction = function(weighted, ...) {
      getTMLEFunction(weighted, version = package_version("1.5.0"))
    },
    ## errors if the fit gets as far as the treatment model
    fitPropensity = function(...) stop("the treatment model was fit"),
    .package = "bartCause"
  )
  expect_error(
    bartc(
      y,
      z,
      x1 + x2 + x3,
      data = wdata,
      weights = w,
      method.trt = "bart",
      method.rsp = "tmle",
      n.burn = 1L,
      n.samples = 1L,
      n.trees = 1L,
      n.chains = 1L,
      n.threads = 1L
    ),
    "version 2.0.0 or later"
  )
})

test_that("weights and responses are paired with their rows in p.weight fits", {
  ## the rows of subset, as if they were the data
  args <- list(
    quote(y),
    quote(z),
    quote(x1 + x2 + x3),
    method.trt = "bart",
    method.rsp = "p.weight",
    verbose = FALSE,
    n.burn = 3L,
    n.samples = 5L,
    n.trees = 7L,
    n.chains = 2L,
    n.threads = 1L
  )
  wkeep <- wdata[keep, ]
  fit <- function(...) {
    suppressWarnings(suppressMessages(do.call(bartc, c(args, list(...)))))
  }
  for (estimand in c("att", "ate")) {
    set.seed(61)
    fit.subset <- fit(
      data = quote(wdata),
      weights = quote(w),
      subset = quote(keep),
      estimand = estimand
    )
    set.seed(61)
    fit.rows <- fit(
      data = quote(wkeep),
      weights = quote(w),
      estimand = estimand
    )
    expect_equal(fit.subset$est, fit.rows$est, label = estimand)
  }

  ## missing responses leave a defined estimate and standard error
  mdata <- wdata
  mdata$y[c(3L, 17L, 40L, 77L)] <- NA
  for (weighted in c(FALSE, TRUE)) {
    set.seed(62)
    fit.missing <- if (weighted) {
      fit(data = quote(mdata), estimand = "att", weights = quote(w))
    } else {
      fit(data = quote(mdata), estimand = "att")
    }
    expect_true(
      all(is.finite(fit.missing$est)),
      label = paste("missing", weighted)
    )
  }

  ## the standard error is the estimator's on the observed responses of the rows that are kept
  for (weighted in c(FALSE, TRUE)) {
    set.seed(63)
    pfit <- if (weighted) {
      fit(data = quote(mdata), estimand = "att", weights = quote(w))
    } else {
      fit(data = quote(mdata), estimand = "att")
    }
    mu.hat.0 <- suppressWarnings(aperm(
      extract(pfit, "mu.0", sample = "all", combineChains = FALSE),
      c(3L, 1L, 2L)
    ))
    mu.hat.1 <- suppressWarnings(aperm(
      extract(pfit, "mu.1", sample = "all", combineChains = FALSE),
      c(3L, 1L, 2L)
    ))
    p.score <- aperm(pfit$samples.p.score, c(3L, 1L, 2L))
    expect_equal(dim(mu.hat.0)[1L], n)
    manual <- bartCause:::getPWeightEstimates(
      mdata$y,
      pfit$trt,
      if (weighted) mdata$w,
      "att",
      matrix(mu.hat.0, n),
      matrix(mu.hat.1, n),
      matrix(p.score, n),
      c(.005, .995),
      c(0.025, 0.975)
    )
    est <- matrix(pfit$est, ncol = 2L)
    expect_equal(est, unname(manual), label = paste("manual", weighted))
  }
})

test_that("the built-in tmle estimator runs on draws and on a single set of means", {
  local_mocked_bindings(
    getTMLEFunction = function(weighted, ...) NULL,
    .package = "bartCause"
  )
  set.seed(41)
  mu.hat.0 <- rnorm(n, 0, 0.3)
  mu.hat.1 <- mu.hat.0 + 0.5 + rnorm(n, 0, 0.1)
  p.score <- runif(n, 0.2, 0.8)
  getEst <- function(estimand, mu.hat.0, mu.hat.1, p.score) {
    suppressWarnings(bartCause:::getTMLEEstimates(
      wdata$y,
      wdata$z,
      NULL,
      estimand,
      mu.hat.0,
      mu.hat.1,
      p.score,
      c(.005, .995),
      c(0.025, 0.975),
      0.001,
      20L,
      n.threads = 1L
    ))
  }
  ## recorded after 20 steps; the standard error is on the response's scale
  expect_equal(
    getEst("att", mu.hat.0, mu.hat.1, p.score),
    c(0.1470576251, 1.0439643746),
    tolerance = 1e-8,
    check.attributes = FALSE
  )
  expect_equal(
    getEst("atc", mu.hat.0, mu.hat.1, p.score),
    c(0.1420476649, 0.6893743833),
    tolerance = 1e-8,
    check.attributes = FALSE
  )
  expect_equal(
    getEst("ate", mu.hat.0, mu.hat.1, p.score),
    c(0.1512659448, 0.7903868723),
    tolerance = 1e-8,
    check.attributes = FALSE
  )
  ## one set of means is one draw
  est <- getEst("att", cbind(mu.hat.0), cbind(mu.hat.1), cbind(p.score))
  expect_equal(
    unname(est[1L, ]),
    c(0.1470576251, 1.0439643746),
    tolerance = 1e-8
  )
})

test_that("the p.weight standard error divides each draw by its own sum of scores", {
  set.seed(51)
  n.draws <- 6L
  mu.hat.0 <- matrix(rnorm(n * n.draws, 0, 0.3), n, n.draws)
  mu.hat.1 <- mu.hat.0 + 0.5 + matrix(rnorm(n * n.draws, 0, 0.1), n, n.draws)
  p.score <- matrix(runif(n * n.draws, 0.2, 0.8), n, n.draws)
  getEst <- function(weights, estimand, cols = seq_len(n.draws)) {
    bartCause:::getPWeightEstimates(
      wdata$y,
      wdata$z,
      weights,
      estimand,
      mu.hat.0[, cols, drop = FALSE],
      mu.hat.1[, cols, drop = FALSE],
      p.score[, cols, drop = FALSE],
      c(.005, .995),
      c(0.025, 0.975)
    )
  }
  for (estimand in c("att", "atc", "ate")) {
    unweighted <- getEst(NULL, estimand)
    ## weights that are all one are no weights
    expect_equal(getEst(rep(1, n), estimand), unweighted, label = estimand)
    for (weights in list(NULL, wdata$w)) {
      ## and a draw's standard error does not depend on the other draws
      for (i in seq_len(n.draws)) {
        expect_equal(
          getEst(weights, estimand)[i, ],
          getEst(weights, estimand, i)[1L, ],
          label = estimand
        )
      }
      expect_equal(
        unname(getEst(weights, estimand, c(1L, 1L, 1L))[, "se"]),
        rep(unname(getEst(weights, estimand, 1L)[, "se"]), 3L),
        label = estimand
      )
    }
  }
})

test_that("the p.weight standard error is how the effect varies between the rows, over their number", {
  set.seed(52)
  n.draws <- 3L
  ## inside the range of the response, so that no bound applies
  mid <- mean(range(wdata$y))
  mu.hat.0 <- matrix(mid + rnorm(n * n.draws, 0, 0.3), n, n.draws)
  mu.hat.1 <- mu.hat.0 + matrix(rnorm(n * n.draws, 0.1, 0.3), n, n.draws)
  p.score <- matrix(runif(n * n.draws, 0.2, 0.8), n, n.draws)
  z <- wdata$z
  y <- wdata$y
  ## a response that is missing takes no row out of the average
  y[which(y > min(y) & y < max(y))[1:4]] <- NA
  for (estimand in c("ate", "att", "atc")) {
    for (weights in list(NULL, wdata$w)) {
      for (scoresEstimated in c(FALSE, TRUE)) {
        label <- paste(estimand, is.null(weights), scoresEstimated)
        got <- bartCause:::getPWeightEstimates(
          y,
          z,
          weights,
          estimand,
          mu.hat.0,
          mu.hat.1,
          p.score,
          NULL,
          NULL,
          scoresEstimated
        )
        w <- if (is.null(weights)) rep(1, n) else weights
        for (i in seq_len(n.draws)) {
          e <- p.score[, i]
          effect <- mu.hat.1[, i] - mu.hat.0[, i]
          g <- switch(estimand, ate = rep(1, n), att = e, atc = 1 - e)
          own <- switch(estimand, ate = rep(1, n), att = z, atc = 1 - z)
          share <- w * (if (scoresEstimated) own else g)
          k <- sum(share > 0)
          share <- share / sum(share)
          deviation <- effect - sum(share * effect)
          expect_equal(
            unname(got[i, ]),
            c(
              weighted.mean(effect, w * g),
              sqrt(sum(share^2 * deviation^2) * k / (k - 1))
            ),
            label = label
          )
        }
        ## each row for the average of itself: the usual standard error of a mean
        if (estimand == "ate" && is.null(weights)) {
          effect <- mu.hat.1 - mu.hat.0
          expect_equal(unname(got[, "se"]), apply(effect, 2L, sd) / sqrt(n))
        }
      }
    }
  }
})

test_that("p.weight draws of the population spread as the estimate and its standard error say", {
  set.seed(54)
  ## one draw of the effects many times over, so that nothing else varies
  n.draws <- 4000L
  mid <- mean(range(wdata$y))
  mu.hat.0 <- matrix(mid, n, n.draws)
  mu.hat.1 <- mu.hat.0 + rnorm(n, 0.1, 0.3)
  p.score <- runif(n, 0.2, 0.8)
  for (estimand in c("ate", "att", "atc")) {
    for (weights in list(NULL, wdata$w)) {
      for (scoresEstimated in c(FALSE, TRUE)) {
        label <- paste(estimand, is.null(weights), scoresEstimated)
        getEst <- function(resampled) {
          bartCause:::getPWeightEstimates(
            wdata$y,
            wdata$z,
            weights,
            estimand,
            mu.hat.0,
            mu.hat.1,
            p.score,
            NULL,
            NULL,
            scoresEstimated,
            resampled
          )
        }
        est <- getEst(FALSE)
        draws <- getEst(TRUE)
        se <- est[[1L, "se"]]
        expect_equal(draws[, "se"], est[, "se"], label = label)
        expect_equal(sd(draws[, "est"]), se, tolerance = 0.06, label = label)
        expect_lt(
          abs(mean(draws[, "est"]) - est[[1L, "est"]]),
          0.1 * se,
          label = label
        )
      }
    }
  }
})

test_that("a p.weight fit has the population in the draws of the pate and not in the estimate", {
  for (method.trt in c("glm", "bart")) {
    pfit <- suppressMessages(bartc(
      y,
      z,
      x1 + x2 + x3,
      data = wdata,
      weights = w,
      method.trt = method.trt,
      method.rsp = "p.weight",
      estimand = "att",
      verbose = FALSE,
      n.burn = 3L,
      n.samples = 13L,
      n.trees = 7L,
      n.chains = 2L,
      n.threads = 1L,
      seed = 8L
    ))
    est <- as.vector(t(pfit$est[,, "est"]))
    before <- .GlobalEnv[[".Random.seed"]]
    draws <- extract(pfit, "pate")
    expect_identical(.GlobalEnv[[".Random.seed"]], before)
    expect_false(isTRUE(all.equal(draws, est)))
    expect_identical(extract(pfit, "pate"), draws)
    expect_identical(
      as.vector(t(extract(pfit, "pate", combineChains = FALSE))),
      draws
    )
    expect_identical(
      extract(suppressWarnings(refit(pfit)), "pate"),
      draws
    )

    ## the estimate has none of it, and the interval of every style has
    expect_equal(fitted(pfit, "pate"), mean(est))
    expect_equal(summary(pfit)$estimates$estimate, mean(est))
    quant <- summary(pfit, ci.style = "quant")$estimates
    expect_equal(quant$estimate, mean(est))
    expect_equal(
      c(quant$ci.lower, quant$ci.upper),
      unname(quantile(draws, c(0.025, 0.975)))
    )

    ## one score for each row from a model, or draws of them
    mu <- function(type) {
      matrix(
        suppressWarnings(aperm(
          extract(pfit, type, sample = "all", combineChains = FALSE),
          c(3L, 1L, 2L)
        )),
        n
      )
    }
    byHand <- bartCause:::getPWeightEstimates(
      wdata$y,
      wdata$z,
      wdata$w,
      "att",
      mu("mu.0"),
      mu("mu.1"),
      if (method.trt == "glm") {
        pfit$p.score
      } else {
        matrix(aperm(pfit$samples.p.score, c(3L, 1L, 2L)), n)
      },
      c(.005, .995),
      c(0.025, 0.975),
      scoresEstimated = method.trt == "glm"
    )
    expect_equal(matrix(pfit$est, ncol = 2L), unname(byHand))
  }
})

test_that("a group with too few rows for an interval has NA, and the others and the total theirs", {
  group <- rep(c("a", "b", "c"), length.out = n)
  fitWith <- function(n.treated, ...) {
    z <- wdata$z
    z[group == "b"] <- rep(c(1, 0), c(n.treated, sum(group == "b") - n.treated))
    suppressMessages(bartc(
      wdata$y,
      z,
      wdata[c("x1", "x2", "x3")],
      estimand = "att",
      group.by = group,
      group.effects = TRUE,
      use.ranef = FALSE,
      verbose = FALSE,
      n.burn = 3L,
      n.samples = 13L,
      n.trees = 7L,
      n.chains = 2L,
      n.threads = 1L,
      seed = 8L,
      ...
    ))
  }
  ends <- c("ci.lower", "ci.upper")

  ## one treated row does not say how the effect varies between them
  for (n.treated in 0:1) {
    pfit <- fitWith(n.treated, method.trt = "glm", method.rsp = "p.weight")
    draws <- extract(pfit, "pate")
    expect_true(all(is.na(draws$b)))
    for (ci.style in c("norm", "quant", "hpd")) {
      est <- summary(pfit, ci.style = ci.style)$estimates
      label <- paste(n.treated, ci.style)
      expect_false(is.na(est["b", "estimate"]), label = label)
      expect_true(all(is.na(est["b", c("sd", ends)])), label = label)
      expect_false(anyNA(est[c("a", "c"), ]), label = label)
    }
    est <- summary(pfit, ci.style = "quant")$estimates
    expect_equal(
      unlist(est["c", ends], use.names = FALSE),
      unname(quantile(draws$c, c(0.025, 0.975)))
    )
  }
  ## by scores that are draws, every row of the group has a share
  pfit <- fitWith(0L, method.trt = "bart", method.rsp = "p.weight")
  expect_false(anyNA(summary(pfit, ci.style = "quant")$estimates))

  bfit <- fitWith(0L, method.trt = "glm", method.rsp = "bart")
  for (target in c("pate", "sate", "cate")) {
    for (ci.style in c("quant", "hpd")) {
      est <- summary(bfit, target = target, ci.style = ci.style)$estimates
      label <- paste(target, ci.style)
      expect_true(all(is.na(est["b", ends])), label = label)
      expect_false(anyNA(est[c("a", "c", "total"), ]), label = label)
    }
    ## the total is the groups' draws by their sizes, but for a new sample of people
    draws <- extract(bfit, target, pate.style = "ppd")
    size <- est[c("a", "c"), "n"]
    expect_equal(
      unlist(
        summary(
          bfit,
          target = target,
          ci.style = "quant",
          pate.style = "ppd"
        )$estimates["total", ends],
        use.names = FALSE
      ),
      unname(quantile(
        (size[1L] * draws$a + size[2L] * draws$c) / sum(size),
        c(0.025, 0.975)
      ))
    )
  }
})

test_that("the built-in tmle agrees with the tmle package", {
  skip_on_cran()
  skip_if_not_installed("tmle")

  z <- wdata$z
  direct <- function(estimand, mu.hat.0, mu.hat.1, p.score) {
    est <- tmle::tmle(
      Y = wdata$y,
      A = z,
      W = matrix(0, n, 1L),
      Q = cbind(Q0W = mu.hat.0, Q1W = mu.hat.1),
      g1W = p.score
    )$estimates[[toupper(estimand)]]
    c(est = est$psi, se = sqrt(est$var.psi))
  }
  builtIn <- function(estimand, mu.hat.0, mu.hat.1, p.score) {
    local_mocked_bindings(
      getTMLEFunction = function(weighted, ...) NULL,
      .package = "bartCause"
    )
    bartCause:::getTMLEEstimates(
      wdata$y,
      z,
      NULL,
      estimand,
      mu.hat.0,
      mu.hat.1,
      p.score,
      c(.005, .995),
      c(0.025, 0.975),
      0.001,
      2000L,
      n.threads = 1L
    )
  }

  ## expected outcomes that owe the average effect a correction
  set.seed(53)
  mid <- mean(range(wdata$y))
  mu.hat.0 <- mid + rnorm(n, 0, 0.3)
  mu.hat.1 <- mu.hat.0 + rnorm(n, 0.1, 0.3)
  p.score <- runif(n, 0.2, 0.8)
  expect_equal(
    builtIn("ate", mu.hat.0, mu.hat.1, p.score),
    direct("ate", mu.hat.0, mu.hat.1, p.score),
    tolerance = 1e-5
  )

  ## a logistic regression in each arm and one score for every row owe it none,
  ## so that every method starts at the same place
  m <- min(wdata$y)
  range.y <- diff(range(wdata$y))
  logistic <- suppressWarnings(glm(
    (y - m) / range.y ~ z * (x1 + x2 + x3),
    binomial,
    data = wdata
  ))
  at <- function(z) {
    m +
      range.y *
        unname(predict(logistic, transform(wdata, z = z), type = "response"))
  }
  p.score <- rep(mean(z), n)
  for (estimand in c("ate", "att", "atc")) {
    expect_equal(
      builtIn(estimand, at(0), at(1), p.score),
      direct(estimand, at(0), at(1), p.score),
      tolerance = 1e-4,
      label = estimand
    )
  }
})

test_that("refit reproduces att and atc estimates", {
  for (estimand in c("att", "atc")) {
    set.seed(22)
    pfit <- bartc(
      y,
      z,
      x1 + x2 + x3,
      data = wdata,
      method.trt = "bart",
      method.rsp = "p.weight",
      estimand = estimand,
      verbose = FALSE,
      n.burn = 3L,
      n.samples = 13L,
      n.trees = 7L,
      n.chains = 2L,
      n.threads = 1L
    )
    expect_equal(suppressWarnings(refit(pfit))$est, pfit$est, label = estimand)
  }

  fit <- fitStub(stubTMLE, estimand = "atc")
  expectRows(
    suppressWarnings(refit(fit, n.threads = 1L))$est,
    seq_len(n),
    label = "tmle atc"
  )
})

test_that("the built-in tmle has a standard error where its loss is not finite", {
  local_mocked_bindings(
    getTMLEFunction = function(weighted, ...) NULL,
    .package = "bartCause"
  )
  ## every treated row answered 1, so that the first step takes the expected
  ## outcomes of these to 1
  z <- rep(c(0, 1), each = 20L)
  y <- c(rep(c(0, 1), 10L), rep(1, 20L))
  mu.hat.0 <- matrix(0.5, 40L, 3L)
  mu.hat.1 <- matrix(0.99, 40L, 3L)
  p.score <- rep(c(0.3, 0.3, 0.7, 0.7), 10L)
  for (estimand in c("ate", "att", "atc")) {
    getEst <- function(draws) {
      suppressWarnings(bartCause:::getTMLEEstimates(
        y,
        z,
        NULL,
        estimand,
        mu.hat.0[, draws, drop = FALSE],
        mu.hat.1[, draws, drop = FALSE],
        p.score,
        c(.005, .995),
        c(0.025, 0.975),
        0.001,
        20L,
        n.threads = 1L
      ))
    }
    for (draws in list(1L, 1:2, 1:3)) {
      est <- getEst(draws)
      expect_equal(dim(est), c(length(draws), 2L), label = estimand)
      expect_equal(
        unname(est[, "est"]),
        rep(0.5, length(draws)),
        tolerance = 1e-3
      )
      ## the controls alone vary: sd .5 over 20 of them
      expect_true(all(est[, "se"] > 0.05 & est[, "se"] < 0.2), label = estimand)
    }
  }
})

test_that("weights are the rows of subset when the variables are not in a data frame", {
  y <- wdata$y
  z <- wdata$z
  x <- as.matrix(wdata[, c("x1", "x2", "x3")])
  w <- wdata$w
  yk <- y[keep]
  zk <- z[keep]
  xk <- x[keep, ]
  wk <- w[keep]
  args <- list(
    method.trt = "glm",
    method.rsp = "p.weight",
    estimand = "att",
    verbose = FALSE,
    n.burn = 3L,
    n.samples = 5L,
    n.trees = 7L,
    n.chains = 2L,
    n.threads = 1L
  )
  set.seed(61)
  fit.subset <- suppressWarnings(suppressMessages(do.call(
    bartc,
    c(
      list(
        quote(y),
        quote(z),
        quote(x),
        weights = quote(w),
        subset = quote(keep)
      ),
      args
    )
  )))
  set.seed(61)
  fit.rows <- suppressWarnings(suppressMessages(do.call(
    bartc,
    c(list(quote(yk), quote(zk), quote(xk), weights = quote(wk)), args)
  )))
  expect_equal(fit.subset$est, fit.rows$est)
})

test_that("a fit with the built-in estimator and posteriorOfTMLE = FALSE carries one named estimate", {
  local_mocked_bindings(
    getTMLEFunction = function(weighted, ...) NULL,
    .package = "bartCause"
  )
  set.seed(8)
  fit <- suppressWarnings(suppressMessages(bartc(
    y,
    z,
    x1 + x2 + x3,
    data = wdata,
    method.trt = "glm",
    method.rsp = "tmle",
    estimand = "att",
    posteriorOfTMLE = FALSE,
    verbose = FALSE,
    n.burn = 3L,
    n.samples = 4L,
    n.trees = 7L,
    n.chains = 2L,
    n.threads = 1L
  )))
  expect_null(dim(fit$est))
  expect_named(fit$est, c("est", "se"))
  expect_true(all(is.finite(fit$est)))
  expect_true(is.finite(suppressWarnings(summary(fit))$estimates$estimate))
})

test_that("refit of an att fit with method.rsp = bart reproduces its summary", {
  set.seed(23)
  fit <- bartc(
    y,
    z,
    x1 + x2 + x3,
    data = wdata,
    method.trt = "glm",
    method.rsp = "bart",
    estimand = "att",
    verbose = FALSE,
    n.burn = 3L,
    n.samples = 13L,
    n.trees = 7L,
    n.chains = 2L,
    n.threads = 1L
  )
  refitted <- refit(fit)
  set.seed(5)
  s1 <- summary(fit, target = "cate")$estimates
  set.seed(5)
  s2 <- summary(refitted, target = "cate")$estimates
  expect_equal(s2, s1)
})

test_that("an unweighted tmle fit never asks for the weighted tmle function", {
  local_mocked_bindings(
    getTMLEFunction = function(weighted, ...) {
      if (weighted) stop("asked for the weighted function") else stubTMLE1
    },
    .package = "bartCause"
  )
  expect_error(
    suppressWarnings(suppressMessages(bartc(
      y,
      z,
      x1 + x2 + x3,
      data = wdata,
      method.trt = "glm",
      method.rsp = "tmle",
      verbose = FALSE,
      n.burn = 3L,
      n.samples = 2L,
      n.trees = 7L,
      n.chains = 1L,
      n.threads = 1L
    ))),
    NA
  )
})

test_that("grouped fits pair the response with its rows when some are missing", {
  mdata <- wdata
  mdata$y[c(3L, 17L, 40L, 77L)] <- NA
  all <- seq_len(n)
  ## p.weight: each group's estimate has a defined standard error, and that of the group's own rows
  set.seed(64)
  pfit <- suppressWarnings(suppressMessages(bartc(
    y,
    z,
    x1 + x2 + x3,
    data = mdata,
    method.trt = "bart",
    method.rsp = "p.weight",
    estimand = "att",
    group.by = grp,
    group.effects = TRUE,
    use.ranef = FALSE,
    verbose = FALSE,
    n.burn = 3L,
    n.samples = 5L,
    n.trees = 7L,
    n.chains = 2L,
    n.threads = 1L
  )))
  mu.hat.0 <- suppressWarnings(aperm(
    extract(pfit, "mu.0", sample = "all", combineChains = FALSE),
    c(3L, 1L, 2L)
  ))
  mu.hat.1 <- suppressWarnings(aperm(
    extract(pfit, "mu.1", sample = "all", combineChains = FALSE),
    c(3L, 1L, 2L)
  ))
  p.score <- aperm(pfit$samples.p.score, c(3L, 1L, 2L))
  for (g in levels(mdata$grp)) {
    rows <- mdata$grp == g
    manual <- bartCause:::getPWeightEstimates(
      mdata$y[rows],
      pfit$trt[rows],
      NULL,
      "att",
      matrix(mu.hat.0[rows, , ], sum(rows)),
      matrix(mu.hat.1[rows, , ], sum(rows)),
      matrix(p.score[rows, , ], sum(rows)),
      c(.005, .995),
      c(0.025, 0.975)
    )
    est <- matrix(pfit$est[[g]], ncol = 2L)
    expect_equal(est, unname(manual), label = paste("manual group", g))
  }
})

test_that("a seeded fit on two tmle workers is reproducible", {
  skip_on_cran()
  drawTMLE <- function(Y, A, W, Q, g1W, obsWeights = NULL, ...) {
    est <- list(psi = stats::runif(1L), var.psi = 1)
    list(estimates = list(ATE = est, ATT = est, ATC = est))
  }
  environment(drawTMLE) <- baseenv()
  expect_equal(
    fitStub(drawTMLE, n.threads = 2L)$est,
    fitStub(drawTMLE, n.threads = 2L)$est
  )
})

test_that("refit with missing responses pairs the response and the weights with their rows", {
  mdata <- wdata
  mdata$y[c(3L, 17L, 40L, 77L)] <- NA
  set.seed(65)
  fit <- suppressWarnings(suppressMessages(
    bartc(
      y,
      z,
      x1 + x2 + x3,
      data = mdata,
      method.trt = "glm",
      method.rsp = "p.weight",
      estimand = "att",
      verbose = FALSE,
      n.burn = 3L,
      n.samples = 5L,
      n.trees = 7L,
      n.chains = 2L,
      n.threads = 1L
    )
  ))
  expect_equal(suppressWarnings(refit(fit, n.threads = 1L))$est, fit$est)
  ## tmle, through the stub, which reports the mean of the response it was handed
  tfit <- fitStub(stubTMLE, data = mdata, weighted = FALSE, post = FALSE)
  expectRows(
    suppressWarnings(refit(tfit, n.threads = 1L))$est,
    rowsOf(tfit, seq_len(n), data = mdata),
    data = filled(tfit, mdata),
    weighted = FALSE,
    label = "tmle"
  )
  for (method.rsp in c("p.weight", "tmle")) {
    wfit <- if (method.rsp == "tmle") {
      fitStub(stubTMLE, data = mdata)
    } else {
      suppressWarnings(suppressMessages(
        bartc(
          y,
          z,
          x1 + x2 + x3,
          data = mdata,
          weights = w,
          method.trt = "glm",
          method.rsp = "p.weight",
          estimand = "att",
          verbose = FALSE,
          n.burn = 3L,
          n.samples = 5L,
          n.trees = 7L,
          n.chains = 2L,
          n.threads = 1L
        )
      ))
    }
    ## the population weights are kept over every row, so refit reads them
    expect_length(wfit$weights, n)
    expect_equal(
      suppressWarnings(refit(wfit, n.threads = 1L))$est,
      wfit$est,
      label = method.rsp
    )
    ## a fit made before they were kept, by bartCause 1.0-10, has the weights
    ## of the complete rows alone, and is refused
    oldFit <- wfit
    oldFit[c("weights", "weights.rsp")] <- NULL
    oldFit$data.rsp@weights <- mdata$w[!is.na(mdata$y)]
    expect_error(
      refit(oldFit, n.threads = 1L),
      "call bartc again",
      label = method.rsp
    )
  }
})

## a stub that reports which of the weight arguments tmle was handed: 1 for obsWeights,
## 2 for the treatment library of the glm and the gam, 4 for any other library
argsTMLE <- function(
  Y,
  A,
  W,
  Q,
  g1W,
  obsWeights = NULL,
  g.SL.library = NULL,
  ...
) {
  code <- (!is.null(obsWeights)) +
    if (is.null(g.SL.library)) {
      0
    } else if (identical(g.SL.library, c("SL.glm", "SL.gam"))) {
      2
    } else {
      4
    }
  est <- list(psi = code, var.psi = 1)
  list(estimates = list(ATE = est, ATT = est, ATC = est))
}
environment(argsTMLE) <- baseenv()

test_that("tmle is handed the glm and the gam in every fit, and weights only when they differ", {
  estOf <- function(e) {
    if (is.null(dim(e))) e[["est"]] else unique(as.vector(e[,, "est"]))
  }
  codes <- function(fit) {
    if (is.list(fit$est)) vapply(fit$est, estOf, 0) else estOf(fit$est)
  }
  ## varied weights, in every caller
  expect_equal(codes(fitStub(argsTMLE)), 3)
  expect_equal(codes(fitStub(argsTMLE, post = FALSE)), 3)
  expect_equal(unname(codes(fitStub(argsTMLE, grouped = TRUE))), c(3, 3, 3))
  expect_equal(codes(fitStub(argsTMLE, subset = keep)), 3)
  ## a fit with no weights names the same library
  for (estimand in c("att", "atc", "ate")) {
    expect_equal(
      codes(fitStub(argsTMLE, weighted = FALSE, estimand = estimand)),
      2,
      label = estimand
    )
  }
  ## equal weights, of any size, are no weights
  for (constant in c(0.7, 1, 3)) {
    cdata <- wdata
    cdata$w <- constant
    label <- paste("constant", constant)
    expect_equal(codes(fitStub(argsTMLE, data = cdata)), 2, label = label)
    expect_equal(
      codes(fitStub(argsTMLE, data = cdata, post = FALSE)),
      2,
      label = label
    )
    fit <- fitStub(argsTMLE, data = cdata)
    expect_equal(
      codes(suppressWarnings(refit(
        fit,
        commonSup.rule = "sd",
        commonSup.cut = -0.5,
        n.threads = 1L
      ))),
      2,
      label = label
    )
  }
  ## the weights that count are those of the rows used: constant in one group, in the rows of subset
  gdata <- wdata
  gdata$w[gdata$grp == levels(gdata$grp)[1L]] <- 0.7
  expect_equal(
    unname(codes(fitStub(argsTMLE, data = gdata, grouped = TRUE))),
    c(2, 3, 3)
  )
  sdata <- wdata
  sdata$w[keep] <- 2
  expect_equal(codes(fitStub(argsTMLE, data = sdata, subset = keep)), 2)
  expect_equal(codes(fitStub(argsTMLE, data = sdata)), 3)
})

test_that("weighted tmle runs without learner errors and agrees with tmle called directly", {
  skip_on_cran()
  ## which brings the gam that the library names
  skip_if_not_installed("tmle", "2.0.0")

  set.seed(81)
  mu.hat.0 <- rnorm(n, 0, 0.3)
  mu.hat.1 <- mu.hat.0 + 0.5
  ## scores with a clearly lower treated minimum, so tmle refits the treatment mechanism
  p.score <- ifelse(wdata$z == 1, runif(n, 0.3, 0.8), runif(n, 0.05, 0.6))
  bounds <- c(.005, .995)
  scoreBounds <- c(0.025, 0.975)
  for (estimand in c("att", "atc", "ate")) {
    name <- switch(estimand, ate = "ATE", att = "ATT", atc = "ATC")
    set.seed(82)
    direct <- tmle::tmle(
      Y = wdata$y,
      A = wdata$z,
      W = matrix(0, n, 1L),
      Q = cbind(Q0W = mu.hat.0, Q1W = mu.hat.1),
      g1W = p.score,
      obsWeights = wdata$w,
      g.SL.library = c("SL.glm", "SL.gam")
    )
    direct <- unlist(direct$estimates[[name]][c("psi", "var.psi")])
    set.seed(82)
    log <- character()
    est <- withCallingHandlers(
      {
        log <- c(
          log,
          capture.output(
            est <- bartCause:::getTMLEEstimates(
              wdata$y,
              wdata$z,
              wdata$w,
              estimand,
              mu.hat.0,
              mu.hat.1,
              p.score,
              bounds,
              scoreBounds,
              0.001,
              20L,
              n.threads = 1L
            )
          )
        )
        est
      },
      message = function(m) {
        log <<- c(log, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
    expect_equal(
      unname(est),
      unname(c(direct[1L], sqrt(direct[2L]))),
      label = estimand
    )
    expect_false(
      any(grepl("enforceWeightPolicy|Error in", log)),
      label = estimand
    )
  }
})

test_that("equal weights of any size reproduce the unweighted tmle estimate exactly", {
  skip_on_cran()
  skip_if_not_installed("tmle")

  set.seed(84)
  mu.hat.0 <- matrix(rnorm(n * 3L, 0, 0.3), n, 3L)
  mu.hat.1 <- mu.hat.0 + 0.5
  ## scores with a clearly lower treated minimum, so tmle refits the treatment mechanism
  p.score <- matrix(
    ifelse(wdata$z == 1, runif(n * 3L, 0.3, 0.8), runif(n * 3L, 0.05, 0.6)),
    n,
    3L
  )
  for (estimand in c("att", "ate")) {
    for (draws in c(TRUE, FALSE)) {
      est <- lapply(list(NULL, rep(0.7, n), rep(3, n)), function(w) {
        set.seed(85)
        suppressWarnings(bartCause:::getTMLEEstimates(
          wdata$y,
          wdata$z,
          w,
          estimand,
          if (draws) mu.hat.0 else mu.hat.0[, 1L],
          if (draws) mu.hat.1 else mu.hat.1[, 1L],
          if (draws) p.score else p.score[, 1L],
          c(.005, .995),
          c(0.025, 0.975),
          0.001,
          20L,
          n.threads = 1L
        ))
      })
      expect_identical(
        est[[2L]],
        est[[1L]],
        label = paste("0.7", estimand, draws)
      )
      expect_identical(
        est[[3L]],
        est[[1L]],
        label = paste("3", estimand, draws)
      )
    }
  }
})

test_that("the tmle workers are shut down when one fails", {
  skip_on_cran()
  failTMLE <- function(Y, A, W, Q, g1W, obsWeights = NULL, ...) {
    stop("worker failure")
  }
  environment(failTMLE) <- baseenv()
  stopped <- 0L
  stopCluster <- parallel::stopCluster
  local_mocked_bindings(
    stopCluster = function(cl) {
      stopped <<- stopped + 1L
      stopCluster(cl)
    },
    .package = "bartCause"
  )
  expect_error(fitStub(failTMLE, n.threads = 2L), "multithreaded tmle failed")
  expect_equal(stopped, 1L)
})

test_that("standard errors are in the units of the response", {
  set.seed(91)
  n.draws <- 4L
  mu.hat.0 <- matrix(rnorm(n * n.draws, 0, 0.3), n, n.draws)
  mu.hat.1 <- mu.hat.0 + 0.5 + matrix(rnorm(n * n.draws, 0, 0.1), n, n.draws)
  p.scores <- list(
    matrix = matrix(runif(n * n.draws, 0.2, 0.8), n, n.draws),
    vector = runif(n, 0.2, 0.8)
  )
  scale <- 100
  for (estimand in c("ate", "att", "atc")) {
    for (weights in list(NULL, wdata$w)) {
      for (kind in names(p.scores)) {
        label <- paste(
          estimand,
          kind,
          if (is.null(weights)) "unweighted" else "weighted"
        )
        getEst <- function(y, mu.hat.0, mu.hat.1) {
          bartCause:::getPWeightEstimates(
            y,
            wdata$z,
            weights,
            estimand,
            mu.hat.0,
            mu.hat.1,
            p.scores[[kind]],
            c(.005, .995),
            c(0.025, 0.975)
          )
        }
        est <- getEst(wdata$y, mu.hat.0, mu.hat.1)
        est.scaled <- getEst(
          wdata$y * scale,
          mu.hat.0 * scale,
          mu.hat.1 * scale
        )
        expect_equal(est.scaled, est * scale, label = label)
      }
    }
  }

  ## the built-in estimator, as used when tmle is absent
  local_mocked_bindings(
    getTMLEFunction = function(weighted, ...) NULL,
    .package = "bartCause"
  )
  p.score <- p.scores$vector
  for (estimand in c("att", "atc", "ate")) {
    getEst <- function(y, mu.hat.0, mu.hat.1, p.score) {
      suppressWarnings(bartCause:::getTMLEEstimates(
        y,
        wdata$z,
        NULL,
        estimand,
        mu.hat.0,
        mu.hat.1,
        p.score,
        c(.005, .995),
        c(0.025, 0.975),
        0.001,
        20L,
        n.threads = 1L
      ))
    }
    est <- getEst(wdata$y, mu.hat.0[, 1L], mu.hat.1[, 1L], p.score)
    est.scaled <- getEst(
      wdata$y * scale,
      mu.hat.0[, 1L] * scale,
      mu.hat.1[, 1L] * scale,
      p.score
    )
    expect_equal(est.scaled, est * scale, label = paste("built-in", estimand))
    est <- getEst(wdata$y, mu.hat.0, mu.hat.1, p.scores$matrix)
    est.scaled <- getEst(
      wdata$y * scale,
      mu.hat.0 * scale,
      mu.hat.1 * scale,
      p.scores$matrix
    )
    expect_equal(
      est.scaled,
      est * scale,
      label = paste("built-in draws", estimand)
    )
  }
})

test_that("the p.weight summary combines the posterior variance with the standard error", {
  set.seed(92)
  fit <- suppressWarnings(suppressMessages(
    bartc(
      y,
      z,
      x1 + x2 + x3,
      data = wdata,
      method.trt = "bart",
      method.rsp = "p.weight",
      estimand = "att",
      verbose = FALSE,
      n.burn = 3L,
      n.samples = 8L,
      n.trees = 7L,
      n.chains = 2L,
      n.threads = 1L
    )
  ))
  est <- as.vector(fit$est[,, "est"])
  se <- as.vector(fit$est[,, "se"])
  expect_equal(
    summary(fit, target = "pate")$estimates$sd,
    sqrt(var(est) + mean(se^2))
  )
})

## tmle also evaluates the ATT and ATC unless told not to, which refits the treatment
## mechanism for every draw. This stub's estimate says what it was told: 0 when told not to
## evaluate them, 1 when not told, 2 when told to.
evalATTStub <- function(Y, A, W, Q, g1W, obsWeights = NULL, ...) {
  told <- list(...)$evalATT
  psi <- if (is.null(told)) {
    1
  } else if (identical(told, FALSE)) {
    0
  } else {
    2
  }
  est <- list(psi = psi, var.psi = 1)
  list(estimates = list(ATE = est, ATT = est, ATC = est))
}
environment(evalATTStub) <- baseenv()

estimateOf <- function(est) {
  if (length(dim(est)) == 3L) {
    as.vector(est[,, "est"])
  } else if (is.null(dim(est))) {
    est[["est"]]
  } else {
    est[, "est"]
  }
}

test_that("tmle is told not to evaluate the ATT and ATC when the estimand is the ATE", {
  for (weighted in c(TRUE, FALSE)) {
    for (post in c(TRUE, FALSE)) {
      for (estimand in c("att", "atc")) {
        fit <- fitStub(
          evalATTStub,
          estimand = estimand,
          weighted = weighted,
          post = post
        )
        expect_true(
          all(estimateOf(fit$est) == 1),
          label = paste(estimand, weighted, post)
        )
      }
      fit <- fitStub(
        evalATTStub,
        estimand = "ate",
        weighted = weighted,
        post = post
      )
      expect_true(
        all(estimateOf(fit$est) == 0),
        label = paste("ate", weighted, post)
      )
    }
  }

  ## grouped estimates, and a refit, read the same draws
  fit <- fitStub(evalATTStub, estimand = "ate", grouped = TRUE)
  for (g in levels(wdata$grp)) {
    expect_true(all(estimateOf(fit$est[[g]]) == 0), label = paste("group", g))
  }
  refit <- suppressWarnings(refit(fit, commonSup.rule = "none", n.threads = 1L))
  expect_true(all(estimateOf(refit$est[[1L]]) == 0))

  ## in the workers, which are handed the same function
  skip_on_cran()
  fit <- fitStub(evalATTStub, estimand = "ate", n.threads = 2L)
  expect_true(all(estimateOf(fit$est) == 0))
  fit <- fitStub(evalATTStub, estimand = "att", n.threads = 2L)
  expect_true(all(estimateOf(fit$est) == 1))
})

test_that("a tmle that has no such argument is called without it", {
  ## stubTMLE1 takes exactly Y, A, W, Q and g1W, as tmle before 1.5
  fit <- fitStub(stubTMLE1, weighted = FALSE, estimand = "ate")
  expectRows(
    fit$est,
    seq_len(n),
    weighted = FALSE,
    label = "ate without evalATT"
  )
})

test_that("the ATE that tmle gives is the same whether or not it also evaluates the ATT and ATC", {
  skip_on_cran()
  skip_if_not_installed("tmle")

  set.seed(16)
  n.draws <- 2L
  mu.hat.0 <- matrix(rnorm(n * n.draws, 0, 0.3), n, n.draws)
  mu.hat.1 <- mu.hat.0 + 0.5 + matrix(rnorm(n * n.draws, 0, 0.1), n, n.draws)
  ## skewed scores, which is where the ATT and ATC refit the treatment mechanism
  p.score <- matrix(plogis(rnorm(n * n.draws, -1, 1.5)), n, n.draws)
  y <- wdata$y

  for (weights in list(NULL, wdata$w)) {
    got <- bartCause:::getTMLEEstimates(
      y,
      wdata$z,
      weights,
      "ate",
      mu.hat.0,
      mu.hat.1,
      p.score,
      c(.005, .995),
      c(0.025, 0.975),
      0.001,
      20L,
      n.threads = 1L
    )
    bounded <- bartCause:::boundValues(p.score, c(0.025, 0.975))
    want <- t(sapply(seq_len(n.draws), function(i) {
      args <- list(
        Y = y,
        A = wdata$z,
        W = matrix(0, n, 1L),
        Q = cbind(Q0W = mu.hat.0[, i], Q1W = mu.hat.1[, i]),
        g1W = bounded[, i]
      )
      if (!is.null(weights)) {
        args <- c(
          args,
          list(obsWeights = weights, g.SL.library = c("SL.glm", "SL.gam"))
        )
      }
      res <- suppressWarnings(do.call(tmle::tmle, args))
      unlist(res$estimates$ATE[c("psi", "var.psi")])
    }))
    want[, 2L] <- sqrt(want[, 2L])
    expect_equal(
      unname(got),
      unname(want),
      tolerance = 0,
      label = if (is.null(weights)) "unweighted" else "weighted"
    )
  }
})

test_that("refit keeps the posterior of a tmle fit, and says nothing of mu", {
  ## the stand-in for the package says that it is one
  skip_if_not_installed("tmle")
  set.seed(16)
  d <- data.frame(x = rnorm(40L), z = rep_len(c(0, 1, 1, 0), 40L))
  d$y <- d$x + d$z + rnorm(40L)
  for (each in c(TRUE, FALSE)) {
    fit <- bartc(
      y,
      z,
      x,
      data = d,
      method.rsp = "tmle",
      posteriorOfTMLE = each,
      n.samples = 6L,
      n.burn = 4L,
      n.chains = 1L,
      n.threads = 1L,
      n.trees = 7L,
      verbose = FALSE
    )
    expect_silent(again <- refit(fit, commonSup.rule = "none", n.threads = 1L))
    expect_equal(again$est, fit$est)
  }
})

test_that("tmle has scores within p.scoreBounds, by the draw and on average", {
  rangeTMLE <- function(g1W, ...) {
    est <- list(psi = min(g1W), var.psi = max(g1W)^2)
    list(estimates = list(ATE = est, ATT = est, ATC = est))
  }
  environment(rangeTMLE) <- baseenv()
  local_mocked_bindings(
    getTMLEFunction = function(...) rangeTMLE,
    .package = "bartCause"
  )
  for (post in c(TRUE, FALSE)) {
    fit <- suppressMessages(bartc(
      y,
      z,
      x1,
      data = wdata,
      method.trt = seq(0.001, 0.999, length.out = n),
      method.rsp = "tmle",
      posteriorOfTMLE = post,
      n.samples = 2L,
      n.burn = 3L,
      n.trees = 7L,
      n.chains = 1L,
      n.threads = 1L,
      verbose = FALSE
    ))
    est <- if (post) fit$est[1L, ] else fit$est
    expect_equal(unname(est), c(0.025, 0.975), label = post)
  }
})

## how many times 'expr' warns that tmle leaves weights out
weightsWarnings <- function(expr) {
  count <- 0L
  withCallingHandlers(expr, warning = function(w) {
    if (grepl("leaves them out", conditionMessage(w), fixed = TRUE)) {
      count <<- count + 1L
    }
    invokeRestart("muffleWarning")
  })
  count
}

test_that("att and atc by tmle warn once where the weights it is handed differ", {
  for (estimand in c("att", "atc")) {
    for (post in c(TRUE, FALSE)) {
      for (grouped in c(TRUE, FALSE)) {
        expect_identical(
          weightsWarnings(
            fit <- fitStub(
              stubTMLE,
              estimand = estimand,
              post = post,
              grouped = grouped,
              quiet = FALSE
            )
          ),
          1L,
          label = paste(estimand, post, grouped)
        )
        expect_identical(weightsWarnings(refit(fit, n.threads = 1L)), 1L)
      }
    }
  }
})

test_that("tmle workers warn of the weights once", {
  skip_on_cran()
  expect_identical(
    weightsWarnings(fitStub(stubTMLE, n.threads = 2L, quiet = FALSE)),
    1L
  )
})

test_that("tmle does not warn of weights for ate, equal weights, counts or none", {
  warningsFor <- function(...) {
    weightsWarnings(fitStub(stubTMLE, ..., quiet = FALSE))
  }
  expect_identical(warningsFor(estimand = "ate"), 0L)
  edata <- wdata
  edata$w <- 3
  cdata <- wdata
  cdata$w <- rep_len(1:3, n)
  counts <- list(weights.rsp = quote(w), weights.type = "frequency")
  ## equal within each group, which tmle is called for alone
  gdata <- wdata
  gdata$w <- as.numeric(gdata$grp)
  written <- wdata[rep(seq_len(n), cdata$w), ]
  for (estimand in c("att", "atc")) {
    expect_identical(warningsFor(data = edata, estimand = estimand), 0L)
    expect_identical(
      warningsFor(data = cdata, estimand = estimand, extra = counts),
      0L
    )
    expect_identical(
      warningsFor(data = gdata, estimand = estimand, grouped = TRUE),
      0L
    )
    expect_identical(
      warningsFor(data = written, estimand = estimand, weighted = FALSE),
      0L
    )
  }
  ## counts alone, each row one in the average: tmle is handed 1 / count
  expect_identical(
    warningsFor(data = cdata, weighted = FALSE, extra = counts),
    1L
  )
})

test_that("each set of rows has the weights that tmle is handed worked out once", {
  count <- 0L
  counted <- bartCause:::weightsOfPersons
  local_mocked_bindings(
    weightsOfPersons = function(weights, people) {
      count <<- count + 1L
      counted(weights, people)
    },
    .package = "bartCause"
  )
  fitStub(stubTMLE)
  expect_equal(count, 1L)
  count <- 0L
  fitStub(stubTMLE, grouped = TRUE)
  expect_equal(count, nlevels(wdata$grp))
})

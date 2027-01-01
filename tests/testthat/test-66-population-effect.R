context("the spread of a population effect")

set.seed(66)
n <- 60L
popData <- data.frame(x1 = rnorm(n), x2 = rnorm(n), w = rexp(n))
popData$z <- rbinom(n, 1L, plogis(0.4 * popData$x1))
popData$y <- popData$x1 +
  popData$z * (0.5 + 1.5 * popData$x1) +
  rnorm(n, 0, 0.5)
popData$g <- c("one", rep(c("a", "b"), length.out = n - 1L))
popData$count <- rep(1:3, length.out = n)

popFit <- function(
  ...,
  data = popData,
  method.trt = "glm",
  n.samples = 50L
) {
  suppressWarnings(bartc(
    y,
    z,
    x1 + x2,
    data = data,
    ...,
    method.trt = method.trt,
    verbose = FALSE,
    n.samples = n.samples,
    n.burn = 10L,
    n.trees = 10L,
    n.chains = 2L,
    n.threads = 1L,
    seed = 2L
  ))
}
fit <- popFit()

test_that("the draws of a pate weight the people at random, from the fit's seed", {
  icate <- extract(fit, "icate")
  draws <- extract(fit, "pate")
  before <- .GlobalEnv[[".Random.seed"]]
  assign(".Random.seed", fit$seed, envir = globalenv())
  random <- matrix(rexp(length(icate)), n)
  assign(".Random.seed", before, envir = globalenv())
  expect_equal(draws, colSums(random * t(icate)) / colSums(random))
  expect_identical(extract(fit, "pate"), draws)
  expect_equal(as.vector(t(extract(fit, "pate", combineChains = FALSE))), draws)
  expect_identical(extract(popFit(combineChains = TRUE), "pate"), draws)

  ## they are what the other intervals are of, and the estimate has no part of it
  estimates <- summary(fit, ci.style = "quant")$estimates
  expect_equal(
    c(estimates$ci.lower, estimates$ci.upper),
    unname(quantile(draws, c(0.025, 0.975)))
  )
  expect_equal(estimates$estimate, mean(rowMeans(icate)))
  expect_equal(fitted(fit, "pate"), mean(rowMeans(icate)))
})

test_that("pate.style says which spread, in extract as in summary", {
  expect_identical(summary(fit), summary(fit, pate.style = "var.exp"))
  sd.ppd <- summary(fit, pate.style = "ppd")$estimates$sd
  expect_equal(
    sd.ppd,
    sqrt(var(extract(fit, "cate")) + 2 * mean(extract(fit, "sigma")^2) / n)
  )
  estimates <- summary(fit, pate.style = "ppd", ci.style = "quant")$estimates
  expect_equal(
    c(estimates$ci.lower, estimates$ci.upper),
    unname(quantile(
      extract(fit, "pate", pate.style = "ppd"),
      c(0.025, 0.975)
    ))
  )
  for (reader in list(summary, extract)) {
    expect_error(
      reader(fit, pate.style = "both"),
      "pate.style must be in 'var.exp', 'ppd'",
      fixed = TRUE
    )
  }
  ## "p.weight" has one spread
  adjusted <- popFit(method.rsp = "p.weight")
  for (ci.style in c("norm", "quant")) {
    expect_identical(
      summary(adjusted, ci.style = ci.style, pate.style = "ppd")$estimates,
      summary(adjusted, ci.style = ci.style)$estimates
    )
  }
})

test_that("the draws of an average over new samples have the variance that its sd adds", {
  x <- rbind(popData$x1, popData$x2)
  n.draws <- 20000L
  repeated <- t(x)[, rep(1:2, n.draws)]
  set.seed(3)
  for (weights in list(1, popData$w)) {
    for (people in list(1, popData$count)) {
      drawn <- bartCause:::averageOfNewSample(repeated, weights, people)
      expect_equal(
        apply(matrix(drawn, 2L), 1L, var),
        bartCause:::averageVariance(t(x), weights, people),
        tolerance = 0.08
      )
    }
  }
})

test_that("a row of a count is as many people, as its rows written out are", {
  x <- cbind(popData$x1, popData$x2)
  count <- popData$count
  expect_equal(
    bartCause:::averageVariance(x, count, count),
    bartCause:::averageVariance(x[rep(seq_len(n), count), ])
  )
  ## a 0/1 and a count response too, whose fits have no weights.type
  for (family in c("gaussian", "logistic", "nbinom")) {
    data <- popData
    data$y <- switch(
      family,
      gaussian = popData$y,
      logistic = as.integer(popData$y > 0.5),
      nbinom = round(exp(popData$y / 2))
    )
    counted <- popFit(
      data = data,
      family = family,
      weights = count,
      weights.rsp = count,
      weights.type = "frequency"
    )
    icate <- extract(counted, "icate")[, rep(seq_len(n), count)]
    expect_equal(
      summary(counted)$estimates$sd,
      sqrt(var(rowMeans(icate)) + mean(apply(icate, 1L, var)) / ncol(icate))
    )
    ## in the noise of outcomes too, each person having their own
    if (family != "gaussian") {
      noise <- function(type) {
        mu <- extract(counted, type)[, rep(seq_len(n), count)]
        v <- if (family == "logistic") {
          mu * (1 - mu)
        } else {
          mu + mu^2 / as.vector(t(bartCause:::shapeDraws(counted, 50L)))
        }
        mean(rowSums(v)) / sum(count)^2
      }
      mu.cf <- t(extract(counted, "mu.cf"))
      sate <- colSums(count * (2 * popData$z - 1) * (data$y - mu.cf)) /
        sum(count)
      expect_equal(
        summary(counted, target = "sate")$estimates$sd,
        sqrt(var(sate) + noise("mu.cf"))
      )
      expect_equal(
        summary(counted, pate.style = "ppd")$estimates$sd,
        sqrt(var(rowMeans(icate)) + noise("mu.obs") + noise("mu.cf"))
      )
    }
    if (family == "logistic") {
      mu.cf <- extract(counted, "mu.cf", combineChains = FALSE)
      before <- .GlobalEnv[[".Random.seed"]]
      assign(".Random.seed", counted$seed, envir = globalenv())
      ones <- rbinom(length(mu.cf), rep(count, each = 100L), mu.cf)
      assign(".Random.seed", before, envir = globalenv())
      effects <- rep((2 * popData$z - 1) * count * data$y, each = 100L) -
        rep(2 * popData$z - 1, each = 100L) * ones
      expect_equal(
        extract(counted, "sate", combineChains = FALSE),
        matrix(rowSums(matrix(effects, 100L)), 2L) / sum(count)
      )
    }
    ## by "p.weight" too, in the sd and the draws
    for (estimand in c("ate", "att")) {
      adjusted <- popFit(
        data = data,
        family = family,
        weights = count,
        weights.rsp = count,
        weights.type = "frequency",
        method.rsp = "p.weight",
        estimand = estimand
      )
      byHand <- function(at, ...) {
        mu <- function(type) {
          suppressWarnings(t(extract(adjusted, type, sample = "all")))[at, ]
        }
        bartCause:::getPWeightEstimates(
          data$y[at],
          popData$z[at],
          estimand = estimand,
          mu.hat.0 = mu("mu.0"),
          mu.hat.1 = mu("mu.1"),
          p.score = adjusted$p.score[at],
          yBounds = c(0.005, 0.995),
          p.scoreBounds = c(0.025, 0.975),
          scoresEstimated = TRUE,
          ...
        )
      }
      written <- byHand(rep(seq_len(n), count), weights = NULL)
      expect_equal(
        summary(adjusted)$estimates$sd,
        sqrt(var(written[, "est"]) + mean(written[, "se"]^2))
      )
      before <- .GlobalEnv[[".Random.seed"]]
      assign(".Random.seed", adjusted$seed, envir = globalenv())
      drawn <- byHand(
        seq_len(n),
        weights = count,
        resampled = TRUE,
        people = count
      )
      assign(".Random.seed", before, envir = globalenv())
      expect_equal(extract(adjusted, "pate"), unname(drawn[, "est"]))
    }
  }
  ## a part of a person is drawn as one, and has the noise of one
  part <- popFit(
    data = data.frame(popData[names(popData) != "y"], y = popData$y > 0.5),
    family = "logistic",
    weights.rsp = count / 10,
    weights.type = "frequency"
  )
  mu.cf <- extract(part, "mu.cf")
  sate <- colMeans((2 * popData$z - 1) * ((popData$y > 0.5) - t(mu.cf)))
  expect_equal(
    summary(part, target = "sate")$estimates$sd,
    sqrt(var(sate) + mean(mu.cf * (1 - mu.cf)) / n)
  )
  ## a 0/1 response fit has no weights.type, and reads counts
  expect_true(bartCause:::responseFitWeightsAreCounts(part))
  ## and a count with a part of a person is rounded, as its draws are
  rounded <- popFit(
    data = data.frame(popData[names(popData) != "y"], y = popData$y > 0.5),
    family = "logistic",
    weights.rsp = count + 0.4,
    weights.type = "frequency"
  )
  mu.cf <- extract(rounded, "mu.cf")
  sate <- colMeans((2 * popData$z - 1) * ((popData$y > 0.5) - t(mu.cf)))
  expect_equal(
    summary(rounded, target = "sate")$estimates$sd,
    sqrt(var(sate) + mean(t(mu.cf * (1 - mu.cf)) / popData$count) / n)
  )
  ## precisions count nobody
  precise <- popFit(weights.rsp = count)
  expect_false(bartCause:::responseFitWeightsAreCounts(precise))
  icate <- extract(precise, "icate")
  expect_equal(
    summary(precise)$estimates$sd,
    sqrt(var(rowMeans(icate)) + mean(apply(icate, 1L, var)) / n)
  )
})

test_that("\"tmle\" gives the estimate and the standard error of the rows written out", {
  skip_if_not_installed("tmle", "2.0.0")
  count <- popData$count
  half <- popData$g == "a"
  someMissing <- popData
  someMissing$y[c(4L, 9L, 30L, 41L)] <- NA
  ## at these tmle does not turn to SuperLearner, which takes long
  scores <- ifelse(popData$x1 > 0, 0.6, 0.4)
  tmleFit <- function(...) {
    popFit(
      ...,
      method.trt = scores,
      weights.rsp = count,
      weights.type = "frequency",
      method.rsp = "tmle",
      n.samples = 2L
    )
  }
  ## tmle on a row for each person of 'rows', each of the weight 'each'
  written <- function(fit, y = popData$y, each = NULL, rows = TRUE) {
    at <- rep(seq_len(n), count * rows)
    of <- function(x) {
      if (isFALSE(fit$fitPars$posteriorOfTMLE)) {
        x <- apply(x, length(dim(x)), mean)
      }
      if (is.null(dim(x))) x[at] else t(x)[at, ]
    }
    mu <- function(type) {
      of(suppressWarnings(extract(fit, type, sample = "all")))
    }
    before <- .GlobalEnv[[".Random.seed"]]
    on.exit(assign(".Random.seed", before, envir = globalenv()))
    args <- list(
      y[at],
      popData$z[at],
      each[at],
      estimand = fit$estimand,
      mu.hat.0 = mu("mu.0"),
      mu.hat.1 = mu("mu.1"),
      p.score = fit$p.score[at],
      p.recorded = lapply(fit$p.recorded, function(p) p[at]),
      yBounds = c(0.005, 0.995),
      p.scoreBounds = c(0.025, 0.975),
      depsilon = 0.001,
      maxIter = 2000
    )
    assign(".Random.seed", fit$seed.est, envir = globalenv())
    suppressWarnings(do.call(bartCause:::getTMLEEstimates, args))
  }
  drawsOf <- function(est) unname(apply(est, 3L, t))

  for (estimand in c("ate", "att", "atc")) {
    counted <- tmleFit(weights = count, estimand = estimand)
    est <- written(counted)
    expect_equal(drawsOf(counted$est), unname(est))
    expect_equal(
      summary(counted)$estimates$sd,
      sqrt(var(est[, "est"]) + mean(est[, "se"]^2))
    )
    expect_identical(refit(counted)$est, counted$est)
    expect_identical(
      tmleFit(weights = count / 10, estimand = estimand)$est,
      counted$est
    )
    means <- tmleFit(
      weights = count,
      estimand = estimand,
      posteriorOfTMLE = FALSE
    )
    expect_equal(means$est, written(means))
  }

  ## nor does the scale matter where tmle does turn to SuperLearner
  scores <- replace(scores, popData$z == 0 & popData$x2 > 0, 0.03)
  expect_identical(
    tmleFit(weights = count / 10, estimand = "att")$est,
    tmleFit(weights = count, estimand = "att")$est
  )
  scores <- ifelse(popData$x1 > 0, 0.6, 0.4)

  missing <- tmleFit(weights = count, data = someMissing)
  expect_equal(drawsOf(missing$est), unname(written(missing, someMissing$y)))
  survey <- tmleFit(weights = count * w)
  expect_equal(drawsOf(survey$est), unname(written(survey, each = popData$w)))
  grouped <- tmleFit(
    weights = count * (g != "one"),
    group.by = g,
    group.effects = TRUE,
    use.ranef = FALSE
  )
  expect_equal(
    drawsOf(grouped$est$a),
    unname(written(grouped, rows = half))
  )
})

test_that("\"tmle\" reads the weights of a 0/1 response as counts, and refuses those that are not whole", {
  skip_if_not_installed("tmle", "2.0.0")
  count <- popData$count
  popData$y <- as.integer(popData$y > 0.5)
  binary <- function(people, ...) {
    popFit(
      data = popData,
      weights = people,
      weights.rsp = people,
      family = "logistic",
      method.rsp = "tmle",
      posteriorOfTMLE = FALSE,
      ...
    )
  }
  counted <- binary(count)
  expect_identical(binary(count, weights.type = "frequency")$est, counted$est)
  ## four times the people, half the standard error, but for the degree of freedom
  N <- sum(count)
  object <- counted
  object$weights.rsp <- 4 * count
  expect_equal(
    refit(object)$est[["se"]],
    counted$est[["se"]] * sqrt((N - 1) / (4 * N - 1))
  )

  ## a fit of an earlier version has population weights alone, which count nobody
  object$weights.rsp <- NULL
  est <- refit(object)$est
  object$weights <- count / 4
  expect_equal(refit(object)$est, est)

  expect_error(
    binary(replace(count, 5L, 2.5)),
    "so it must be whole numbers; row 5 is not. Give survey weights as 'weights' alone.",
    fixed = TRUE
  )
  ## that the fit alone can say
  logit <- binomial("logit")
  expect_error(
    popFit(
      data = popData,
      weights.rsp = count / 2,
      family = logit,
      method.rsp = "tmle"
    ),
    "so it must be whole numbers; rows 1, 3, 4, 6, 7 and",
    fixed = TRUE
  )
  ## precisions are any
  expect_s3_class(
    popFit(weights.rsp = count / 2, method.rsp = "tmle"),
    "bartcFit"
  )
})

test_that("the other methods warn of counts of a 0/1 response that are not whole", {
  popData$y <- as.integer(popData$y > 0.5)
  messages <- function(people, method, ...) {
    warnings <- capture_warnings(bartc(
      y,
      z,
      x1 + x2,
      data = popData,
      weights = people,
      weights.rsp = people,
      family = "logistic",
      method.rsp = method,
      method.trt = "glm",
      verbose = FALSE,
      n.samples = 5L,
      n.burn = 5L,
      n.trees = 5L,
      n.chains = 1L,
      n.threads = 1L,
      ...
    ))
    grep("weights.rsp", warnings, value = TRUE)
  }
  count <- popData$count
  for (method in c("bart", "p.weight")) {
    expect_identical(
      messages(replace(count, 5L, 2.5), method),
      paste(
        "'weights.rsp' says how many people each row stands for, so it should be whole numbers;",
        "row 5 is not. Give survey weights as 'weights' alone."
      )
    )
    expect_identical(messages(count, method), character())
    expect_identical(
      messages(count / 2, method, weights.type = "frequency"),
      character()
    )
  }
})

test_that("the total of a grouped fit is of a sample of everyone, and one person has no spread", {
  for (combineChains in c(FALSE, TRUE)) {
    grouped <- popFit(
      group.by = g,
      group.effects = TRUE,
      use.ranef = FALSE,
      combineChains = combineChains
    )
    whole <- grouped
    whole$group.effects <- FALSE
    for (ci.style in c("norm", "quant", "hpd")) {
      estimates <- summary(grouped, ci.style = ci.style)$estimates
      expect_equal(estimates["one", "n"], 1)
      expect_true(all(is.na(estimates["one", c("sd", "ci.lower", "ci.upper")])))
      expect_false(anyNA(estimates[c("a", "b", "total"), ]))
      expect_equal(
        unlist(estimates["total", 1:4]),
        unlist(summary(whole, ci.style = ci.style)$estimates[1:4])
      )
    }
    expect_false(anyNA(fitted(grouped, "pate")))
    expect_identical(extract(grouped, "pate")$one, rep(NA_real_, 100L))
  }
})

context("responses of categories and counts")

catData <- formData
catData$yb <- as.integer(catData$y > median(catData$y))
catData$y12 <- catData$yb + 1L
catData$fb <- factor(catData$yb, labels = c("no", "yes"))
catData$cb <- as.character(catData$fb)
catData$y3 <- as.integer(cut(
  catData$y,
  quantile(catData$y, c(0, 1 / 3, 2 / 3, 1)),
  include.lowest = TRUE
)) -
  1L
catData$o3 <- factor(catData$y3, labels = c("lo", "mid", "hi"), ordered = TRUE)
catData$f3 <- factor(catData$y3, labels = c("lo", "mid", "hi"))
catData$yn <- rnbinom(
  nrow(catData),
  size = 3,
  mu = exp(1 + 0.5 * catData$x1 + 0.3 * catData$z)
)
catData$nf <- 1L - catData$yb
catData$yh <- ifelse(catData$y > 0, exp(catData$y), 0)
## a hurdle response missing at a few rows, and a response with t noise
catData$yhm <- replace(catData$yh, c(3L, 8L, 21L), NA)
catData$yt <- catData$x1 + catData$z + 0.5 * rt(nrow(catData), 4)
## an ordered factor declaring a level no row holds
catData$o2u <- factor(
  c("lo", "hi")[catData$yb + 1L],
  levels = c("lo", "mid", "hi"),
  ordered = TRUE
)

## a fit on catData, the response and the other arguments written as a user
## writes them, quoted; an argument given replaces the small fit's
fitCat <- function(response, confounders = quote(x1 + x2), ...) {
  eval(
    as.call(c(
      list(
        quote(bartCause::bartc),
        response,
        quote(z),
        confounders,
        data = quote(catData)
      ),
      modifyList(small, list(...))
    )),
    parent.frame()
  )
}

test_that("a two-category response under family = \"ordinal\" is the probit fit of its second category", {
  methods <- c(
    "bart",
    "bcf",
    "p.weight",
    if (requireNamespace("tmle", quietly = TRUE)) "tmle"
  )
  for (method in methods) {
    probit <- fitCat(
      quote(yb),
      method.rsp = method,
      family = "probit",
      seed = 3L
    )
    for (response in list(quote(yb), quote(y12), quote(fb), quote(cb))) {
      info <- paste(method, deparse(response))
      ordinal <- fitCat(
        response,
        method.rsp = method,
        family = "ordinal",
        seed = 3L
      )
      expect_identical(
        summary(ordinal)$estimates,
        summary(probit)$estimates,
        info = info
      )
      expect_identical(
        extract(ordinal, "icate"),
        extract(probit, "icate"),
        info = info
      )
      expect_equal(ordinal$fit.rsp$family, "probit", info = info)
      ## the call kept is the one written
      expect_equal(ordinal$call$family, "ordinal", info = info)
    }
  }
  ## every estimand, the posterior predictive draws of the outcome included
  for (estimand in c("ate", "att", "atc")) {
    probit <- fitCat(quote(yb), estimand = estimand, seed = 5L)
    ordinal <- fitCat(
      quote(fb),
      estimand = estimand,
      family = "ordinal",
      seed = 5L
    )
    for (target in c("pate", "sate", "cate")) {
      expect_identical(
        summary(ordinal, target = target)$estimates,
        summary(probit, target = target)$estimates,
        info = paste(estimand, target)
      )
    }
    expect_identical(
      extract(ordinal, "y.1"),
      extract(probit, "y.1"),
      info = estimand
    )
  }
  ## several chains, common support, and the family in args.rsp, written out
  ## or as a list's value, as a string or dbarts's constructor
  probit <- fitCat(quote(yb), n.chains = 2L, commonSup.rule = "sd", seed = 7L)
  args <- list(family = "ordinal")
  for (given in list(
    list(family = quote(ordinal())),
    list(args.rsp = quote(list(family = "ordinal"))),
    list(args.rsp = quote(list(family = ordinal()))),
    list(args.rsp = quote(args))
  )) {
    ordinal <- do.call(
      fitCat,
      c(
        list(quote(y12), n.chains = 2L, commonSup.rule = "sd", seed = 7L),
        given
      ),
      quote = TRUE
    )
    expect_identical(
      summary(ordinal)$estimates,
      summary(probit)$estimates,
      info = deparse(given)
    )
    expect_identical(
      ordinal$commonSup.sub,
      probit$commonSup.sub,
      info = deparse(given)
    )
  }
  ## new rows need no response
  probit <- fitCat(quote(yb), seed = 9L)
  ordinal <- fitCat(quote(fb), family = "ordinal", seed = 9L)
  newdata <- catData[1:5, c("x1", "x2", "z")]
  expect_identical(
    predict(ordinal, newdata, type = "icate"),
    predict(probit, newdata, type = "icate")
  )
})

test_that("the two-category response is fit as probit by stan4bart", {
  skip_if_not_installed("stan4bart")
  probit <- fitCat(
    quote(yb),
    confounders = quote(x2),
    parametric = quote(x1),
    seed = 3L
  )
  ordinal <- fitCat(
    quote(y12),
    confounders = quote(x2),
    parametric = quote(x1),
    family = "ordinal",
    seed = 3L
  )
  expect_identical(summary(ordinal)$estimates, summary(probit)$estimates)
  expect_true(bartCause:::responseIsBinary(ordinal))
  ## a two-category factor or character response is binary there without a
  ## family, as on the dbarts route, with a parametric part or a varying
  ## intercept
  for (response in list(quote(fb), quote(cb))) {
    binary <- fitCat(
      response,
      confounders = quote(x2),
      parametric = quote(x1),
      seed = 3L
    )
    expect_identical(
      summary(binary)$estimates,
      summary(probit)$estimates,
      info = deparse(response)
    )
  }
  probit <- fitCat(quote(yb), group.by = quote(country), seed = 3L)
  binary <- fitCat(quote(fb), group.by = quote(country), seed = 3L)
  expect_identical(summary(binary)$estimates, summary(probit)$estimates)
})

test_that("a response of three or more categories is refused before any model is fit", {
  ordered <- "bartc cannot fit a response of 3 ordered categories, which has no single treatment effect"
  unordered <- "bartc cannot fit a response of 3 categories, which has no single treatment effect"
  cases <- list(
    list(quote(y3), family = "ordinal", message = ordered, example = "y3 >= 1"),
    list(
      quote(o3),
      family = "ordinal",
      message = ordered,
      example = "o3 >= \"mid\""
    ),
    ## dbarts fits an ordered factor of three or more levels as
    ## ordinal and an unordered one as multinomial
    list(quote(o3), message = ordered, example = "o3 >= \"mid\""),
    list(quote(f3), message = unordered, example = "f3 == \"hi\""),
    list(
      quote(f3),
      family = "multinomial",
      message = unordered,
      example = "f3 == \"hi\""
    ),
    list(
      quote(yb),
      family = "multinomial",
      message = "bartc does not fit family = \"multinomial\"",
      example = "leave out family"
    )
  )
  for (case in cases) {
    for (method in c("bart", "bcf", "tmle", "p.weight")) {
      info <- paste(deparse(case[[1L]]), case$family, method)
      args <- c(
        list(case[[1L]], method.rsp = method, verbose = TRUE),
        case["family"]
      )
      printed <- capture.output(
        refused <- tryCatch(
          do.call(fitCat, args, quote = TRUE),
          error = identity
        )
      )
      expect_is(refused, "error", info = info)
      expect_match(
        conditionMessage(refused),
        case$message,
        fixed = TRUE,
        info = info
      )
      expect_match(
        conditionMessage(refused),
        case$example,
        fixed = TRUE,
        info = info
      )
      ## nothing was fit
      expect_identical(printed, character(), info = info)
    }
  }
  expect_error(
    fitCat(quote(o3), confounders = quote(x2), parametric = quote(x1)),
    ordered,
    fixed = TRUE
  )
  expect_error(
    fitCat(quote(x1), family = "ordinal"),
    "family = \"ordinal\" needs a response of categories"
  )
  ## the response is named as written
  written <- tryCatch(
    eval(as.call(c(
      list(
        quote(bartCause::bartc),
        quote(catData$o3),
        quote(catData$z),
        quote(catData$x1)
      ),
      small
    ))),
    error = identity
  )
  expect_match(
    conditionMessage(written),
    "response = catData$o3 >= \"mid\"",
    fixed = TRUE
  )
})

test_that("a factor outcome's categories are the levels in use among the rows fit", {
  ## the declared level no row holds does not count, with or without a family
  binaryFit <- function(family) {
    fitCat(
      quote(yb),
      family = if (identical(family, "ordinal")) "probit" else family,
      seed = 3L
    )
  }
  for (family in list(NULL, "probit", "logistic", "ordinal")) {
    info <- format(family)
    declared <- fitCat(quote(o2u), family = family, seed = 3L)
    expect_identical(
      summary(declared)$estimates,
      summary(binaryFit(family))$estimates,
      info = info
    )
    expect_true(bartCause:::responseIsBinary(declared), info = info)
  }
  ## a subset that leaves two of three levels in use fits as the effect on the second in use
  catData$f3s <- factor(
    c("lo", "mid", "hi")[catData$y3 + 1L],
    levels = c("lo", "mid", "hi")
  )
  catData$yhi <- as.integer(catData$f3s == "hi")
  for (family in list(NULL, "ordinal")) {
    info <- format(family)
    fromSubset <- do.call(
      fitCat,
      list(
        quote(f3s),
        family = family,
        subset = quote(f3s != "mid"),
        seed = 3L
      ),
      quote = TRUE
    )
    binary <- do.call(
      fitCat,
      list(quote(yhi), subset = quote(f3s != "mid"), seed = 3L),
      quote = TRUE
    )
    expect_identical(
      summary(fromSubset)$estimates,
      summary(binary)$estimates,
      info = info
    )
  }
  ## binomial, glm's binary family, reads the levels in use as the others do
  for (family in list(
    "binomial",
    quote(binomial()),
    quote(binomial("probit"))
  )) {
    viaBinomial <- do.call(
      fitCat,
      list(
        quote(f3s),
        family = family,
        subset = quote(f3s != "mid"),
        seed = 3L
      ),
      quote = TRUE
    )
    plain <- do.call(
      fitCat,
      list(
        quote(f3s),
        family = "logistic",
        subset = quote(f3s != "mid"),
        seed = 3L
      ),
      quote = TRUE
    )
    expect_equal(
      dim(extract(viaBinomial, "icate")),
      dim(extract(plain, "icate")),
      info = deparse(family)
    )
    expect_true(
      bartCause:::responseIsBinary(viaBinomial),
      info = deparse(family)
    )
  }
  ## a character response of one value is refused as a factor's is; a numeric
  ## or logical one with one value is left to dbarts' warning
  catData$c1 <- "a"
  for (family in list(NULL, "ordinal")) {
    expect_identical(
      tryCatch(
        do.call(
          fitCat,
          list(quote(c1), family = family, seed = 3L),
          quote = TRUE
        ),
        error = conditionMessage
      ),
      "the response c1 has one category among the rows fit, \"a\". bartc needs two",
      info = format(family)
    )
  }
  catData$n1 <- 3
  catData$l1 <- TRUE
  for (name in c("n1", "l1")) {
    expect_true(
      is(suppressWarnings(fitCat(as.name(name), seed = 3L)), "bartcFit"),
      info = name
    )
  }
  ## three in use are refused as before, without the hint that no longer applies
  refused <- tryCatch(fitCat(quote(f3s)), error = conditionMessage)
  expect_match(
    refused,
    "bartc cannot fit a response of 3 categories, which has no single treatment effect",
    fixed = TRUE
  )
  expect_false(grepl("droplevels", refused, fixed = TRUE))
  ## one in use has no effect to estimate, and says so
  for (family in list(NULL, "ordinal")) {
    one <- tryCatch(
      do.call(
        fitCat,
        list(quote(f3s), family = family, subset = quote(f3s == "lo")),
        quote = TRUE
      ),
      error = conditionMessage
    )
    expect_identical(
      one,
      "the response f3s has one category among the rows fit, \"lo\". bartc needs two",
      info = format(family)
    )
  }
})

test_that("a response given as a bare vector is read as one of data is", {
  yf <- catData$fb
  yc <- catData$cb
  yl <- catData$yb == 1L
  x <- as.matrix(catData[c("x1", "x2")])
  zv <- catData$z
  bare <- function(response, ...) {
    bartCause::bartc(
      response,
      zv,
      x,
      n.samples = 10L,
      n.burn = 10L,
      n.chains = 1L,
      n.threads = 1L,
      n.trees = 10L,
      verbose = FALSE,
      seed = 3L,
      ...
    )
  }
  for (name in c("yf", "yc", "yl")) {
    fitted <- bare(get(name))
    expect_identical(fitted$fit.rsp$family, "probit", info = name)
    expect_true(bartCause:::responseIsBinary(fitted), info = name)
  }
  ## with a parametric part, the stan4bart route reads it as a 0/1 response
  if (requireNamespace("stan4bart", quietly = TRUE)) {
    parametric <- x[, 1L, drop = FALSE]
    expect_identical(
      bare(yc, parametric = parametric)$fit.rsp$family$family,
      "binomial"
    )
  }
  ## one category among the rows fit is refused as it is through data
  one <- rep("a", nrow(catData))
  for (response in list(one, factor(one))) {
    expect_error(
      bare(response),
      "has one category among the rows fit, \"a\". bartc needs two",
      fixed = TRUE
    )
  }
})

test_that("a matrix response is refused before any model is fit", {
  for (family in list(NULL, "logistic")) {
    printed <- capture.output(
      refused <- tryCatch(
        do.call(
          fitCat,
          list(quote(cbind(yb, nf)), family = family, verbose = TRUE),
          quote = TRUE
        ),
        error = identity
      )
    )
    expect_match(
      conditionMessage(refused),
      paste0(
        "bartc takes a response of one column, and cbind(yb, nf) has 2 ",
        "columns. A matrix response is not supported"
      ),
      fixed = TRUE
    )
    expect_identical(printed, character())
  }
})

test_that("a negative binomial fit draws counts from its posterior predictive distribution", {
  for (family in list("nbinom", quote(nbinom(shape = 3)))) {
    info <- deparse(family)
    fit <- fitCat(
      quote(yn),
      family = family,
      n.chains = 2L,
      n.samples = 50L,
      seed = 3L
    )
    expect_false(bartCause:::responseIsBinary(fit), info = info)
    y.1 <- extract(fit, "y.1")
    expect_false(anyNA(y.1), info = info)
    expect_true(all(y.1 >= 0 & y.1 == round(y.1)), info = info)
    expect_error(
      extract(fit, "sigma"),
      "count response model does not have a residual standard deviation",
      info = info
    )
    ## the draws are dbarts' own posterior predictive draws
    set.seed(11)
    drawn <- bartCause:::sampleFromPPD(fit, fit$mu.hat.obs)
    set.seed(11)
    expect_identical(
      unname(drawn),
      unname(extract(fit$fit.rsp, "ppd", combineChains = FALSE)),
      info = info
    )
    ## the sds add the negative binomial variance mu + mu^2 / shape of each
    ## draw to that of the average of the expected values
    shape <- as.vector(extract(fit$fit.rsp, "shape", combineChains = TRUE))
    mu.obs <- extract(fit, "mu.obs", "all")
    mu.cf <- extract(fit, "mu.cf", "all")
    n.obs <- nrow(catData)
    pate.sd <- sqrt(
      var(rowMeans(extract(fit, "icate", "all"))) +
        mean(colMeans(mu.obs + mu.obs^2 / shape + mu.cf + mu.cf^2 / shape)) /
          n.obs
    )
    sate <- rowMeans(t((catData$yn - t(mu.cf)) * (2 * catData$z - 1)))
    sate.sd <- sqrt(var(sate) + mean(colMeans(mu.cf + mu.cf^2 / shape)) / n.obs)
    expect_equal(
      summary(fit, target = "pate")$estimates$sd,
      pate.sd,
      info = info
    )
    expect_equal(
      summary(fit, target = "sate")$estimates$sd,
      sate.sd,
      info = info
    )
    ## the outcome's noise adds to the uncertainty of the expected values
    cate <- summary(fit, target = "cate")$estimates
    for (target in c("pate", "sate")) {
      for (ci.style in c("norm", "quant", "hpd")) {
        estimates <- summary(
          fit,
          target = target,
          ci.style = ci.style
        )$estimates
        expect_true(
          all(is.finite(unlist(estimates))),
          info = paste(info, target, ci.style)
        )
      }
    }
    expect_true(
      summary(fit, target = "pate")$estimates$sd > cate$sd,
      info = info
    )
  }
})

test_that("a hurdle fit draws its outcomes from dbarts' posterior predictive distribution", {
  fit <- fitCat(
    quote(yh),
    family = "hurdle.lognormal",
    n.chains = 2L,
    n.samples = 25L,
    seed = 3L
  )
  fit.rsp <- fit$fit.rsp
  expect_false(bartCause:::responseIsBinary(fit))
  y.1 <- extract(fit, "y.1")
  expect_false(anyNA(y.1))
  expect_true(all(y.1 >= 0) && any(y.1 == 0) && any(y.1 > 0))
  ## the draws are dbarts' own, at the training rows and at the counterfactual
  ## rows of the test set
  set.seed(11)
  drawn <- bartCause:::dbartsOutcomeDraws(fit)
  set.seed(11)
  expect_identical(
    unname(drawn$y.obs),
    unname(extract(fit.rsp, "ppd", combineChains = FALSE))
  )
  expect_identical(
    unname(drawn$y.cf),
    unname(extract(fit.rsp, "ppd", sample = "test", combineChains = FALSE))
  )
  ## which are the draws extract reads, from the fit's own seed
  assign(".Random.seed", fit$seed, envir = globalenv())
  extract(fit.rsp, "ppd")
  cf <- extract(fit.rsp, "ppd", sample = "test")
  expect_identical(unname(extract(fit, "y.cf", "all")), unname(cf))
  treated <- catData$z == 1
  cf[, treated] <- rep(catData$yh[treated], each = nrow(cf))
  expect_identical(unname(extract(fit, "y.1", "all")), unname(cf))
  ## the pate's draws are the average of the observed rows' draws less the
  ## counterfactual rows', the treated's sign kept
  assign(".Random.seed", fit$seed, envir = globalenv())
  obs <- extract(fit.rsp, "ppd")
  cf <- extract(fit.rsp, "ppd", sample = "test")
  sign <- 2 * catData$z - 1
  expect_equal(unname(extract(fit, "pate")), rowMeans(t(t(obs - cf) * sign)))

  ## the sds add the variance of the outcome at each draw's parameters, the
  ## zero part's probability p and the lognormal part's log mean f and sigma,
  ## E[Y^2] - E[Y]^2 = p exp(2 f + 2 sigma^2) - p^2 exp(2 f + sigma^2), to that
  ## of the average of the expected values
  sigma <- as.vector(extract(fit.rsp, "sigma"))
  outcomeVariance <- function(sample) {
    p <- extract(fit.rsp, "prob", sample = sample)
    f <- extract(fit.rsp, "bart", sample = sample)
    p * exp(2 * f + 2 * sigma^2) - p^2 * exp(2 * f + sigma^2)
  }
  var.obs <- outcomeVariance("train")
  var.cf <- outcomeVariance("test")
  n.obs <- nrow(catData)
  pate.sd <- sqrt(
    var(rowMeans(extract(fit, "icate", "all"))) +
      mean(colMeans(var.obs + var.cf)) / n.obs
  )
  mu.cf <- extract(fit, "mu.cf", "all")
  sate <- rowMeans(t((catData$yh - t(mu.cf)) * (2 * catData$z - 1)))
  sate.sd <- sqrt(var(sate) + mean(colMeans(var.cf)) / n.obs)
  expect_equal(summary(fit, target = "pate")$estimates$sd, pate.sd)
  expect_equal(summary(fit, target = "sate")$estimates$sd, sate.sd)
  cate <- summary(fit, target = "cate")$estimates
  for (target in c("pate", "sate")) {
    for (ci.style in c("norm", "quant", "hpd")) {
      estimates <- summary(fit, target = target, ci.style = ci.style)$estimates
      expect_true(
        all(is.finite(unlist(estimates))),
        info = paste(target, ci.style)
      )
    }
  }
  expect_true(summary(fit, target = "pate")$estimates$sd > cate$sd)
  ## a pate read from the expected values alone is as it was
  pate <- summary(fit, target = "pate", pate.style = "var.exp")$estimates
  expect_equal(pate$estimate, cate$estimate)
  expect_error(
    extract(fit, "sigma"),
    paste0(
      "bartc does not extract a residual standard deviation (sigma) from a ",
      "hurdle.lognormal fit"
    ),
    fixed = TRUE
  )

  ## a row out of the fit (weights.rsp 0) has no draws of its outcomes, so it
  ## can be in no average
  catData$w01 <- rep(c(1, 1, 1, 0), length.out = nrow(catData))
  expect_error(
    fitCat(quote(yh), family = "hurdle.lognormal", weights.rsp = quote(w01)),
    "weights.rsp 0 but a positive population weight: a row out of the response fit has no predicted outcomes",
    fixed = TRUE
  )
  weighted <- fitCat(
    quote(yh),
    family = "hurdle.lognormal",
    weights.rsp = quote(w01),
    weights = quote(w01),
    seed = 3L
  )
  expect_true(all(is.na(extract(weighted, "y.cf", "all")[, catData$w01 == 0])))
  for (target in c("pate", "sate")) {
    expect_true(
      all(is.finite(unlist(
        summary(weighted, target = target, ci.style = "quant")$estimates
      ))),
      info = target
    )
  }
})

test_that("a hurdle fit draws the outcome of a row missing its response at its own treatment", {
  fit <- fitCat(
    quote(yhm),
    family = "hurdle.lognormal",
    n.chains = 2L,
    seed = 3L
  )
  missing <- is.na(catData$yhm)
  n.obs <- nrow(catData)
  ## dbarts draws a missing row's outcome at its treatment among the test rows,
  ## after the counterfactual rows, and the outcome at the other one among them
  assign(".Random.seed", fit$seed, envir = globalenv())
  extract(fit$fit.rsp, "ppd")
  test <- extract(fit$fit.rsp, "ppd", sample = "test")
  own <- test[, n.obs + seq_len(sum(missing)), drop = FALSE]
  other <- test[, which(missing), drop = FALSE]
  treated <- catData$z[missing] == 1
  y.1 <- extract(fit, "y.1", "all")[, missing, drop = FALSE]
  y.0 <- extract(fit, "y.0", "all")[, missing, drop = FALSE]
  expect_identical(unname(y.1[, treated]), unname(own[, treated]))
  expect_identical(unname(y.1[, !treated]), unname(other[, !treated]))
  expect_identical(unname(y.0[, treated]), unname(other[, treated]))
  expect_identical(unname(y.0[, !treated]), unname(own[, !treated]))
  for (target in c("pate", "sate")) {
    expect_true(
      all(is.finite(unlist(
        summary(fit, target = target, ci.style = "quant")$estimates
      ))),
      info = target
    )
  }
})

test_that("a fit whose outcomes bartc does not draw says so", {
  ## no family bartc fits is such a fit today; one is made by naming another
  ## family in a fit without sigma
  fit <- fitCat(quote(yb), seed = 3L)
  fit$fit.rsp$family <- "hazard.probit"
  expect_identical(bartCause:::responseKind(fit), "other")
  refused <- "bartc cannot draw outcomes of a hazard.probit fit, which target = "
  expect_error(
    summary(fit),
    paste0(
      refused,
      "\"pate\" needs. Use target = \"cate\", or pate.style = \"var.exp\" ",
      "with ci.style = \"norm\", or extract(fit, \"mu.1\") for expected outcomes"
    ),
    fixed = TRUE
  )
  expect_error(
    summary(fit, target = "pate", pate.style = "var.exp", ci.style = "quant"),
    paste0(refused, "\"pate\" needs"),
    fixed = TRUE
  )
  expect_error(
    summary(fit, target = "sate"),
    paste0(refused, "\"sate\" needs"),
    fixed = TRUE
  )
  expect_true(is.finite(
    summary(fit, target = "pate", pate.style = "var.exp")$estimates$sd
  ))
  ## without a target, the message names no argument the call does not take
  untargeted <- paste0(
    "bartc cannot draw outcomes of a hazard.probit fit. Use extract(fit, \"mu.1\") for ",
    "expected outcomes, or summary(fit, target = \"cate\")"
  )
  expect_error(extract(fit, "y.1"), untargeted, fixed = TRUE)
  expect_error(fitted(fit), untargeted, fixed = TRUE)
})

test_that("a hurdle fit draws at new rows by dbarts, of the variance it has at fixed parameters", {
  ## without a propensity score among the response model's columns, dbarts
  ## predicts at the rows as bartc does
  bartcFit <- fitCat(
    quote(yh),
    family = "hurdle.lognormal",
    method.trt = "none",
    n.chains = 2L,
    n.samples = 4L,
    seed = 3L
  )
  fit <- bartcFit$fit.rsp
  newRows <- catData[1:5, ]
  newRows$z <- 1
  set.seed(11)
  predicted <- predict(bartcFit, newRows, type = "y.1")
  set.seed(11)
  expect_equal(unname(predicted), unname(predict(fit, newRows, type = "ppd")))
  newRows$z <- 0
  set.seed(11)
  predicted <- predict(bartcFit, newRows, type = "y.0")
  set.seed(11)
  expect_equal(unname(predicted), unname(predict(fit, newRows, type = "ppd")))
  expect_equal(dim(predict(bartcFit, newRows, type = "ite")), c(2L * 4L, 5L))
  expect_equal(dim(predict(bartcFit, newRows, type = "y")), c(2L * 4L, 5L))

  ## each posterior draw's parameters are fixed over the copies of a row, so
  ## the draws across the copies are of one hurdle outcome
  copies <- 100000L
  rows <- catData[rep(c(1L, 2L, 3L), each = copies), ]
  set.seed(5)
  draws <- predict(fit, rows, type = "ppd")
  p <- predict(fit, rows, type = "prob")
  f <- predict(fit, rows, type = "bart")
  sigma <- as.vector(extract(fit, "sigma"))
  for (row in 1:3) {
    columns <- (row - 1L) * copies + seq_len(copies)
    expected <- bartCause:::hurdleOutcomeVariance(
      p[, columns[1L]],
      f[, columns[1L]],
      sigma
    )
    observed <- apply(draws[, columns], 1L, var)
    expect_equal(observed, expected, tolerance = 0.05, info = paste("row", row))
  }
})

test_that("a Student t fit draws its outcomes from dbarts' posterior predictive distribution", {
  fit <- fitCat(
    quote(yt),
    family = "student",
    n.chains = 2L,
    n.samples = 25L,
    seed = 3L
  )
  fit.rsp <- fit$fit.rsp
  ## the draws are dbarts' own, from the fit's seed
  assign(".Random.seed", fit$seed, envir = globalenv())
  obs <- extract(fit.rsp, "ppd")
  cf <- extract(fit.rsp, "ppd", sample = "test")
  expect_identical(unname(extract(fit, "y.cf", "all")), unname(cf))
  sign <- 2 * catData$z - 1
  expect_equal(unname(extract(fit, "pate")), rowMeans(t(t(obs - cf) * sign)))

  ## the sds add the variance of t noise, sigma^2 nu / (nu - 2) in a draw of
  ## nu degrees of freedom, to that of the average of the expected values
  outcomeVariance <- as.vector(extract(fit.rsp, "sigma"))^2 *
    fit.rsp$resid.df /
    (fit.rsp$resid.df - 2)
  n.obs <- nrow(catData)
  pate.sd <- sqrt(
    var(rowMeans(extract(fit, "icate", "all"))) +
      2 * mean(outcomeVariance) / n.obs
  )
  mu.cf <- extract(fit, "mu.cf", "all")
  sate <- rowMeans(t((catData$yt - t(mu.cf)) * sign))
  sate.sd <- sqrt(var(sate) + mean(outcomeVariance) / n.obs)
  expect_equal(summary(fit, target = "pate")$estimates$sd, pate.sd)
  expect_equal(summary(fit, target = "sate")$estimates$sd, sate.sd)

  ## a row of counts is drawn by dbarts as one of its units, and inside an
  ## average as the average of its units, as gaussian noise is
  catData$count <- rep(1:3, length.out = n.obs)
  counted <- fitCat(
    quote(yt),
    family = "student",
    weights.rsp = quote(count),
    weights.type = "frequency",
    n.chains = 2L,
    seed = 3L
  )
  assign(".Random.seed", counted$seed, envir = globalenv())
  obs <- extract(counted$fit.rsp, "ppd")
  cf <- extract(counted$fit.rsp, "ppd", sample = "test")
  mu.obs <- extract(counted, "mu.obs", "all")
  mu.cf <- extract(counted, "mu.cf", "all")
  scale <- 1 / sqrt(catData$count)
  average <- (mu.obs + t(t(obs - mu.obs) * scale)) -
    (mu.cf + t(t(cf - mu.cf) * scale))
  expect_equal(unname(extract(counted, "pate")), rowMeans(t(t(average) * sign)))
  expect_true(all(is.finite(unlist(
    summary(counted, ci.style = "quant")$estimates
  ))))

  ## at 2 or fewer degrees of freedom the variance is infinite, and so is the sd
  heavy <- fitCat(quote(yt), family = quote(student(df = 1.5)), seed = 3L)
  expect_warning(
    estimates <- summary(heavy)$estimates,
    "the outcome's variance is infinite in 10 of 10 posterior draws, whose degrees of freedom are 2 or less"
  )
  expect_identical(estimates$sd, Inf)
  expect_warning(
    estimates <- summary(heavy, ci.style = "quant")$estimates,
    "so the sd is infinite$"
  )
  expect_true(all(is.finite(c(estimates$ci.lower, estimates$ci.upper))))
})

test_that("a Student t fit draws at new rows by dbarts, of the variance it has at fixed parameters", {
  bartcFit <- fitCat(
    quote(yt),
    family = quote(student(df = 10)),
    method.trt = "none",
    n.chains = 2L,
    n.samples = 4L,
    seed = 3L
  )
  fit <- bartcFit$fit.rsp
  newRows <- catData[1:5, ]
  for (z in 0:1) {
    newRows$z <- z
    set.seed(11)
    predicted <- predict(bartcFit, newRows, type = paste0("y.", z))
    set.seed(11)
    expect_equal(
      unname(predicted),
      unname(predict(fit, newRows, type = "ppd")),
      info = z
    )
  }
  copies <- 100000L
  rows <- catData[rep(c(1L, 2L), each = copies), ]
  set.seed(5)
  draws <- predict(fit, rows, type = "ppd")
  sigma <- as.vector(extract(fit, "sigma"))
  expected <- sigma^2 * 10 / (10 - 2)
  for (row in 1:2) {
    observed <- apply(draws[, (row - 1L) * copies + seq_len(copies)], 1L, var)
    expect_equal(observed, expected, tolerance = 0.03, info = paste("row", row))
  }
})

test_that("a weighted Student t fit draws new rows at weight 1, with or without the weights", {
  ## a local copy, with the weights as a column; a hurdle fit takes weights of
  ## 0 and 1 only, which hold a row out or keep it
  catData$w <- rep(c(0.25, 4), length.out = nrow(catData))
  bartcFit <- fitCat(
    quote(yt),
    family = "student",
    weights.rsp = quote(w),
    method.trt = "none",
    n.chains = 2L,
    seed = 3L
  )
  fit <- bartcFit$fit.rsp
  newRows <- catData[1:5, ]
  newRows$z <- 1
  for (columns in list(names(newRows), setdiff(names(newRows), "w"))) {
    info <- if ("w" %in% columns) "with the weights" else "without them"
    set.seed(11)
    predicted <- expect_silent(predict(
      bartcFit,
      newRows[columns],
      type = "y.1"
    ))
    set.seed(11)
    expect_equal(
      unname(predicted),
      unname(predict(fit, newRows[columns], type = "ppd", weights = 1)),
      info = info
    )
  }
})

## stan4bart's refusal of a response family, for the form of the route and
## the family it fits that response by
stan4bartRefusal <- function(form, named, want) {
  parametric <- form == "a parametric part"
  paste0(
    "bartc fits a model with ",
    if (parametric) {
      form
    } else {
      "a varying intercept (group.by, with use.ranef = TRUE)"
    },
    " by stan4bart, which fits a 0/1 response by probit and any other response by gaussian, ",
    named,
    ". Give family = \"",
    want,
    "\", or, to fit it by dbarts with method.rsp = \"bart\", ",
    if (parametric) {
      "move the parametric terms into the confounders"
    } else {
      "give use.ranef = FALSE, so that group.by enters as a fixed effect"
    }
  )
}
stan4bartForms <- list(
  "a parametric part" = list(confounders = quote(x2), parametric = quote(x1)),
  "a varying intercept" = list(group.by = quote(country))
)

test_that("a family the route fitting the response cannot fit is refused before any fit", {
  responses <- list(
    nbinom = quote(yn),
    hurdle.lognormal = quote(yh),
    student = quote(yt)
  )
  refusedBy <- function(response, ...) {
    printed <- capture.output(
      refused <- tryCatch(
        fitCat(response, verbose = TRUE, ...),
        error = conditionMessage
      )
    )
    expect_identical(printed, character())
    refused
  }
  for (family in names(responses)) {
    response <- responses[[family]]
    named <- paste0("not family = \"", family, "\"")
    expect_identical(
      refusedBy(
        response,
        family = family,
        confounders = quote(x2),
        parametric = quote(x1)
      ),
      stan4bartRefusal("a parametric part", named, "gaussian"),
      info = family
    )
    expect_identical(
      refusedBy(response, family = family, group.by = quote(country)),
      stan4bartRefusal("a varying intercept", named, "gaussian"),
      info = family
    )
    expect_identical(
      refusedBy(response, family = family, method.rsp = "bcf"),
      paste0(
        "method.rsp = \"bcf\" fits a continuous or binary response only, ",
        named,
        ". Use method.rsp = \"bart\""
      ),
      info = family
    )
    expect_identical(
      refusedBy(response, family = family, crossvalidate = TRUE),
      paste0(
        "crossvalidate fits a continuous or binary response only, ",
        named,
        ". Leave out ",
        "crossvalidate, or give crossvalidate = \"trt\" for the treatment model alone"
      ),
      info = family
    )
  }
  ## a family given in args.rsp, or as a call, is read the same way
  expect_match(
    refusedBy(
      quote(yn),
      args.rsp = list(family = "nbinom"),
      group.by = quote(country)
    ),
    "not family = \"nbinom\"",
    fixed = TRUE
  )
  expect_match(
    refusedBy(quote(yn), family = quote(poisson()), method.rsp = "bcf"),
    "not family = \"poisson\"",
    fixed = TRUE
  )
  ## a continuous or binary family is fit there, and the others elsewhere
  expect_s3_class(
    fitCat(
      quote(yh),
      family = "hurdle.lognormal",
      group.by = quote(country),
      use.ranef = FALSE
    ),
    "bartcFit"
  )
  expect_s3_class(
    fitCat(quote(yh), family = "hurdle.lognormal", crossvalidate = "trt"),
    "bartcFit"
  )
  expect_s3_class(
    fitCat(quote(yb), family = "logistic", method.rsp = "bcf"),
    "bartcFit"
  )
})

test_that("stan4bart fits a 0/1 response by probit and any other by gaussian, and refuses any other family", {
  refusedBy <- function(response, ...) {
    printed <- capture.output(
      refused <- tryCatch(
        fitCat(response, verbose = TRUE, ...),
        error = conditionMessage
      )
    )
    expect_identical(printed, character())
    refused
  }
  ## a 0/1 response: logistic, binomial with any link but probit, and gaussian
  binaryRefused <- list(
    "logistic",
    quote(binomial),
    quote(binomial()),
    quote(stats::binomial()),
    quote(binomial(link = "logit")),
    quote(binomial("cloglog")),
    binomial(),
    "gaussian",
    quote(gaussian()),
    quote(stats::gaussian)
  )
  ## any other response: probit in any spelling, and gaussian with an argument
  continuousRefused <- list(
    "probit",
    quote(binomial("probit")),
    quote(probit()),
    quote(gaussian(link = "log")),
    quote(stats::gaussian("log")),
    quote(gaussian(sigma = fixed(1))),
    "logistic",
    stats::gaussian("log")
  )
  for (form in names(stan4bartForms)) {
    for (family in binaryRefused) {
      named <- paste0("not family = ", bartCause:::familyLabel(family))
      expect_identical(
        do.call(
          refusedBy,
          c(list(quote(yb), family = family), stan4bartForms[[form]]),
          quote = TRUE
        ),
        stan4bartRefusal(form, named, "probit"),
        info = paste(form, named)
      )
    }
    for (family in continuousRefused) {
      named <- paste0("not family = ", bartCause:::familyLabel(family))
      expect_identical(
        do.call(
          refusedBy,
          c(list(quote(y), family = family), stan4bartForms[[form]]),
          quote = TRUE
        ),
        stan4bartRefusal(form, named, "gaussian"),
        info = paste(form, named)
      )
    }
    ## dbarts' gaussian family with a fixed sigma, held in a variable
    sigmaFixed <- dbarts::dbartsFamilies$gaussian(
      sigma = dbarts::dbartsPriors$fixed(1)
    )
    expect_identical(
      do.call(
        refusedBy,
        c(list(quote(y), family = quote(sigmaFixed)), stan4bartForms[[form]]),
        quote = TRUE
      ),
      stan4bartRefusal(form, "not family = sigmaFixed", "gaussian"),
      info = form
    )
    ## args.rsp, which governs, is read the same way
    expect_identical(
      do.call(
        refusedBy,
        c(
          list(
            quote(yb),
            family = "probit",
            args.rsp = quote(list(family = "logistic"))
          ),
          stan4bartForms[[form]]
        ),
        quote = TRUE
      ),
      stan4bartRefusal(form, "not family = \"logistic\"", "probit"),
      info = form
    )
    ## the propensity score model is binary, so it takes probit alone
    parametric <- form == "a parametric part"
    for (family in list("logistic", quote(binomial()), "gaussian")) {
      named <- paste0("not family = ", bartCause:::familyLabel(family))
      expect_identical(
        do.call(
          refusedBy,
          c(
            list(quote(y), args.trt = call("list", family = family)),
            stan4bartForms[[form]]
          ),
          quote = TRUE
        ),
        paste0(
          "bartc fits the propensity score model with ",
          if (parametric) {
            form
          } else {
            "a varying intercept (group.by, with use.ranef = TRUE)"
          },
          " by stan4bart, which fits it by probit, ",
          named,
          " in args.trt. Give family = ",
          "\"probit\" in args.trt, or, to fit it by dbarts, ",
          if (parametric) {
            "move the parametric terms into the confounders"
          } else {
            "give use.ranef = FALSE, so that group.by enters as a fixed effect"
          }
        ),
        info = paste(form, named)
      )
    }
  }

  ## a family stan4bart fits as given is the fit without one, and is not
  ## reported as unused
  skip_if_not_installed("stan4bart")
  quiet <- function(...) {
    fit <- expect_silent(do.call(fitCat, list(...), quote = TRUE))
    summary(fit)$estimates
  }
  binaryAccepted <- list(
    "auto",
    "probit",
    quote(binomial("probit")),
    quote(binomial(link = probit)),
    quote(stats::binomial(link = "probit")),
    binomial("probit"),
    quote(probit())
  )
  continuousAccepted <- list(
    "auto",
    "gaussian",
    quote(gaussian()),
    quote(stats::gaussian()),
    quote(gaussian),
    stats::gaussian(),
    quote(gaussian(link = "identity")),
    quote(stats::gaussian("identity"))
  )
  for (form in names(stan4bartForms)) {
    plain <- do.call(
      quiet,
      c(list(quote(yb), seed = 3L), stan4bartForms[[form]]),
      quote = TRUE
    )
    for (family in binaryAccepted) {
      expect_identical(
        do.call(
          quiet,
          c(
            list(quote(yb), family = family, seed = 3L),
            stan4bartForms[[form]]
          ),
          quote = TRUE
        ),
        plain,
        info = paste(form, bartCause:::familyLabel(family))
      )
    }
    expect_identical(
      do.call(
        quiet,
        c(
          list(quote(yb), args.trt = quote(list(family = "probit")), seed = 3L),
          stan4bartForms[[form]]
        ),
        quote = TRUE
      ),
      plain,
      info = form
    )
    plain <- do.call(
      quiet,
      c(list(quote(y), seed = 3L), stan4bartForms[[form]]),
      quote = TRUE
    )
    for (family in continuousAccepted) {
      expect_identical(
        do.call(
          quiet,
          c(list(quote(y), family = family, seed = 3L), stan4bartForms[[form]]),
          quote = TRUE
        ),
        plain,
        info = paste(form, bartCause:::familyLabel(family))
      )
    }
  }
})

test_that("summary and extract read a fit made with combineChains = TRUE", {
  for (response in list(quote(y), quote(yb), quote(yh), quote(yn))) {
    info <- deparse(response)
    family <- if (identical(response, quote(yn))) {
      "nbinom"
    } else if (identical(response, quote(yh))) {
      "hurdle.lognormal"
    }
    apart <- do.call(
      fitCat,
      list(response, family = family, n.chains = 2L, seed = 3L),
      quote = TRUE
    )
    together <- do.call(
      fitCat,
      list(
        response,
        family = family,
        n.chains = 2L,
        combineChains = TRUE,
        seed = 3L
      ),
      quote = TRUE
    )
    expect_equal(
      dim(extract(together, "icate", "all")),
      c(2L * small$n.samples, nrow(catData)),
      info = info
    )
    expect_equal(
      extract(together, "icate", "all"),
      extract(apart, "icate", "all"),
      info = info
    )
    for (target in c("pate", "sate", "cate")) {
      expect_equal(
        summary(together, target = target)$estimates,
        summary(apart, target = target)$estimates,
        info = paste(info, target)
      )
    }
  }
  ## a count's shape draws lie along combined draws as dbarts combines them
  expect_identical(
    bartCause:::shapeAlong(together, together$mu.hat.obs),
    as.vector(extract(together$fit.rsp, "shape", combineChains = TRUE))
  )
})

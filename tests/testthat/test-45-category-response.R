context("responses of categories and counts")

catData <- formData
catData$yb  <- as.integer(catData$y > median(catData$y))
catData$y12 <- catData$yb + 1L
catData$fb  <- factor(catData$yb, labels = c("no", "yes"))
catData$cb  <- as.character(catData$fb)
catData$y3  <- as.integer(cut(catData$y, quantile(catData$y, c(0, 1 / 3, 2 / 3, 1)), include.lowest = TRUE)) - 1L
catData$o3  <- factor(catData$y3, labels = c("lo", "mid", "hi"), ordered = TRUE)
catData$f3  <- factor(catData$y3, labels = c("lo", "mid", "hi"))
catData$yn  <- rnbinom(nrow(catData), size = 3, mu = exp(1 + 0.5 * catData$x1 + 0.3 * catData$z))
catData$nf  <- 1L - catData$yb
## an ordered factor declaring a level no row holds
catData$o2u <- factor(c("lo", "hi")[catData$yb + 1L], levels = c("lo", "mid", "hi"), ordered = TRUE)

## a fit on catData, the response and the other arguments written as a user
## writes them, quoted; an argument given replaces the small fit's
fitCat <- function(response, confounders = quote(x1 + x2), ...)
  eval(as.call(c(list(quote(bartCause::bartc), response, quote(z), confounders, data = quote(catData)),
                 modifyList(small, list(...)))), parent.frame())

test_that("a two-category response under family = \"ordinal\" is the probit fit of its second category", {
  methods <- c("bart", "bcf", "p.weight", if (requireNamespace("tmle", quietly = TRUE)) "tmle")
  for (method in methods) {
    probit <- fitCat(quote(yb), method.rsp = method, family = "probit", seed = 3L)
    for (response in list(quote(yb), quote(y12), quote(fb), quote(cb))) {
      info <- paste(method, deparse(response))
      ordinal <- fitCat(response, method.rsp = method, family = "ordinal", seed = 3L)
      expect_identical(summary(ordinal)$estimates, summary(probit)$estimates, info = info)
      expect_identical(extract(ordinal, "icate"), extract(probit, "icate"), info = info)
      expect_equal(ordinal$fit.rsp$family, "probit", info = info)
      ## the call kept is the one written
      expect_equal(ordinal$call$family, "ordinal", info = info)
    }
  }
  ## every estimand, the posterior predictive draws of the outcome included
  for (estimand in c("ate", "att", "atc")) {
    probit <- fitCat(quote(yb), estimand = estimand, seed = 5L)
    ordinal <- fitCat(quote(fb), estimand = estimand, family = "ordinal", seed = 5L)
    for (target in c("pate", "sate", "cate"))
      expect_identical(summary(ordinal, target = target)$estimates, summary(probit, target = target)$estimates,
                       info = paste(estimand, target))
    expect_identical(extract(ordinal, "y.1"), extract(probit, "y.1"), info = estimand)
  }
  ## several chains, common support, and the family in args.rsp, written out
  ## or as a list's value, as a string or dbarts's constructor
  probit <- fitCat(quote(yb), n.chains = 2L, commonSup.rule = "sd", seed = 7L)
  args <- list(family = "ordinal")
  for (given in list(list(family = quote(ordinal())),
                     list(args.rsp = quote(list(family = "ordinal"))),
                     list(args.rsp = quote(list(family = ordinal()))),
                     list(args.rsp = quote(args)))) {
    ordinal <- do.call(fitCat, c(list(quote(y12), n.chains = 2L, commonSup.rule = "sd", seed = 7L), given), quote = TRUE)
    expect_identical(summary(ordinal)$estimates, summary(probit)$estimates, info = deparse(given))
    expect_identical(ordinal$commonSup.sub, probit$commonSup.sub, info = deparse(given))
  }
  ## new rows need no response
  probit <- fitCat(quote(yb), seed = 9L)
  ordinal <- fitCat(quote(fb), family = "ordinal", seed = 9L)
  newdata <- catData[1:5, c("x1", "x2", "z")]
  expect_identical(predict(ordinal, newdata, type = "icate"), predict(probit, newdata, type = "icate"))
})

test_that("the two-category response is fit as probit by stan4bart", {
  skip_if_not_installed("stan4bart")
  probit <- fitCat(quote(yb), confounders = quote(x2), parametric = quote(x1), seed = 3L)
  ordinal <- fitCat(quote(y12), confounders = quote(x2), parametric = quote(x1), family = "ordinal", seed = 3L)
  expect_identical(summary(ordinal)$estimates, summary(probit)$estimates)
  expect_true(bartCause:::responseIsBinary(ordinal))
  ## a two-category factor or character response is binary there without a
  ## family, as on the dbarts route, with a parametric part or a varying
  ## intercept
  for (response in list(quote(fb), quote(cb))) {
    binary <- fitCat(response, confounders = quote(x2), parametric = quote(x1), seed = 3L)
    expect_identical(summary(binary)$estimates, summary(probit)$estimates, info = deparse(response))
  }
  probit <- fitCat(quote(yb), group.by = quote(country), seed = 3L)
  binary <- fitCat(quote(fb), group.by = quote(country), seed = 3L)
  expect_identical(summary(binary)$estimates, summary(probit)$estimates)
})

test_that("a response of three or more categories is refused before any model is fit", {
  ordered <- "bartc cannot fit a response of 3 ordered categories, which has no single treatment effect"
  unordered <- "bartc cannot fit a response of 3 categories, which has no single treatment effect"
  cases <- list(list(quote(y3), family = "ordinal", message = ordered, example = "y3 >= 1"),
                list(quote(o3), family = "ordinal", message = ordered, example = "o3 >= \"mid\""),
                ## dbarts fits an ordered factor of three or more levels as
                ## ordinal and an unordered one as multinomial
                list(quote(o3), message = ordered, example = "o3 >= \"mid\""),
                list(quote(f3), message = unordered, example = "f3 == \"hi\""),
                list(quote(f3), family = "multinomial", message = unordered, example = "f3 == \"hi\""),
                list(quote(yb), family = "multinomial", message = "bartc does not fit family = \"multinomial\"",
                     example = "leave out family"))
  for (case in cases) for (method in c("bart", "bcf", "tmle", "p.weight")) {
    info <- paste(deparse(case[[1L]]), case$family, method)
    args <- c(list(case[[1L]], method.rsp = method, verbose = TRUE), case["family"])
    printed <- capture.output(refused <- tryCatch(do.call(fitCat, args, quote = TRUE), error = identity))
    expect_is(refused, "error", info = info)
    expect_match(conditionMessage(refused), case$message, fixed = TRUE, info = info)
    expect_match(conditionMessage(refused), case$example, fixed = TRUE, info = info)
    ## nothing was fit
    expect_identical(printed, character(), info = info)
  }
  expect_error(fitCat(quote(o3), confounders = quote(x2), parametric = quote(x1)), ordered, fixed = TRUE)
  expect_error(fitCat(quote(x1), family = "ordinal"), "family = \"ordinal\" needs a response of categories")
  ## the response is named as written
  written <- tryCatch(eval(as.call(c(list(quote(bartCause::bartc), quote(catData$o3), quote(catData$z),
                                          quote(catData$x1)), small))), error = identity)
  expect_match(conditionMessage(written), "response = catData$o3 >= \"mid\"", fixed = TRUE)
})

test_that("a factor outcome's categories are the levels in use among the rows fit", {
  ## the declared level no row holds does not count, with or without a family
  binaryFit <- function(family) fitCat(quote(yb), family = if (identical(family, "ordinal")) "probit" else family, seed = 3L)
  for (family in list(NULL, "probit", "logistic", "ordinal")) {
    info <- format(family)
    declared <- fitCat(quote(o2u), family = family, seed = 3L)
    expect_identical(summary(declared)$estimates, summary(binaryFit(family))$estimates, info = info)
    expect_true(bartCause:::responseIsBinary(declared), info = info)
  }
  ## a subset that leaves two of three levels in use fits as the effect on the second in use
  catData$f3s <- factor(c("lo", "mid", "hi")[catData$y3 + 1L], levels = c("lo", "mid", "hi"))
  catData$yhi <- as.integer(catData$f3s == "hi")
  for (family in list(NULL, "ordinal")) {
    info <- format(family)
    fromSubset <- do.call(fitCat, list(quote(f3s), family = family, subset = quote(f3s != "mid"), seed = 3L), quote = TRUE)
    binary <- do.call(fitCat, list(quote(yhi), subset = quote(f3s != "mid"), seed = 3L), quote = TRUE)
    expect_identical(summary(fromSubset)$estimates, summary(binary)$estimates, info = info)
  }
  ## binomial, glm's binary family, reads the levels in use as the others do
  for (family in list("binomial", quote(binomial()), quote(binomial("probit")))) {
    viaBinomial <- do.call(fitCat, list(quote(f3s), family = family, subset = quote(f3s != "mid"), seed = 3L), quote = TRUE)
    plain <- do.call(fitCat, list(quote(f3s), family = "logistic", subset = quote(f3s != "mid"), seed = 3L), quote = TRUE)
    expect_equal(dim(extract(viaBinomial, "icate")), dim(extract(plain, "icate")), info = deparse(family))
    expect_true(bartCause:::responseIsBinary(viaBinomial), info = deparse(family))
  }
  ## a character response of one value is left to the fit, as it was
  catData$c1 <- "a"
  one <- tryCatch(suppressWarnings(fitCat(quote(c1), seed = 3L)), error = conditionMessage)
  expect_false(is.character(one) && grepl("has one category among the rows fit", one, fixed = TRUE))
  ## three in use are refused as before, without the hint that no longer applies
  refused <- tryCatch(fitCat(quote(f3s)), error = conditionMessage)
  expect_match(refused, "bartc cannot fit a response of 3 categories, which has no single treatment effect", fixed = TRUE)
  expect_false(grepl("droplevels", refused, fixed = TRUE))
  ## one in use has no effect to estimate, and says so
  for (family in list(NULL, "ordinal")) {
    one <- tryCatch(do.call(fitCat, list(quote(f3s), family = family, subset = quote(f3s == "lo")), quote = TRUE),
                    error = conditionMessage)
    expect_identical(one, "the response f3s has one category among the rows fit, \"lo\". bartc needs two",
                     info = format(family))
  }
})

test_that("a matrix response is refused before any model is fit", {
  for (family in list(NULL, "logistic")) {
    printed <- capture.output(refused <- tryCatch(do.call(fitCat, list(quote(cbind(yb, nf)), family = family,
                                                                       verbose = TRUE), quote = TRUE),
                                                  error = identity))
    expect_match(conditionMessage(refused), paste0("bartc takes a response of one column, and cbind(yb, nf) has 2 ",
                                                   "columns. A matrix response is not supported"), fixed = TRUE)
    expect_identical(printed, character())
  }
})

test_that("a negative binomial fit draws counts from its posterior predictive distribution", {
  for (family in list("nbinom", quote(nbinom(shape = 3)))) {
    info <- deparse(family)
    fit <- fitCat(quote(yn), family = family, n.chains = 2L, n.samples = 50L, seed = 3L)
    expect_false(bartCause:::responseIsBinary(fit), info = info)
    y.1 <- extract(fit, "y.1")
    expect_false(anyNA(y.1), info = info)
    expect_true(all(y.1 >= 0 & y.1 == round(y.1)), info = info)
    expect_error(extract(fit, "sigma"), "count response model does not have a residual standard deviation",
                 info = info)
    ## the draws are dbarts' own posterior predictive draws
    set.seed(11)
    drawn <- bartCause:::sampleFromPPD(fit, fit$mu.hat.obs)
    set.seed(11)
    expect_identical(unname(drawn), unname(extract(fit$fit.rsp, "ppd", combineChains = FALSE)), info = info)
    ## the sds add the negative binomial variance mu + mu^2 / shape of each
    ## draw to that of the average of the expected values
    shape <- as.vector(extract(fit$fit.rsp, "shape", combineChains = TRUE))
    mu.obs <- extract(fit, "mu.obs", "all")
    mu.cf  <- extract(fit, "mu.cf", "all")
    n.obs <- nrow(catData)
    pate.sd <- sqrt(var(rowMeans(extract(fit, "icate", "all"))) +
                    mean(colMeans(mu.obs + mu.obs^2 / shape + mu.cf + mu.cf^2 / shape)) / n.obs)
    sate <- rowMeans(t((catData$yn - t(mu.cf)) * (2 * catData$z - 1)))
    sate.sd <- sqrt(var(sate) + mean(colMeans(mu.cf + mu.cf^2 / shape)) / n.obs)
    expect_equal(summary(fit, target = "pate")$estimates$sd, pate.sd, info = info)
    expect_equal(summary(fit, target = "sate")$estimates$sd, sate.sd, info = info)
    ## the outcome's noise adds to the uncertainty of the expected values
    cate <- summary(fit, target = "cate")$estimates
    for (target in c("pate", "sate")) {
      for (ci.style in c("norm", "quant", "hpd")) {
        estimates <- summary(fit, target = target, ci.style = ci.style)$estimates
        expect_true(all(is.finite(unlist(estimates))), info = paste(info, target, ci.style))
      }
    }
    expect_true(summary(fit, target = "pate")$estimates$sd > cate$sd, info = info)
  }
})

test_that("a hurdle fit, whose outcomes bartc does not draw, says so rather than draw them as binary", {
  hurdleData <- catData
  hurdleData$yh <- ifelse(hurdleData$y > 0, exp(hurdleData$y), 0)
  fit <- eval(as.call(c(list(quote(bartCause::bartc), quote(yh), quote(z), quote(x1 + x2), data = quote(hurdleData)),
                        modifyList(small, list(family = "hurdle.lognormal", seed = 3L)))))
  expect_false(bartCause:::responseIsBinary(fit))
  cate <- summary(fit, target = "cate")$estimates
  expect_true(is.finite(cate$estimate))
  ## a pate read from the expected values alone needs no draws of the outcome
  pate <- summary(fit, target = "pate", pate.style = "var.exp")$estimates
  expect_equal(pate$estimate, cate$estimate)
  expect_true(pate$sd > cate$sd)
  refused <- "bartc cannot draw outcomes of a hurdle.lognormal fit, which target = "
  expect_error(summary(fit), paste0(refused, "\"pate\" needs"), fixed = TRUE)
  expect_error(summary(fit, target = "pate", pate.style = "var.exp", ci.style = "quant"),
               paste0(refused, "\"pate\" needs"), fixed = TRUE)
  for (ci.style in c("norm", "quant"))
    expect_error(summary(fit, target = "sate", ci.style = ci.style), paste0(refused, "\"sate\" needs"), fixed = TRUE)
  expect_error(summary(fit), paste0(refused, "\"pate\" needs. Use target = \"cate\", or pate.style = \"var.exp\" ",
                                    "with ci.style = \"norm\", or extract(fit, \"mu.1\") for expected outcomes"),
               fixed = TRUE)
  ## without a target, the message names no argument the call does not take
  untargeted <- paste0("bartc cannot draw outcomes of a hurdle.lognormal fit. Use extract(fit, \"mu.1\") for ",
                       "expected outcomes, or summary(fit, target = \"cate\")")
  expect_error(extract(fit, "y.1"), untargeted, fixed = TRUE)
  expect_error(fitted(fit), untargeted, fixed = TRUE)
  expect_error(extract(fit, "sigma"), "bartc does not extract a residual standard deviation (sigma) from a hurdle",
               fixed = TRUE)
})

test_that("summary and extract read a fit made with combineChains = TRUE", {
  for (response in list(quote(y), quote(yb), quote(yn))) {
    info <- deparse(response)
    family <- if (identical(response, quote(yn))) "nbinom"
    apart <- do.call(fitCat, list(response, family = family, n.chains = 2L, seed = 3L), quote = TRUE)
    together <- do.call(fitCat, list(response, family = family, n.chains = 2L, combineChains = TRUE, seed = 3L),
                        quote = TRUE)
    expect_equal(dim(extract(together, "icate", "all")), c(2L * small$n.samples, nrow(catData)), info = info)
    expect_equal(extract(together, "icate", "all"), extract(apart, "icate", "all"), info = info)
    for (target in c("pate", "sate", "cate"))
      expect_equal(summary(together, target = target)$estimates, summary(apart, target = target)$estimates,
                   info = paste(info, target))
  }
  ## a count's shape draws lie along combined draws as dbarts combines them
  expect_identical(bartCause:::shapeAlong(together, together$mu.hat.obs),
                   as.vector(extract(together$fit.rsp, "shape", combineChains = TRUE)))
})

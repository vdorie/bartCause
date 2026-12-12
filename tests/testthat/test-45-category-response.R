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
  expect_true(is.finite(summary(fit, target = "cate")$estimates$estimate))
  for (target in c("pate", "sate"))
    expect_error(summary(fit, target = target),
                 paste0("bartc does not draw outcomes of a hurdle.lognormal response, which target = \"", target,
                        "\" needs"), fixed = TRUE)
  expect_error(extract(fit, "y.1"), "bartc does not draw outcomes of a hurdle.lognormal response", fixed = TRUE)
})

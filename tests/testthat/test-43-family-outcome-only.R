context("family sets the response model only")

famData <- formData
famData$yb <- as.integer(famData$y > median(famData$y))

## the fit of a binary response, as the helper's fit is of a continuous one
fitBinary <- function(...) {
  eval(
    as.call(c(
      list(
        quote(bartCause::bartc),
        quote(yb),
        quote(z),
        quote(x1 + x2),
        data = quote(famData)
      ),
      small,
      list(...)
    )),
    parent.frame()
  )
}

## the fit's warnings, with the fit
fitWarned <- function(..., binary = FALSE) {
  warned <- character()
  result <- withCallingHandlers(
    if (binary) fitBinary(...) else fit(...),
    warning = function(w) {
      warned <<- c(warned, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  list(fit = result, warned = warned)
}

test_that("a family in the call reaches the response fit and not a BART propensity fit", {
  with <- fitWarned(family = "gaussian", seed = 3L)
  without <- fitWarned(seed = 3L)
  expect_equal(with$warned, character())
  expect_equal(with$fit$fit.rsp$call$family, "gaussian")
  expect_null(with$fit$fit.trt$call$family)
  ## the propensity model is the one fit without a family
  expect_identical(with$fit$p.score, without$fit$p.score)
  expect_true(all(with$fit$p.score > 0 & with$fit$p.score < 1))
})

test_that("a family in the call is not read by a glm propensity fit", {
  without <- fitWarned(method.trt = "glm", seed = 3L, binary = TRUE)
  for (family in c("gaussian", "logistic", "probit")) {
    given <- fitWarned(
      method.trt = "glm",
      family = family,
      seed = 3L,
      binary = TRUE
    )
    expect_equal(given$warned, character(), info = family)
    expect_identical(given$fit$p.score, without$fit$p.score, info = family)
  }
  expect_equal(family(without$fit$fit.trt)$family, "binomial")
})

test_that("args.trt gives the propensity model its own family", {
  both <- fitWarned(
    family = "gaussian",
    args.trt = quote(list(family = "logistic")),
    seed = 3L
  )
  expect_equal(both$warned, character())
  expect_equal(both$fit$fit.rsp$call$family, "gaussian")
  expect_equal(both$fit$fit.trt$call$family, "logistic")
  probit <- fitWarned(
    method.trt = "glm",
    family = "gaussian",
    args.trt = quote(list(family = binomial(link = "probit"))),
    seed = 3L
  )
  expect_equal(probit$warned, character())
  expect_equal(family(probit$fit$fit.trt)$link, "probit")
})

test_that("a family in the call that args.rsp takes the place of reaches no fit, and is named", {
  for (method.trt in c("bart", "glm", "none")) {
    fitted <- fitWarned(
      method.trt = method.trt,
      family = "logistic",
      args.rsp = quote(list(family = "gaussian"))
    )
    expect_equal(
      fitted$warned,
      "arguments not used: 'family' (args.rsp gives 'family', which governs in the response fit)",
      info = method.trt
    )
  }
})

test_that("an args.trt entry where there is no propensity model to fit is named", {
  tree <- "(method.trt = \"none\" fits no propensity model)"
  expect_equal(
    fitWarned(method.trt = "none", args.trt = quote(list(n.trees = 5L)))$warned,
    paste0("arguments not used: 'n.trees' ", tree)
  )
  expect_equal(
    fitWarned(
      method.trt = "none",
      args.trt = quote(list(family = "logistic", k = 2))
    )$warned,
    paste0("arguments not used: 'family', 'k' ", tree)
  )
  given <- fitWarned(
    method.trt = rep(0.5, nrow(formData)),
    args.trt = quote(list(n.trees = 5L))
  )
  expect_equal(
    given$warned,
    "arguments not used: 'n.trees' (the propensity scores are given, so no propensity model is fit)"
  )
  ## an entry of NULL gives nothing, and is not named
  expect_equal(
    fitWarned(
      method.trt = "none",
      args.trt = quote(list(n.trees = NULL))
    )$warned,
    character()
  )
  expect_equal(
    fitWarned(
      method.trt = "none",
      args.trt = quote(list(n.trees = NULL, k = 2))
    )$warned,
    paste0("arguments not used: 'k' ", tree)
  )
  ## the same under a glm propensity model, which names the others
  expect_equal(
    fitWarned(
      method.trt = "glm",
      args.trt = quote(list(n.trees = NULL))
    )$warned,
    character()
  )
  expect_equal(
    fitWarned(
      method.trt = "glm",
      args.trt = quote(list(n.trees = NULL, k = 2))
    )$warned,
    "arguments not used: 'k' (not an argument of the glm propensity model)"
  )
  ## an empty list has nothing to name
  expect_equal(
    fitWarned(method.trt = "none", args.trt = list())$warned,
    character()
  )
})

test_that("an argument bcf does not take is named in bcf's wording", {
  warned <- fitWarned(method.rsp = "bcf", kappa = 1)$warned
  expect_equal(
    warned,
    "arguments not used: 'kappa' (not an argument of dbarts::dbarts or dbartsControl)"
  )
  ## named once where the BART propensity fit gives its own reason as well
  once <- fitWarned(method.rsp = "bcf", rngKind = "Mersenne-Twister")$warned
  expect_equal(
    once,
    "arguments not used: 'rngKind' (dbarts 1.0-0 has no choice of random number generator)"
  )
})

## the two routes stan4bart fits: a varying intercept (group.by) and a
## parametric part
stan4bartForms <- list(
  group.by = list(group.by = quote(country)),
  parametric = list(parametric = quote(x1))
)

## a fit on the stan4bart route, with its warnings; the family and the rest as
## a user writes them, quoted
fitS4b <- function(response, form, ...) {
  warned <- character()
  result <- withCallingHandlers(
    eval(
      as.call(c(
        list(
          quote(bartCause::bartc),
          response,
          quote(z),
          if (form == "parametric") quote(x2) else quote(x1 + x2),
          data = quote(famData)
        ),
        modifyList(small, c(stan4bartForms[[form]], list(...)))
      )),
      parent.frame()
    ),
    warning = function(w) {
      warned <<- c(warned, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  list(fit = result, warned = warned)
}

## the family and link a stan4bart fit was made with
fitsAs <- function(fit) paste(fit$family$family, fit$family$link)

test_that("a family written for the response reaches stan4bart as written, on both routes", {
  skip_on_cran()
  skip_if_not_installed("stan4bart")
  binary <- list(
    list(NULL, "binomial probit"),
    list("auto", "binomial probit"),
    list("probit", "binomial probit"),
    list("logistic", "binomial logit"),
    list(quote(binomial), "binomial logit"),
    list(quote(binomial()), "binomial logit"),
    list(quote(binomial("logit")), "binomial logit"),
    list(quote(binomial("probit")), "binomial probit"),
    list(quote(probit()), "binomial probit"),
    list("gaussian", "gaussian identity")
  )
  for (form in names(stan4bartForms)) {
    for (entry in binary) {
      family <- entry[[1L]]
      info <- paste(form, deparse(family))
      given <- if (is.null(family)) list() else list(family = family)
      made <- do.call(fitS4b, c(list(quote(yb), form), given), quote = TRUE)
      expect_identical(made$warned, character(), info = info)
      expect_identical(fitsAs(made$fit$fit.rsp), entry[[2L]], info = info)
      ## the family is in the fit's call as written, not as a value; "auto"
      ## says to follow the response, as no family does
      expect_identical(
        made$fit$fit.rsp$call$family,
        if (identical(family, "auto")) NULL else family,
        info = info
      )
    }
    ## a continuous response
    for (family in list("gaussian", quote(gaussian()), quote(gaussian))) {
      info <- paste(form, deparse(family))
      made <- fitS4b(quote(y), form, family = family)
      expect_identical(made$warned, character(), info = info)
      expect_identical(
        fitsAs(made$fit$fit.rsp),
        "gaussian identity",
        info = info
      )
    }
  }
})

test_that("the response's family in args.rsp governs on the stan4bart route", {
  skip_on_cran()
  skip_if_not_installed("stan4bart")
  for (form in names(stan4bartForms)) {
    made <- fitS4b(
      quote(yb),
      form,
      family = "probit",
      args.rsp = quote(list(family = "logistic"))
    )
    ## the call's family is the one named as not read
    expect_identical(
      made$warned,
      "arguments not used: 'family' (args.rsp gives 'family', which governs in the response fit)",
      info = form
    )
    expect_identical(fitsAs(made$fit$fit.rsp), "binomial logit", info = form)
  }
})

test_that("a two-level ordinal response is the binary probit model on the stan4bart route", {
  skip_on_cran()
  skip_if_not_installed("stan4bart")
  famData$fb <- factor(famData$yb, labels = c("no", "yes"))
  for (form in names(stan4bartForms)) {
    for (response in list(quote(yb), quote(fb))) {
      for (given in list(
        list(family = "ordinal"),
        list(family = quote(ordinal())),
        list(args.rsp = quote(list(family = "ordinal"))),
        list(family = "logistic", args.rsp = quote(list(family = "ordinal")))
      )) {
        info <- paste(form, deparse(response), deparse(given))
        made <- do.call(fitS4b, c(list(response, form), given), quote = TRUE)
        expect_identical(made$warned, character(), info = info)
        expect_identical(
          fitsAs(made$fit$fit.rsp),
          "binomial probit",
          info = info
        )
        expect_identical(
          made$fit$fit.rsp$call$family,
          quote(binomial("probit")),
          info = info
        )
      }
    }
  }
})

test_that("a family stan4bart cannot fit reaches its own refusal, before any fit", {
  skip_on_cran()
  skip_if_not_installed("stan4bart")
  refusals <- list(
    list("nbinom", "stan4bart cannot fit family \"nbinom\""),
    list("student", "stan4bart cannot fit family \"student\""),
    list(quote(poisson()), "stan4bart cannot fit family"),
    list(quote(binomial("cloglog")), "stan4bart fits binomial with link"),
    list(quote(gaussian(link = "log")), "stan4bart fits gaussian with link"),
    list(quote(gaussian(sigma = fixed(1))), "prior_aux"),
    list(quote(gaussian(sigma = chisq(3, 0.9))), "prior_aux")
  )
  for (form in names(stan4bartForms)) {
    for (entry in refusals) {
      info <- paste(form, deparse(entry[[1L]]))
      made <- tryCatch(
        fitS4b(quote(yb), form, family = entry[[1L]]),
        error = conditionMessage
      )
      expect_true(is.character(made), info = info)
      expect_match(made, entry[[2L]], fixed = TRUE, info = info)
      ## the refusal is stan4bart's, not R's about an argument
      expect_false(grepl("unused argument", made, fixed = TRUE), info = info)
    }
    ## the same refusal from args.rsp
    expect_match(
      tryCatch(
        fitS4b(quote(yb), form, args.rsp = quote(list(family = "nbinom"))),
        error = conditionMessage
      ),
      "stan4bart cannot fit family \"nbinom\"",
      fixed = TRUE
    )
  }
})

test_that("args.trt's family reaches stan4bart's propensity model as written", {
  skip_on_cran()
  skip_if_not_installed("stan4bart")
  for (form in names(stan4bartForms)) {
    plain <- fitS4b(quote(yb), form)
    expect_identical(fitsAs(plain$fit$fit.trt), "binomial probit", info = form)
    for (entry in list(
      list("probit", "binomial probit"),
      list("logistic", "binomial logit"),
      list(quote(binomial()), "binomial logit"),
      list(quote(binomial("probit")), "binomial probit"),
      list("ordinal", "binomial probit")
    )) {
      info <- paste(form, deparse(entry[[1L]]))
      made <- fitS4b(
        quote(yb),
        form,
        family = "gaussian",
        args.trt = call("list", family = entry[[1L]])
      )
      expect_identical(made$warned, character(), info = info)
      expect_identical(fitsAs(made$fit$fit.trt), entry[[2L]], info = info)
      ## the response model keeps the call's own family
      expect_identical(
        fitsAs(made$fit$fit.rsp),
        "gaussian identity",
        info = info
      )
    }
    ## the propensity model is binary, so a family that is not is refused
    for (family in list(
      "gaussian",
      "nbinom",
      quote(gaussian(sigma = fixed(1)))
    )) {
      expect_error(
        fitS4b(quote(yb), form, args.trt = call("list", family = family)),
        "but the treatment is binary",
        info = paste(form, deparse(family))
      )
    }
  }
})

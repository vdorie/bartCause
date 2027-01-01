context("semiparametric models fit with stan4bart")

source(system.file("common", "friedmanData.R", package = "bartCause"))

testData <- generateFriedmanData(100, ranef = TRUE, causal = TRUE)

test.df <- with(testData, data.frame(x, y, z, g.1))

test_that("semiparametric models are consistent with each other", {
  # Because this is not documented, to enable this test execute from R
  #   Sys.setenv(NOT_CRAN = "true")
  # or from shell
  #   export NOT_CRAN=true
  skip_on_cran()
  skip_if_not_installed("stan4bart")

  seed <- 0
  fit1 <- bartc(
    y,
    z,
    X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9 + X10,
    group.by = g.1,
    seed = seed,
    data = test.df,
    verbose = FALSE,
    n.threads = 2L
  )

  summary1 <- summary(fit1)

  fit2 <- bartc(
    y,
    z,
    X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9 + X10,
    parametric = (1 | g.1),
    seed = seed,
    data = test.df,
    verbose = FALSE,
    n.threads = 2L
  )

  summary2 <- summary(fit2)

  expect_true(inherits(fit2$fit.trt, "stan4bartFit"))
  expect_equal(
    fit2$fit.trt$call$formula,
    str2lang(
      "z ~ (1 | g.1) + bart(X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9 + X10)"
    )
  )
  data_frame <- test.df[setdiff(names(test.df), "y")]
  fit_frame <- fit2$fit.trt$frame[names(data_frame)]
  expect_equal(fit_frame, data_frame)

  expect_true(inherits(fit2$fit.rsp, "stan4bartFit"))
  expect_equal(
    fit2$fit.rsp$call$formula,
    str2lang(
      "y ~ z + ps + (1 | g.1) + bart(X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9 + X10 + ps + z)"
    )
  )
  expect_equal(fit2$fit.rsp$frame[names(test.df)], test.df)

  fit3 <- bartc(
    y,
    z,
    X1 + X2 + X3 + X5 + X6 + X7 + X8 + X9 + X10,
    parametric = X4 + (1 | g.1),
    seed = seed,
    data = test.df,
    verbose = FALSE,
    n.threads = 2L
  )

  summary3 <- summary(fit3)
  expect_true(inherits(fit3$fit.trt, "stan4bartFit"))
  expect_equal(
    fit3$fit.trt$call$formula,
    str2lang(
      "z ~ X4 + (1 | g.1) + bart(X1 + X2 + X3 + X5 + X6 + X7 + X8 + X9 + X10)"
    )
  )
  data_frame <- test.df[setdiff(names(test.df), "y")]
  fit_frame <- fit3$fit.trt$frame[names(data_frame)]
  expect_equal(fit_frame, data_frame)

  expect_true(inherits(fit3$fit.rsp, "stan4bartFit"))
  expect_equal(
    fit3$fit.rsp$call$formula,
    str2lang(
      "y ~ z + ps + (X4 + (1 | g.1)) + bart(X1 + X2 + X3 + X5 + X6 + X7 + X8 + X9 + X10 + ps + z)"
    )
  )
  expect_equal(fit3$fit.rsp$frame[names(test.df)], test.df)

  expect_in_range <- function(x, r) expect_true(all(x >= r[1L] & x <= r[2L]))

  # ranges re-baselined for dbarts 1.0-0 (the stan4bart structSize fix shifted the
  # semiparametric draws) and kept wide for cross-platform statistical variation;
  # observed at seed 0: estimate 5.26 / 5.61 / 4.94, sd 0.75 / 1.11 / 1.02 (true ATE = 5)
  expect_in_range(summary1$estimates$estimate, c(4.5, 6.0))
  expect_in_range(summary2$estimates$estimate, c(4.5, 6.0))
  expect_in_range(summary3$estimates$estimate, c(4.5, 6.0))

  expect_in_range(summary1$estimates$sd, c(0.55, 1.4))
  expect_in_range(summary2$estimates$sd, c(0.55, 1.4))
  expect_in_range(summary3$estimates$sd, c(0.55, 1.4))
})

test_that("semiparametric model does not have constant treatment effect", {
  skip_if_not_installed("stan4bart")

  p.score <- fitted(glm(
    z ~ X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9 + X10,
    data = test.df,
    family = binomial
  ))

  fit <- bartc(
    y,
    z,
    X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9 + X10,
    parametric = (1 | g.1),
    seed = 0,
    data = test.df,
    method.trt = p.score,
    iter = 20,
    warmup = 10,
    chains = 1,
    verbose = FALSE
  )

  icate <- extract(fit, type = "icate")
  # a constant effect is the same for every row, to rounding; over 40 seeds this
  # sd runs from 0.15 to 1.9
  expect_true(sd(colMeans(icate)) > 0.01)
})

test_that("semiparametric predict works", {
  skip_if_not_installed("stan4bart")

  fit <- bartc(
    y,
    z,
    X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9 + X10,
    parametric = (1 | g.1),
    seed = 0,
    data = test.df,
    verbose = FALSE,
    iter = 10,
    warmup = 3,
    chains = 2,
    bart_args = list(keepTrees = TRUE, n.trees = 7)
  )

  expect_true(is.finite(fitted(fit)))

  p.score.train <- extract(fit, type = "p.score")
  p.score.test <- predict(fit, test.df, type = "p.score")

  expect_true(sqrt(mean((p.score.train - p.score.test)^2)) <= 1e-10)

  icate.train <- extract(fit, type = "icate")
  icate.test <- predict(fit, test.df, type = "icate")

  expect_true(sqrt(mean((icate.train - icate.test)^2)) <= 1e-10)
})

test_that("refit works with common support", {
  skip_on_cran()
  skip_if_not_installed("stan4bart")

  sdcut <- 0.5
  chisqcut <- 0.3

  fit_sd <- bartc(
    y,
    z,
    X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9 + X10,
    parametric = (1 | g.1),
    data = test.df,
    verbose = FALSE,
    n.threads = 2L,
    seed = 5,
    commonSup.rule = "sd",
    commonSup.cut = sdcut
  )

  fit_chisq <- bartc(
    y,
    z,
    X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9 + X10,
    parametric = (1 | g.1),
    data = test.df,
    verbose = FALSE,
    n.threads = 2L,
    seed = 5,
    commonSup.rule = "chisq",
    commonSup.cut = chisqcut
  )

  refit_chisq <- refit(
    fit_chisq,
    commonSup.rule = "chisq",
    commonSup.cut = chisqcut
  )

  refit_sd <- refit(fit_sd, commonSup.rule = "sd", commonSup.cut = sdcut)

  expect_equal(fit_sd$commonSup.sub, refit_sd$commonSup.sub)
  expect_equal(fit_chisq$commonSup.sub, refit_chisq$commonSup.sub)
})


test_that("dbarts sampling arguments reach stan4bart", {
  skip_if_not_installed("stan4bart")

  fit <- bartc(
    y,
    z,
    X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9 + X10,
    group.by = g.1,
    data = test.df,
    verbose = FALSE,
    seed = 0,
    n.samples = 7L,
    n.burn = 3L,
    n.chains = 2L,
    n.trees = 5L,
    k = 2.5
  )

  for (component in list(fit$fit.rsp, fit$fit.trt)) {
    expect_true(inherits(component, "stan4bartFit"))
    # stan4bart's iter includes the warmup that dbarts' n.samples excludes
    expect_equal(component$call$iter, 10L)
    expect_equal(component$call$warmup, 3L)
    expect_equal(component$call$chains, 2L)
    expect_equal(component$call$bart_args, quote(list(n.trees = 5L, k = 2.5)))
    expect_equal(dim(component$parametric)[2L:3L], c(7L, 2L))
  }
  expect_equal(dim(fit$mu.hat.obs), c(2L, 7L, nrow(test.df)))

  # arguments written in stan4bart's own vocabulary win over the mapping, and
  # the setting of the trees that no fit uses is named
  expect_warning(
    fit <- bartc(
      y,
      z,
      X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9 + X10,
      group.by = g.1,
      data = test.df,
      verbose = FALSE,
      seed = 0,
      n.samples = 7L,
      n.burn = 3L,
      n.chains = 2L,
      n.trees = 5L,
      iter = 12L,
      warmup = 4L,
      chains = 3L,
      bart_args = list(n.trees = 6L)
    ),
    "'n.trees' \\(bart_args gives 'n.trees', which governs\\)"
  )

  expect_equal(fit$fit.rsp$call$iter, 12L)
  expect_equal(fit$fit.rsp$call$warmup, 4L)
  expect_equal(fit$fit.rsp$call$chains, 3L)
  expect_equal(fit$fit.rsp$call$bart_args, quote(list(n.trees = 6L)))
  expect_equal(dim(fit$mu.hat.obs), c(3L, 8L, nrow(test.df)))
})

test_that("stan4bart runs as many chains at once as n.threads allows, and is handed no seed", {
  skip_if_not_installed("stan4bart", "0.0-14")
  mapArgs <- function(...) {
    bartCause:::addStan4BartSamplingArguments(
      quote(stan4bart::stan4bart(y ~ bart(x))),
      as.call(c(list(quote(f)), list(...))),
      environment()
    )
  }

  # bartCause's own default chain count and dbarts' default sample counts
  default <- mapArgs()
  expect_equal(default[["chains"]], 10L)
  expect_equal(default[["iter"]], 1000L)
  expect_equal(default[["warmup"]], 500L)

  small <- mapArgs(
    n.samples = 100L,
    n.burn = 100L,
    n.chains = 4L,
    n.threads = 4L
  )
  expect_equal(small[["iter"]], 200L)
  expect_equal(small[["chains"]], 4L)
  expect_identical(small[["cores"]], 4L)
  # stan4bart draws its own seed from R's generator, so set.seed governs
  expect_null(small[["seed"]])

  expect_identical(mapArgs(n.chains = 4L, n.threads = 2L)[["cores"]], 2L)
  expect_identical(mapArgs(n.chains = 4L, n.threads = 1L)[["cores"]], 1L)
  expect_identical(mapArgs(n.chains = 1L, n.threads = 4L)[["cores"]], 1L)
  # a stated count that is not one is refused, as dbarts refuses it
  for (bad in list(NA, 2.5, "a", c(1L, 2L))) {
    expect_error(
      mapArgs(n.chains = 4L, n.threads = bad),
      "'n.threads'",
      label = deparse(bad)
    )
  }
  # cores written in stan4bart's own vocabulary wins
  expect_identical(
    bartCause:::addStan4BartSamplingArguments(
      quote(stan4bart::stan4bart(y ~ bart(x), cores = 3L)),
      quote(f(n.chains = 4L, n.threads = 4L)),
      environment()
    )[["cores"]],
    3L
  )

  # n.thin is stan4bart's skip: transitions per kept draw; dbarts keeps
  # n.samples %/% n.thin of the draws asked for, so stan4bart is asked for that many
  thinned <- mapArgs(n.samples = 13L, n.burn = 5L, n.thin = 3L)
  expect_equal(thinned[["skip"]], 3L)
  expect_equal(thinned[["iter"]], 9L)
  expect_equal(thinned[["warmup"]], 5L)
  expect_equal(
    mapArgs(n.samples = 13L, n.burn = 5L, n.thin = 1L)[["iter"]],
    18L
  )
  # a count or a skip written in stan4bart's own vocabulary is not divided
  ownArgs <- function(call, ...) {
    bartCause:::addStan4BartSamplingArguments(
      call,
      as.call(c(list(quote(f)), list(...))),
      environment()
    )
  }

  own <- ownArgs(
    quote(stan4bart::stan4bart(y ~ bart(x), iter = 7L)),
    n.samples = 13L,
    n.thin = 3L
  )
  expect_equal(own[["iter"]], 7L)
  expect_equal(own[["skip"]], 3L)

  own <- ownArgs(
    quote(stan4bart::stan4bart(y ~ bart(x), skip = 2L)),
    n.samples = 12L,
    n.burn = 5L,
    n.thin = 3L
  )
  expect_equal(own[["iter"]], 17L)
  expect_equal(own[["skip"]], 2L)
})

test_that("one-chain stan4bart readers keep a chain margin, as the bart path does", {
  skip_if_not_installed("stan4bart")

  fit <- bartc(
    y,
    z,
    X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9 + X10,
    parametric = (1 | g.1),
    seed = 0,
    data = test.df,
    method.trt = fitted(glm(z ~ X1 + X2, data = test.df, family = binomial)),
    iter = 20,
    warmup = 10,
    chains = 1,
    verbose = FALSE
  )
  n.obs <- length(test.df$y)

  expect_equal(dim(extract(fit, "sigma", combineChains = FALSE)), c(1L, 10L))
  expect_equal(dim(extract(fit, "pate", combineChains = FALSE)), c(1L, 10L))
  expect_equal(
    dim(extract(fit, "icate", "all", combineChains = FALSE)),
    c(1L, 10L, n.obs)
  )
  expect_equal(
    dim(extract(fit, "mu.obs", "all", combineChains = FALSE)),
    c(1L, 10L, n.obs)
  )
  expect_equal(dim(extract(fit, "icate", "all")), c(10L, n.obs))
})

test_that("n.thin keeps n.samples %/% n.thin draws on the stan4bart path, as on the dbarts path", {
  skip_if_not_installed("stan4bart")

  withGroup <- bartc(
    y,
    z,
    X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9 + X10,
    data = test.df,
    group.by = g.1,
    verbose = FALSE,
    seed = 0,
    n.chains = 1L,
    n.threads = 1L,
    n.samples = 20L,
    n.burn = 10L,
    n.thin = 2L,
    n.trees = 5L
  )
  without <- bartc(
    y,
    z,
    X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9 + X10,
    data = test.df,
    verbose = FALSE,
    seed = 0,
    n.chains = 1L,
    n.threads = 1L,
    n.samples = 20L,
    n.burn = 10L,
    n.thin = 2L,
    n.trees = 5L
  )
  # the stan4bart fit keeps a chain margin that the dbarts fit drops for one chain
  expect_equal(
    tail(dim(withGroup$mu.hat.obs), 2L),
    tail(dim(without$mu.hat.obs), 2L)
  )
  expect_equal(dim(extract(withGroup, "icate")), dim(extract(without, "icate")))
  expect_equal(dim(extract(withGroup, "icate"))[1L], 10L)

  fit <- bartc(
    y,
    z,
    X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9 + X10,
    data = test.df,
    group.by = g.1,
    verbose = FALSE,
    seed = 0,
    n.chains = 2L,
    n.threads = 1L,
    n.samples = 20L,
    n.burn = 10L,
    n.thin = 2L,
    n.trees = 5L
  )
  for (component in list(fit$fit.rsp, fit$fit.trt)) {
    expect_equal(dim(component$parametric)[2L:3L], c(10L, 2L))
  }
  expect_equal(fit$fit.rsp$call$skip, 2L)
})

test_that("keepTrees reaches both stan4bart fits, so predict works with group.by", {
  skip_if_not_installed("stan4bart")

  checkPredict <- function(fit) {
    expect_equal(fit$fit.rsp$call$bart_args$keepTrees, TRUE)
    expect_equal(fit$fit.trt$call$bart_args$keepTrees, TRUE)

    icate.train <- extract(fit, type = "icate")
    icate.test <- predict(fit, test.df, type = "icate", group.by = test.df$g.1)
    expect_true(sqrt(mean((icate.train - icate.test)^2)) <= 1e-10)

    p.score.train <- extract(fit, type = "p.score")
    p.score.test <- predict(
      fit,
      test.df,
      type = "p.score",
      group.by = test.df$g.1
    )
    expect_true(sqrt(mean((p.score.train - p.score.test)^2)) <= 1e-10)
  }

  # through the dots, and through the response's and treatment's own lists
  checkPredict(bartc(
    y,
    z,
    X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9 + X10,
    data = test.df,
    group.by = g.1,
    verbose = FALSE,
    seed = 0,
    n.chains = 2L,
    n.threads = 1L,
    n.samples = 10L,
    n.burn = 5L,
    n.trees = 5L,
    keepTrees = TRUE
  ))
  checkPredict(bartc(
    y,
    z,
    X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9 + X10,
    data = test.df,
    group.by = g.1,
    verbose = FALSE,
    seed = 0,
    n.chains = 2L,
    n.threads = 1L,
    n.samples = 10L,
    n.burn = 5L,
    n.trees = 5L,
    args.rsp = list(keepTrees = TRUE),
    args.trt = list(keepTrees = TRUE)
  ))

  # next to a bart_args the caller wrote, keepTrees is added to it
  fit <- bartc(
    y,
    z,
    X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9 + X10,
    data = test.df,
    group.by = g.1,
    verbose = FALSE,
    seed = 0,
    n.chains = 2L,
    n.threads = 1L,
    n.samples = 10L,
    n.burn = 5L,
    keepTrees = TRUE,
    bart_args = list(n.trees = 6L)
  )
  expect_equal(
    fit$fit.rsp$call$bart_args,
    quote(list(n.trees = 6L, keepTrees = TRUE))
  )

  # without it, the message names the argument bartc takes
  fit <- bartc(
    y,
    z,
    X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9 + X10,
    data = test.df,
    group.by = g.1,
    verbose = FALSE,
    seed = 0,
    n.chains = 2L,
    n.threads = 1L,
    n.samples = 10L,
    n.burn = 5L,
    n.trees = 5L
  )
  expect_error(
    predict(fit, test.df, type = "icate", group.by = test.df$g.1),
    "response model to be fit with keepTrees = TRUE; pass keepTrees = TRUE to bartc"
  )
  fit <- bartc(
    y,
    z,
    X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9 + X10,
    data = test.df,
    group.by = g.1,
    verbose = FALSE,
    seed = 0,
    n.chains = 2L,
    n.threads = 1L,
    n.samples = 10L,
    n.burn = 5L,
    n.trees = 5L,
    args.rsp = list(keepTrees = TRUE)
  )
  expect_error(
    predict(fit, test.df, type = "icate", group.by = test.df$g.1),
    "treatment model to be fit with keepTrees = TRUE; pass keepTrees = TRUE to bartc"
  )
})

test_that("response weights with group.by raise no warning about the counterfactual rows", {
  skip_if_not_installed("stan4bart")

  weighted <- cbind(test.df, wt = seq(0.5, 2, length.out = nrow(test.df)))

  expect_warning(
    fit <- bartc(
      y,
      z,
      X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9 + X10,
      data = weighted,
      group.by = g.1,
      weights.rsp = wt,
      verbose = FALSE,
      seed = 0,
      n.chains = 1L,
      n.threads = 1L,
      n.samples = 10L,
      n.burn = 5L,
      n.trees = 5L
    ),
    NA
  )
  expect_equal(fit$fit.rsp$test$frame[["(weights)"]], weighted$wt)

  # the same with the weights as a vector outside of any data
  expect_warning(
    bartc(
      weighted$y,
      weighted$z,
      weighted[paste0("X", 1:10)],
      group.by = weighted$g.1,
      weights.rsp = weighted$wt,
      verbose = FALSE,
      seed = 0,
      n.chains = 1L,
      n.threads = 1L,
      n.samples = 10L,
      n.burn = 5L,
      n.trees = 5L
    ),
    NA
  )

  # population weights alone leave the response fit unweighted and set the average
  fit <- bartc(
    y,
    z,
    X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9 + X10,
    data = weighted,
    group.by = g.1,
    weights = wt,
    verbose = FALSE,
    seed = 0,
    n.chains = 1L,
    n.threads = 1L,
    n.samples = 10L,
    n.burn = 5L,
    n.trees = 5L
  )
  expect_null(fit$fit.rsp$frame[["(weights)"]])
  icate <- extract(fit, "icate", sample = "all")
  expect_equal(
    fitted(fit, "cate"),
    mean(icate %*% (weighted$wt / sum(weighted$wt)))
  )
})

test_that("stan4bart reads its weights as precisions only, and refuses them as counts", {
  skip_if_not_installed("stan4bart")

  weighted <- cbind(test.df, wt = rep(1:2, length.out = nrow(test.df)))
  expect_error(
    bartc(
      y,
      z,
      X1 + X2,
      data = weighted,
      group.by = g.1,
      weights.rsp = wt,
      weights.type = "frequency",
      verbose = FALSE,
      n.chains = 1L,
      n.threads = 1L,
      n.samples = 10L,
      n.burn = 5L,
      n.trees = 5L
    ),
    "stan4bart reads weights as precisions only"
  )
  ## "precision" is what stan4bart does, and is taken without a word
  expect_warning(
    fit <- bartc(
      y,
      z,
      X1 + X2,
      data = weighted,
      group.by = g.1,
      weights.rsp = wt,
      weights.type = "precision",
      method.trt = "none",
      verbose = FALSE,
      n.chains = 1L,
      n.threads = 1L,
      n.samples = 10L,
      n.burn = 5L,
      n.trees = 5L
    ),
    NA
  )
  expect_equal(fit$fit.rsp$frame[["(weights)"]], weighted$wt)
})

test_that("frequency weights for a stan4bart response model are refused before the treatment model is fit, with advice that fits", {
  skip_if_not_installed("stan4bart")

  weighted <- cbind(test.df, wt = rep(1:2, length.out = nrow(test.df)))
  local_mocked_bindings(
    fitPropensity = function(...) stop("the treatment model was fit"),
    .package = "bartCause"
  )
  expect_error(
    bartc(
      y,
      z,
      X1 + X2,
      data = weighted,
      group.by = g.1,
      weights.rsp = wt,
      weights.type = "frequency",
      verbose = FALSE
    ),
    "use.ranef = FALSE"
  )
  expect_error(
    bartc(
      y,
      z,
      X1 + X2,
      data = weighted,
      group.by = g.1,
      weights.rsp = wt,
      args.rsp = list(weights.type = "frequency"),
      verbose = FALSE
    ),
    "stan4bart reads weights as precisions only"
  )
  ## a parametric part cannot be given up by use.ranef = FALSE
  err <- tryCatch(
    bartc(
      y,
      z,
      X1,
      parametric = X2,
      data = weighted,
      weights.rsp = wt,
      weights.type = "frequency",
      verbose = FALSE
    ),
    error = conditionMessage
  )
  expect_match(err, "drop the parametric part")
  expect_false(grepl("use.ranef", err))
})

test_that("a short stan4bart fit reaches bartc without a mixing warning", {
  skip_if_not_installed("stan4bart")
  skip_if_not(stan4bartChecksMixing(), "stan4bart does not check mixing")

  warned <- character()
  fit <- withCallingHandlers(
    bartc(
      y,
      z,
      X1 + X2 + X3 + X4 + X5 + X6 + X7 + X8 + X9 + X10,
      parametric = (1 | g.1),
      seed = 0,
      data = test.df,
      method.trt = fitted(glm(z ~ X1 + X2, data = test.df, family = binomial)),
      iter = 10,
      warmup = 3,
      chains = 2,
      verbose = FALSE
    ),
    warning = function(w) {
      warned <<- c(warned, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )

  # stan4bart reports the R-hats in the fit and warns of nothing
  expect_equal(length(warned), 0L)
  expect_true(!is.null(fit$fit.rsp$mixing))
})

test_that("a stan4bart fit seeded by set.seed alone is reproducible, with one chain and with two", {
  skip_if_not_installed("stan4bart")
  fit <- function(...) {
    set.seed(11)
    bartc(
      y,
      z,
      X1 + X2 + X3,
      data = test.df,
      verbose = FALSE,
      n.samples = 10L,
      n.burn = 5L,
      n.trees = 10L,
      n.threads = 2L,
      ...
    )
  }
  for (n.chains in c(1L, 2L)) {
    for (route in list(
      list(group.by = quote(g.1)),
      list(parametric = quote((1 | g.1)))
    )) {
      info <- paste(names(route), n.chains, "chains")
      fit1 <- eval(as.call(c(list(fit), route, n.chains = n.chains)))
      fit2 <- eval(as.call(c(list(fit), route, n.chains = n.chains)))
      expect_identical(
        extract(fit1, "icate", combineChains = FALSE),
        extract(fit2, "icate", combineChains = FALSE),
        info = info
      )
      expect_identical(fit1$p.score, fit2$p.score, info = info)
      expect_identical(fit1$fit.rsp$ranef, fit2$fit.rsp$ranef, info = info)
    }
  }
})

test_that("max_energy_error reaches the stan4bart fits", {
  skip_if_not_installed("stan4bart")
  skip_if_not(
    "max_energy_error" %in% names(formals(stan4bart::stan4bart)),
    "this stan4bart has no max_energy_error"
  )

  fit <- function(...) {
    bartc(
      y,
      z,
      X1 + X2 + X3,
      parametric = X4 + (1 | g.1),
      data = test.df,
      verbose = FALSE,
      seed = 0,
      n.chains = 1L,
      n.threads = 1L,
      n.samples = 50L,
      n.burn = 50L,
      n.trees = 3L,
      ...
    )
  }
  draws <- function(x) as.array(x, include_warmup = FALSE)
  unset <- fit()

  expect_silent(both <- fit(max_energy_error = 0.05))
  for (component in c("fit.rsp", "fit.trt")) {
    expect_equal(both[[component]]$call$max_energy_error, 0.05)
    expect_false(identical(draws(both[[component]]), draws(unset[[component]])))
  }

  expect_silent(response <- fit(args.rsp = list(max_energy_error = 0.05)))
  expect_equal(response$fit.rsp$call$max_energy_error, 0.05)
  expect_null(response$fit.trt$call$max_energy_error)
  expect_identical(draws(response$fit.trt), draws(unset$fit.trt))

  expect_error(fit(max_energy_error = Inf), "max_energy_error")
})

test_that("a bad n.threads is refused before any model is fit", {
  skip_if_not_installed("stan4bart", "0.0-14")
  local_mocked_bindings(
    fitPropensity = function(...) stop("a model was fit"),
    fitOutcome = function(...) stop("a model was fit"),
    .package = "bartCause"
  )
  fit <- function(...) {
    bartc(
      y,
      z,
      X1 + X2 + X3,
      parametric = (1 | g.1),
      data = test.df,
      verbose = FALSE,
      ...
    )
  }
  for (method.trt in c("bart", "glm")) {
    for (method.rsp in c("bart", "tmle")) {
      expect_error(
        fit(method.trt = method.trt, method.rsp = method.rsp, n.threads = NA),
        "'n.threads' must be a positive integer, not NA",
        label = paste(method.trt, method.rsp)
      )
    }
  }
  ## and where one model's list gives it
  expect_error(
    fit(args.rsp = list(n.threads = 2.5)),
    "'n.threads' must be a whole number"
  )
})

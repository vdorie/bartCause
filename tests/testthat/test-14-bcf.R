context("bcf and bartBCF")

source(system.file("common", "linearData.R", package = "bartCause"))

linearFrame <- with(
  testData,
  data.frame(y = y, z = z, x1 = x[, 1], x2 = x[, 2], x3 = x[, 3])
)
n.obs <- nrow(linearFrame)

## The sequence bcf() drives dbarts through, written out by hand. Every
## structural test compares against this rather than against itself.
handBCFSampler <- function(
  frame,
  n.trees = 20L,
  n.trees.treatment = 10L,
  n.chains = 2L,
  rngSeed = 11L,
  extraColumns = character(),
  subset = seq_len(nrow(frame)),
  muVars = NULL,
  tauVars = NULL
) {
  rhs <- paste0(c("x1", "x2", "x3", extraColumns, "z"), collapse = " + ")
  formula <- eval(str2lang(paste0("y ~ ", rhs)))
  data <- dbarts::dbartsData(
    formula,
    data = frame,
    subset = subset,
    keep.data = FALSE
  )
  ## the basis covers the frame before 'subset', which dbarts restricts it with
  basis <- factor(frame$z, levels = c(0, 1))
  if (is.null(muVars)) {
    muVars <- setdiff(colnames(data@x), "z")
  }
  if (is.null(tauVars)) {
    tauVars <- setdiff(colnames(data@x), "z")
  }
  control <- dbarts::dbartsControl(
    n.chains = n.chains,
    n.threads = 1L,
    n.burn = 5L,
    n.samples = 7L,
    verbose = FALSE,
    updateState = FALSE,
    seed = rngSeed
  )
  dbarts::dbarts(
    data,
    control = control,
    power = 2.0,
    base = 0.95,
    forests = list(
      forest(
        vars = muVars,
        n.trees = n.trees,
        amplitude = student(1),
        sd = 2 * sd(data@y)
      ),
      forest(
        vars = tauVars,
        n.trees = n.trees.treatment,
        base = 0.25,
        power = 3,
        basis = basis
      )
    )
  )
}

toBartCause <- function(x) aperm(x, c(3L, 2L, 1L))

test_that("bcf reproduces a hand-written dbarts driver bitwise (FB0)", {
  set.seed(101)
  fit <- bcf(
    y ~ x1 + x2 + x3,
    data = linearFrame,
    treatment = z,
    n.trees = 20L,
    n.trees.treatment = 10L,
    n.samples = 7L,
    n.burn = 5L,
    n.chains = 2L,
    n.threads = 1L,
    verbose = FALSE,
    seed = 11L
  )

  set.seed(101)
  sampler <- handBCFSampler(linearFrame)
  sampler$sampleTreesFromPrior(updateState = FALSE)
  burn <- sampler$run(0L, 5L, updateState = FALSE)
  samples <- sampler$run(0L, 7L, updateState = FALSE)

  expect_identical(fit$forests$mu, toBartCause(samples$forestFits[, 1L, , ]))
  expect_identical(fit$forests$tau, toBartCause(samples$forestFits[, 2L, , ]))
  expect_identical(unname(fit$glue), unname(toBartCause(samples$glue)))
  expect_identical(fit$mu.hat.obs, toBartCause(samples$train))
  expect_identical(fit$sigma, t(samples$sigma))
  expect_identical(fit$first.sigma, t(burn$sigma))
  expect_identical(
    unname(fit$varcount$tau),
    unname(toBartCause(samples$varcount[, 2L, , ]))
  )

  ## negative half: perturb the sequence and the draws must differ
  set.seed(101)
  perturbed <- handBCFSampler(linearFrame)
  perturbed$sampleTreesFromPrior(updateState = FALSE)
  invisible(perturbed$run(0L, 6L, updateState = FALSE))
  expect_false(identical(
    fit$forests$mu,
    toBartCause(perturbed$run(0L, 7L, updateState = FALSE)$forestFits[, 1L, , ])
  ))
})

test_that("bcf gives the cut count and rule to the data and not to the control", {
  fitWith <- function(...) {
    set.seed(101)
    bcf(
      y ~ x1 + x2 + x3,
      data = linearFrame,
      treatment = z,
      n.trees = 20L,
      n.trees.treatment = 10L,
      n.samples = 7L,
      n.burn = 5L,
      n.chains = 1L,
      n.threads = 1L,
      verbose = FALSE,
      seed = 11L,
      ...
    )
  }
  warned <- character()
  fit <- withCallingHandlers(
    fitWith(n.cuts = 5L, useQuantiles = TRUE),
    warning = function(w) {
      warned <<- c(warned, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_identical(warned, character())
  expect_false(identical(fit$mu.hat.obs, fitWith()$mu.hat.obs))
})

test_that("the fitted surface reconstructs from mu, tau, glue and the offset (FB1)", {
  offsetFrame <- linearFrame
  set.seed(3)
  offsetFrame$off <- rnorm(n.obs)

  fit <- bcf(
    y ~ x1 + x2 + x3,
    data = offsetFrame,
    treatment = z,
    offset = off,
    n.trees = 20L,
    n.samples = 5L,
    n.burn = 3L,
    n.chains = 2L,
    n.threads = 1L,
    verbose = FALSE,
    seed = 4L
  )

  a <- fit$glue[,, "a"]
  b.0 <- fit$glue[,, "b.0"]
  b.1 <- fit$glue[,, "b.1"]
  b.z <- b.cf <- array(0, dim(fit$forests$mu))
  for (i in seq_along(fit$trt)) {
    b.z[,, i] <- if (fit$trt[i] == 1) b.1 else b.0
    b.cf[,, i] <- if (fit$trt[i] == 1) b.0 else b.1
  }
  combined <- fit$response.scale *
    (as.vector(a) * fit$forests$mu + b.z * fit$forests$tau) +
    fit$response.shift
  offsetArray <- array(
    rep(fit$data@offset, each = prod(dim(combined)[1:2])),
    dim(combined)
  )

  expect_lt(max(abs(combined + offsetArray - fit$mu.hat.obs)), 1e-14)
  expect_gt(max(abs(combined - fit$mu.hat.obs)), 1e-2)

  ## flipping the b index moves the surface by exactly response.scale * (b_1-z - b_z) * tau
  expect_equal(
    fit$mu.hat.cf,
    fit$mu.hat.obs + fit$response.scale * (b.cf - b.z) * fit$forests$tau
  )
  treated <- fit$trt == 1
  delta <- fit$mu.hat.cf - fit$mu.hat.obs
  expect_equal(
    delta[,, treated],
    (fit$response.scale * as.vector(b.0 - b.1) * fit$forests$tau)[,, treated]
  )
  expect_equal(
    delta[,, !treated],
    (fit$response.scale * as.vector(b.1 - b.0) * fit$forests$tau)[,, !treated]
  )
})

test_that("the effect is the difference of the whole prediction at the two treatments", {
  frame <- linearFrame
  frame$g <- factor(rep_len(c("a", "b", "c"), n.obs))
  arms <- c("none", "drug")
  frame$arm <- factor(arms[frame$z + 1], arms)
  frame$binary <- as.numeric(frame$y > median(frame$y))
  beside <- frame$x3
  given <- frame$z
  withNumber <- c(as.list(frame), list(k = 5, low = 0.5))
  z.x1 <- function(z) z * frame$x1
  arm.g <- function(z) interaction(factor(arms[z + 1], arms), frame$g)
  ## each call, its term and that term's values at a treatment
  forms <- list(
    list(
      quote(bcf(y ~ x1 + x2 + I(z * x1), frame, treatment = z)),
      "I(z * x1)",
      z.x1
    ),
    list(
      quote(bcf(y ~ beside + I(z * x1), as.list(frame), treatment = z)),
      "I(z * x1)",
      z.x1
    ),
    ## a list has a number beside its columns
    list(
      quote(bcf(y ~ x2 + I(z * x1 * k), withNumber, treatment = z)),
      "I(z * x1 * k)",
      function(z) 5 * z.x1(z)
    ),
    list(
      quote(bcf(
        y ~ x2 + I((z > low) * x1) + I(x3 * k),
        withNumber,
        treatment = z > low
      )),
      "I((z > low) * x1)",
      z.x1
    ),
    list(
      quote(bcf(
        y ~ x1 + I(given * x1),
        frame,
        treatment = given,
        subset = x2 > 0,
        n.chains = 1L
      )),
      "I(given * x1)",
      z.x1
    ),
    list(
      quote(bcf(
        y ~ x1 + interaction(arm, g),
        frame,
        treatment = arm == "drug",
        factors = "indicators"
      )),
      "interaction(arm, g)",
      arm.g
    ),
    list(
      quote(bcf(
        binary ~ x1 + I(z * x1),
        frame,
        treatment = z,
        p.score = x2,
        moderators = "x1",
        offset = z * x1
      )),
      "I(z * x1)",
      z.x1,
      frame$x1
    ),
    list(
      quote(bcf(
        binary ~ x1 + I(z * x1),
        frame,
        treatment = z,
        family = "logistic"
      )),
      "I(z * x1)",
      z.x1
    ),
    list(
      quote(bartc(y, z, x1 + I(z * x1), data = frame, method.rsp = "bcf")),
      "I(z * x1)",
      z.x1
    ),
    list(
      quote(bartc(
        y,
        arm,
        x1 + interaction(arm, g),
        data = frame,
        method.rsp = "bcf",
        group.by = g,
        use.ranef = FALSE,
        subset = x2 > 0
      )),
      "interaction(arm, g)",
      arm.g
    )
  )
  for (form in forms) {
    expr <- form[[1L]]
    info <- deparse1(expr)
    if (is.null(expr$n.chains)) {
      expr$n.chains <- 2L
    }
    settings <- list(
      n.trees = 10L,
      n.trees.treatment = 5L,
      n.samples = 4L,
      n.burn = 3L,
      n.threads = 1L,
      verbose = FALSE,
      seed = 7L,
      keepSampler = TRUE
    )
    if (identical(expr[[1L]], quote(bartc))) {
      settings$method.trt <- "glm"
    }
    expr <- as.call(c(as.list(expr), settings))
    result <- suppressMessages(eval(expr))
    fit <- if (inherits(result, "bartcFit")) result$fit.rsp else result

    ## two predictions of the saved trees, on data written out at each treatment
    rows <- if (is.null(expr$subset)) seq_len(n.obs) else which(frame$x2 > 0)
    dims <- c(fit$n.chains, fit$n.samples, length(rows))
    glue <- array(fit$glue, c(dims[1:2], 3L))
    predictionAt <- function(z) {
      new <- frame
      new$beside <- beside
      new[["I(x3 * k)"]] <- 5 * frame$x3
      new$arm <- factor(arms[z + 1], arms)
      new[[form[[2L]]]] <- form[[3L]](z)
      new[[fit$name.trt]] <- z
      new <- new[rows, ]
      if (!is.null(fit$name.p.score)) {
        new[[fit$name.p.score]] <- fit$data@x[, fit$name.p.score]
      }
      forests <- array(fit$fit$predictForests(new), c(dims[3L], 2L, dims[2:1]))
      forests <- aperm(forests, c(4L, 3L, 1L, 2L))
      ## the offset of a fourth element is nothing untreated
      offset <- if (z == 1 && length(form) > 3L) {
        rep(form[[4L]][rows], each = prod(dims[1:2]))
      } else {
        0
      }
      fit$response.shift +
        fit$response.scale *
          (as.vector(glue[,, 1L]) *
            forests[,,, 1L] +
            as.vector(glue[,, 2L + z]) * forests[,,, 2L]) +
        offset
    }
    mean.of <- switch(
      fit$family,
      probit = pnorm,
      logistic = plogis,
      gaussian = identity
    )
    at.1 <- array(predictionAt(1), dims)
    at.0 <- array(predictionAt(0), dims)
    effect <- array(mean.of(at.1) - mean.of(at.0), dims)
    extracted <- function(object, type) {
      array(extract(object, type, combineChains = FALSE), dims)
    }
    expect_equal(extracted(fit, "icate"), effect, info = info)
    link <- switch(
      fit$family,
      probit = qnorm,
      logistic = qlogis,
      gaussian = identity
    )
    expect_equal(
      extracted(fit, "icate"),
      extracted(fit, "mu.1") - extracted(fit, "mu.0"),
      info = info
    )
    ## the effect on the latent scale, as the help gives it
    latent <- link(extracted(fit, "mu.1")) - link(extracted(fit, "mu.0"))
    expect_equal(latent, at.1 - at.0, info = info)
    if (inherits(result, "bartcFit")) {
      expect_equal(
        as.vector(extract(result, "icate", "all", combineChains = FALSE)),
        as.vector(effect),
        info = info
      )
    }
  }
})

test_that("bartBCF carries the documented structure", {
  set.seed(11)
  fit <- bcf(
    y ~ x1 + x2 + x3,
    data = linearFrame,
    treatment = z,
    n.trees = 20L,
    n.trees.treatment = 10L,
    n.samples = 7L,
    n.burn = 5L,
    n.chains = 2L,
    n.threads = 1L,
    verbose = FALSE,
    seed = 11L
  )

  expect_is(fit, "bartBCF")
  expect_equal(names(fit$forests), c("mu", "tau"))
  expect_equal(names(fit$varcount), names(fit$forests))
  expect_equal(dim(fit$forests$mu), c(2L, 7L, n.obs))
  expect_equal(dim(fit$forests$tau), c(2L, 7L, n.obs))
  expect_equal(dim(fit$mu.hat.obs), c(2L, 7L, n.obs))
  expect_equal(dim(fit$mu.hat.cf), c(2L, 7L, n.obs))
  expect_equal(dim(fit$glue), c(2L, 7L, 3L))
  expect_equal(dimnames(fit$glue)[[3L]], c("a", "b.0", "b.1"))
  expect_equal(dim(fit$varcount$tau), c(2L, 7L, 4L))
  expect_equal(dimnames(fit$varcount$tau)[[3L]], c("x1", "x2", "x3", "z"))
  expect_equal(dim(fit$sigma), c(2L, 7L))
  expect_equal(dim(fit$first.sigma), c(2L, 5L))
  expect_equal(as.vector(fit$y), linearFrame$y)
  expect_equal(as.vector(fit$trt), linearFrame$z)
  expect_equal(fit$name.trt, "z")
  expect_null(fit$name.p.score)
  expect_equal(fit$family, "gaussian")
  expect_null(fit$fit)
  expect_equal(fit$n.trees, c(mu = 20L, tau = 10L))

  ## one chain drops the leading margin, but sigma stays a matrix
  set.seed(11)
  fit.1 <- bcf(
    y ~ x1 + x2 + x3,
    data = linearFrame,
    treatment = z,
    n.trees = 20L,
    n.samples = 7L,
    n.burn = 5L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE,
    seed = 11L
  )
  expect_equal(dim(fit.1$mu.hat.obs), c(7L, n.obs))
  expect_equal(dim(fit.1$glue), c(7L, 3L))
  expect_equal(dim(fit.1$sigma), c(1L, 7L))
  expect_equal(dim(fit.1$first.sigma), c(1L, 5L))

  ## a zero-burn fit has a zero-column first.sigma rather than none
  fit.0 <- bcf(
    y ~ x1 + x2 + x3,
    data = linearFrame,
    treatment = z,
    n.trees = 10L,
    n.samples = 4L,
    n.burn = 0L,
    n.chains = 2L,
    n.threads = 1L,
    verbose = FALSE
  )
  expect_equal(dim(fit.0$first.sigma), c(2L, 0L))

  expect_output(print(fit), "Bayesian causal forest")
  expect_output(print(fit), "mu: 20 trees, tau: 10 trees")
})

test_that("the treatment and the propensity score are masked out by forest (FB2)", {
  set.seed(5)
  fit <- bcf(
    y ~ x1 + x2 + x3,
    data = linearFrame,
    treatment = z,
    p.score = as.vector(testData$p.score),
    n.trees = 20L,
    n.samples = 5L,
    n.burn = 3L,
    n.chains = 2L,
    n.threads = 1L,
    verbose = FALSE,
    keepSampler = TRUE,
    seed = 6L
  )

  expect_equal(fit$name.p.score, "ps")
  expect_equal(dimnames(fit$varcount$mu)[[3L]], c("x1", "x2", "x3", "z", "ps"))

  ## the per-draw container
  expect_equal(sum(fit$varcount$tau[,, fit$name.p.score]), 0)
  expect_equal(sum(fit$varcount$tau[,, fit$name.trt]), 0)
  expect_equal(sum(fit$varcount$mu[,, fit$name.trt]), 0)
  expect_gt(sum(fit$varcount$mu[,, fit$name.p.score]), 0)
  ## and the live read, on the kept sampler; the design order is
  ## (x1, x2, x3, z, ps), so the treatment is column 4 and the score column 5
  expect_true(all(fit$fit$getForestVariableCounts(2L)[c(4L, 5L), ] == 0))
  expect_true(all(fit$fit$getForestVariableCounts(1L)[4L, ] == 0))
  expect_gt(sum(fit$fit$getForestVariableCounts(2L)[1:3, ]), 0)

  ## negative half: the same seed with no masks puts counts on both columns
  frame <- linearFrame
  frame$ps <- as.vector(testData$p.score)
  sampler <- handBCFSampler(
    frame,
    n.trees = 20L,
    n.trees.treatment = 50L,
    rngSeed = 6L,
    extraColumns = "ps",
    muVars = c("x1", "x2", "x3", "ps", "z"),
    tauVars = c("x1", "x2", "x3", "ps", "z")
  )
  sampler$sampleTreesFromPrior(updateState = FALSE)
  invisible(sampler$run(0L, 3L, updateState = FALSE))
  unmasked <- sampler$run(0L, 5L, updateState = FALSE)
  expect_gt(sum(unmasked$varcount[4L, 2L, , ]), 0)
  expect_gt(sum(unmasked$varcount[5L, 2L, , ]), 0)
  expect_gt(sum(unmasked$varcount[5L, 1L, , ]), 0)
})

test_that("every subset kind reaches the same fit, and the basis covers the full data (FB11)", {
  namedFrame <- linearFrame
  rownames(namedFrame) <- paste0("r", seq_len(n.obs))
  keep <- seq_len(60L)

  fitBy <- function(subset) {
    bcf(
      y ~ x1 + x2 + x3,
      data = namedFrame,
      treatment = z,
      subset = subset,
      n.trees = 10L,
      n.samples = 3L,
      n.burn = 2L,
      n.chains = 1L,
      n.threads = 1L,
      verbose = FALSE,
      seed = 12L
    )
  }

  fit.int <- fitBy(keep)
  expect_equal(fit.int$n.obs, 60L)
  expect_equal(as.vector(fit.int$trt), namedFrame$z[keep])

  fit.neg <- fitBy(-seq.int(61L, n.obs))
  expect_equal(fit.neg$n.obs, 60L)
  expect_identical(fit.neg$mu.hat.obs, fit.int$mu.hat.obs)

  fit.chr <- fitBy(paste0("r", keep))
  expect_equal(fit.chr$n.obs, 60L)
  expect_identical(fit.chr$mu.hat.obs, fit.int$mu.hat.obs)

  mask <- rep(FALSE, n.obs)
  mask[keep] <- TRUE
  fit.lgl <- fitBy(mask)
  expect_equal(fit.lgl$n.obs, 60L)
  expect_identical(fit.lgl$mu.hat.obs, fit.int$mu.hat.obs)

  ## man/bartc.Rd's canonical workflow: refit under a common support rule, then
  ## refit on the logical subset it produces
  base <- bartc(
    y,
    z,
    x,
    data = testData,
    method.rsp = "bcf",
    method.trt = "glm",
    n.trees = 10L,
    n.samples = 5L,
    n.burn = 3L,
    n.chains = 2L,
    n.threads = 1L,
    verbose = FALSE
  )
  cut <- refit(base, commonSup.rule = "sd")
  onSupport <- bartc(
    y,
    z,
    x,
    data = testData,
    subset = cut$commonSup.sub,
    method.rsp = "bcf",
    method.trt = "glm",
    n.trees = 10L,
    n.samples = 5L,
    n.burn = 3L,
    n.chains = 2L,
    n.threads = 1L,
    verbose = FALSE
  )
  expect_equal(length(onSupport$trt), sum(cut$commonSup.sub))

  ## the basis contract bcf() hands its treatment basis over under: one covering
  ## the data before 'subset' is restricted to the kept rows, and one already at
  ## the kept-row count is refused loudly rather than aligned by position
  keptData <- dbarts::dbartsData(
    y ~ x1 + x2 + x3 + z,
    data = namedFrame,
    subset = keep,
    keep.data = FALSE
  )
  oneBasis <- function(basis) {
    dbarts::dbarts(
      keptData,
      control = dbarts::dbartsControl(
        n.chains = 1L,
        n.threads = 1L,
        verbose = FALSE
      ),
      forests = list(
        forest(vars = c("x1", "x2", "x3")),
        forest(vars = c("x1", "x2", "x3"), basis = basis)
      )
    )
  }
  expect_is(oneBasis(factor(namedFrame$z, levels = c(0, 1))), "dbartsSampler")
  expect_error(
    oneBasis(factor(namedFrame$z[keep], levels = c(0, 1))),
    paste0("it has ", length(keep), " rows and the data ", n.obs),
    fixed = TRUE
  )
  ## a subset that loses an arm is refused by name
  expect_error(
    fitBy(which(namedFrame$z == 1)),
    "the treatment is 1 in every row that is fit"
  )
  expect_error(fitBy(c("r1", "nope")), "names rows not present in the data")
})

test_that("a missing response is refused rather than dropped (FB4)", {
  missFrame <- linearFrame
  missFrame$y[seq_len(5L)] <- NA

  expect_error(
    bcf(
      y ~ x1 + x2 + x3,
      data = missFrame,
      treatment = z,
      n.trees = 5L,
      n.samples = 3L,
      n.burn = 2L,
      n.chains = 1L,
      verbose = FALSE
    ),
    "leave those rows out with na.action = dbarts::na.keepPredictors, or with subset$"
  )

  missData <- testData
  missData$y[seq_len(5L)] <- NA
  expect_error(
    bartc(
      y,
      z,
      x,
      data = missData,
      method.rsp = "bcf",
      method.trt = "glm",
      n.samples = 3L,
      n.burn = 2L,
      n.chains = 1L,
      verbose = FALSE
    ),
    "or with subset, or use method.rsp = 'bart'$"
  )

  ## the same data under 'bart' fits
  expect_is(
    bartc(
      y,
      z,
      x,
      data = missData,
      method.rsp = "bart",
      method.trt = "glm",
      n.trees = 7L,
      n.samples = 3L,
      n.burn = 2L,
      n.chains = 1L,
      n.threads = 1L,
      verbose = FALSE
    ),
    "bartcFit"
  )
})

test_that("a term that reads the treatment of other rows is refused, as in bartc", {
  for (term in alist(I((z - mean(z)) * x1), rank(z * x1))) {
    formula <- eval(bquote(y ~ x1 + .(term)))
    expect_error(
      bcf(formula, linearFrame, treatment = z, verbose = FALSE),
      paste0(
        "'",
        deparse1(term),
        "' cannot be worked out at the other treatment"
      ),
      fixed = TRUE
    )
  }
})

test_that("a binary response is linked last and reports no sigma (FB7)", {
  source(
    system.file("common", "binaryData.R", package = "bartCause"),
    local = TRUE
  )
  binaryFrame <- with(
    testData,
    data.frame(y = y, z = z, x1 = x[, 1], x2 = x[, 2], x3 = x[, 3])
  )

  fit <- bcf(
    y ~ x1 + x2 + x3,
    data = binaryFrame,
    treatment = z,
    n.trees = 20L,
    n.samples = 5L,
    n.burn = 3L,
    n.chains = 2L,
    n.threads = 1L,
    verbose = FALSE
  )

  expect_equal(fit$family, "probit")
  expect_null(fit$sigma)
  expect_null(fit$first.sigma)
  expect_true(all(fit$mu.hat.obs > 0 & fit$mu.hat.obs < 1))
  expect_true(all(fit$mu.hat.cf > 0 & fit$mu.hat.cf < 1))
  expect_error(
    extract(fit, "sigma"),
    "does not have a residual standard deviation"
  )

  bartcBCF <- bartc(
    y,
    z,
    x,
    data = testData,
    method.rsp = "bcf",
    method.trt = "glm",
    n.trees = 20L,
    n.samples = 5L,
    n.burn = 3L,
    n.chains = 2L,
    n.threads = 1L,
    verbose = FALSE
  )
  expect_true(bartCause:::responseIsBinary(bartcBCF))
  expect_error(
    extract(bartcBCF, "sigma"),
    "binary response model does not have"
  )

  logit <- bcf(
    y ~ x1 + x2 + x3,
    data = binaryFrame,
    treatment = z,
    n.trees = 20L,
    n.samples = 5L,
    n.burn = 3L,
    n.chains = 2L,
    n.threads = 1L,
    verbose = FALSE,
    family = "logistic"
  )
  expect_equal(logit$family, "logistic")
  expect_null(logit$sigma)
  expect_null(logit$first.sigma)
  expect_true(all(logit$mu.hat.obs > 0 & logit$mu.hat.obs < 1))
  expect_error(
    extract(logit, "sigma"),
    "does not have a residual standard deviation"
  )
})

test_that("plot_sigma reads a bcf fit's per-chain sigma (FB10)", {
  fit <- bartc(
    y,
    z,
    x,
    data = testData,
    method.rsp = "bcf",
    method.trt = "glm",
    n.trees = 15L,
    n.samples = 5L,
    n.burn = 3L,
    n.chains = 2L,
    n.threads = 1L,
    verbose = FALSE
  )
  expect_equal(dim(fit$fit.rsp$first.sigma), c(2L, 3L))
  expect_equal(dim(fit$fit.rsp$sigma), c(2L, 5L))

  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  expect_silent(plot_sigma(fit))

  ## negative half: without first.sigma the call must fail
  broken <- fit
  broken$fit.rsp$first.sigma <- NULL
  expect_error(
    suppressWarnings(plot_sigma(broken)),
    "argument is of length zero"
  )

  ## third leg: a zero-burn fit still plots
  zeroBurn <- bartc(
    y,
    z,
    x,
    data = testData,
    method.rsp = "bcf",
    method.trt = "glm",
    n.trees = 15L,
    n.samples = 5L,
    n.burn = 0L,
    n.chains = 2L,
    n.threads = 1L,
    verbose = FALSE
  )
  expect_equal(dim(zeroBurn$fit.rsp$first.sigma), c(2L, 0L))
  expect_silent(plot_sigma(zeroBurn))
})

test_that("the bartBCF accessors return the documented quantities", {
  set.seed(7)
  fit <- bcf(
    y ~ x1 + x2 + x3,
    data = linearFrame,
    treatment = z,
    n.trees = 15L,
    n.samples = 5L,
    n.burn = 3L,
    n.chains = 2L,
    n.threads = 1L,
    verbose = FALSE,
    seed = 8L
  )

  expect_equal(dim(extract(fit, "mu.obs")), c(10L, n.obs))
  expect_identical(
    extract(fit, "mu.obs", combineChains = FALSE),
    fit$mu.hat.obs
  )
  expect_equal(dim(extract(fit, "glue")), c(10L, 3L))
  expect_equal(length(extract(fit, "sigma")), 10L)
  expect_identical(extract(fit, "mu", combineChains = FALSE), fit$forests$mu)
  expect_identical(extract(fit, "tau", combineChains = FALSE), fit$forests$tau)

  ## icate is mu.1 - mu.0, which on a gaussian fit is also
  ## response.scale * (b.1 - b.0) * tau
  b <- extract(fit, "glue")
  expect_equal(
    extract(fit, "icate"),
    fit$response.scale * (b[, "b.1"] - b[, "b.0"]) * extract(fit, "tau")
  )
  expect_equal(
    extract(fit, "icate"),
    extract(fit, "mu.1") - extract(fit, "mu.0")
  )
  ## and mu.1/mu.0 recover the observed surface where the condition was observed
  mu.1 <- extract(fit, "mu.1", combineChains = FALSE)
  expect_equal(mu.1[,, fit$trt == 1], fit$mu.hat.obs[,, fit$trt == 1])
  expect_equal(mu.1[,, fit$trt == 0], fit$mu.hat.cf[,, fit$trt == 0])

  expect_true(is.list(extract(fit, "varcount")))
  expect_equal(names(extract(fit, "varcount")), c("mu", "tau"))
  expect_identical(
    extract(fit, "varcount", forest = "tau", combineChains = FALSE),
    fit$varcount$tau
  )
  expect_error(
    extract(fit, "mu", forest = "tau"),
    "applies only to type = 'varcount'"
  )
  expect_error(extract(fit, "not-a-type"), "type must be in")

  expect_equal(fitted(fit, "mu.obs"), apply(fit$mu.hat.obs, 3L, mean))
  expect_equal(fitted(fit, "sigma"), mean(fit$sigma))
  expect_equal(fitted(fit, "glue"), apply(fit$glue, 3L, mean))
  expect_equal(residuals(fit), as.vector(fit$y) - fitted(fit, "mu.obs"))
  expect_warning(extract(fit, value = "mu.obs"), "called with unknown argument")
})

test_that("bcf refuses what it cannot express", {
  expect_error(
    bcf(
      y ~ x1 + x2 + x3,
      data = linearFrame,
      treatment = z,
      mu.blocks = dbarts::dbartsForests$blocks(c("x1", "x2"))
    ),
    "prognostic-forest block partition is not supported"
  )
  expect_error(
    bcf(
      y ~ x1 + x2 + x3,
      data = linearFrame,
      treatment = z,
      blocks = dbarts::dbartsForests$blocks(c("x1", "x2"))
    ),
    "prognostic-forest block partition is not supported"
  )
  expect_error(
    bcf(
      y ~ x1 + x2 + x3,
      data = linearFrame,
      treatment = z,
      moderators = c("x1", "z"),
      n.trees = 5L,
      n.samples = 2L,
      n.burn = 1L,
      n.chains = 1L,
      verbose = FALSE
    ),
    "'moderators' cannot include 'z'"
  )
  expect_error(
    bcf(
      y ~ x1 + x2 + x3,
      data = linearFrame,
      treatment = z,
      moderators = "not-a-column",
      n.trees = 5L,
      n.samples = 2L,
      n.burn = 1L,
      n.chains = 1L,
      verbose = FALSE
    ),
    "names columns not in the design"
  )
  expect_error(
    bcf(y ~ x1 + x2 + x3, data = linearFrame),
    "'treatment' variable must be specified"
  )
  expect_error(
    bcf(
      y ~ x1 + x2 + x3,
      data = linearFrame,
      treatment = x1,
      n.trees = 5L,
      n.samples = 2L,
      n.burn = 1L,
      n.chains = 1L,
      verbose = FALSE
    ),
    "must be a binary treatment coded 0 and 1"
  )
  expect_error(
    bcf(y ~ x1 + x2 + x3, data = linearFrame, treatment = z, forests = list()),
    "is set by bcf\\(\\) itself"
  )
  ## 'bases' is no argument of dbarts or its control, so it is named as unused
  ## like any other, not as one bcf() sets itself
  expect_warning(
    bcf(
      y ~ x1 + x2 + x3,
      data = linearFrame,
      treatment = z,
      bases = 1,
      n.trees = 5L,
      n.samples = 2L,
      n.burn = 1L,
      n.chains = 1L,
      n.threads = 1L,
      verbose = FALSE
    ),
    "bases"
  )
})

test_that("moderators restrict the treatment forest and nothing else", {
  set.seed(9)
  fit <- bcf(
    y ~ x1 + x2 + x3,
    data = linearFrame,
    treatment = z,
    moderators = "x1",
    n.trees = 15L,
    n.samples = 5L,
    n.burn = 3L,
    n.chains = 2L,
    n.threads = 1L,
    verbose = FALSE,
    seed = 10L
  )
  tauCounts <- apply(fit$varcount$tau, 3L, sum)
  expect_gt(tauCounts[["x1"]], 0)
  expect_equal(unname(tauCounts[c("x2", "x3", "z")]), c(0, 0, 0))
  muCounts <- apply(fit$varcount$mu, 3L, sum)
  expect_gt(sum(muCounts[c("x1", "x2", "x3")]), 0)
  expect_equal(muCounts[["z"]], 0)
})

test_that("bcf takes an x/y interface as bart does", {
  fit <- bcf(
    testData$x,
    testData$y,
    treatment = testData$z,
    p.score = as.vector(testData$p.score),
    n.trees = 15L,
    n.samples = 4L,
    n.burn = 3L,
    n.chains = 2L,
    n.threads = 1L,
    verbose = FALSE
  )
  expect_equal(dimnames(fit$varcount$mu)[[3L]], c("V1", "V2", "V3", "z", "ps"))
  expect_equal(fit$name.trt, "z")
  expect_equal(fit$name.p.score, "ps")
  expect_equal(sum(fit$varcount$tau[,, "ps"]), 0)
  expect_equal(dim(fit$mu.hat.obs), c(2L, 4L, n.obs))
})

test_that("bcf's default n.threads is capped at n.chains (dbarts dec-B115)", {
  # both defaults resolve dbarts::guessNumCores(); on a machine with more
  # cores than chains, an uncapped default warns "n.threads (N) exceeds
  # n.chains (M)" out of dbartsControl. Two chains keep the default at no more
  # than two threads.
  expect_no_warning(
    bcf(
      y ~ x1 + x2 + x3,
      data = linearFrame,
      treatment = z,
      n.trees = 5L,
      n.samples = 3L,
      n.burn = 2L,
      n.chains = 2L,
      verbose = FALSE
    ),
    message = "n.threads.*exceeds n.chains"
  )
})

test_that("tau.interactions resolves by bare name, including through a wrapper's dots", {
  fit <- bcf(
    y ~ x1 + x2 + x3,
    data = linearFrame,
    treatment = z,
    tau.interactions = interactions(max.order = 1),
    n.trees = 5L,
    n.trees.treatment = 5L,
    n.samples = 3L,
    n.burn = 2L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE,
    seed = 11L
  )
  expect_true(inherits(fit, "bartBCF"))

  # dbarts::dbartsForests$interactions built the same constraint ahead of
  # the call, as a value, is the same fit
  set.seed(11L)
  fit.value <- bcf(
    y ~ x1 + x2 + x3,
    data = linearFrame,
    treatment = z,
    tau.interactions = dbarts::dbartsForests$interactions(max.order = 1),
    n.trees = 5L,
    n.trees.treatment = 5L,
    n.samples = 3L,
    n.burn = 2L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE,
    seed = 11L
  )
  expect_equal(fit.value$varcount, fit$varcount)

  # a bare call written inside bcf()'s own arguments has to survive an extra
  # frame of '...' forwarding, recovered the way dbarts's own '..N' handling
  # does for a wrapper that just passes its dots through
  wrapper <- function(...) bcf(...)
  fit.wrapped <- wrapper(
    y ~ x1 + x2 + x3,
    data = linearFrame,
    treatment = z,
    tau.interactions = interactions(max.order = 1),
    n.trees = 5L,
    n.trees.treatment = 5L,
    n.samples = 3L,
    n.burn = 2L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE,
    seed = 11L
  )
  expect_true(inherits(fit.wrapped, "bartBCF"))
  expect_equal(fit.wrapped$varcount, fit$varcount)

  # the constraint genuinely reaches dbarts's own validation, rather than
  # being silently dropped
  expect_error(
    bcf(
      y ~ x1 + x2 + x3,
      data = linearFrame,
      treatment = z,
      tau.interactions = interactions(max.order = 0L),
      n.trees = 5L,
      n.samples = 2L,
      n.burn = 1L,
      n.chains = 1L,
      n.threads = 1L,
      verbose = FALSE
    ),
    "max.order"
  )
})

test_that("bcf reads what a function's dots forward as it was written", {
  d <- linearFrame
  through <- function(...) bcf(...)
  deeper <- function(...) through(...)
  trt <- d$z
  off <- d$x2
  keep <- d$x1 > -1
  k <- 2
  x <- as.matrix(d[c("x1", "x2")])
  settings <- list(
    n.trees = 5L,
    n.trees.treatment = 5L,
    n.samples = 3L,
    n.burn = 2L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE,
    seed = 11L
  )
  parts <- c("forests", "mu.hat.obs", "mu.hat.cf", "varcount", "name.trt")
  forms <- alist(
    bcf(y ~ x1, d, treatment = z),
    bcf(y ~ ., d, treatment = z),
    bcf(y ~ x1, d, treatment = trt),
    bcf(y ~ x1, d, treatment = z, offset = k * z + off + x2),
    bcf(
      y ~ x1,
      d,
      subset = keep & x2 < k,
      treatment = trt,
      weights = exp(x2 / k),
      p.score = plogis(x2 / k),
      offset = k * trt + x2
    ),
    bcf(y ~ x1, d, treatment = z, na.action = function(d) {
      d[rev(seq_len(nrow(d))), ]
    }),
    bcf(x, d$y, subset = keep, treatment = trt, offset = k * trt + off)
  )
  for (form in forms) {
    direct <- eval(as.call(c(as.list(form), settings)))
    for (fn in c("through", "deeper")) {
      form[[1L]] <- as.name(fn)
      expect_silent(fit <- eval(as.call(c(as.list(form), settings))))
      expect_equal(fit[parts], direct[parts], info = deparse1(form))
    }
    ## the call is kept as written, so that it can be updated
    expect_identical(fit$call$treatment, form$treatment)
    if (is.null(form$na.action)) {
      expect_equal(update(fit)$mu.hat.obs, fit$mu.hat.obs)
    }
  }
})

test_that("bcf reads what is not in data where the formula was made, as lm does", {
  n <- 40L
  ## the variables of each place, all of the same names
  variablesOf <- function(seed) {
    set.seed(seed)
    list(
      y = rnorm(n, 10 * seed),
      x = rnorm(n),
      z = sample(rep(0:1, n / 2)),
      w = runif(n, seed, seed + 1),
      o = rnorm(n),
      s = seq_len(n) > seed,
      p = runif(n)
    )
  }
  workspace <- list2env(variablesOf(1), parent = globalenv())
  make <- function() {
    list2env(variablesOf(2), environment())
    y ~ x
  }
  environment(make) <- list2env(
    list(variablesOf = variablesOf),
    parent = workspace
  )
  made <- make()
  through <- function(...) {
    list2env(variablesOf(3), environment())
    bcf(...)
  }
  deeper <- function(...) through(...)
  turned <- function(d) d[rev(seq_len(nrow(d))), ]
  settings <- list(
    n.trees = 5L,
    n.trees.treatment = 5L,
    n.samples = 3L,
    n.burn = 2L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE,
    seed = 11L
  )
  parts <- c("y", "mu.hat.obs", "mu.hat.cf")
  forms <- alist(
    bcf(made, treatment = z),
    bcf(made, treatment = z, weights = w),
    bcf(made, treatment = z, subset = s),
    bcf(made, treatment = z, offset = 2 * z + o),
    bcf(made, treatment = z, p.score = p),
    bcf(made, treatment = z, weights = w, na.action = "turned"),
    bcf(made, treatment = z, tau.interactions = interactions(max.order = few))
  )
  fitsOf <- function(given) {
    list2env(variablesOf(4), environment())
    few <- 1L
    held <- as.data.frame(variablesOf(5)[given])
    ## lm says which of the variables each name is
    fitted <- if (length(given) > 0L) {
      lm(made, held, subset = s, weights = w, offset = o)
    } else {
      lm(made, subset = s, weights = w, offset = o)
    }
    frame <- model.frame(fitted)
    used <- variablesOf(2)
    used[given] <- variablesOf(5)[given]
    expect_equal(unname(frame$y), used$y[used$s])
    expect_equal(unname(frame$x), used$x[used$s])
    expect_equal(unname(model.weights(frame)), used$w[used$s])
    expect_equal(unname(model.offset(frame)), used$o[used$s])
    used <- as.data.frame(used)
    for (form in forms) {
      form <- as.call(c(as.list(form), settings))
      expected <- form
      expected[[2L]] <- quote(y ~ x)
      expected$data <- quote(used)
      expected <- eval(expected)
      if (length(given) > 0L) {
        form$data <- quote(held)
      }
      for (fn in c("bcf", "through", "deeper")) {
        form[[1L]] <- as.name(fn)
        expect_equal(
          eval(form)[parts],
          expected[parts],
          info = paste(length(given), deparse1(form))
        )
      }
    }
  }
  fitsOf(character())
  fitsOf(c("y", "x", "z"))
})

test_that("bcf reads with its formula only what the same function wrote", {
  d <- linearFrame
  z <- d$z
  o1 <- d$x3
  p1 <- exp(d$x3)
  settings <- list(
    n.trees = 5L,
    n.trees.treatment = 5L,
    n.samples = 3L,
    n.burn = 2L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE,
    seed = 11L
  )
  ## the function that writes the formula, and one that writes the rest
  writesFormula <- function(...) {
    o <- 0
    w <- 1
    eval(bquote(
      bcf(y ~ x1 + x2, d, treatment = z, ..., ..(settings)),
      splice = TRUE
    ))
  }
  writesWeights <- function(...) {
    w <- p1
    eval(bquote(bcf(..., weights = w, ..(settings)), splice = TRUE))
  }
  parts <- c("mu.hat.obs", "mu.hat.cf")
  o <- rev(o1)
  w <- rev(p1)
  asCaller <- function(expr) {
    o <- o1
    w <- p1
    eval(substitute(expr))[parts]
  }
  expect_equal(
    asCaller(writesFormula(offset = o)),
    writesFormula(offset = o1)[parts]
  )
  expect_equal(
    asCaller(writesFormula(offset = o * z)),
    writesFormula(offset = o1 * z)[parts]
  )
  expect_equal(
    asCaller(writesFormula(weights = w)),
    writesFormula(weights = p1)[parts]
  )
  expect_equal(
    writesWeights(y ~ x1 + x2, d, treatment = z)[parts],
    writesFormula(weights = p1)[parts]
  )
  ## a formula made elsewhere keeps its own variable of a forwarded name
  made <- local({
    ofMaker <- p1
    y ~ x1 + ofMaker
  })
  takesFormula <- function(form, ...) {
    eval(bquote(bcf(form, d, treatment = z, ..., ..(settings)), splice = TRUE))
  }
  other <- o1
  expect_equal(
    local({
      ofMaker <- o1
      takesFormula(made, offset = ofMaker)
    })[parts],
    takesFormula(made, offset = other)[parts]
  )
  ## the data are read once
  count <- 0
  counted <- function() {
    count <<- count + 1
    d
  }
  form <- quote(bcf(y ~ x1 + x2, counted(), treatment = z))
  eval(as.call(c(as.list(form), settings)))
  expect_equal(count, 1)
  ## one left empty is not given
  expect_equal(writesFormula(weights = )[parts], writesFormula()[parts])
})

test_that("extract keeps a length-1 chain margin at one chain and none when combined (dec-A79)", {
  n.obs <- nrow(linearFrame)
  set.seed(102)
  fit <- bcf(
    y ~ x1 + x2 + x3,
    data = linearFrame,
    treatment = z,
    n.trees = 20L,
    n.trees.treatment = 10L,
    n.samples = 7L,
    n.burn = 5L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE,
    combineChains = FALSE
  )
  for (type in c("mu.obs", "mu.cf", "mu.1", "mu.0", "icate", "mu", "tau")) {
    expect_equal(
      dim(extract(fit, type, combineChains = FALSE)),
      c(1L, 7L, n.obs),
      label = type
    )
  }
  expect_equal(dim(extract(fit, "glue", combineChains = FALSE)), c(1L, 7L, 3L))
  expect_equal(dim(extract(fit, "sigma", combineChains = FALSE)), c(1L, 7L))
  for (v in extract(fit, "varcount", combineChains = FALSE)) {
    expect_equal(dim(v)[1:2], c(1L, 7L))
  }
  expect_equal(dim(extract(fit, "mu.obs", combineChains = TRUE)), c(7L, n.obs))
  expect_null(dim(extract(fit, "sigma", combineChains = TRUE)))
  expect_equal(length(extract(fit, "sigma", combineChains = TRUE)), 7L)
  expect_equal(length(fitted(fit, "icate")), n.obs)
  expect_equal(dim(fit$mu.hat.obs), c(7L, n.obs))

  fit2 <- bcf(
    y ~ x1 + x2 + x3,
    data = linearFrame,
    treatment = z,
    n.trees = 20L,
    n.trees.treatment = 10L,
    n.samples = 7L,
    n.burn = 5L,
    n.chains = 2L,
    n.threads = 1L,
    verbose = FALSE
  )
  expect_equal(
    dim(extract(fit2, "icate", combineChains = FALSE)),
    c(2L, 7L, n.obs)
  )
  expect_equal(dim(extract(fit2, "sigma", combineChains = FALSE)), c(2L, 7L))
  expect_equal(dim(extract(fit2, "icate")), c(14L, n.obs))
  expect_equal(length(extract(fit2, "sigma")), 14L)
})

test_that("update.a and update.b are read as flags", {
  fitFlag <- function(...) {
    bcf(
      y ~ x1 + x2 + x3,
      data = linearFrame,
      treatment = z,
      n.trees = 5L,
      n.samples = 3L,
      n.burn = 2L,
      n.chains = 1L,
      verbose = FALSE,
      ...
    )
  }

  expect_error(fitFlag(update.a = NA), "'update.a' must be TRUE or FALSE")
  expect_error(fitFlag(update.a = "yes"), "'update.a' must be TRUE or FALSE")
  expect_error(
    fitFlag(update.b = c(TRUE, FALSE)),
    "'update.b' must be TRUE or FALSE"
  )

  ## 0 and 1 are taken as FALSE and TRUE, and NULL as not stated
  expect_s3_class(fitFlag(update.a = 0, update.b = 1), "bartBCF")
  expect_s3_class(fitFlag(update.a = FALSE, update.b = FALSE), "bartBCF")
  expect_s3_class(fitFlag(update.b = NULL), "bartBCF")
})

test_that("bcf refuses k, which R once matched to keepSampler, by name and before any value is read", {
  message <- "'k' is not an argument of bcf: bcf sets its forests' prior size with sd.control and sd.moderate"
  fitK <- function(...) {
    bcf(
      y ~ x1 + x2 + x3,
      data = linearFrame,
      treatment = z,
      n.trees = 5L,
      n.samples = 3L,
      n.burn = 2L,
      n.chains = 1L,
      verbose = FALSE,
      ...
    )
  }
  expect_error(fitK(k = 3), message, fixed = TRUE)
  ## a prior written as k is never evaluated, so no chi() is looked for
  expect_error(fitK(k = chi(1.25, Inf)), message, fixed = TRUE)
  wrapper <- function(...) fitK(...)
  expect_error(wrapper(k = 3), message, fixed = TRUE)
  expect_error(
    bartc(
      y,
      z,
      x1 + x2,
      data = linearFrame,
      method.rsp = "bcf",
      k = 3,
      n.trees = 5L,
      n.samples = 3L,
      n.burn = 2L,
      n.chains = 1L,
      n.threads = 1L,
      verbose = FALSE
    ),
    message,
    fixed = TRUE
  )
  expect_error(
    bartc(
      y,
      z,
      x1 + x2,
      data = linearFrame,
      method.rsp = "bcf",
      k = chi(1.25, Inf),
      n.trees = 5L,
      n.samples = 3L,
      n.burn = 2L,
      n.chains = 1L,
      n.threads = 1L,
      verbose = FALSE
    ),
    message,
    fixed = TRUE
  )
  expect_error(
    bartc(
      y,
      z,
      x1 + x2,
      data = linearFrame,
      method.rsp = "bcf",
      args.rsp = list(k = 3),
      n.trees = 5L,
      n.samples = 3L,
      n.burn = 2L,
      n.chains = 1L,
      n.threads = 1L,
      verbose = FALSE
    ),
    message,
    fixed = TRUE
  )
  ## keepSampler is matched by its full name only
  expect_true(inherits(fitK(keepSampler = TRUE)$fit, "dbartsSampler"))
  expect_warning(partial <- fitK(keepSamp = TRUE), "keepSamp")
  expect_null(partial$fit)
})

test_that("a held prognostic forest takes bcf's size and b.prior.variance is refused", {
  fitHeld <- function(...) {
    bcf(
      y ~ x1 + x2 + x3,
      data = linearFrame,
      treatment = z,
      n.trees = 5L,
      n.samples = 3L,
      n.burn = 2L,
      n.chains = 1L,
      verbose = FALSE,
      keepSampler = TRUE,
      ...
    )
  }

  expect_error(
    fitHeld(b.prior.variance = 1),
    "'b.prior.variance' is no longer an argument",
    fixed = TRUE
  )
  ## held, sd.control not given: 2 sd(y), held exactly
  held <- fitHeld(update.a = FALSE)$fit$getLeafPrior(1L)
  expect_equal(held$sd, 2 * sd(linearFrame$y), tolerance = 1e-12)
  expect_equal(held$k.scale, held$sd, tolerance = 1e-12)
  ## stated, it is the stated number
  expect_identical(
    fitHeld(update.a = FALSE, sd.control = 1.5)$fit$getLeafPrior(1L)$sd,
    1.5
  )
  ## drawn, the same size is stated
  drawn <- fitHeld()$fit$getLeafPrior(1L)
  expect_true(drawn$sd.stated)
  expect_equal(drawn$sd, 2 * sd(linearFrame$y), tolerance = 1e-12)
  ## under case weights, the sd of the rows with a positive weight
  w <- rep(1, n.obs)
  w[seq(1L, n.obs, by = 4L)] <- 0
  weighted <- fitHeld(weights = w, update.a = FALSE)$fit$getLeafPrior(1L)
  expect_equal(weighted$sd, 2 * sd(linearFrame$y[w > 0]), tolerance = 1e-12)
})

test_that("a held prognostic forest's size follows the family, not the response's values", {
  source(
    system.file("common", "binaryData.R", package = "bartCause"),
    local = TRUE
  )
  binaryFrame <- with(
    testData,
    data.frame(y = y, z = z, x1 = x[, 1], x2 = x[, 2], x3 = x[, 3])
  )
  fitHeld <- function(...) {
    bcf(
      y ~ x1 + x2 + x3,
      data = binaryFrame,
      treatment = z,
      n.trees = 5L,
      n.samples = 3L,
      n.burn = 2L,
      n.chains = 1L,
      verbose = FALSE,
      keepSampler = TRUE,
      ...
    )
  }

  ## a 0/1 response fit as gaussian takes 2 sd(y)
  for (family in list("gaussian", stats::gaussian())) {
    held <- fitHeld(family = family, update.a = FALSE)
    expect_equal(held$family, "gaussian")
    expect_equal(
      held$fit$getLeafPrior(1L)$sd,
      2 * sd(binaryFrame$y),
      tolerance = 1e-12
    )
  }
  ## fit as probit, stated or not, or as logistic, the link's unit is stated,
  ## held or drawn
  unit <- list(probit = 1, logistic = pi / sqrt(3))
  expect_equal(fitHeld()$fit$getLeafPrior(1L)$sd, 1, tolerance = 1e-12)
  for (family in list(
    "probit",
    "logistic",
    stats::binomial(),
    stats::binomial("probit")
  )) {
    link <- if (is.character(family)) {
      family
    } else if (family$link == "probit") {
      "probit"
    } else {
      "logistic"
    }
    for (held in c(FALSE, TRUE)) {
      prior <- fitHeld(family = family, update.a = held)$fit$getLeafPrior(1L)
      expect_true(prior$sd.stated)
      expect_equal(prior$sd, unit[[link]], tolerance = 1e-12)
    }
  }
})

test_that("bcf fits on one thread where the cores cannot be counted, and refuses a stated NA", {
  local_mocked_bindings(
    guessNumCores = function() NA_integer_,
    .package = "dbarts"
  )
  fit <- bcf(
    y ~ x1 + x2 + x3,
    data = linearFrame,
    treatment = z,
    n.trees = 10L,
    n.trees.treatment = 5L,
    n.samples = 3L,
    n.burn = 2L,
    n.chains = 2L,
    verbose = FALSE,
    seed = 5L
  )
  expect_s3_class(fit, "bartBCF")
  expect_error(
    bcf(
      y ~ x1 + x2 + x3,
      data = linearFrame,
      treatment = z,
      n.trees = 10L,
      n.trees.treatment = 5L,
      n.samples = 3L,
      n.burn = 2L,
      n.chains = 2L,
      n.threads = NA,
      verbose = FALSE,
      seed = 5L
    ),
    "n.threads"
  )
})

test_that("a fit's sampler holds no threads once the fit is made", {
  skip_if_not(
    exists("releaseThreads", envir = asNamespace("dbarts")),
    "dbarts keeps no threads from run to run"
  )
  ## ends the threads that the sampler keeps, and returns how many it had
  held <- getFromNamespace("releaseThreads", "dbarts")
  fit <- bcf(
    y ~ x1 + x2 + x3,
    data = linearFrame,
    treatment = z,
    n.trees = 5L,
    n.trees.treatment = 5L,
    n.samples = 3L,
    n.burn = 2L,
    n.chains = 2L,
    n.threads = 2L,
    verbose = FALSE,
    keepSampler = TRUE,
    seed = 5L
  )
  expect_equal(held(fit$fit), 0L)
  fit$fit$run(0L, 1L)
  expect_equal(held(fit$fit), 1L)
})

test_that("bcf refuses an n.threads that is not one positive whole number", {
  fit <- function(n.threads) {
    bcf(
      y ~ x1 + x2 + x3,
      data = linearFrame,
      treatment = z,
      n.samples = 2L,
      n.burn = 2L,
      n.trees = 3L,
      n.trees.treatment = 2L,
      n.threads = n.threads,
      verbose = FALSE
    )
  }
  for (bad in list(NA, 2.5, "a", c(1L, 2L), NULL)) {
    expect_error(fit(bad), "'n.threads'", label = deparse(bad))
  }
  expect_error(
    bartc(
      y,
      z,
      x1 + x2 + x3,
      data = linearFrame,
      method.rsp = "bcf",
      method.trt = "glm",
      n.threads = 2.5,
      verbose = FALSE
    ),
    "'n.threads' must be a whole number"
  )
})

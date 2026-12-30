context("regression")

source(system.file("common", "linearData.R", package = "bartCause"))

test_that("naive bart matches old", {
  ## a seed for which a tree splits on the treatment
  set.seed(26)
  fit <- bartc(
    y,
    z,
    x,
    data = testData,
    method.rsp = "bart",
    method.trt = "none",
    estimand = "att",
    verbose = FALSE,
    n.samples = 5L,
    n.burn = 5L,
    n.chains = 1L,
    n.threads = 1L,
    n.trees = 5L
  )
  # snapshot refreshed for the order of the columns (the treatment is last), which
  # moves every fit's draws; noise-dominated 5-tree/5-sample fit (true
  # tau ~ 0.27) - the pin is a draw-stream tripwire, not an estimate
  expect_equal(fitted(fit, "cate"), 0.44740231692806)
})

test_that("bart on p.score matches old", {
  set.seed(22)
  fit <- bartc(
    y,
    z,
    x,
    data = testData,
    method.rsp = "bart",
    method.trt = "bart",
    estimand = "att",
    verbose = FALSE,
    n.samples = 5L,
    n.burn = 5L,
    n.chains = 1L,
    n.threads = 1L,
    n.trees = 5L
  )
  # snapshot refreshed for the order of the columns (the treatment is last), which
  # moves every fit's draws; noise-dominated 5-tree/5-sample fit (true
  # tau ~ 0.27): over 150 seeds this value has mean 0.02 to 0.05 and sd about
  # 0.3 on either side of that change - the pin is a draw-stream tripwire, not
  # an estimate
  expect_equal(fitted(fit, "cate"), 0.0943368515651683)
})

test_that("bart w/p.weighting matches old", {
  set.seed(22)
  fit <- bartc(
    y,
    z,
    x,
    data = testData,
    method.rsp = "p.weight",
    method.trt = "bart",
    estimand = "att",
    verbose = FALSE,
    n.samples = 5L,
    n.burn = 5L,
    n.chains = 1L,
    n.threads = 1L,
    n.trees = 5L
  )
  # snapshot refreshed for the order of the columns (the treatment is last), which
  # moves every fit's draws; noise-dominated 5-tree/5-sample fit (true
  # tau ~ 0.27): over 150 seeds this value has mean 0.02 to 0.05 and sd about
  # 0.3 on either side of that change - the pin is a draw-stream tripwire, not
  # an estimate
  expect_equal(fitted(fit, "pate"), 0.10098024298041)
})

test_that("bart w/TMLE matches old", {
  # Because this is not documented, to enable this test execute from R
  #   Sys.setenv(NOT_CRAN = "true")
  # or from shell
  #   export NOT_CRAN=true
  skip_on_cran()
  skip_if_not_installed("tmle")

  set.seed(22)

  fit <- bartc(
    y,
    z,
    x,
    data = testData,
    method.rsp = "tmle",
    method.trt = "bart",
    estimand = "att",
    verbose = FALSE,
    n.samples = 5L,
    n.burn = 5L,
    n.chains = 1L,
    n.threads = 1L,
    n.trees = 5L
  )

  tmle_version <- packageVersion("tmle")
  if (tmle_version >= "2.1") {
    # tmle's default SuperLearner library fits its dbarts learner through
    # dbarts's BayesTree-style door (bartBT), so this value tracks that
    # door's tree-move mixture as well as bart's; moved since dbarts 093dd035
    # by d1de9ad1 (a probit forest is rescaled once a sweep), f946d728 (the
    # default rule's one cut per gap is weighted by its width), latents-first
    # (a sweep draws the probit latents before its trees), f57a7782f (its
    # exponential draws are made another way), 41890bd77 (its normal draws are)
    # and the order of the columns here, and recorded after all six.
    # Skipped on CRAN. Noise-dominated fit (true tau ~ 0.27). Only the
    # installed tmle branch (2.1.x) was regenerated; older-tmle branches below
    # are historical.
    #
    # The value was recorded on arm64 macOS. The BART draws feeding tmle are
    # the same on x86_64 (their means agree to 7 digits), but tmle's targeting
    # step reads random numbers (for fixed inputs its ATT estimate of one draw
    # moves by about 0.1 with the seed), and with 5 draws the pate moves with
    # it: before f57a7782f, 0.909 there, 0.834 on x86_64 Linux with other
    # package versions, 0.999 on CI's Linux. Elsewhere the pate is only checked
    # to be finite.
    if (Sys.info()[["sysname"]] == "Darwin" && R.version$arch == "aarch64") {
      expect_equal(fitted(fit, "pate"), 0.647806282547029)
    } else {
      expect_true(is.finite(fitted(fit, "pate")))
    }
  } else if (tmle_version >= "2.0.1") {
    expect_equal(fitted(fit, "pate"), 0.445429512755897)
  } else if (tmle_version >= "1.5.0") {
    expect_equal(fitted(fit, "pate"), 0.30048319956979)
  } else {
    expect_equal(fitted(fit, "pate"), 0.293195268298812)
  }
})

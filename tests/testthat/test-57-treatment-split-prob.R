context(
  "treatment.split.prob sets how often the outcome's trees split on the treatment"
)

set.seed(57)
splitN <- 80L
splitData <- data.frame(
  x1 = rnorm(splitN),
  x2 = rnorm(splitN),
  f = factor(sample(letters[1:3], splitN, TRUE)),
  g = factor(sample(1:4, splitN, TRUE)),
  z = rbinom(splitN, 1L, 0.5)
)
splitData$y <- splitData$x1 + splitData$z + rnorm(splitN)
splitData$zf <- factor(ifelse(splitData$z == 1, "trt", "ctl"))
splitData$dose <- splitData$z + 0.5 * runif(splitN)
splitData$y.na <- replace(splitData$y, c(3L, 9L), NA)

## a small fit of the call written in '...', with 'more' arguments
splitFit <- function(..., n.trees = 5L) {
  call <- as.call(c(
    quote(bartCause::bartc),
    match.call(expand.dots = FALSE)$...
  ))
  small <- list(
    n.samples = 5L,
    n.burn = 5L,
    n.chains = 1L,
    n.threads = 1L,
    n.trees = n.trees,
    keepTrees = TRUE,
    verbose = FALSE,
    seed = 1L
  )
  call[names(small)] <- small
  eval(call, parent.frame())
}
## the probability of each column that the trees of a dbarts fit were given, NULL
## where they are equal
splitProbsOf <- function(fit) {
  probs <- fit$fit$model@tree.prior@splitProbabilities
  if (length(probs) > 0L) {
    structure(
      probs,
      names = dimnames(fit$varcount)[[length(dim(fit$varcount))]]
    )
  }
}
stan4bartProbsOf <- function(fit) {
  probs <- attr(fit, "sampler.bart")
  if (is.null(probs)) {
    probs <- fit$sampler.bart
  }
  probs <- probs$model@tree.prior@splitProbabilities
  if (length(probs) > 0L) {
    structure(probs, names = colnames(fit$bartData@x))
  }
}
drawsOf <- function(fit) {
  list(
    extract(fit, "mu.obs", "all"),
    extract(fit, "mu.cf", "all"),
    fit$p.score
  )
}

test_that("splits of the prior's trees are on the treatment as often as asked", {
  fit <- splitFit(
    y,
    z,
    x1 + x2,
    data = splitData,
    treatment.split.prob = 0.4,
    split.probs = c(x1 = 3, .default = 1),
    n.trees = 200L
  )
  sampler <- fit$fit.rsp$fit
  counts <- numeric(4L)
  for (i in 1:20) {
    sampler$sampleTreesFromPrior()
    trees <- sampler$getTrees(current = TRUE)
    ## every column can be split on at the first split of a tree
    first <- trees$var[!duplicated(trees$tree)]
    counts <- counts + tabulate(first[first > 0L], 4L)
  }
  expected <- c(x1 = 0.36, x2 = 0.12, ps = 0.12, z = 0.4)
  expect_equal(splitProbsOf(fit$fit.rsp), expected)
  share <- counts / sum(counts)
  error <- sqrt(expected * (1 - expected) / sum(counts))
  expect_true(all(abs(share - expected) < 4 * error))
})

test_that("a fit on noise splits on the treatment more often when asked to", {
  noise <- transform(splitData, y = rnorm(splitN))
  share <- vapply(
    list(NULL, 0.6),
    function(prob) {
      fit <- splitFit(
        y,
        z,
        x1 + x2 + f + dose,
        data = noise,
        treatment.split.prob = prob,
        n.trees = 50L
      )
      counts <- colSums(fit$fit.rsp$varcount)
      counts[["z"]] / sum(counts)
    },
    0
  )
  expect_true(share[1L] < 0.3)
  expect_true(share[2L] > 0.4 && share[2L] < 0.65)
})

test_that("the fit is the one of split.probs written by hand", {
  fit <- splitFit(
    y,
    z,
    x1 + x2 + f,
    data = splitData,
    treatment.split.prob = 0.4
  )
  byHand <- splitFit(
    y,
    z,
    x1 + x2 + f,
    data = splitData,
    args.rsp = list(split.probs = c(z = 0.4, .default = 0.15))
  )
  expect_equal(drawsOf(fit), drawsOf(byHand))
  ## the propensity model is as it was
  expect_null(splitProbsOf(fit$fit.trt))
  expect_identical(fit$call$treatment.split.prob, 0.4)

  ## one that is what the treatment has already, and none, change nothing
  default <- splitFit(y, z, x1 + x2 + f, data = splitData)
  for (prob in list(NULL, 0.2)) {
    fit <- splitFit(
      y,
      z,
      x1 + x2 + f,
      data = splitData,
      treatment.split.prob = prob
    )
    expect_identical(drawsOf(fit), drawsOf(default))
  }
})

test_that("the other columns keep the proportions of split.probs", {
  expected <- c(x1 = 0.45, x2 = 0.15, ps = 0.15, z = 0.25)
  fit <- splitFit(
    y,
    z,
    x1 + x2,
    data = splitData,
    treatment.split.prob = 0.25,
    split.probs = c(x1 = 3, .default = 1)
  )
  expect_equal(splitProbsOf(fit$fit.rsp), expected)
  expect_equal(splitProbsOf(fit$fit.trt), c(x1 = 0.75, x2 = 0.25))
  ## with each of the others named, the treatment needs no value
  fit <- splitFit(
    y,
    z,
    x1 + x2,
    data = splitData,
    treatment.split.prob = 0.25,
    args.rsp = list(split.probs = c(x1 = 3, x2 = 1, ps = 1))
  )
  expect_equal(splitProbsOf(fit$fit.rsp), expected)
  expect_error(
    splitFit(
      y,
      z,
      x1 + x2,
      data = splitData,
      treatment.split.prob = 0.25,
      args.rsp = list(split.probs = c(x1 = 3, x2 = 1))
    ),
    "missing values for columns 'ps'"
  )
  expect_error(
    splitFit(
      y,
      z,
      x1 + x2,
      data = splitData,
      treatment.split.prob = 0.25,
      args.rsp = list(split.probs = c(.default = 0))
    ),
    "at least one column other than the treatment a positive probability"
  )
  ## a value for a term is that of each of its columns
  fit <- splitFit(
    y,
    z,
    x1 + f,
    data = splitData,
    treatment.split.prob = 0.2,
    split.probs = c(f = 2, .default = 1),
    factors = "indicators"
  )
  expect_equal(
    splitProbsOf(fit$fit.rsp),
    c(x1 = 0.1, f.a = 0.2, f.b = 0.2, f.c = 0.2, ps = 0.1, z = 0.2)
  )
})

test_that("both read through a function's dots, in dbarts' words", {
  wrapper <- function(prob, ...) {
    bartCause::bartc(
      y,
      z,
      x1 + x2,
      data = splitData,
      treatment.split.prob = prob,
      n.samples = 5L,
      n.burn = 5L,
      n.chains = 1L,
      n.threads = 1L,
      keepTrees = TRUE,
      verbose = FALSE,
      ...
    )
  }
  fit <- wrapper(0.4, split.probs = c(x1 = num.vars, .default = 1))
  expect_equal(
    splitProbsOf(fit$fit.rsp),
    c(x1 = 0.4, x2 = 0.1, ps = 0.1, z = 0.4)
  )
  fit <- wrapper(
    NULL,
    split.probs = c(z = 0.4, .default = 0.6 / (num.vars - 1))
  )
  expect_equal(
    splitProbsOf(fit$fit.rsp),
    c(x1 = 0.2, x2 = 0.2, ps = 0.2, z = 0.4)
  )
  expect_error(
    wrapper(0.4, split.probs = dart(rho = num.vars - 1)),
    "cannot be used with split.probs = dart\\(\\)"
  )
})

test_that("a split.probs that has a value for the treatment too is refused", {
  refused <- function(call, pattern) {
    call <- as.call(c(
      quote(splitFit),
      quote(y),
      quote(z),
      quote(x1 + x2),
      data = quote(splitData),
      treatment.split.prob = 0.25,
      as.list(call)[-1L]
    ))
    ## and before anything is fit
    expect_output(
      expect_error(eval(call), pattern, fixed = TRUE),
      NA
    )
  }
  twice <- "'split.probs' has a value for the treatment ('z'), and so does"
  refused(quote(list(split.probs = c(z = 3, .default = 1))), twice)
  refused(
    quote(list(args.rsp = list(split.probs = c(z = 3, .default = 1)))),
    twice
  )
  given <- list(split.probs = c(z = 3, .default = 1))
  refused(quote(list(args.rsp = given)), twice)
  refused(quote(list(split.probs = dart())), "split.probs = dart()")
  refused(quote(list(args.rsp = list(split.probs = dart))), "dart()")
  refused(
    quote(list(args.rsp = list(split.probs = c(1, 1, 1, 1)))),
    "the values of 'split.probs' need names"
  )
  ## the propensity model's own is another's
  fit <- splitFit(
    y,
    z,
    x1 + x2 + f,
    data = splitData,
    treatment.split.prob = 0.4,
    args.trt = list(split.probs = dart())
  )
  expect_equal(splitProbsOf(fit$fit.rsp)[["z"]], 0.4)
})

test_that("it is one number in (0, 1)", {
  for (prob in list(0, 1, -0.1, NA, NA_real_, "a", TRUE, c(0.1, 0.2))) {
    for (args in list(
      list(treatment.split.prob = prob),
      list(args.rsp = list(treatment.split.prob = prob)),
      list(treatment.split.prob = prob, crossvalidate = TRUE)
    )) {
      expect_error(
        do.call(
          splitFit,
          c(alist(y, z, x1 + x2, data = splitData), args)
        ),
        "'treatment.split.prob' must be a single number in (0, 1)",
        fixed = TRUE
      )
    }
  }
})

test_that("a causal forest refuses it, naming what governs its effect", {
  pattern <- "effect has trees of its own, set by 'n.trees.treatment', 'treatment.base'"
  expect_error(
    splitFit(
      y,
      z,
      x1,
      data = splitData,
      method.rsp = "bcf",
      treatment.split.prob = 0.25
    ),
    pattern
  )
  expect_error(
    splitFit(
      y,
      z,
      x1,
      data = splitData,
      method.rsp = "bcf",
      args.rsp = list(treatment.split.prob = 0.25)
    ),
    pattern
  )
  expect_error(
    bcf(y ~ x1, splitData, treatment = z, treatment.split.prob = 0.25),
    pattern
  )
  expect_s3_class(
    splitFit(
      y,
      z,
      x1,
      data = splitData,
      method.rsp = "bcf",
      treatment.split.prob = NULL
    ),
    "bartcFit"
  )
})

test_that("args.rsp gives it too, and an argument that no fit uses is reported", {
  fit <- splitFit(
    y,
    z,
    x1 + x2,
    data = splitData,
    args.rsp = list(treatment.split.prob = 0.4)
  )
  expect_equal(splitProbsOf(fit$fit.rsp)[["z"]], 0.4)
  expect_warning(
    fit <- splitFit(
      y,
      z,
      x1 + x2,
      data = splitData,
      treatment.split.prob = 0.3,
      args.rsp = list(treatment.split.prob = 0.4)
    ),
    "'treatment.split.prob' \\(args.rsp gives"
  )
  expect_equal(splitProbsOf(fit$fit.rsp)[["z"]], 0.4)
  ## the propensity model has no treatment to split on
  reasons <- c(
    bart = "'treatment.split.prob' \\(the propensity model does not split on",
    glm = "'treatment.split.prob' \\(not an argument of the glm",
    none = "'treatment.split.prob' \\(method.trt = \"none\""
  )
  for (method in names(reasons)) {
    expect_warning(
      fit <- splitFit(
        y,
        z,
        x1 + x2 + f,
        data = splitData,
        method.trt = method,
        args.trt = list(treatment.split.prob = 0.4)
      ),
      reasons[[method]]
    )
    expect_null(splitProbsOf(fit$fit.rsp))
  }
})

test_that("every response method and family with BART trees takes it", {
  probOf <- function(...) {
    fit <- splitFit(..., data = splitData, treatment.split.prob = 0.4)
    splitProbsOf(fit$fit.rsp)[[fit$name.trt]]
  }
  expect_equal(probOf(y, z, x1 + x2, method.rsp = "tmle"), 0.4)
  expect_equal(probOf(y, z, x1 + x2, method.rsp = "p.weight"), 0.4)
  expect_equal(probOf(y > 0, z, x1 + x2), 0.4)
  expect_equal(probOf(y.na, z, x1 + x2), 0.4)
  expect_equal(probOf(y, z, x1, group.by = g, use.ranef = FALSE), 0.4)
  expect_equal(probOf(y, z, x1, method.trt = "none"), 0.4)
  fit <- splitFit(
    ifelse(y > 0, exp(y), 0),
    z,
    x1 + x2,
    data = splitData,
    family = "hurdle.lognormal",
    treatment.split.prob = 0.4
  )
  expect_equal(splitProbsOf(fit$fit.rsp$zero)[["z"]], 0.4)
  expect_equal(splitProbsOf(fit$fit.rsp$positive)[["z"]], 0.4)
})

test_that("the treatment is its own column, by its name", {
  probs <- function(...) {
    splitProbsOf(
      splitFit(..., data = splitData, treatment.split.prob = 0.4)$fit.rsp
    )
  }
  expect_equal(probs(y, zf, x1 + f), c(x1 = 0.2, f = 0.2, ps = 0.2, zf = 0.4))
  ## a treatment that is computed is not the column it is computed from
  expect_equal(
    probs(y, dose > 0.7, x1 + dose),
    c(x1 = 0.2, dose = 0.2, ps = 0.2, dose...0.7 = 0.4)
  )
  ## nor is a confounder computed from it, or one whose name begins with its name
  expect_equal(
    probs(y, z, x1 + I(z * x1)),
    c(x1 = 0.2, `I(z * x1)` = 0.2, ps = 0.2, z = 0.4)
  )
  expect_equal(
    splitProbsOf(
      splitFit(
        y,
        z,
        x1 + z.f,
        data = transform(splitData, z.f = f),
        treatment.split.prob = 0.4,
        factors = "indicators"
      )$fit.rsp
    ),
    c(x1 = 0.12, z.f.a = 0.12, z.f.b = 0.12, z.f.c = 0.12, ps = 0.12, z = 0.4)
  )
  ## vectors by themselves, the treatment's column being z
  x <- as.matrix(splitData[c("x1", "x2")])
  fit <- splitFit(
    splitData$y,
    splitData$zf,
    x,
    treatment.split.prob = 0.4,
    split.probs = c(x1 = 4, .default = 1)
  )
  expect_equal(
    splitProbsOf(fit$fit.rsp),
    c(z = 0.4, x1 = 0.4, x2 = 0.1, ps = 0.1)
  )
  expect_error(
    splitFit(
      splitData$y,
      splitData$z,
      x,
      treatment.split.prob = 0.4,
      split.probs = c(z = 4, .default = 1)
    ),
    "has a value for the treatment \\('z'\\)"
  )
})

test_that("a confounder computed from all of the rows is not the treatment", {
  probs <- function(...) {
    splitProbsOf(
      splitFit(..., data = splitData, treatment.split.prob = 0.4)$fit.rsp
    )
  }
  polynomial <- c(x1 = 0.15, 0.15, 0.15, ps = 0.15, z = 0.4)
  names(polynomial)[2:3] <- c("poly(x2, 2).1", "poly(x2, 2).2")
  expect_equal(probs(y, z, x1 + poly(x2, 2)), polynomial)
  expect_equal(
    probs(
      y,
      z,
      x1 + poly(x2, 2),
      split.probs = c(`poly(x2, 2)` = 2, .default = 1)
    ),
    polynomial * c(2 / 3, 4 / 3, 4 / 3, 2 / 3, 1)
  )
  centered <- c(`I(x1 - mean(x1))` = 0.2, x2 = 0.2, ps = 0.2, z = 0.4)
  expect_equal(probs(y.na, z, I(x1 - mean(x1)) + x2), centered)
  expect_equal(
    probs(y, z, I(x1 - mean(x1)) + x2, subset = x2 > -0.5),
    centered
  )
})

test_that("a shortened name is not used, as the warning says", {
  expect_warning(
    fit <- splitFit(y, z, x1 + x2 + f, data = splitData, treatment.split = 0.4),
    "arguments not used: 'treatment.split'"
  )
  expect_null(splitProbsOf(fit$fit.rsp))
  skip_if_not_installed("stan4bart")
  expect_warning(
    fit <- splitFit(
      y,
      z,
      x1 + x2 + f,
      data = splitData,
      group.by = g,
      treatment.split = 0.4
    ),
    "arguments not used: 'treatment.split'"
  )
  expect_null(stan4bartProbsOf(fit$fit.rsp))
})

test_that("cross-validation keeps it", {
  fit <- splitFit(
    y,
    z,
    x1 + x2,
    data = splitData,
    method.trt = "none",
    crossvalidate = "rsp",
    treatment.split.prob = 0.4
  )
  byHand <- splitFit(
    y,
    z,
    x1 + x2,
    data = splitData,
    method.trt = "none",
    crossvalidate = "rsp",
    split.probs = c(z = 0.4, .default = 0.3)
  )
  expect_equal(splitProbsOf(fit$fit.rsp)[["z"]], 0.4)
  expect_equal(extract(fit, "mu.obs"), extract(byHand, "mu.obs"))
})

test_that("a fit made with it predicts, is saved, refit and updated", {
  fit <- splitFit(
    y,
    z,
    x1 + x2,
    data = splitData,
    treatment.split.prob = 0.4
  )
  expect_equal(
    as.vector(predict(fit, splitData, type = "icate")),
    as.vector(extract(fit, "icate", "all"))
  )
  path <- tempfile(fileext = ".rds")
  on.exit(unlink(path))
  ## the trees of a saved fit are kept by what reads the sampler's state
  invisible(fit$fit.rsp$fit$storeState())
  invisible(fit$fit.trt$fit$storeState())
  saveRDS(fit, path)
  expect_equal(
    predict(readRDS(path), splitData, type = "icate"),
    predict(fit, splitData, type = "icate")
  )
  again <- refit(fit, commonSup.rule = "sd")
  expect_equal(extract(again, "mu.obs", "all"), extract(fit, "mu.obs", "all"))
  updated <- update(fit, treatment.split.prob = 0.1)
  expect_equal(splitProbsOf(updated$fit.rsp)[["z"]], 0.1)
})

test_that("the trees of stan4bart take it, with the split.probs of bart_args", {
  skip_if_not_installed("stan4bart")
  probs <- function(...) {
    stan4bartProbsOf(
      splitFit(..., data = splitData, treatment.split.prob = 0.4)$fit.rsp
    )
  }
  expect_equal(
    probs(y, z, x1 + f, group.by = g),
    c(x1 = 0.2, f = 0.2, ps = 0.2, z = 0.4)
  )
  expect_equal(
    probs(y, z, poly(x1, 2) + I(z * x1), parametric = x2)[c("z", "I(z * x1)")],
    c(z = 0.4, `I(z * x1)` = 0.15)
  )
  expect_equal(
    probs(
      y.na,
      z,
      x1 + f,
      group.by = g,
      bart_args = list(
        k = chi(1.25, Inf),
        split.probs = c(f = 4, .default = 1),
        keepTrees = TRUE
      )
    ),
    c(x1 = 0.1, f = 0.4, ps = 0.1, z = 0.4)
  )
  given <- list(split.probs = c(f = 4, .default = 1), keepTrees = TRUE)
  expect_equal(
    probs(y, z, x1 + f, group.by = g, args.rsp = list(bart_args = given)),
    c(x1 = 0.1, f = 0.4, ps = 0.1, z = 0.4)
  )
  expect_equal(
    probs(y, z, x1 + f, group.by = g, method.rsp = "p.weight")[["z"]],
    0.4
  )
  expect_error(
    probs(
      y,
      z,
      x1 + f,
      group.by = g,
      bart_args = list(split.probs = c(z = 4, .default = 1))
    ),
    "has a value for the treatment \\('z'\\)"
  )
  expect_error(
    probs(
      y,
      z,
      x1 + f,
      group.by = g,
      args.rsp = list(bart_args = list(split.probs = dart()))
    ),
    "split.probs = dart()",
    fixed = TRUE
  )
})

test_that("the propensity model leaves out what split.probs has for the outcome's own columns", {
  fit <- splitFit(
    y,
    z,
    x1 + x2,
    data = splitData,
    split.probs = c(z = 4, x1 = 3, ps = 2, .default = 1)
  )
  expect_equal(
    splitProbsOf(fit$fit.rsp),
    c(x1 = 0.3, x2 = 0.1, ps = 0.2, z = 0.4)
  )
  expect_equal(splitProbsOf(fit$fit.trt), c(x1 = 0.75, x2 = 0.25))
  ## a confounder of the score's name is one of the propensity model's
  fit <- splitFit(
    y,
    z,
    x1 + ps,
    data = transform(splitData, ps = x2),
    split.probs = c(ps = 2, .default = 1)
  )
  expect_equal(splitProbsOf(fit$fit.trt), c(x1 = 1, ps = 2) / 3)
  expect_equal(
    splitProbsOf(fit$fit.rsp),
    c(x1 = 0.2, ps = 0.4, psps = 0.2, z = 0.2)
  )
  ## any other name is still refused, and so is the treatment in args.trt
  expect_error(
    splitFit(
      y,
      z,
      x1 + x2,
      data = splitData,
      split.probs = c(x3 = 2, .default = 1)
    ),
    "unrecognized variable name 'x3'"
  )
  expect_error(
    splitFit(
      y,
      z,
      x1 + x2,
      data = splitData,
      args.trt = list(split.probs = c(z = 2, .default = 1))
    ),
    "unrecognized variable name 'z'"
  )
  ## where args.rsp has its own, the call's is the propensity model's alone
  for (name in c("z", "ps")) {
    given <- structure(c(2, 1), names = c(name, ".default"))
    expect_error(
      splitFit(
        y,
        z,
        x1 + x2,
        data = splitData,
        split.probs = given,
        args.rsp = list(split.probs = c(x1 = 2, .default = 1))
      ),
      paste0("unrecognized variable name '", name, "'")
    )
  }

  skip_if_not_installed("stan4bart")
  fit <- splitFit(
    y,
    z,
    x1 + x2,
    data = splitData,
    group.by = g,
    bart_args = list(split.probs = c(z = 4, x1 = 3, ps = 2, .default = 1))
  )
  expect_equal(
    stan4bartProbsOf(fit$fit.rsp),
    c(x1 = 0.3, x2 = 0.1, ps = 0.2, z = 0.4)
  )
  expect_equal(stan4bartProbsOf(fit$fit.trt), c(x1 = 0.75, x2 = 0.25))
})

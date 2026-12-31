context("print methods")

source(system.file("common", "linearData.R", package = "bartCause"))

test_that("print.bartcFit shows the call and matches the conditional average estimate", {
  set.seed(22)
  fit <- bartc(
    y,
    z,
    x,
    data = testData,
    method.trt = "glm",
    method.rsp = "bart",
    verbose = FALSE,
    n.burn = 3L,
    n.samples = 13L,
    n.trees = 7L,
    n.chains = 2L,
    n.threads = 1L
  )

  out <- capture.output(print(fit))
  expect_true(any(grepl("^Call:", out)))
  expect_true(any(grepl("bartc\\(", paste(out, collapse = " "))))

  digits <- max(3L, getOption("digits") - 3L)
  expected <- format(fitted(fit, "cate"), digits = digits)
  expect_true(any(grepl(
    paste0("Treatment effect \\(ate, conditional average\\): ", expected),
    out,
    fixed = FALSE
  )))
})

test_that("print.bartcFit uses population average for p.weight/tmle methods", {
  set.seed(22)
  fit <- bartc(
    y,
    z,
    x,
    data = testData,
    method.trt = "bart",
    method.rsp = "p.weight",
    verbose = FALSE,
    n.burn = 3L,
    n.samples = 13L,
    n.trees = 7L,
    n.chains = 1L,
    n.threads = 1L
  )

  out <- capture.output(print(fit))
  digits <- max(3L, getOption("digits") - 3L)
  expected <- format(fitted(fit, "pate"), digits = digits)
  expect_true(any(grepl("population average", out)))
  expect_true(any(grepl(expected, out, fixed = TRUE)))
})

test_that("print.bartcFit.summary reports call, method, estimates table, and sample counts", {
  set.seed(22)
  fit <- bartc(
    y,
    z,
    x,
    data = testData,
    method.trt = "bart",
    method.rsp = "bart",
    estimand = "att",
    verbose = FALSE,
    n.burn = 3L,
    n.samples = 13L,
    n.trees = 7L,
    n.chains = 2L,
    n.threads = 1L
  )
  sum <- summary(fit, target = "cate")
  out <- capture.output(print(sum))

  expect_true(any(grepl("^Call:", out)))
  expect_true(any(grepl("model.rsp:\\s*bart", out)))
  expect_true(any(grepl("model.trt:\\s*bart", out)))
  expect_true(any(grepl("conditional average", out)))

  digits <- max(3L, getOption("digits") - 3L)
  expect_true(any(grepl(
    format(round(sum$estimates$estimate, digits), nsmall = 0),
    out
  )))

  expect_true(any(grepl(
    paste0("Estimates fit from ", sum$n.obs, " total observations"),
    out
  )))
  expect_true(any(grepl("normal approximation", out)))
  expect_true(any(grepl(paste0(sum$n.samples, " posterior samples"), out)))
  expect_true(any(grepl(paste0("times ", sum$n.chains, " chains"), out)))
})

test_that("print.bartcFit.summary says what the spread of a population effect is, and of that alone", {
  set.seed(22)
  fit <- bartc(
    y,
    z,
    x,
    data = testData,
    method.trt = "bart",
    method.rsp = "bart",
    verbose = FALSE,
    n.burn = 3L,
    n.samples = 13L,
    n.trees = 7L,
    n.chains = 1L,
    n.threads = 1L
  )

  out.norm <- capture.output(print(summary(fit, ci.style = "norm")))
  out.quant <- capture.output(print(summary(fit, ci.style = "quant")))

  expect_true(any(grepl("population TE approximated by", out.norm)))
  expect_true(any(grepl("population TE approximated by", out.quant)))
  out.cate <- capture.output(print(summary(fit, target = "cate")))
  expect_false(any(grepl("population TE approximated by", out.cate)))
  expect_true(any(grepl("empirical quantiles", out.quant)))

  ## what the sd is of, by method
  says <- function(method, ...) {
    s <- summary(fit, ...)
    s$method.rsp <- method
    sub(
      ".*approximated by: ",
      "",
      grep("approximated by", capture.output(print(s)), value = TRUE)
    )
  }
  sampled <- "posterior draws and variation of the effect between people"
  expect_equal(says("bart"), sampled)
  expect_equal(
    says("bart", pate.style = "ppd"),
    "posterior predictive distribution"
  )
  for (pate.style in c("var.exp", "ppd")) {
    expect_equal(says("p.weight", pate.style = pate.style), sampled)
    expect_equal(
      says("tmle", pate.style = pate.style),
      "standard errors of tmle and any spread of its draws"
    )
  }
  ## the other intervals of "tmle" are of its draws alone
  expect_equal(says("bart", ci.style = "quant"), sampled)
  expect_length(says("tmle", ci.style = "quant"), 0L)
})

test_that("print.bartcFit.summary reports common support cutoffs and suppressed counts", {
  set.seed(22)
  fit <- bartc(
    y,
    z,
    x,
    data = testData,
    method.trt = "bart",
    method.rsp = "bart",
    verbose = FALSE,
    commonSup.rule = "sd",
    n.burn = 3L,
    n.samples = 13L,
    n.trees = 7L,
    n.chains = 1L,
    n.threads = 1L
  )
  sum <- summary(fit)
  out <- capture.output(print(sum))

  expect_true(any(grepl(
    "Common support enforced by cutting using 'sd' rule",
    out
  )))
  expect_true(any(grepl("Suppressed observations:", out)))
  expect_equal(
    sum(sum$n.cut),
    sum(fit$trt & !fit$commonSup.sub) + sum(!fit$trt & !fit$commonSup.sub)
  )
})

test_that("print.bartcFit.summary warns about unstable small-group estimates", {
  set.seed(1)
  n <- 60L
  xx <- matrix(rnorm(3 * n), n, 3)
  zz <- rbinom(n, 1, 0.5)
  yy <- 2 * zz + xx[, 1] + rnorm(n)
  gg <- factor(c(rep("small", 5L), rep("big", n - 5L)))

  fit <- bartc(
    yy,
    zz,
    xx,
    group.by = gg,
    group.effects = TRUE,
    use.ranef = FALSE,
    method.trt = "bart",
    method.rsp = "bart",
    verbose = FALSE,
    n.burn = 3L,
    n.samples = 13L,
    n.trees = 7L,
    n.chains = 1L,
    n.threads = 1L
  )
  sum <- summary(fit)
  expect_true(any(sum$estimates$n <= 10L))

  out <- capture.output(print(sum))
  expect_true(any(grepl("group-size estimates may be unstable", out)))
})

test_that("print.bartcFit of a grouped fit gives each group's effect, named", {
  set.seed(22)
  nn <- 90L
  gg <- factor(rep(c("a", "b", "c"), each = 30L))
  xx <- matrix(rnorm(nn * 2L), nn)
  zz <- rbinom(nn, 1L, 0.5)
  yy <- xx[, 1L] + zz + rnorm(nn)
  fit <- bartc(
    yy,
    zz,
    xx,
    group.by = gg,
    group.effects = TRUE,
    use.ranef = FALSE,
    method.trt = "glm",
    verbose = FALSE,
    n.burn = 3L,
    n.samples = 10L,
    n.trees = 5L,
    n.chains = 1L,
    n.threads = 1L
  )
  out <- capture.output(print(fit))
  digits <- max(3L, getOption("digits") - 3L)
  expect_true(any(grepl(
    "Treatment effect \\(ate, conditional average\\), by group:",
    out
  )))
  effects <- fitted(fit, "cate")
  expect_length(effects, 3L)
  header <- grep("by group:", out)
  expect_identical(
    out[header + 0:2],
    c(out[header], capture.output(print(effects, digits = digits)))
  )
  expect_true(all(
    names(effects) %in% strsplit(trimws(out[header + 1L]), " +")[[1L]]
  ))
  ## the values are not run together on one line
  expect_false(any(grepl(
    paste0(
      "average\\): ",
      format(effects[[1L]], digits = digits),
      format(effects[[2L]], digits = digits)
    ),
    out
  )))
})

test_that("keepCall = FALSE stores no call: print and summary omit it and update refuses, as for a base R fit", {
  fitWith <- function(...) {
    bartc(
      y,
      z,
      x,
      data = testData,
      method.trt = "glm",
      method.rsp = "bart",
      verbose = FALSE,
      seed = 5L,
      n.burn = 3L,
      n.samples = 13L,
      n.trees = 7L,
      n.chains = 1L,
      n.threads = 1L,
      ...
    )
  }
  fit <- fitWith(keepCall = FALSE)

  expect_false("call" %in% names(unclass(fit)))
  expect_null(fit$call)
  expect_null(stats::getCall(fit))
  expect_null(summary(fit)$call)
  expect_false(any(grepl("Call:", capture.output(print(fit)), fixed = TRUE)))
  expect_false(any(grepl(
    "Call:",
    capture.output(print(summary(fit))),
    fixed = TRUE
  )))
  expect_false(any(grepl(
    "NULL",
    capture.output(print(summary(fit))),
    fixed = TRUE
  )))
  expect_error(
    stats::update(fit, n.trees = 9L),
    "need an object with call component"
  )

  ## a fit saved by an earlier version holds the placeholder NULL(), and reads the same
  old <- unclass(fit)
  old[["call"]] <- call("NULL")
  old <- structure(old, class = oldClass(fit))
  expect_null(stats::getCall(old))
  expect_null(summary(old)$call)
  expect_false(any(grepl("Call:", capture.output(print(old)), fixed = TRUE)))
  expect_false(any(grepl(
    "Call:",
    capture.output(print(summary(old))),
    fixed = TRUE
  )))
  expect_error(
    stats::update(old, n.trees = 9L),
    "need an object with call component"
  )

  ## a kept call still prints and updates
  kept <- fitWith()
  expect_true(any(grepl("^Call:", capture.output(print(summary(kept))))))
  expect_is(stats::getCall(kept), "call")
  expect_is(stats::update(kept, n.trees = 9L, n.samples = 8L), "bartcFit")
})

context("what a group's term is, and a group.by that an equation writes too")

set.seed(56)
gtN <- 80L
gtData <- data.frame(
  x = rnorm(gtN),
  g = factor(rep_len(letters[1:4], gtN)),
  a = factor(rep_len(c("u", "v", "v"), gtN)),
  u = rep_len(c(TRUE, FALSE, FALSE), gtN),
  v = rep_len(c(FALSE, FALSE, TRUE, FALSE, TRUE), gtN)
)
gtData$z <- rbinom(gtN, 1L, pnorm(0.5 * gtData$x))
gtData$y <- gtData$x + gtData$z + as.integer(gtData$g) + rnorm(gtN)

gtFit <- function(...) {
  suppressWarnings(suppressMessages(eval(
    as.call(c(
      list(quote(bartc), quote(y), quote(z), quote(x), data = quote(gtData)),
      list(...),
      list(
        n.samples = 5L,
        n.burn = 5L,
        n.trees = 5L,
        n.chains = 1L,
        n.threads = 1L,
        seed = 4L,
        verbose = FALSE,
        keepTrees = TRUE
      )
    )),
    parent.frame()
  )))
}

test_that("a function written out in group.by matches its copy in a term", {
  skip_if_not_installed("stan4bart")
  previous <- options(keep.source = TRUE)
  on.exit(options(previous))
  ## two copies of the text have their own source
  fit <- eval(parse(
    text = "gtFit(
      parametric = quote((function(k) toupper(k))(g)),
      group.by = quote((function(k) toupper(k))(g)),
      use.ranef = FALSE,
      method.trt = 'glm'
    )",
    keep.source = TRUE
  )[[1L]])
  expect_equal(sum(is.na(coef(fit$fit.trt))), 0L)
})

test_that("a function written out among the confounders matches group.by", {
  previous <- options(keep.source = TRUE)
  on.exit(options(previous))
  fit <- eval(parse(
    text = "suppressMessages(bartc(
      y, z, x + (function(k) toupper(k))(g), data = gtData,
      group.by = (function(k) toupper(k))(g), use.ranef = FALSE,
      method.trt = 'glm', n.samples = 5L, n.burn = 5L, n.trees = 5L,
      n.chains = 1L, n.threads = 1L, seed = 4L, verbose = FALSE
    ))",
    keep.source = TRUE
  )[[1L]])
  expect_equal(sum(is.na(coef(fit$fit.trt))), 0L)
})

test_that("a bar inside a function in a confounder is a logical or", {
  confounders <- quote(x + as.numeric(u | v))
  fit <- suppressMessages(eval(call(
    "bartc",
    quote(y),
    quote(z),
    confounders,
    data = quote(gtData),
    group.by = quote(g),
    use.ranef = FALSE,
    method.trt = "glm",
    n.samples = 5L,
    n.burn = 5L,
    n.trees = 5L,
    n.chains = 1L,
    n.threads = 1L,
    seed = 4L,
    verbose = FALSE
  )))
  expect_true("`as.numeric(u | v)`" %in% names(coef(fit$fit.trt)))

  ## with a varying intercept the propensity model is glmer's, which reads a bar
  ## anywhere in its formula
  skip_if_not_installed("lme4")
  skip_if_not_installed("stan4bart")
  fit <- suppressWarnings(suppressMessages(bartc(
    y,
    z,
    x + as.numeric(u | v),
    data = gtData,
    group.by = g,
    method.trt = "glm",
    n.samples = 5L,
    n.burn = 5L,
    n.trees = 5L,
    n.chains = 1L,
    n.threads = 1L,
    seed = 4L,
    verbose = FALSE
  )))
  expect_equal(names(lme4::getME(fit$fit.trt, "cnms")), "g")
})

test_that("a user's function that has the name of one of lme4's is a term", {
  cs <- function(v) toupper(v)
  expect_false(bartCause:::hasBarTerm(quote(x + cs(g))))
  fit <- suppressMessages(bartc(
    y,
    z,
    x + cs(g),
    data = gtData,
    group.by = cs(g),
    use.ranef = FALSE,
    method.trt = "glm",
    n.samples = 5L,
    n.burn = 5L,
    n.trees = 5L,
    n.chains = 1L,
    n.threads = 1L,
    seed = 4L,
    verbose = FALSE
  ))
  expect_equal(sum(is.na(coef(fit$fit.trt))), 0L)
})

test_that("a bar inside a function is a logical or", {
  expect_false(bartCause:::hasBarTerm(quote(as.numeric(u | v))))
  expect_true(bartCause:::hasBarTerm(quote(x + (1 | g))))
  expect_equal(
    bartCause:::withoutBars(quote(as.numeric(u | v) + (x | g))),
    quote(as.numeric(u | v) + (x + g))
  )
  expect_equal(
    bartCause:::parametricVariables(quote(as.numeric(u | v) + (1 | g))),
    list(covariates = c("u", "v"), groups = "g")
  )

  skip_if_not_installed("lme4")
  skip_if_not_installed("stan4bart")
  or <- quote(as.numeric(u | v))
  for (groups in list(list(), list(group.by = quote(g)))) {
    for (method.trt in c("glm", "bart")) {
      fit <- do.call(
        gtFit,
        c(list(parametric = or, method.trt = method.trt), groups),
        quote = TRUE
      )
      expect_true("`as.numeric(u | v)`" %in% colnames(fit$fit.rsp$X))
      expect_equal(
        names(fit$fit.rsp$reTrms$cnms),
        if (length(groups) > 0L) "g"
      )
      expect_equal(
        dim(predict(fit, gtData[1:3, ], group.by = gtData$g[1:3]))[2L],
        3L
      )
    }
  }
})

test_that("a bar in lme4's us() is a group's term", {
  expect_true(bartCause:::hasBarTerm(quote(x + us(x | g))))
  skip_if_not_installed("lme4")
  skip_if_not_installed("stan4bart")
  skip_if_not(packageVersion("lme4") >= "2.0-1", "lme4 has no us()")
  fit <- suppressMessages(gtFit(
    args.trt = quote(list(parametric = quote(us(x | g)))),
    method.trt = "glm"
  ))
  expect_is(fit$fit.trt, "glmerMod")
})

test_that("us() and diag() are group terms with a package in front and inside I()", {
  skip_if_not_installed("lme4")
  skip_if_not_installed("stan4bart")
  gtData$g[c(3, 8)] <- NA
  new <- gtData[1:4, ]
  drawn <- function(term) {
    fit <- gtFit(parametric = term, method.trt = "none")
    set.seed(1)
    list(extract(fit, "mu.cf"), predict(fit, new, type = "mu.0"))
  }
  us <- drawn(quote(us(1 | g)))
  for (term in alist(I(us(1 | g)), I((us(1 | g))), lme4::us(1 | g))) {
    expect_equal(drawn(term), us, info = deparse1(term))
  }
  diag <- drawn(quote(diag(x | g)))
  for (term in alist(I(diag(x | g)), base::diag(x | g))) {
    expect_equal(drawn(term), diag, info = deparse1(term))
  }
  ## and are read by their parts alone
  term <- quote(x + I(base::diag(x | g)))
  expect_equal(
    bartCause:::withoutBars(term),
    call("+", quote(x), quote(x + g))
  )
  expect_false(bartCause:::hasBarTerm(quote(I(x | g))))
})

test_that("a second intercept for the groups is refused by bartc's names", {
  skip_if_not_installed("lme4")
  skip_if_not_installed("stan4bart")
  said <- "'group.by' and 'parametric' both give each group of 'g'"
  expect_error(
    gtFit(
      parametric = quote((1 | g)),
      group.by = quote(g),
      method.trt = "glm"
    ),
    said
  )
  expect_error(
    gtFit(
      parametric = quote((x || g)),
      group.by = quote(g),
      method.trt = "bart"
    ),
    said
  )
  ## group.by as a fixed effect gives no intercept of a group's term
  expect_error(
    gtFit(
      parametric = quote((1 | g) + (x | g)),
      group.by = quote(g),
      use.ranef = FALSE,
      method.trt = "glm"
    ),
    "duplicate group-specific terms"
  )

  ## a slope alone is no second intercept
  fit <- gtFit(
    parametric = quote((0 + x | g)),
    group.by = quote(g),
    method.trt = "glm"
  )
  expect_is(fit, "bartcFit")
})

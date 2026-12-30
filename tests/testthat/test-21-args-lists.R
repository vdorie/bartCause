context("args.rsp and args.trt as variables")

nTrees <- function(sampler) sampler$fit$control@n.trees

test_that("args.rsp and args.trt take a variable or any expression that evaluates to a list", {
  ar <- list(n.trees = 7L)
  expect_equal(nTrees(fit(args.rsp = quote(ar))$fit.rsp), 7L)
  expect_equal(nTrees(fit(args.rsp = quote(list(n.trees = 7L)))$fit.rsp), 7L)
  expect_equal(nTrees(fit(args.rsp = quote(c(ar, list(k = 2))))$fit.rsp), 7L)
  expect_equal(
    nTrees(fit(args.rsp = quote(base::list(n.trees = 7L)))$fit.rsp),
    7L
  )
  expect_equal(nTrees(fit(args.rsp = ar)$fit.rsp), 7L)
  expect_equal(nTrees(fit()$fit.rsp), 10L)

  at <- list(n.trees = 5L)
  expect_equal(nTrees(fit(args.trt = quote(at))$fit.trt), 5L)
  expect_equal(nTrees(fit(args.trt = quote(at))$fit.rsp), 10L)
  expect_equal(
    nTrees(fit(args.rsp = quote(ar), args.trt = quote(at))$fit.trt),
    5L
  )
  expect_equal(
    nTrees(fit(args.rsp = quote(ar), args.trt = quote(at))$fit.rsp),
    7L
  )

  ## the same list read from a variable and written out is the same fit
  prior <- list(power = 1.5, base = 0.7)
  set.seed(1)
  written <- fit(args.rsp = quote(list(power = 1.5, base = 0.7)))
  set.seed(1)
  variable <- fit(args.rsp = quote(prior))
  expect_equal(variable$mu.hat.obs, written$mu.hat.obs)
  expect_equal(variable$fit.rsp$fit$model@tree.prior@power, 1.5)
  expect_equal(variable$fit.rsp$fit$model@tree.prior@base, 0.7)

  ## a value that is language reaches the fit as a value rather than being evaluated
  quoted <- list(k = quote(chi))
  expect_error(fit(args.rsp = quote(quoted)), "'k' is a quoted expression")
  ## and a NULL value is a value
  nothing <- list(n.trees = 7L, k = NULL)
  expect_equal(nTrees(fit(args.rsp = quote(nothing))$fit.rsp), 7L)

  ## an empty list is no arguments
  none <- list()
  expect_equal(nTrees(fit(args.rsp = quote(none))$fit.rsp), 10L)

  expect_error(fit(args.rsp = 3), "'args.rsp' must be a list of arguments")
  unnamed <- list(7L)
  expect_error(
    fit(args.rsp = quote(unnamed)),
    "every element of 'args.rsp' must be named"
  )
  expect_error(
    fit(args.trt = quote(unnamed)),
    "every element of 'args.trt' must be named"
  )
})

test_that("a prior written in a list for args.rsp or args.trt reaches the fit as written", {
  ## chi is not exported by dbarts, so a list that was evaluated first would fail on it
  set.seed(3)
  rsp <- fit(method.trt = "none", k = quote(chi(1.25, Inf)))
  set.seed(3)
  listed <- fit(method.trt = "none", args.rsp = quote(list(k = chi(1.25, Inf))))
  expect_identical(listed$mu.hat.obs, rsp$mu.hat.obs)
  expect_identical(listed$mu.hat.cf, rsp$mu.hat.cf)

  ## the propensity fit is the first drawn, so it matches the top-level k as well
  set.seed(3)
  top <- fit(k = quote(chi(1.25, Inf)))
  set.seed(3)
  listed <- fit(args.trt = quote(list(k = chi(1.25, Inf))))
  expect_identical(listed$p.score, top$p.score)

  ## the forms that were already read: held in a variable, and the string
  held <- list(k = dbarts::dbartsPriors$chi(1.25, Inf))
  set.seed(3)
  variable <- fit(method.trt = "none", args.rsp = quote(held))
  expect_identical(variable$mu.hat.obs, rsp$mu.hat.obs)
  set.seed(3)
  string <- fit(
    method.trt = "none",
    args.rsp = quote(list(k = "chi(1.25, Inf)"))
  )
  expect_identical(string$mu.hat.obs, variable$mu.hat.obs)
})

test_that("each entry of a list written out is evaluated once", {
  counter <- new.env()
  counter$rsp <- 0L
  counter$trt <- 0L
  fitted <- fit(
    args.rsp = quote(list(n.trees = {
      counter$rsp <- counter$rsp + 1L
      7L
    })),
    args.trt = quote(list(n.trees = {
      counter$trt <- counter$trt + 1L
      5L
    }))
  )
  expect_equal(counter$rsp, 1L)
  expect_equal(counter$trt, 1L)
  expect_equal(nTrees(fitted$fit.rsp), 7L)
  expect_equal(nTrees(fitted$fit.trt), 5L)
})

test_that("an empty list, NULL and an unnamed entry are as before", {
  expect_equal(nTrees(fit(args.rsp = quote(list()))$fit.rsp), 10L)
  expect_equal(nTrees(fit(args.trt = quote(list()))$fit.trt), 10L)
  expect_equal(
    nTrees(fit(args.rsp = quote(NULL), args.trt = quote(NULL))$fit.rsp),
    10L
  )
  expect_error(
    fit(args.rsp = quote(list(7L))),
    "every element of 'args.rsp' must be named"
  )
  expect_error(
    fit(args.trt = quote(list(7L))),
    "every element of 'args.trt' must be named"
  )
})

test_that("a forest constraint in a list for args.rsp with method.rsp = 'bcf' is read as before", {
  ## an entry is evaluated by the response fitter, so the constraint is built beforehand
  fitted <- fit(
    method.rsp = "bcf",
    args.rsp = quote(list(
      mu.interactions = dbarts::dbartsForests$interactions(max.order = 1)
    ))
  )
  expect_s3_class(fitted, "bartcFit")
  expect_error(
    fit(
      method.rsp = "bcf",
      args.rsp = quote(list(mu.interactions = interactions(max.order = 1)))
    ),
    "interactions"
  )
})

test_that("an equation held in a variable gives way to a column of its name", {
  d <- formData
  d$held <- rnorm(n)
  d$gap <- replace(d$x1, 1:3, NA)
  draws <- function(held, arguments) {
    call <- as.call(c(
      quote(bartCause::bartc),
      utils::modifyList(
        c(alist(y, z, confounders = x1, data = d, method.trt = "glm"), small),
        c(arguments, list(seed = 1L))
      )
    ))
    env <- list2env(c(list(d = d), held))
    fitted <- eval(call, env)
    list(
      extract(fitted, "mu.obs", sample = "all"),
      extract(fitted, "mu.cf", sample = "all"),
      fitted$p.score
    )
  }
  forms <- list(
    alist(confounders = held),
    alist(args.trt = list(confounders = held)),
    alist(args.rsp = list(confounders = held)),
    alist(confounders = held, method.trt = "bart"),
    alist(confounders = held, method.rsp = "bcf"),
    alist(confounders = held, na.action = na.omit),
    alist(confounders = held, na.action = function(d) {
      d[rev(seq_len(nrow(d))), ]
    }),
    alist(confounders = held, na.action = function(d) {
      d$y <- d$y / 2
      d
    }),
    alist(confounders = held + x2)
  )
  if (requireNamespace("stan4bart", quietly = TRUE)) {
    forms <- c(
      forms,
      list(
        alist(parametric = held),
        alist(args.trt = list(parametric = held)),
        alist(args.rsp = list(parametric = held))
      )
    )
  }
  for (form in forms) {
    ofColumn <- draws(NULL, form)
    for (held in list(
      "x2",
      "z + gap",
      ".",
      "offset(x2)",
      "no equation",
      quote(x2),
      ~x2,
      rnorm(n)
    )) {
      expect_equal(
        draws(list(held = held), form),
        ofColumn,
        info = paste(deparse1(form), deparse1(held))
      )
    }
  }
  ## a column that the response is made of is one too: what a string of its name
  ## says, here a column with missing values, is not read
  gained <- function(...) {
    call <- quote(bartc(y - held, z, held, data = d, na.action = na.omit))
    env <- list2env(list(d = d, ...))
    extract(eval(as.call(c(as.list(call), small, seed = 1L)), env), "mu.obs")
  }
  expect_equal(gained(held = "gap"), gained())
  ## where there is none, the equation is read, as is one that is only quoted
  written <- draws(NULL, alist(confounders = x1 + x2))
  names(d)[names(d) == "held"] <- "other"
  for (held in list("x1 + x2", quote(x1 + x2))) {
    expect_equal(draws(list(held = held), alist(confounders = held)), written)
  }
  for (form in alist(
    quote(x1 + x2),
    "x1 + x2",
    paste(c("x1", "x2"), collapse = "+"),
    held$x1
  )) {
    arguments <- list(confounders = form)
    expect_equal(draws(list(held = list(x1 = "x1 + x2")), arguments), written)
  }
})

test_that("telling a column from a held equation takes no random numbers", {
  d <- formData
  d$held <- rnorm(n)
  drawsWith <- function(held) {
    set.seed(9)
    call <- quote(bartc(
      y,
      z,
      {
        runif(1)
        held
      },
      data = d,
      method.trt = "glm"
    ))
    fitted <- eval(as.call(c(as.list(call), small)))
    list(extract(fitted, "mu.obs"), runif(1))
  }
  ## a number is not read twice, and a string is
  expect_equal(drawsWith("x2"), drawsWith(rnorm(n)))
})

test_that("the weights of a glm propensity model hide no variable of a held equation", {
  d <- formData[c("y", "z", "x1")]
  w <- formData$x2
  held <- "x1 + w"
  scores <- function(confounders) {
    eval(bquote(
      bartc(
        y,
        z,
        .(confounders),
        data = d,
        weights = exp(x1),
        method.trt = "glm",
        ..(small)
      ),
      splice = TRUE
    ))$p.score
  }
  expect_equal(scores(quote(held)), scores(quote(x1 + w)))
})

test_that("an estimand or a p.score in args.rsp is not used, with where to give it", {
  for (method.rsp in c("bart", "bcf", "p.weight", "tmle")) {
    fitRsp <- function(...) {
      withCallingHandlers(
        bartc(
          y,
          z,
          x1 + x2,
          data = formData,
          method.rsp = method.rsp,
          n.samples = 4L,
          n.burn = 2L,
          n.trees = 5L,
          n.chains = 1L,
          n.threads = 1L,
          seed = 1L,
          verbose = FALSE,
          ...
        ),
        warning = function(w) said <<- c(said, conditionMessage(w))
      )
    }
    said <- character()
    plain <- suppressWarnings(fitRsp())
    att <- suppressWarnings(fitRsp(args.rsp = list(estimand = "att")))
    expect_equal(extract(att, "pate"), extract(plain, "pate"))
    suppressWarnings(fitRsp(args.rsp = list(estimand = "ATT")))
    told <- "arguments not used: 'estimand' (give it to bartc itself)"
    expect_equal(sum(said == told), 2L, label = method.rsp)
    scored <- suppressWarnings(fitRsp(args.rsp = list(p.score = x1)))
    expect_equal(extract(scored, "pate"), extract(plain, "pate"))
    told <- "arguments not used: 'p.score' (give propensity scores by method.trt)"
    expect_true(told %in% said, label = method.rsp)
  }
})

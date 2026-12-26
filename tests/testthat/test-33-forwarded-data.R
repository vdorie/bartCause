context(
  "data and the arguments read with it, forwarded through a wrapper's dots"
)

## a wrapper that holds its defaults and forwards its dots reads data, a local
## subset and local weights where they were written, and a name in a condition
## where the wrapper was called, as a direct call does

mkData <- function(n, effect, seed) {
  set.seed(seed)
  x <- rnorm(n)
  x2 <- runif(n)
  z <- rbinom(n, 1L, pnorm(0.3 * x))
  data.frame(x = x, x2 = x2, z = z, y = 1 + x + effect * z + rnorm(n, 0, 0.3))
}
good <- mkData(60L, 1, 1)
other <- mkData(60L, 3, 3)

w1 <- function(...) {
  bartc(
    ...,
    verbose = FALSE,
    seed = 7L,
    n.samples = 20L,
    n.burn = 20L,
    n.trees = 10L,
    n.chains = 1L,
    n.threads = 1L,
    method.trt = "glm"
  )
}
w2 <- function(...) w1(...)
direct <- function(...) {
  bartc(
    ...,
    verbose = FALSE,
    seed = 7L,
    n.samples = 20L,
    n.burn = 20L,
    n.trees = 10L,
    n.chains = 1L,
    n.threads = 1L,
    method.trt = "glm"
  )
}

## the fit's estimate and the rows it used
summ <- function(fit) {
  list(
    est = as.vector(extract(fit, "cate")),
    trt = fit$trt,
    n = length(fit$trt)
  )
}

test_that("data read in the function that wrote it, not the wrapper's frame or the workspace", {
  ref <- summ(direct(y, z, x, data = good))
  decoy <- mkData(40L, 50, 9)
  dat <- decoy

  expect_equal(summ((function(dat) w1(y, z, x, data = dat))(good)), ref)
  expect_equal(summ((function(dat) w2(y, z, x, data = dat))(good)), ref)
  expect_equal(summ((function(d) w1(y, z, x, data = d))(good)), ref)

  ## no object of that name in the workspace
  rm(dat)
  expect_equal(summ((function(dat) w1(y, z, x, data = dat))(good)), ref)

  ## the wrapper writes a data set of its own under the same name
  wOwn <- function(...) {
    dat <- other
    bartc(
      ...,
      verbose = FALSE,
      seed = 7L,
      n.samples = 20L,
      n.burn = 20L,
      n.trees = 10L,
      n.chains = 1L,
      n.threads = 1L,
      method.trt = "glm"
    )
  }
  expect_equal(summ((function(dat) wOwn(y, z, x, data = dat))(good)), ref)

  ## the data is an expression of the caller's variables
  rows <- 1:40
  ref40 <- summ(direct(y, z, x, data = good[rows, ]))
  expect_equal(
    summ((function(dat) {
      rows <- 1:40
      w1(y, z, x, data = dat[rows, ])
    })(good)),
    ref40
  )

  ## over a list of data sets, a Map and a split
  both <- list(good, other)
  refs <- lapply(both, function(d) summ(direct(y, z, x, data = d)))
  expect_equal(lapply(both, function(d) summ(w1(y, z, x, data = d))), refs)
  expect_equal(unname(Map(function(d) summ(w1(y, z, x, data = d)), both)), refs)
  stacked <- rbind(good, other)
  stacked$g <- rep(1:2, each = 60L)
  expect_equal(
    unname(lapply(split(stacked[, 1:4], stacked$g), function(d) {
      summ(w1(y, z, x, data = d))
    })),
    refs
  )
})

test_that("a local subset, local weights and local response are read in the function that wrote them", {
  keep <- rep(c(TRUE, FALSE), 30L)
  s <- rep(TRUE, 60L)
  refSub <- summ(direct(y, z, x, data = good, subset = keep))
  expect_equal(refSub$n, 30L)
  expect_equal(
    summ((function(dat) {
      s <- keep
      w1(y, z, x, data = dat, subset = s)
    })(good)),
    refSub
  )
  expect_equal(
    summ((function(dat) {
      s <- keep
      w2(y, z, x, data = dat, subset = s)
    })(good)),
    refSub
  )

  pw <- runif(60L, 0.5, 2)
  refW <- summ(direct(y, z, x, data = good, weights = pw))
  expect_equal(
    summ((function(dat) {
      pw <- pw
      w1(y, z, x, data = dat, weights = pw)
    })(good)),
    refW
  )
  expect_equal(
    summ((function(dat) {
      pw <- rep(2, 60L)
      w1(y, z, x, data = dat, weights = pw)
    })(good)),
    summ(direct(y, z, x, data = good, weights = rep(2, 60L)))
  )

  expect_equal(
    summ((function(dat) {
      yy <- dat$y
      w1(yy, z, x, data = dat)
    })(good)),
    summ((function(dat) {
      yy <- dat$y
      direct(yy, z, x, data = dat)
    })(good))
  )
})

test_that("a name in a condition is read where the wrapper was called, at any depth", {
  cut <- -99
  ref <- summ(direct(y, z, x, data = good, subset = x > 0))
  expect_true(ref$n < 60L)
  expect_equal(
    summ((function() {
      cut <- 0
      w1(y, z, x, data = good, subset = x > cut)
    })()),
    ref
  )
  expect_equal(
    summ((function() {
      cut <- 0
      w2(y, z, x, data = good, subset = x > cut)
    })()),
    ref
  )
  expect_equal(
    summ((function(dat) {
      cut <- 0
      w1(y, z, x, data = dat, subset = x > cut)
    })(good)),
    ref
  )
  expect_equal(
    summ(lapply(1L, function(i) {
      cut <- 0
      w1(y, z, x, data = good, subset = x > cut)
    })[[1L]]),
    ref
  )
  ## a name of the workspace is still found
  cut <- 0
  expect_equal(summ(w1(y, z, x, data = good, subset = x > cut)), ref)

  ## a condition written inside an intermediate wrapper reads its own variables
  ## there; one the outer caller wrote reads the outer caller's
  inner <- function(...) {
    cut <- 0
    direct(..., subset = x > cut)
  }
  outer <- function(d) {
    cut <- -5
    inner(y, z, x, data = d)
  }
  cut <- -5
  expect_equal(summ(outer(good)), ref)
  expect_equal(summ(inner(y, z, x, data = good)), ref)
  inner2 <- function(...) direct(...)
  outer2 <- function(d) {
    cut <- 0
    inner2(y, z, x, data = d, subset = x > cut)
  }
  expect_equal(summ(outer2(good)), ref)
  cut <- 0
  outer3 <- function(d) {
    cut <- -5
    inner2(y, z, x, data = d, subset = x > cut)
  }
  expect_equal(summ(outer3(good))$n, 60L)

  ## two functions write a condition and weights that use the same name, in either order
  set.seed(5)
  big <- mkData(200L, 1, 5)
  big$w <- runif(200L, 0.5, 1.5)
  refTwo <- summ(direct(
    y,
    z,
    x,
    data = big,
    subset = x > 0.5,
    weights = w * 0.2
  ))
  expect_equal(refTwo$n, sum(big$x > 0.5))
  innerW <- function(...) {
    cut <- 0.2
    direct(..., weights = w * cut)
  }
  callerS <- function(d) {
    cut <- 0.5
    innerW(y, z, x, data = d, subset = x > cut)
  }
  expect_equal(summ(callerS(big)), refTwo)
  innerS <- function(...) {
    cut <- 0.5
    direct(..., subset = x > cut)
  }
  callerW <- function(d) {
    cut <- 0.2
    innerS(y, z, x, data = d, weights = w * cut)
  }
  expect_equal(summ(callerW(big)), refTwo)

  ## the same with a cut of 3 in the weights and 0.5 in the condition
  refThree <- summ(direct(
    y,
    z,
    x,
    data = big,
    subset = x > 0.5,
    weights = w * 3
  ))
  innerW3 <- function(...) {
    cut <- 3
    direct(..., weights = w * cut)
  }
  expect_equal(
    summ((function(d) {
      cut <- 0.5
      innerW3(y, z, x, data = d, subset = x > cut)
    })(big)),
    refThree
  )
  innerS5 <- function(...) {
    cut <- 0.5
    direct(..., subset = x > cut)
  }
  expect_equal(
    summ((function(d) {
      cut <- 3
      innerS5(y, z, x, data = d, weights = w * cut)
    })(big)),
    refThree
  )

  ## and a transformed response with a local constant
  refLog <- summ(direct(log(y + 10), z, x, data = good))
  expect_equal(
    summ((function() {
      c0 <- 10
      w1(log(y + c0), z, x, data = good)
    })()),
    refLog
  )
})

test_that("a fit made through a wrapper keeps the expressions as written, and updates as a direct fit does", {
  cut <- 0.5
  fit <- w1(y, z, x, data = good, subset = x > cut)
  ref <- direct(y, z, x, data = good, subset = x > cut)
  expect_equal(getCall(fit)$subset, quote(x > cut))
  expect_equal(
    summ(update(fit, n.samples = 30L)),
    summ(update(ref, n.samples = 30L))
  )
  expect_equal(
    summ(update(fit, subset = x > 0)),
    summ(update(ref, subset = x > 0))
  )

  ## a function's own variable
  inFn <- function(d) {
    cut <- 0.5
    w1(y, z, x, data = d, subset = x > cut)
  }
  expect_equal(getCall(inFn(good))$subset, quote(x > cut))
})

test_that("a column or a variable named like a generated binding does not hide it", {
  cut <- 0
  ref <- summ(direct(y, z, x, data = good, subset = x > cut))
  clash <- good
  clash$.subset.cut <- 100
  expect_equal(summ(w1(y, z, x, data = clash, subset = x > cut))$n, ref$n)
  inFn <- function(d) {
    cut <- 0
    .subset.cut <- 100
    w1(y, z, x, data = d, subset = x > cut)
  }
  expect_equal(summ(inFn(good)), ref)
  inFn2 <- function(d) {
    cut <- 0
    w1(y, z, x, data = d, subset = x > cut + 0 * .subset.cut)
  }
  .subset.cut <- 100
  expect_equal(summ(inFn2(good)), ref)
})

test_that("the stored call keeps the written form of every forwarded argument, so each updates through a wrapper", {
  keep <- good$x > 0
  yy <- good$y
  pw <- rep(1, 60L) * 2
  goodG <- good
  goodG$g <- rep(1:2, 30L)
  off <- 0
  wg <- function(...) w1(..., use.ranef = FALSE)
  dg <- function(...) direct(..., use.ranef = FALSE)
  cases <- list(
    subset = list(subset = quote(which(keep))),
    weights = list(weights = quote(rep(1, 60L) * 2)),
    weights.rsp = list(weights.rsp = quote(rep(1, 60L) * 2)),
    offset.rsp = list(offset.rsp = quote(rep(1, 60L) * 2)),
    offset.trt = list(offset.trt = quote(rep(1, 60L) / 2)),
    data = list(data = quote(good[keep, ])),
    response = list(response = quote(yy + 0)),
    confounders = list(confounders = quote(x + I(x2^2))),
    group.by = list(group.by = quote(as.factor(g + off)), data = quote(goodG)),
    symbols = list(response = quote(yy), weights = quote(pw))
  )
  for (name in names(cases)) {
    args <- cases[[name]]
    given <- utils::modifyList(
      list(
        response = quote(y),
        treatment = quote(z),
        confounders = quote(x),
        data = quote(good)
      ),
      args
    )
    mk <- function(f) as.call(c(list(f), given))
    fit <- eval(mk(quote(wg)))
    ref <- eval(mk(quote(dg)))
    for (a in names(args)) {
      expect_equal(getCall(fit)[[a]], args[[a]], info = name)
    }
    expect_false(
      any(grepl(
        "^\\.(subset|weights|weights.rsp|offset.rsp|offset.trt|data|response|treatment|group.by)\\.?",
        all.names(getCall(fit))
      )),
      info = name
    )
    expect_equal(
      summ(update(fit, n.samples = 30L)),
      summ(update(ref, n.samples = 30L)),
      info = name
    )
  }
})

test_that("no stored call, the glm treatment fit's included, holds a name generated for reading", {
  cut <- 0
  fit <- w1(y, z, x, data = good, subset = x > cut, weights = x * cut + 1)
  expect_equal(fit$fit.trt$call$subset, quote(x > cut))
  expect_false(any(grepl(
    "^\\.(subset|weights)\\.",
    all.names(fit$fit.trt$call)
  )))
  expect_false(any(grepl("^\\.(subset|weights)\\.", all.names(getCall(fit)))))
})

test_that("a formula with a dot, a transformed confounder and a prior expression reach the fit as in a direct call", {
  dat <- good[, c("y", "z", "x", "x2")]
  for (conf in list(quote(.), quote(x + I(x^2)), quote(x + x2))) {
    ref <- eval(bquote(direct(y, z, .(conf), data = dat)))
    got <- eval(bquote((function(dd) w1(y, z, .(conf), data = dd))(dat)))
    expect_equal(
      as.vector(extract(got, "cate")),
      as.vector(extract(ref, "cate"))
    )
    expect_equal(colnames(got$fit.rsp$varcount), colnames(ref$fit.rsp$varcount))
  }

  ## a prior expression written in the forwarded dots is read as in the direct call
  refK <- direct(y, z, x, data = dat, k = 3)
  gotK <- (function(dd) {
    kk <- 3
    w1(y, z, x, data = dd, k = kk)
  })(dat)
  expect_equal(
    as.vector(extract(gotK, "cate")),
    as.vector(extract(refK, "cate"))
  )
})

test_that("a call through a wrapper without data reads the function's own variables, as a direct call does", {
  yy <- good$y
  zz <- good$z
  xx <- good$x
  ref <- summ(direct(yy, zz, xx))
  local <- function() {
    yy <- 2 * good$y
    zz <- good$z
    xx <- good$x
    list(w1(yy, zz, xx), direct(yy, zz, xx))
  }
  fits <- local()
  expect_equal(summ(fits[[1L]]), summ(fits[[2L]]))
  expect_false(isTRUE(all.equal(summ(fits[[1L]])$est, ref$est)))
})

test_that("a fit made through a wrapper without data stores the expressions as written, and updates", {
  skip_if_not_installed("stan4bart")
  yy <- good$y
  zz <- good$z
  xx <- good$x
  pp <- good$x2
  ww <- runif(60L, 0.5, 1.5)
  wn <- function(...) {
    bartc(
      ...,
      verbose = FALSE,
      seed = 7L,
      n.samples = 20L,
      n.burn = 20L,
      n.trees = 10L,
      n.chains = 1L,
      n.threads = 1L,
      method.trt = "none"
    )
  }
  dn <- function(...) {
    bartc(
      ...,
      verbose = FALSE,
      seed = 7L,
      n.samples = 20L,
      n.burn = 20L,
      n.trees = 10L,
      n.chains = 1L,
      n.threads = 1L,
      method.trt = "none"
    )
  }
  fit <- wn(yy, zz, xx, parametric = pp, weights = ww)
  ref <- dn(yy, zz, xx, parametric = pp, weights = ww)
  for (a in c(
    "response",
    "treatment",
    "confounders",
    "parametric",
    "weights"
  )) {
    expect_equal(getCall(fit)[[a]], getCall(ref)[[a]], info = a)
  }
  expect_false(any(grepl("^\\.\\.[0-9]+$", all.names(getCall(fit)))))
  expect_equal(summ(fit), summ(ref))
  expect_equal(
    summ(update(fit, n.samples = 25L)),
    summ(update(ref, n.samples = 25L))
  )

  ## a wrapper deeper still, and one that forwards some of its arguments only
  wn2 <- function(...) wn(...)
  expect_equal(getCall(wn2(yy, zz, xx))$treatment, quote(zz))
  part <- function(resp, ...) {
    bartc(
      resp,
      ...,
      verbose = FALSE,
      seed = 7L,
      n.samples = 20L,
      n.burn = 20L,
      n.trees = 10L,
      n.chains = 1L,
      n.threads = 1L,
      method.trt = "none"
    )
  }
  expect_equal(getCall(part(yy, zz, xx))$response, quote(resp))
  expect_equal(getCall(part(yy, zz, xx))$confounders, quote(xx))
})

test_that("a wrapper's own local named like a generated name is read as the wrapper wrote it", {
  set.seed(33)
  dd <- data.frame(
    y = rnorm(60L),
    z = rbinom(60L, 1L, 0.5),
    x = rnorm(60L),
    w = runif(60L, 0.5, 1.5)
  )
  cut <- 0.2
  ## weights are shares, so only a power of them moves the average
  wr <- function(...) {
    .subset.cut <- 3
    bartc(
      ...,
      weights = w^.subset.cut,
      verbose = FALSE,
      seed = 3L,
      n.trees = 10L,
      n.samples = 20L,
      n.burn = 20L,
      n.chains = 1L,
      n.threads = 1L
    )
  }
  fit <- wr(y, z, x, data = dd, subset = x > cut)
  .subset.cut <- 3
  ref <- bartc(
    y,
    z,
    x,
    data = dd,
    subset = x > cut,
    weights = w^.subset.cut,
    verbose = FALSE,
    seed = 3L,
    n.trees = 10L,
    n.samples = 20L,
    n.burn = 20L,
    n.chains = 1L,
    n.threads = 1L
  )
  expect_equal(extract(fit, "cate"), extract(ref, "cate"))
  expect_equal(fit$trt, ref$trt)
  expect_equal(getCall(fit)$subset, quote(x > cut))
  expect_equal(getCall(fit)$weights, quote(w^.subset.cut))
})

test_that("a list for args.rsp or args.trt written in a forwarded call is read as in a direct call", {
  settings <- list(
    verbose = FALSE,
    seed = 7L,
    n.samples = 6L,
    n.burn = 4L,
    n.trees = 5L,
    n.chains = 1L,
    n.threads = 1L
  )
  ## what each function holds under the names below is not what the call means
  once <- function(...) {
    by <- 100
    trees <- 3L
    off <- "x"
    scaled <- function(v) 0 * v
    w <- "x"
    bartc(...)
  }
  twice <- function(...) {
    by <- -100
    once(...)
  }
  dat <- good
  dat$w <- rev(good$x2)
  dat$arm <- dat$z + 1
  dat$y0 <- dat$y > 1
  ## 'n.trees' is no argument that reads the data
  dat$trees <- 1
  y <- dat$y
  z <- dat$z
  X <- as.matrix(dat["x"])
  by <- 2
  off <- dat$x2
  held <- "x + w"
  trees <- 7L
  scaled <- function(v) by * v
  given <- list(confounders = "x + w", n.trees = trees)
  ofTreatment <- list(offset = by * z)
  ## a string of a column's name is not read in its place
  w <- "x"
  forms <- alist(
    bartc(y, z, x, data = dat, args.trt = list(confounders = w)),
    bartc(y, z, x, data = dat, args.trt = list(confounders = held)),
    bartc(
      y,
      z,
      x,
      data = dat,
      method.trt = "glm",
      args.trt = list(confounders = w + x2, weights = exp(x), offset = w / by)
    ),
    bartc(
      y,
      z,
      x,
      data = dat,
      args.trt = list(k = by, n.trees = trees),
      args.rsp = list(confounders = x + w, k = chi(1.25, Inf))
    ),
    bartc(y, z, x, data = dat, args.rsp = list(offset = by * z + off)),
    bartc(y, z, x, data = dat, args.rsp = list(offset = scaled(z))),
    bartc(
      y,
      arm == 2,
      x,
      data = dat,
      args.rsp = list(offset = by * (arm == 2) + w)
    ),
    bartc(
      y,
      z,
      x,
      data = dat,
      method.rsp = "bcf",
      args.rsp = list(offset = by * z, confounders = x + w)
    ),
    bartc(
      y,
      z,
      x,
      data = dat,
      subset = x > -by,
      na.action = function(d) d[rev(seq_len(nrow(d))), ],
      args.rsp = list(offset = by * z + w)
    ),
    bartc(y0, z, x, data = dat, args.rsp = list(offset = scaled(z))),
    bartc(y, z, X, args.rsp = list(offset = by * z + off)),
    bartc(y, z, X, args.trt = list(confounders = off, n.trees = trees)),
    ## one held in a variable is its value, the same at both treatments
    bartc(y, z, x, data = dat, args.trt = given, args.rsp = ofTreatment),
    ## and each argument of the call itself reads its functions so too
    bartc(y, z, x, data = dat, offset.rsp = scaled(z))
  )
  drawsOf <- function(fit) {
    c(
      lapply(c("mu.0", "mu.1"), extract, object = fit, sample = "all"),
      list(fit$p.score)
    )
  }
  for (form in forms) {
    form <- as.call(c(as.list(form), settings))
    direct <- suppressMessages(eval(form))
    for (wrapper in alist(once, twice)) {
      form[[1L]] <- wrapper
      fit <- suppressMessages(eval(form))
      expect_equal(drawsOf(fit), drawsOf(direct), info = deparse1(form))
      expect_equal(as.list(fit$call)[-1L], as.list(direct$call)[-1L])
      expect_false(any(grepl("^\\.args", all.names(fit$fit.trt$call))))
      expect_equal(
        drawsOf(suppressMessages(update(fit, n.samples = 5L))),
        drawsOf(suppressMessages(update(direct, n.samples = 5L))),
        info = deparse1(form)
      )
    }
  }
  ## two functions that each wrote an argument can use one name
  plain <- function(...) bartc(...)
  middle <- function(...) {
    off <- rep(c(1, 3), 30L)
    plain(..., weights = off)
  }
  form <- quote(middle(y, z, x, data = dat, args.rsp = list(offset = off)))
  fit <- suppressMessages(eval(as.call(c(as.list(form), settings))))
  form[[1L]] <- quote(bartc)
  form$weights <- quote(rep(c(1, 3), 30L))
  direct <- suppressMessages(eval(as.call(c(as.list(form), settings))))
  expect_equal(drawsOf(fit), drawsOf(direct))
  ## each entry is evaluated once
  count <- 0
  counted <- function(v) {
    count <<- count + 1
    v
  }
  form <- quote(twice(y, z, x, data = dat, args.rsp = list(k = counted(by))))
  suppressMessages(eval(as.call(c(as.list(form), settings))))
  expect_equal(count, 1)
  ## and its names are checked as those of a direct call are
  expect_error(
    once(y, z, x, data = dat, args.rsp = list(offset.rsp = off)),
    "'offset.rsp' is not an argument in 'args.rsp'",
    fixed = TRUE
  )
})

test_that("each name in a forwarded argument is read where that argument was written", {
  dat <- good
  y <- dat$y
  z <- dat$z
  x <- dat$x
  x2 <- dat$x2
  set.seed(5)
  o1 <- rnorm(60L)
  o2 <- rnorm(60L)
  p1 <- runif(60L)
  p2 <- 1 + 3 * runif(60L)
  ## what the variables of the functions below are named, elsewhere
  o <- rnorm(60L)
  w <- runif(60L)
  h <- function(...) w1(y, z, x, data = dat, ...)
  drawsOf <- function(fit) {
    fit <- suppressMessages(fit)
    list(
      extract(fit, "mu.1", sample = "all"),
      extract(fit, "mu.0", sample = "all"),
      fit$p.score
    )
  }
  expect_reads <- function(fit, ...) expect_equal(drawsOf(fit), drawsOf(h(...)))
  asCaller <- function(expr) {
    o <- o2
    w <- p2
    eval(substitute(expr))
  }

  ## two arguments of the same text from two functions
  addsList <- function(...) {
    o <- o1
    h(args.rsp = list(offset = o), ...)
  }
  expect_reads(
    asCaller(addsList(args.trt = list(offset = o))),
    args.rsp = list(offset = o1),
    args.trt = list(offset = o2)
  )
  addsWeights <- function(...) {
    w <- p1
    w1(y, z, x, data = dat, weights = w, ...)
  }
  expect_reads(
    asCaller(addsWeights(weights.rsp = w)),
    weights = p1,
    weights.rsp = p2
  )
  addsOffset <- function(...) {
    o <- o1
    w1(y, z, x, data = dat, offset.trt = o, ...)
  }
  expect_reads(
    asCaller(addsOffset(offset.rsp = o)),
    offset.trt = o1,
    offset.rsp = o2
  )

  ## the dots of the function that wrote it
  for (own in alist(
    function(...) h(weights = p2, args.rsp = list(offset = ..1)),
    function(...) h(weights = p2, args.rsp = list(offset = ...elt(1))),
    function(...) h(weights = p2, offset.rsp = ..1)
  )) {
    expect_reads(eval(own)(o1), weights = p2, offset.rsp = o1)
  }
  own <- function(...) h(weights = p2, offset.rsp = ..1 + x)
  expect_reads(own(o1), weights = p2, offset.rsp = o1 + x)

  ## one that is not there is not taken from the function between
  holds <- function(...) {
    onlyHere <- o1
    bartc(
      y,
      z,
      x,
      data = dat,
      ...,
      verbose = FALSE,
      n.burn = 5L,
      n.trees = 5L,
      n.chains = 1L,
      n.threads = 1L,
      method.trt = "glm"
    )
  }
  for (call in alist(
    holds(offset.rsp = onlyHere),
    holds(offset.rsp = onlyHere + x),
    holds(args.rsp = list(offset = onlyHere)),
    holds(args.rsp = list(n.samples = onlyHere)),
    holds(args.rsp = list(confounders = x + onlyHere))
  )) {
    expect_error(
      eval(call),
      "object 'onlyHere' not found",
      fixed = TRUE,
      info = deparse1(call)
    )
  }

  ## the terms of an equation of variables beside the data stay terms, as do
  ## those of one held in a variable
  whole <- dat
  whole$a <- o1
  whole$b <- p1
  ofLocal <- function(confounders) {
    a <- o1
    b <- p1
    held <- "x + a"
    . <- "x"
    fit <- eval(bquote(w1(y, z, .(confounders), data = dat)))
    c(drawsOf(fit), ncol(fit$fit.rsp$varcount))
  }
  equations <- alist(
    a + b,
    a + b,
    held,
    x + a,
    a + b + a,
    a + b,
    . + a + b,
    .
  )
  for (i in c(1L, 3L, 5L, 7L)) {
    ref <- eval(bquote(w1(y, z, .(equations[[i + 1L]]), data = whole)))
    expect_equal(
      ofLocal(equations[[i]]),
      c(drawsOf(ref), ncol(ref$fit.rsp$varcount)),
      info = deparse1(equations[[i]])
    )
  }

  ## a name that another object of the call explains is read there
  other <- list(o = o1)
  expect_reads(
    asCaller(h(args.rsp = list(offset = x * with(other, o)))),
    offset.rsp = x * o1
  )

  ## an entry that is not read with the data
  own <- function(...) h(weights = p2, args.rsp = list(k = ...elt(1)))
  expect_reads(own(3), weights = p2, args.rsp = list(k = 3))

  ## a function is told from a variable of its name, and one written out has
  ## its own arguments
  scaled <- function(v) 3 * v
  masks <- function(...) {
    scaled <- function(v) v
    h(...)
  }
  asCaller({
    scaled <- 1
    v <- 5
    expect_reads(masks(offset.rsp = scaled(x) + o), offset.rsp = 3 * x + o2)
    expect_reads(
      masks(
        offset.rsp = vapply(
          x,
          function(v, by = scaled) (v + by) * 2 + 0 * x[1],
          0
        )
      ),
      offset.rsp = 2 * (x + 1)
    )
  })

  ## an offset is written with the treatment where both name the same one
  tr <- z
  onArms <- function(...) w1(y, confounders = x, data = dat, ...)
  expect_offsets <- function(fit, direct) {
    expect_equal(drawsOf(fit), drawsOf(direct))
  }
  expect_offsets(
    onArms(offset.rsp = 2 * tr + x, treatment = tr),
    direct(y, z, x, data = dat, offset.rsp = 2 * z + x)
  )
  expect_offsets(
    onArms(
      treatment = tr == 1,
      offset.rsp = vapply(x, function(tr) 2 * (tr == 1) + 0 * x[1], 0)
    ),
    direct(y, z, x, data = dat, offset.rsp = 0 * x)
  )
  addsTreatment <- function(...) {
    tr <- z
    onArms(treatment = tr, ...)
  }
  asCaller({
    tr <- o
    expect_offsets(
      addsTreatment(offset.rsp = tr + x),
      direct(y, z, x, data = dat, offset.rsp = o2 + x)
    )
  })

  ## a '.' leaves out the column that a treatment is taken from, by any
  ## spelling, out of a data frame that only its writer has
  h2 <- function(...) w1(...)
  environment(h2) <- list2env(list(w1 = w1), parent = globalenv())
  ofFrame <- function(dot) {
    own <- dat
    treatments <- alist(own$z, own["z"], own[["z"]], 1 * (own[["z"]] == 1))
    lapply(treatments, function(treatment) {
      drawsOf(eval(bquote(h2(y, .(treatment), .(dot), data = own))))
    })
  }
  expect_equal(ofFrame(quote(.)), ofFrame(quote(x + x2)))

  ## one left empty is not given
  expect_reads(h(weights = , args.rsp = ))

  ## a function that has returned leaves the values of what it forwards
  returned <- function(...) function() h(...)
  expect_reads(asCaller(returned(offset.rsp = o))(), offset.rsp = o2)
  expect_reads(returned(offset.rsp = exp(x) * 2)(), offset.rsp = exp(x) * 2)
  assign(".forwardedOnly", o1, globalenv())
  on.exit(rm(".forwardedOnly", envir = globalenv()))
  expect_error(
    returned(offset.rsp = .forwardedOnly + x)(),
    "the variables of '.forwardedOnly' in 'offset.rsp' cannot be found",
    fixed = TRUE
  )

  ## a list that reads no column is its value, whoever wrote it
  part <- function(...) function() h(...)
  expect_reads(
    asCaller(part(args.rsp = list(offset = o)))(),
    offset.rsp = o2
  )

  ## a call made in an environment that is no running function's, also where the
  ## function between calls bartc in eval()
  he <- function(...) eval(quote(h(...)))
  for (wrapper in alist(h, he)) {
    late <- function(e) function() e
    ofDead <- asCaller(late(eval(call(
      deparse(wrapper),
      offset.rsp = quote(o * x)
    ))))
    expect_reads(ofDead(), offset.rsp = o2 * x)
    fit <- do.call(
      deparse(wrapper),
      alist(args.rsp = list(offset = o * x), args.trt = list(offset = o)),
      envir = list2env(list(o = o2), parent = environment())
    )
    expect_reads(
      fit,
      args.rsp = list(offset = o2 * x),
      args.trt = list(offset = o2)
    )
  }

  ## Recall and NextMethod, whose calls R records as the first one: that of
  ## Recall itself is there to read
  again <- function(k, ...) {
    if (k == 0) {
      return(h(...))
    }
    o <- o2
    if (k == 1) {
      Recall(0, args.rsp = list(offset = o))
    } else {
      Recall(0, offset.rsp = o * x)
    }
  }
  forFit <- function(object, ...) UseMethod("forFit")
  forFit.default <- function(object, ...) h(...)
  forFit.whole <- function(object, ...) {
    o <- o2
    NextMethod(forFit, object, args.rsp = list(offset = o))
  }
  forFit.part <- function(object, ...) {
    o <- o2
    NextMethod(forFit, object, offset.rsp = o * x)
  }
  expect_reads(again(1), offset.rsp = o2)
  expect_reads(again(2), offset.rsp = o2 * x)
  expect_reads(forFit(structure(1, class = "whole")), offset.rsp = o2)
  lost <- "the variables of 'o' in 'offset.rsp' cannot be found"
  expect_error(forFit(structure(1, class = "part")), lost, fixed = TRUE)

  ## what the function between reads itself is not hidden by a name forwarded
  ownFunction <- function(...) {
    sc <- function(x) exp(x)
    w1(y, z, x, data = dat, offset.trt = sc(x), ...)
  }
  ownGet <- function(...) {
    w <- p1
    bartc(
      y,
      z,
      x,
      data = dat,
      weights = get("w"),
      ...,
      verbose = FALSE,
      seed = 7L,
      n.samples = 20L,
      n.burn = 20L,
      n.trees = 10L,
      n.chains = 1L,
      n.threads = 1L,
      method.trt = "glm"
    )
  }
  asCaller({
    sc <- function(x) 2 * x
    expect_reads(
      ownFunction(offset.rsp = sc(x) + z),
      offset.trt = exp(x),
      offset.rsp = 2 * x + z
    )
    expect_reads(ownGet(offset.rsp = w), weights = p1, offset.rsp = p2)
  })

  ## one name as a function and as a variable
  t <- function(v) 2 * v
  local({
    t <- o1
    expect_reads(h(offset.rsp = t(t) * x), offset.rsp = 2 * o1 * x)
    expect_reads(h(offset.rsp = t(t * x)), offset.rsp = 2 * o1 * x)
  })
})

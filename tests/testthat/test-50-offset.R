context("the outcome's offset")

set.seed(50)
offN <- 60L
offData <- data.frame(
  x1 = rnorm(offN),
  x2 = rnorm(offN),
  g = factor(rep_len(letters[1:4], offN))
)
offData$z <- rbinom(offN, 1L, pnorm(0.5 * offData$x1))
offData$o <- rnorm(offN, 0, 4)
offData$y <- offData$x1 + offData$z + offData$o + rnorm(offN, 0, 0.5)
offData$yb <- as.integer(offData$x1 + offData$z + offData$o / 4 > 0)
offData$count <- rpois(offN, exp(0.3 * offData$z + offData$o / 8))
offData$amount <- ifelse(offData$x2 > 0.5, 0, exp(offData$o / 4))
offData$zl <- offData$z == 1
offData$zc <- ifelse(offData$zl, "drug", "control")
offData$zf <- factor(offData$zc)
offData$arm <- offData$z + 1L
offData$twoZ <- 2 * offData$z
offValues <- offData$o
offSmall <- list(
  n.samples = 6L,
  n.burn = 4L,
  n.trees = 6L,
  n.chains = 1L,
  n.threads = 1L,
  seed = 1L,
  verbose = FALSE
)
## evaluates a call to bartc or bcf, or to a function that calls one, with the
## settings above where it does not give its own
offFit <- function(call, ..., env = parent.frame()) {
  force(env)
  settings <- utils::modifyList(offSmall, list(...))
  eval(as.call(c(as.list(call), settings)), env)
}
offDraws <- function(fit) {
  if (inherits(fit, "bartcFit")) {
    types <- c("mu.obs", "mu.cf")
    lapply(types, function(type) extract(fit, type, sample = "all"))
  } else {
    list(extract(fit, "mu.0"), extract(fit, "mu.1"))
  }
}
offSame <- function(call, as, ..., env = parent.frame()) {
  expect_warning(fit <- offFit(call, ..., env = env), NA)
  expect_equal(
    offDraws(fit),
    offDraws(offFit(as, ..., env = env)),
    info = deparse1(call)
  )
}
hasStan4bart <- requireNamespace("stan4bart", quietly = TRUE)

test_that("an offset is evaluated as written, and again where the treatment is in it", {
  trt <- offData$z
  held <- 2 * offData$z + offData$o
  inList <- list(d = offData)
  perSite <- c(control = 0, drug = 2)
  model <- lm(y ~ zf + o, offData)
  written <- function(z) 2 * z
  atBoth <- list(
    list(quote(z), quote(2 * z + o)),
    list(quote(z), quote(ifelse(z == 1, 2, 0) + offValues)),
    list(quote(z), quote(sapply(z, function(v) 2 * v) + o)),
    list(quote(z), quote(written(z) + o)),
    list(quote(z), quote(2 * z + offData$o)),
    list(quote(z), quote(c(0, 2)[z + 1] + o)),
    list(quote(zl), quote(2 * zl + o)),
    list(quote(trt), quote(2 * trt + o)),
    list(quote(offData$z), quote(2 * offData$z + o)),
    list(quote(zf), quote(2 * (zf == "drug") + o)),
    list(quote(arm == 2), quote(2 * (arm == 2) + o)),
    list(quote(factor(arm)), quote(2 * (factor(arm) == 2) + o)),
    list(quote(arm == 2), quote(2 * (arm - 1) + o)),
    list(quote(factor(z)), quote(2 * z + o))
  )
  asGiven <- list(
    list(quote(z), quote(2 * offData$z + o)),
    list(quote(z), quote(2 * trt + o)),
    list(quote(z), quote(2 * inList$d$z + o)),
    list(quote(z), quote(twoZ + o)),
    list(quote(z), quote(held)),
    list(quote(z), quote(2 * zl + o)),
    list(quote(z), quote(2 * (arm == 2) + o)),
    list(quote(z), quote(perSite[zc] + o)),
    list(quote(zf), quote(2 * (zc == "drug") + o)),
    list(quote(z), quote(sapply(offData$z, function(z) 2 * z) + o))
  )
  isNumeric <- function(treatment) {
    !(treatment %in% c("zf", "factor(arm)", "factor(z)"))
  }
  less <- offDraws(offFit(quote(bartc(y - 2 * z - o, z, x1, data = offData))))
  lessBCF <- offDraws(offFit(quote(
    bcf(I(y - 2 * z - o) ~ x1, offData, treatment = z, offset = 0)
  )))
  z <- offData$z
  add <- function(draws, offset) draws + rep(offset, each = nrow(draws))
  for (isWritten in c(TRUE, FALSE)) {
    for (form in if (isWritten) atBoth else asGiven) {
      label <- paste(vapply(form, deparse1, ""), collapse = ", ")
      expect_warning(
        fit <- offFit(bquote(
          bartc(
            y,
            .(form[[1L]]),
            x1,
            data = offData,
            offset.rsp = .(form[[2L]])
          )
        )),
        NA
      )
      draws <- offDraws(fit)
      other <- if (isWritten) 1 - z else z
      expect_equal(
        draws[[1L]],
        add(less[[1L]], 2 * z + offValues),
        info = label
      )
      expect_equal(
        draws[[2L]],
        add(less[[2L]], 2 * other + offValues),
        info = label
      )
      ## a treatment is given to bcf as 0/1 or logical
      if (isNumeric(deparse1(form[[1L]]))) {
        fit <- offFit(bquote(
          bcf(
            y ~ x1,
            offData,
            treatment = .(form[[1L]]),
            offset = .(form[[2L]])
          )
        ))
        draws <- offDraws(fit)
        at <- function(value) 2 * (if (isWritten) value else z) + offValues
        expect_equal(draws[[1L]], add(lessBCF[[1L]], at(0)), info = label)
        expect_equal(draws[[2L]], add(lessBCF[[2L]], at(1)), info = label)
      }
    }
  }
})

test_that("an offset that reads the treatment of other rows stops", {
  z <- offData$z
  offData$l <- z == 1
  offData$arm <- ifelse(offData$l, "treated", "control")
  offData$f <- factor(offData$arm)
  says <- function(centered, label = "offset.rsp") {
    paste0(
      "'",
      label,
      "' cannot be worked out at the other treatment: its value in a row ",
      "depends on the treatment of other rows, as mean(",
      centered,
      ") does. Work the center out before the fit and write "
    )
  }
  refused <- function(treatment, offset, centered) {
    expect_error(
      offFit(bquote(
        bartc(
          y,
          .(treatment),
          x1,
          data = offData,
          offset.rsp = .(offset)
        )
      )),
      says(centered),
      fixed = TRUE
    )
  }
  for (offset in alist(
    2 * (z - mean(z)) + o,
    3 * mean(z),
    scale(z, scale = FALSE),
    z - ave(z, x1 > 0),
    fitted(lm(y ~ z))
  )) {
    refused(quote(z), offset, "z")
  }
  refused(quote(l), quote((l - mean(l)) * x1), "l")
  isTreated <- quote(f == "treated")
  refused(
    quote(f),
    bquote(.(isTreated) - mean(.(isTreated))),
    "f == \"treated\""
  )
  refused(
    quote(factor(arm)),
    quote((arm == "treated") - mean(arm == "treated")),
    "factor(arm) == \"treated\""
  )
  expect_error(
    offFit(quote(
      bartc(
        y,
        z,
        x1,
        data = offData,
        args.rsp = list(offset = z - mean(z))
      )
    )),
    says("z", "offset' in 'args.rsp"),
    fixed = TRUE
  )
  expect_error(
    offFit(quote(
      bcf(y ~ x1, offData, treatment = z, offset = z - mean(z))
    )),
    says("z", "offset"),
    fixed = TRUE
  )
  ## what is the same whoever else is treated is at both treatments still
  draws <- lapply(
    alist(2 * (z - 0.4) * x1, 2 * (z / max(z) - 0.4) * x1),
    function(offset) {
      offDraws(offFit(bquote(
        bartc(y, z, x1, data = offData, offset.rsp = .(offset))
      )))
    }
  )
  expect_equal(draws[[2L]], draws[[1L]])
})

test_that("an offset that needs both treatments among the rows has them in newdata", {
  effects <- function(offset, treatment = quote(z)) {
    fit <- offFit(bquote(
      bartc(
        y,
        .(treatment),
        x1,
        data = offData,
        offset.rsp = .(offset),
        method.trt = "none",
        keepTrees = TRUE
      )
    ))
    ## the rows that were fit have the fit's own, those of one treatment as well
    own <- unname(extract(fit, "icate"))
    if (!identical(offset, quote(0.5 * z))) {
      expect_error(
        predict(fit, offData[3L, ], type = "icate"),
        "'offset.rsp' has no value for the rows of 'newdata': it reads all of the rows, and there is one; give newdata more rows, or the row twice if it reads only the treatment of the others, or give predict an 'offset'",
        fixed = TRUE
      )
    }
    for (rows in list(1:10, which(offData$z == 1)[1:4], c(3L, 3L))) {
      expect_equal(
        unname(predict(fit, offData[rows, ], type = "icate")),
        own[, rows, drop = FALSE],
        info = deparse1(offset)
      )
      expect_equal(
        unname(predict(fit, offData[rows, ], type = "mu")),
        unname(extract(fit, "mu.obs"))[, rows, drop = FALSE],
        info = deparse1(offset)
      )
    }
    own
  }
  plain <- effects(quote(0.5 * z))
  for (offset in alist(
    (z - min(z)) * 0.5,
    c(0, 0.5)[factor(z)],
    0.5 * z / max(z)
  )) {
    expect_equal(effects(offset), plain, info = deparse1(offset))
  }
  expect_equal(effects(quote(0.5 * z), quote(z == 1)), plain)
  ## one that depends on the other rows as well is asked for
  for (offset in alist(
    z / max(z) * (x1 - mean(x1)),
    (as.numeric(factor(z)) - 1) * rank(x1),
    z / max(z) * offValues[seq_along(z)]
  )) {
    fit <- offFit(bquote(
      bartc(y, z, x1, data = offData, offset.rsp = .(offset), keepTrees = TRUE)
    ))
    for (rows in list(1:10, offN:1)) {
      expect_error(
        predict(fit, offData[rows, ], type = "mu.1"),
        "'offset.rsp' has no value for the rows of 'newdata'; give predict",
        info = deparse1(offset)
      )
    }
  }
})

test_that("an offset that finds the treatment by a string is evaluated at both", {
  as <- quote(bartc(
    y,
    z,
    x1,
    data = offData,
    offset.rsp = 2 * z + o,
    keepTrees = TRUE
  ))
  call <- as
  call$offset.rsp <- quote(2 * get("z") + o)
  offSame(call, as)
  expect_equal(
    predict(offFit(call), offData[1:5, ], type = "icate"),
    predict(offFit(as), offData[1:5, ], type = "icate")
  )
})

test_that("an offset says what it has to say once", {
  speaks <- function(x) {
    message("said")
    warning("warned")
    x
  }
  said <- character()
  withCallingHandlers(
    offFit(quote(bartc(y, z, x1, data = offData, offset.rsp = speaks(o) + z))),
    message = function(m) {
      said <<- c(said, conditionMessage(m))
      invokeRestart("muffleMessage")
    },
    warning = function(w) {
      said <<- c(said, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_identical(sort(said), c("said\n", "warned"))
})

test_that("the fits read the offset as dbarts does", {
  other <- offData
  other$z <- 1 - other$z
  set.seed(1L)
  seed <- sample.int(.Machine$integer.max, 1L)
  direct <- function(call) {
    settings <- c(offSmall[names(offSmall) != "seed"], seed = seed)
    eval(as.call(c(as.list(call), combineChains = FALSE, settings)))
  }
  fit <- offFit(quote(
    bartc(y, z, x1, data = offData, method.trt = "none", offset.rsp = z + o)
  ))
  bart <- direct(quote(dbarts::bart(
    y ~ x1 + z,
    offData,
    test = other,
    offset = offData$z + offValues,
    offset.test = other$z + offValues
  )))
  expect_equal(fit$mu.hat.obs, bart$yhat.train, ignore_attr = TRUE)
  expect_equal(fit$mu.hat.cf, bart$yhat.test, ignore_attr = TRUE)

  fit <- offFit(quote(bartc(
    amount,
    z,
    x1,
    data = offData,
    method.trt = "none",
    family = "hurdle.lognormal",
    args.rsp = list(offset = list(zero = o / 2, positive = o / 4))
  )))
  bart <- direct(quote(dbarts::bart(
    amount ~ x1 + z,
    offData,
    test = other,
    offset = list(zero = o / 2, positive = o / 4),
    family = "hurdle.lognormal"
  )))
  for (part in c("zero", "positive")) {
    for (values in c("yhat.train", "yhat.test")) {
      expect_equal(fit$fit.rsp[[part]][[values]], bart[[part]][[values]])
    }
  }
})

test_that("a column, a vector and args.rsp's offset are one fit on every route", {
  x2 <- offData$x2
  routes <- alist(
    bartc(y, z, x1, data = offData),
    bartc(y, z, x1, data = offData, group.by = g, use.ranef = FALSE),
    bartc(y, z, x1, data = offData, method.rsp = "bcf"),
    bartc(y, z, x1, data = offData, method.rsp = "p.weight"),
    bartc(y, z, x1, data = offData, method.rsp = "tmle"),
    bartc(yb, z, x1, data = offData),
    bartc(count, z, x1, data = offData, family = "nbinom"),
    bartc(y, z, x1, data = offData, subset = x2 > -1),
    bartc(y, z, x1, data = offData, subset = x2 > -1, method.rsp = "bcf"),
    bartc(y, z, x1, data = offData, commonSup.rule = "sd")
  )
  if (hasStan4bart) {
    routes <- c(
      routes,
      quote(bartc(y, z, x1, data = offData, group.by = g)),
      quote(bartc(y, z, x1, data = offData, parametric = x2))
    )
  }
  for (route in routes) {
    given <- function(...) offFit(as.call(c(as.list(route), ...)))
    none <- given()
    fits <- lapply(
      list(
        alist(offset.rsp = offValues),
        alist(offset.rsp = o),
        alist(args.rsp = list(offset = o))
      ),
      given
    )
    expect_false(isTRUE(all.equal(offDraws(fits[[1L]]), offDraws(none))))
    ## the propensity model does not read it
    expect_identical(fits[[1L]]$p.score, none$p.score)
    for (fit in fits[2:3]) {
      expect_equal(offDraws(fit), offDraws(fits[[1L]]), info = deparse1(route))
      expect_equal(fit$est, fits[[1L]]$est)
    }
    ## written with the treatment, by a different amount in each row, the
    ## outcome at the other one differs from that of the same numbers by it
    if (identical(route[[2L]], quote(y))) {
      held <- given(alist(offset.rsp = 2 * x2 * offData$z + o))
      written <- given(alist(offset.rsp = 2 * x2 * z + o))
      adds <- 2 * if (is.null(route$subset)) x2 else x2[x2 > -1]
      adds <- adds * (1 - 2 * written$trt)
      draws <- offDraws(held)
      draws[[2L]] <- draws[[2L]] + rep(adds, each = nrow(draws[[2L]]))
      expect_equal(offDraws(written), draws, info = deparse1(route))
    }
  }
  held <- offFit(quote(bcf(
    y ~ x1,
    offData,
    subset = x2 > -1,
    treatment = z,
    offset = 2 * x2 * offData$z + o
  )))
  written <- offFit(quote(bcf(
    y ~ x1,
    offData,
    subset = x2 > -1,
    treatment = z,
    offset = 2 * x2 * z + o
  )))
  effects <- extract(held, "icate")
  expect_equal(
    extract(written, "icate"),
    effects + rep(2 * x2[x2 > -1], each = nrow(effects))
  )
  bare <- offFit(quote(
    bartc(offData$y, offData$z, cbind(offData$x1), offset.rsp = offValues)
  ))
  for (draws in offDraws(bare)) {
    expect_gt(cor(colMeans(draws), offValues), 0.9)
  }
})

test_that("the propensity model has its own offset", {
  routes <- alist(
    bartc(y, z, x1, data = offData),
    bartc(y, z, x1, data = offData, method.trt = "glm"),
    bartc(y, z, x1, data = offData, method.rsp = "bcf")
  )
  if (hasStan4bart) {
    routes <- c(routes, quote(bartc(y, z, x1, data = offData, group.by = g)))
  }
  for (route in routes) {
    scores <- function(...) offFit(as.call(c(as.list(route), ...)))$p.score
    own <- scores(alist(offset.trt = o / 4))
    expect_false(isTRUE(all.equal(own, scores())))
    expect_equal(scores(alist(offset.trt = offValues / 4)), own)
    expect_equal(scores(alist(args.trt = list(offset = o / 4))), own)
    expect_equal(
      scores(alist(offset.trt = 0.5)),
      scores(alist(offset.trt = rep(0.5, offN)))
    )
  }
  expect_warning(
    offFit(quote(
      bartc(y, z, x1, data = offData, method.trt = "none", offset.trt = o)
    )),
    "arguments not used: 'offset.trt'",
    fixed = TRUE
  )
})

test_that("each row has its own offset under subset and with a missing response", {
  gone <- c(3L, 9L, 20L)
  d <- offData
  d$y[gone] <- NA
  ## differs between the rows, so that no row can take another's
  d$less <- d$y - d$o - 2 * d$x2 * d$z
  routes <- list(list(), list(method.trt = "glm"))
  if (hasStan4bart) {
    routes <- c(routes, list(alist(group.by = g)))
  }
  for (route in routes) {
    for (rows in list(seq_len(offN), 11:offN)) {
      given <- c(route, alist(data = d, subset = rows))
      fit <- offDraws(offFit(as.call(c(
        as.list(quote(bartc(y, z, x1, offset.rsp = o + 2 * x2 * z))),
        given
      ))))
      less <- offDraws(offFit(as.call(c(
        as.list(quote(bartc(less, z, x1))),
        given
      ))))
      used <- d[rows, ]
      for (i in 1:2) {
        z <- if (i == 1L) used$z else 1 - used$z
        offset <- used$o + 2 * used$x2 * z
        if (!is.null(route$group.by)) {
          ## another parameterization, whose draws are not the same ones
          expect_gt(cor(colMeans(fit[[i]]), offset), 0.8)
        } else {
          expect_equal(
            fit[[i]],
            less[[i]] + rep(offset, each = nrow(less[[i]]))
          )
        }
      }
    }
  }
})

test_that("each part of a hurdle fit has its own offset", {
  hurdle <- function(...) {
    offFit(as.call(c(
      as.list(quote(bartc(amount, z, x1, data = offData))),
      family = "hurdle.lognormal",
      keepTrees = TRUE,
      ...
    )))
  }
  one <- hurdle(alist(offset.rsp = o / 4))
  none <- hurdle()
  parts <- list(zero = offValues / 2, positive = offValues / 4)
  both <- hurdle(alist(
    args.rsp = list(offset = list(zero = o / 2, positive = o / 4))
  ))
  same <- function(fit, as) expect_equal(offDraws(fit), offDraws(as))
  same(hurdle(alist(args.rsp = list(offset = list(positive = o / 4)))), one)
  same(
    hurdle(alist(
      args.rsp = list(offset = list(zero = NULL, positive = o / 4))
    )),
    one
  )
  same(hurdle(alist(args.rsp = list(offset = list()))), none)
  same(hurdle(alist(args.rsp = list(offset = parts))), both)
  expect_identical(one$fit.rsp$zero$yhat.train, none$fit.rsp$zero$yhat.train)

  ofZ <- hurdle(alist(args.rsp = list(offset = list(zero = z, positive = o))))
  new <- offData[1:7, ]
  for (type in c("mu.0", "mu.1")) {
    expect_equal(
      predict(ofZ, new, type = type),
      extract(ofZ, type, sample = "all")[, 1:7],
      ignore_attr = TRUE
    )
  }
  for (offset in alist(parts, list(zero = x1 - mean(x1), positive = o))) {
    fit <- hurdle(list(args.rsp = bquote(list(offset = .(offset)))))
    ## as many rows as were fit too
    for (rows in list(new, offData[offN:1, ])) {
      expect_error(
        predict(fit, rows, type = "mu.1"),
        "give predict offset = list(zero = , positive = ) to use in its place",
        fixed = TRUE
      )
    }
  }
  ## and what is given is used alone
  given <- list(zero = offData$o[offN:1] / 2, positive = offData$o[offN:1] / 4)
  held <- hurdle(alist(args.rsp = list(offset = parts)))
  expect_equal(
    predict(held, offData[offN:1, ], type = "mu.1", offset = given),
    extract(both, "mu.1", sample = "all")[, offN:1],
    ignore_attr = TRUE
  )
  expect_equal(
    predict(one, new, type = "mu.1", offset = 1),
    predict(one, new, type = "mu.1") * exp(1)
  )
  expect_error(
    hurdle(alist(args.rsp = list(offset = list(zero = 1:3)))),
    "the zero part's 'offset' in 'args.rsp' must be one number or have one value",
    fixed = TRUE
  )
  expect_error(
    hurdle(alist(args.rsp = list(offset = list(o, o)))),
    "has elements named 'zero' and 'positive'",
    fixed = TRUE
  )
})

test_that("a function that calls bartc forwards an offset or evaluates its own", {
  y <- offData$y
  x1 <- offData$x1
  trt <- offData$z
  held <- offData$twoZ + offData$o
  inside <- function(...) bartc(y, z, x1, data = offData, ...)
  all <- function(...) bartc(...)
  through <- function(...) all(...)
  ofBCF <- function(off, ...) {
    bcf(y ~ x1, offData, treatment = z, offset = off, ...)
  }
  own <- function(data, off, ...) {
    bartc(y, z, x1, data = data, offset.rsp = off, ...)
  }
  direct <- quote(bartc(y, z, x1, data = offData, offset.rsp = 2 * z + o))
  numbers <- quote(bartc(y, z, x1, data = offData, offset.rsp = twoZ + o))
  ## the name right of $ is not that of a variable
  inList <- list(d = offData)
  offSame(quote(inside(offset.rsp = 2 * inList$d$z + o)), numbers)
  d <- offData
  offSame(
    quote(through(y, z, x1, data = d, offset.rsp = 2 * inList$d$z + d$o)),
    quote(bartc(y, z, x1, data = d, offset.rsp = twoZ + o))
  )
  offSame(
    quote(through(
      y,
      z,
      x1,
      data = d,
      offset.rsp = sapply(z, function(v, by = held) 2 * v)
    )),
    quote(bartc(y, z, x1, data = d, offset.rsp = 2 * z))
  )
  offSame(quote(inside(offset.rsp = 2 * z + o)), direct)
  offSame(
    quote(through(y, z, x1, data = offData, offset.rsp = 2 * z + o)),
    direct
  )
  offSame(
    quote(through(
      y,
      arm == 2,
      x1,
      data = offData,
      offset.rsp = 2 * (arm == 2)
    )),
    quote(bartc(y, arm == 2, x1, data = offData, offset.rsp = 2 * (arm == 2)))
  )
  offSame(
    quote(all(y, trt, x1, offset.rsp = 2 * trt)),
    quote(bartc(y, trt, x1, offset.rsp = 2 * trt))
  )
  offSame(
    quote(ofBCF(2 * offData$z + offData$o)),
    quote(bcf(y ~ x1, offData, treatment = z, offset = twoZ + o))
  )
  ## a function's own argument is evaluated where the function was called
  offSame(quote(own(offData, 2 * offData$z + offData$o)), numbers)
  fit <- do.call(own, c(list(offData, held), offSmall))
  expect_equal(offDraws(fit), offDraws(offFit(numbers)))
  fit <- offFit(quote(inside(offset.rsp = 2 * z + o)))
  expect_identical(getCall(fit)$offset.rsp, quote(2 * z + o))
})

test_that("predict evaluates an offset on new rows, or asks for one", {
  half <- offValues / 2
  inList <- list(o = offValues)
  new <- offData[c(5, 9, 30), ]
  fits <- list(
    offFit(
      quote(bartc(y, zl, x1, data = offData, offset.rsp = 2 * zl + o)),
      keepTrees = TRUE
    ),
    offFit(
      quote(bartc(y, z, x1, data = offData, offset.rsp = 2 * z + o)),
      keepTrees = TRUE
    ),
    offFit(
      quote(bartc(
        y,
        zf,
        x1,
        data = offData,
        offset.rsp = 2 * (zf == "drug") + o
      )),
      keepTrees = TRUE
    )
  )
  for (fit in fits) {
    for (z in 0:1) {
      type <- paste0("mu.", z)
      draws <- predict(fit, new, type = type)
      train <- extract(fit, type, sample = "all")
      expect_equal(draws, train[, c(5, 9, 30)], ignore_attr = TRUE)
      moved <- new
      moved$o <- moved$o + 1:3
      expect_equal(
        predict(fit, moved, type = type),
        draws + rep(1:3, each = nrow(draws)),
        ignore_attr = TRUE
      )
      ## one given to predict is added
      expect_equal(
        predict(fit, new, type = type, offset = 1:3),
        draws + rep(1:3, each = nrow(draws)),
        ignore_attr = TRUE
      )
    }
  }
  ## as the log of no exposure is
  draws <- predict(fits[[1L]], new, type = "mu.1", offset = c(-Inf, 0, 0))
  expect_true(all(draws[, 1L] == -Inf) && all(is.finite(draws[, -1L])))
  expect_error(
    predict(fits[[1L]], new[names(new) != "o"], type = "mu.1"),
    "'offset.rsp' has no value for the rows of 'newdata', which lacks 'o'; give predict an 'offset' to use in its place",
    fixed = TRUE
  )

  for (given in alist(offValues, inList$o, half + o)) {
    fit <- offFit(
      bquote(bartc(y, z, x1, data = offData, offset.rsp = .(given))),
      keepTrees = TRUE
    )
    ## also where newdata has as many rows as the data, and a column of the
    ## name right of $
    for (rows in list(new, offData)) {
      expect_error(
        predict(fit, rows, type = "mu.1"),
        "'offset.rsp' has no value for the rows of 'newdata'.*; give predict an 'offset'"
      )
    }
    offset <- eval(given, offData)
    expect_equal(
      predict(fit, new, type = "mu.1", offset = offset[c(5, 9, 30)]),
      extract(fit, "mu.1", sample = "all")[, c(5, 9, 30)],
      ignore_attr = TRUE
    )
  }
  expect_error(
    predict(fit, new, type = "mu.1", offset = 1:2),
    "'offset' must be one number or have one value for each row of 'newdata' (3)",
    fixed = TRUE
  )
  expect_error(
    predict(fit, new, type = "mu.1", offset = c(1, NA, 1)),
    "'offset' is missing at row 2 of 'newdata'",
    fixed = TRUE
  )

  routes <- alist(
    bartc(y, z, x1, data = offData),
    bartc(y, z, x1, data = offData, method.trt = "glm")
  )
  if (hasStan4bart) {
    routes <- c(routes, quote(bartc(y, z, x1, data = offData, group.by = g)))
  }
  if (requireNamespace("lme4", quietly = TRUE)) {
    routes <- c(
      routes,
      quote(
        bartc(
          y,
          z,
          x1,
          data = offData,
          group.by = g,
          use.ranef = FALSE,
          method.trt = "glm"
        )
      )
    )
  }
  for (route in routes) {
    given <- function(offset) {
      call <- route
      call$offset.trt <- offset
      suppressMessages(offFit(call, keepTrees = TRUE))
    }
    fit <- given(quote(o / 4))
    scores <- predict(fit, new, type = "p.score")
    if (is.matrix(scores)) {
      scores <- colMeans(scores)
    }
    expect_equal(
      scores,
      fitted(fit, "p.score", sample = "all")[c(5, 9, 30)],
      ignore_attr = TRUE
    )
    expect_error(
      predict(given(quote(offValues / 4)), new, type = "p.score"),
      "'offset.trt' has no value for the rows of 'newdata', which lacks 'offValues'; add it to 'newdata'",
      fixed = TRUE
    )
  }
})

test_that("an offset that says neither model, or both, stops before a fit", {
  twoWays <- "give the outcome's offset as 'offset.rsp', or the treatment model's as 'offset.trt'"
  through <- function(...) bartc(...)
  y <- offData$y
  z <- offData$z
  o <- offData$o
  own <- function(rhs) bartc(y, z, rhs)
  equation <- ~ x1 + offset(o)
  for (form in alist(
    bartc(y, z, x1, data = offData, offset = o),
    bartc(y, z, x1, data = offData, off = o),
    bartc(y, z, x1, data = offData, offset.test = o),
    through(y, z, x1, data = offData, offset = o),
    bartc(y, z, x1, data = offData, offset_type = "fixef"),
    bartc(y, z, x1 + offset(o), data = offData),
    bartc(y, z, x1 + stats::offset(o), data = offData),
    bartc(y, z, equation, data = offData),
    bartc(y, z, x1, parametric = x2 + offset(o), data = offData),
    through(y, z, x1 + offset(o), data = offData),
    bartc(y, z, z + offset(o)),
    through(y, z, z + offset(o))
  )) {
    expect_error(offFit(form), twoWays, fixed = TRUE, info = deparse1(form))
  }
  expect_error(own(z + offset(o)), twoWays, fixed = TRUE)
  for (name in c("off", "offset.rsp", "offset.test")) {
    given <- structure(list(quote(list), quote(o)), names = c("", name))
    call <- quote(bartc(y, z, x1, data = offData))
    call$args.rsp <- as.call(given)
    expect_error(
      offFit(call),
      paste0("'", name, "' is not an argument in 'args.rsp': write 'offset'"),
      fixed = TRUE
    )
  }
  expect_error(
    offFit(quote(bartc(
      y,
      z,
      x1,
      data = offData,
      offset.rsp = o,
      args.rsp = list(offset = o)
    ))),
    "'offset.rsp' and 'offset' in 'args.rsp' are the same offset; give one of them",
    fixed = TRUE
  )
  for (none in alist(
    bartc(y, z, x1, data = offData, offset = NULL),
    bartc(y, z, x1, data = offData, offset.test = NULL),
    bartc(y, z, x1, data = offData, offset.rsp = NULL),
    bartc(y, z, x1, data = offData, args.rsp = list(offset = NULL))
  )) {
    offSame(none, quote(bartc(y, z, x1, data = offData)))
  }
})

test_that("an offset without a number for each row stops, naming the argument", {
  cases <- alist(
    " must be one number or have one value for each row (60), but its length is 3" = 1:3,
    " must be one number or a numeric vector with one value for each row" = zc,
    " must be one number or a numeric vector with one value for each row" = list(
      o
    ),
    " is missing at " = replace(o, x1 > 0, NA),
    " is infinite at " = log(0 * o)
  )
  for (i in seq_along(cases)) {
    given <- list(
      "'offset.rsp'" = alist(bartc(y, z, x1, data = offData), "offset.rsp"),
      "'offset.trt'" = alist(bartc(y, z, x1, data = offData), "offset.trt"),
      "'offset'" = alist(bcf(y ~ x1, offData, treatment = z), "offset")
    )
    for (label in names(given)) {
      call <- given[[label]][[1L]]
      call[[given[[label]][[2L]]]] <- cases[[i]]
      expect_error(offFit(call), paste0(label, names(cases)[i]), fixed = TRUE)
    }
  }
  ## those that subset leaves out are not read
  expect_silent(offFit(quote(bartc(
    y,
    z,
    x1,
    data = offData,
    subset = x1 <= 0,
    offset.rsp = replace(o, x1 > 0, NA)
  ))))
})

test_that("a matrix of one column is read as its vector, and one of two stops", {
  centered <- as.vector(scale(offData$o))
  forms <- alist(
    bartc(y, z, x1, data = offData, offset.rsp = given),
    bartc(y, z, x1, data = offData, args.rsp = list(offset = given)),
    bartc(y, z, x1, data = offData, offset.trt = given),
    bartc(y, z, x1, data = offData, method.trt = "glm", offset.trt = given),
    bartc(y, z, x1, data = offData, offset.rsp = given, na.action = na.omit),
    bartc(y, z, x1, data = offData, method.rsp = "bcf", offset.rsp = given),
    bcf(y ~ x1, offData, treatment = z, offset = given)
  )
  with <- function(form, given) {
    do.call(substitute, list(form, list(given = given)))
  }
  for (form in forms) {
    offSame(with(form, quote(scale(o))), with(form, quote(centered)))
    expect_error(
      offFit(with(form, quote(cbind(o, x1)))),
      "one value for each row, not a matrix of 2 columns",
      fixed = TRUE
    )
  }
  ## the treatment in it is still changed for the other one
  offSame(
    with(forms[[1L]], quote(as.matrix(2 * z + o))),
    with(forms[[1L]], quote(2 * z + o))
  )
  hurdle <- quote(bartc(
    amount,
    z,
    x1,
    data = offData,
    family = "hurdle.lognormal",
    args.rsp = list(offset = list(zero = given, positive = o / 4))
  ))
  offSame(with(hurdle, quote(scale(o))), with(hurdle, quote(centered)))

  new <- offData[c(5, 9, 30), ]
  for (offset in alist(NULL, o)) {
    form <- with(forms[[1L]], offset)
    fit <- offFit(form, keepTrees = TRUE)
    expect_equal(
      predict(fit, new, type = "mu.1", offset = as.matrix(new$x2)),
      predict(fit, new, type = "mu.1", offset = new$x2)
    )
    expect_error(
      predict(fit, new, offset = cbind(new$x2, 1)),
      "each row of 'newdata', not a matrix of 2 columns",
      fixed = TRUE
    )
  }
})

test_that("a treatment's level in no row modeled is not an offset's other treatment", {
  d <- offData
  d$low <- rep_len(c(TRUE, FALSE, FALSE), offN)
  levels <- c("low", "control", "drug")
  d$three <- factor(ifelse(d$low, "low", d$zc), levels)
  d$two <- factor(d$zc, c("control", "low", "drug"))
  for (method.rsp in c("bart", "bcf")) {
    offSame(
      quote(bartc(
        y,
        three,
        x1,
        data = d,
        subset = !low,
        offset.rsp = 2 * (three == "drug") + o
      )),
      quote(bartc(
        y,
        z,
        x1,
        data = d,
        subset = !low,
        offset.rsp = 2 * z + o
      )),
      method.rsp = method.rsp
    )
    offSame(
      quote(bartc(y, two, x1, data = d, offset.rsp = 2 * (two == "drug") + o)),
      quote(bartc(y, z, x1, data = d, offset.rsp = 2 * z + o)),
      method.rsp = method.rsp
    )
  }
})

test_that("bcf checks and changes the treatment and the offset on the rows of subset", {
  d <- offData
  rownames(d) <- paste0("r", seq_len(offN))
  keep <- d$x2 > -0.5
  cut <- d[keep, ]
  d$z[!keep] <- 2
  d$o[!keep] <- c(NA, Inf)
  as <- quote(bcf(y ~ x1, cut, treatment = z, offset = 2 * z + o))
  for (rows in alist(keep, which(keep), -which(!keep), rownames(d)[keep])) {
    form <- quote(bcf(y ~ x1, d, treatment = z, offset = 2 * z + o))
    form$subset <- rows
    offSame(form, as)
  }
  d$o[which(keep)[3L]] <- NA
  expect_error(
    offFit(form),
    paste0("'offset' is missing at row ", which(keep)[3L]),
    fixed = TRUE
  )
})

test_that("an offset that a function forwards without data reads its variables where it was written", {
  through <- function(...) {
    o <- k <- "the function's own"
    bartc(...)
  }
  deeper <- function(...) through(...)
  y <- offData$y
  x <- as.matrix(offData["x1"])
  trt <- offData$z
  o <- offData$o
  k <- 2
  forms <- alist(
    bartc(y, trt, x, offset.rsp = k * trt + o),
    bartc(y, trt, x, offset.rsp = k * trt + o, method.rsp = "bcf"),
    bartc(y, trt, x, offset.rsp = k * trt + o, subset = o > -k),
    bartc(y, trt == 1, x, offset.rsp = k * (trt == 1) + o),
    bartc(y, trt, x, offset.trt = o / k)
  )
  for (form in forms) {
    for (fn in c("through", "deeper")) {
      through.form <- form
      through.form[[1L]] <- as.name(fn)
      offSame(through.form, form)
    }
  }
})

test_that("an offset that has no value at the other treatment stops", {
  ## where the treatment is in it, a row needs both
  d <- offData
  d$dose <- ifelse(d$z == 1, NA, 1)
  expect_error(
    offFit(quote(
      bartc(y, z, x1, data = d, offset.rsp = ifelse(z == 1, 2, dose))
    )),
    "'offset.rsp' at the treatment a row did not get is missing at ",
    fixed = TRUE
  )
  expect_error(
    offFit(quote(
      bcf(y ~ x1, d, treatment = z, offset = ifelse(z == 1, 2, dose))
    )),
    "'offset' at the treatment a row did not get is missing at ",
    fixed = TRUE
  )
})

test_that("bcf says so where the response less its offset does not vary", {
  for (given in alist(y, 1e200 * x1)) {
    call <- bquote(bcf(y ~ x1 + x2, offData, treatment = z, offset = .(given)))
    expect_error(
      offFit(call, n.trees = NULL),
      "check the offset, or give 'sd.control'",
      fixed = TRUE
    )
  }
})

test_that("confounders given without data are evaluated once, from the call's seed", {
  y <- offData$y
  z <- offData$z
  seen <- list()
  noisy <- function(value) {
    seen[[length(seen) + 1L]] <<- .Random.seed
    stats::runif(1L)
    value
  }
  x <- as.matrix(offData[c("x1", "x2")])
  forward <- function(...) bartc(y, z, ...)
  own <- function(rhs, ...) bartc(y, z, rhs, ...)
  set.seed(offSmall$seed)
  drawn <- .Random.seed
  for (call in alist(bartc(y, z, noisy(x)), forward(noisy(x)), own(noisy(x)))) {
    seen <- list()
    offFit(call)
    expect_identical(seen, list(drawn))
  }
})

test_that("offset_type is stan4bart's", {
  skip_if_not_installed("stan4bart")
  ## the names that begin with 'offset' are all known here: a new one would stop
  fits <- list(dbarts::bart, dbarts::dbartsControl, stan4bart::stan4bart)
  named <- unlist(lapply(fits, function(fit) names(formals(fit))))
  expect_setequal(
    grep("^offset", named, value = TRUE),
    c("offset", "offset.test", "offset_test", "offset_type")
  )
  ranef <- quote(bartc(
    y,
    z,
    x1,
    data = offData,
    group.by = g,
    offset.rsp = o,
    offset_type = "ranef"
  ))
  default <- ranef
  default$offset_type <- "default"
  expect_false(isTRUE(all.equal(
    offDraws(offFit(ranef)),
    offDraws(offFit(default))
  )))
  offSame(
    quote(bartc(
      y,
      z,
      x1,
      data = offData,
      group.by = g,
      offset.rsp = o,
      args.rsp = list(offset_type = "ranef")
    )),
    ranef
  )
})

context("the outcome's offset")

set.seed(50)
offN <- 60L
offData <- data.frame(
  x1 = rnorm(offN),
  x2 = rnorm(offN),
  g = factor(rep_len(letters[1:4], offN))
)
offData$z <- rbinom(offN, 1L, pnorm(0.5 * offData$x1))
offData$off <- rnorm(offN, 0, 4)
offData$y <- offData$x1 + offData$z + offData$off + rnorm(offN, 0, 0.5)
offData$yb <- as.integer(offData$x1 + offData$z + offData$off / 4 > 0)
offData$count <- rpois(offN, exp(0.3 * offData$z + offData$off / 8))
offData$zl <- offData$z == 1
offData$zf <- factor(c("no", "yes")[offData$z + 1L])
offVector <- offData$off
offSmall <- list(
  n.samples = 6L,
  n.burn = 4L,
  n.trees = 6L,
  n.chains = 1L,
  n.threads = 1L,
  seed = 1L,
  verbose = FALSE
)
## the call is evaluated where offFit is called, so its quoted arguments name
## that frame's variables
offFit <- function(
  ...,
  response = quote(y),
  treatment = quote(z),
  confounders = quote(x1 + x2),
  data = quote(offData)
) {
  eval(
    as.call(c(
      list(quote(bartCause::bartc), response, treatment, confounders),
      if (!is.null(data)) list(data = data),
      list(...),
      offSmall
    )),
    parent.frame()
  )
}
## the arguments as a list, quoted as offFit's are
offCall <- function(args) {
  eval(as.call(c(list(offFit), lapply(args, enquote))), parent.frame())
}
surfaces <- c("mu.hat.obs", "mu.hat.cf")
## the value of 'expr', which warns once that the offset of 'label' has one value
## for each treatment and is held there, and says to write it as in 'asIn'
withHeldWarning <- function(
  expr,
  label = "'offset.rsp' is",
  asIn = if (startsWith(label, "'offset' is")) {
    "offset = 2 * z"
  } else {
    "offset.rsp = 2 * z"
  }
) {
  warned <- list()
  value <- withCallingHandlers(expr, warning = function(w) {
    warned[[length(warned) + 1L]] <<- w
    invokeRestart("muffleWarning")
  })
  expect_identical(
    vapply(warned, conditionMessage, ""),
    paste0(
      label,
      " one number for all treated rows and another for all untreated rows. ",
      "Each row keeps its own number under both treatments, so the effect does ",
      "not include the difference. If that is intended, ignore this warning. ",
      "Otherwise write the offset with the treatment, as in treatment = z, ",
      asIn,
      "."
    )
  )
  expect_identical(
    class(warned[[1L]])[1:2],
    c("bartCauseHeldOffsetWarning", "bartCauseWarning")
  )
  expect_null(conditionCall(warned[[1L]]))
  value
}
## a fit computes these from its draws where $ asks for them, and `[` finds none
surfacesOf <- function(fit, names = surfaces) {
  values <- lapply(names, function(name) eval(call("$", fit, name)))
  stopifnot(lengths(values) > 0L)
  values
}
## the routes that can be fit here: stan4bart, which fits a varying intercept or
## a parametric part, may not be installed
offRoutes <- function(...) {
  routes <- list(...)
  if (requireNamespace("stan4bart", quietly = TRUE)) {
    return(routes)
  }
  Filter(
    function(route) {
      is.null(route$parametric) &&
        (is.null(route$group.by) || identical(route$use.ranef, FALSE))
    },
    routes
  )
}

test_that("the response model reads the offset at both outcomes, as dbarts does", {
  direct <- offData
  direct$z <- 1 - direct$z
  ## bartc draws the seed of each of its fits from its own
  set.seed(1L)
  seed <- sample.int(.Machine$integer.max, 1L)
  bartFit <- dbarts::bart(
    y ~ x1 + x2 + z,
    offData,
    test = direct,
    offset = offVector,
    offset.test = offVector,
    n.samples = 6L,
    n.burn = 4L,
    n.trees = 6L,
    n.chains = 1L,
    n.threads = 1L,
    seed = seed,
    keepTrees = FALSE,
    verbose = FALSE
  )
  for (offset in list(quote(offVector), quote(off), quote(2 * off / 2))) {
    expect_warning(
      fit <- offFit(offset.rsp = offset, method.trt = "none"),
      NA
    )
    expect_equal(fit$mu.hat.obs, bartFit$yhat.train, ignore_attr = TRUE)
    expect_equal(fit$mu.hat.cf, bartFit$yhat.test, ignore_attr = TRUE)
  }
})

test_that("the propensity model reads its own offset only", {
  for (route in offRoutes(
    list(),
    list(method.trt = "glm"),
    list(group.by = quote(g)),
    list(method.rsp = "bcf")
  )) {
    none <- offCall(route)
    fit <- offCall(c(route, list(offset.rsp = quote(offVector))))
    expect_identical(fit$p.score, none$p.score)
    expect_false(isTRUE(all.equal(fit$mu.hat.obs, none$mu.hat.obs)))
    given <- offCall(c(route, list(args.trt = quote(list(offset = off / 4)))))
    expect_false(isTRUE(all.equal(given$p.score, none$p.score)))
    same <- c(surfaces, "p.score")
    for (offset in list(quote(off / 4), quote(offVector / 4))) {
      own <- offCall(c(route, list(offset.trt = offset)))
      expect_equal(surfacesOf(own, same), surfacesOf(given, same))
    }
  }
})

test_that("a vector, a column and args.rsp's offset are one fit on every route", {
  for (route in offRoutes(
    list(),
    list(group.by = quote(g)),
    list(group.by = quote(g), use.ranef = FALSE),
    list(parametric = quote(x2), confounders = quote(x1)),
    list(method.rsp = "bcf"),
    list(method.rsp = "p.weight"),
    list(response = quote(yb)),
    list(response = quote(count), family = "nbinom"),
    list(subset = quote(x2 > -1)),
    list(commonSup.rule = "sd")
  )) {
    fits <- lapply(
      list(
        list(offset.rsp = quote(offVector)),
        list(offset.rsp = quote(off)),
        list(args.rsp = quote(list(offset = off)))
      ),
      function(given) offCall(c(route, given))
    )
    for (i in 2:3) {
      expect_equal(
        surfacesOf(fits[[i]]),
        surfacesOf(fits[[1L]]),
        info = names(route)
      )
      expect_equal(summary(fits[[i]])$estimates, summary(fits[[1L]])$estimates)
    }
  }
  ## arguments that are bare vectors take the offset as one
  x <- as.matrix(offData[c("x1", "x2")])
  for (route in offRoutes(list(), list(group.by = quote(offData$g)))) {
    bare <- offCall(c(
      route,
      list(
        response = quote(offData$y),
        treatment = quote(offData$z),
        confounders = quote(x),
        data = NULL,
        offset.rsp = quote(offVector)
      )
    ))
    expect_gt(cor(fitted(bare, "mu.obs", sample = "all"), offVector), 0.9)
    expect_gt(cor(fitted(bare, "mu.cf", sample = "all"), offVector), 0.9)
  }
})

test_that("rows with a missing response keep their own offset", {
  missing <- c(3L, 9L, 20L)
  offMissing <- offData
  offMissing$y[missing] <- NA
  offMissing$off[missing] <- 100
  offOf <- offMissing$off
  for (route in offRoutes(list(), list(group.by = quote(g)))) {
    for (given in list(quote(off), quote(offOf))) {
      fit <- offCall(c(
        route,
        list(data = quote(offMissing), offset.rsp = given)
      ))
      for (type in c("mu.obs", "mu.cf")) {
        high <- colMeans(bartCause::extract(fit, type, sample = "all"))
        expect_true(all(high[missing] > 80))
        expect_true(all(high[-missing] < 80))
      }
    }
  }
})

test_that("an offset that reads the treatment is read at each outcome", {
  flat <- offData
  flat$y <- 100 * flat$z + rnorm(offN, 0, 0.1)
  for (route in offRoutes(
    list(offset.rsp = quote(100 * z)),
    list(offset.rsp = quote(100 * zl), treatment = quote(zl)),
    list(offset.rsp = quote(100 * z), group.by = quote(g)),
    list(offset.rsp = quote(100 * z), method.rsp = "bcf")
  )) {
    fit <- offCall(c(route, list(data = quote(flat))))
    icate <- bartCause::extract(fit, "icate", sample = "all")
    expect_true(all(abs(icate - 100) < 5))
    expect_equal(
      icate,
      bartCause::extract(fit, "mu.1", sample = "all") -
        bartCause::extract(fit, "mu.0", sample = "all"),
      ignore_attr = TRUE
    )
  }
  fit <- bartCause::bcf(
    y ~ x1 + x2,
    flat,
    offset = 100 * z,
    treatment = z,
    n.samples = 6L,
    n.burn = 4L,
    n.trees = 6L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE
  )
  expect_true(all(abs(bartCause::extract(fit, "icate") - 100) < 5))
})

test_that("an offset that is not one number for each row is refused before any fit", {
  expect_error(
    offFit(offset.rsp = 1:3),
    "'offset.rsp' must be one number or have one value for each row (60), but its length is 3",
    fixed = TRUE
  )
  expect_error(
    offFit(offset.rsp = quote(cbind(off, off))),
    "'offset.rsp' must be one number or a numeric vector"
  )
  expect_error(
    offFit(offset.rsp = "a"),
    "'offset.rsp' must be one number or a numeric"
  )
  holed <- offVector
  holed[c(4L, 7L)] <- NA
  expect_error(
    offFit(offset.rsp = quote(holed)),
    "'offset.rsp' is missing at rows 4, 7; give every row a value, or leave the rows out with subset",
    fixed = TRUE
  )
  expect_error(offFit(offset.rsp = quote(holed), subset = quote(-c(4, 7))), NA)
  holed[c(4L, 7L)] <- c(0, Inf)
  expect_error(
    offFit(offset.rsp = quote(holed)),
    "must be finite, which row 7 is not"
  )
  expect_error(
    offFit(offset.rsp = quote(off), offset.test = quote(off)),
    "'offset.test' is not an argument of 'bartc'"
  )
  ## NULL is no offset, and one number is every row's
  none <- offFit()
  nothing <- NULL
  expect_warning(null <- offFit(offset.rsp = quote(nothing)), NA)
  expect_identical(surfacesOf(null), surfacesOf(none))
  shifted <- offFit(offset.rsp = 2)
  every <- offFit(offset.rsp = quote(rep(2, offN)))
  expect_identical(surfacesOf(shifted), surfacesOf(every))
})

test_that("a function that forwards its arguments forwards the offset", {
  forward <- function(...) {
    bartCause::bartc(y, z, x1 + x2, data = offData, ...)
  }
  direct <- offFit(offset.rsp = quote(off))
  within <- (function() {
    local <- offData$off
    do.call(forward, c(list(offset.rsp = local), offSmall))
  })()
  expect_equal(surfacesOf(within), surfacesOf(direct))
  within <- forward(
    offset.rsp = off,
    n.samples = 6L,
    n.burn = 4L,
    n.trees = 6L,
    n.chains = 1L,
    n.threads = 1L,
    seed = 1L,
    verbose = FALSE
  )
  expect_equal(surfacesOf(within), surfacesOf(direct))
})

test_that("predict reads a column on new rows and asks for the offset a vector has none for", {
  same <- offData
  fewer <- offData[1:7, ]
  for (route in offRoutes(list(), list(group.by = quote(g)))) {
    byVector <- offCall(c(
      route,
      list(offset.rsp = quote(offVector), keepTrees = TRUE)
    ))
    byColumn <- offCall(c(
      route,
      list(offset.rsp = quote(off), keepTrees = TRUE)
    ))
    for (rows in list(same, fewer)) {
      expect_error(predict(byVector, rows, type = "p.score"), NA)
      for (type in c("mu", "mu.1", "icate")) {
        expect_error(
          predict(byVector, rows, type = type),
          paste0(
            "the fit's 'offset' was given as 'offVector', which has one value for each training row and none for ",
            "the rows of 'newdata'; give predict an 'offset' for them, or use fitted or extract if they are the ",
            "training rows"
          ),
          fixed = TRUE
        )
        expect_equal(
          predict(byVector, rows, type = type, offset = rows$off),
          predict(byColumn, rows, type = type)
        )
      }
      expect_equal(
        predict(byVector, rows, type = "mu.1", offset = 3),
        predict(byVector, rows, type = "mu.1", offset = 0) + 3
      )
    }
    expect_equal(
      predict(byVector, same, type = "mu", offset = offVector),
      bartCause::extract(byVector, "mu.obs", sample = "all"),
      ignore_attr = TRUE
    )
    expect_error(
      predict(byVector, fewer, type = "mu", offset = 1:2),
      "'offset' must be one number or have one value for each row of 'newdata' (7)",
      fixed = TRUE
    )
    expect_error(
      predict(byVector, fewer, type = "mu", offset = c(1:6, NA)),
      "'offset' is missing at row 7 of 'newdata'"
    )
    expect_warning(
      predict(byVector, fewer, type = "p.score", offset = 1),
      "arguments not used: 'offset'"
    )
    lacking <- fewer[names(fewer) != "off"]
    expect_error(
      predict(byColumn, lacking, type = "mu.1"),
      "'off', which cannot be evaluated on the rows of 'newdata'; give predict an 'offset' for them$"
    )
  }
})

test_that("a hurdle fit's offset is its positive part's, and predict asks for it", {
  amounts <- offData
  amounts$amount <- ifelse(amounts$x2 > 0.5, 0, exp(amounts$off / 4))
  byVector <- offFit(
    response = quote(amount),
    data = quote(amounts),
    family = "hurdle.lognormal",
    offset.rsp = quote(offVector),
    keepTrees = TRUE
  )
  zero <- offFit(
    response = quote(amount),
    data = quote(amounts),
    family = "hurdle.lognormal"
  )
  expect_identical(
    byVector$fit.rsp$zero$yhat.train,
    zero$fit.rsp$zero$yhat.train
  )
  rows <- amounts[1:7, ]
  expect_error(
    predict(byVector, rows, type = "mu.1"),
    "none for the rows of 'newdata'; give predict an 'offset' for them, or use fitted or extract if"
  )
  expect_equal(
    predict(byVector, rows, type = "mu.1", offset = 1),
    predict(byVector, rows, type = "mu.1", offset = 0) * exp(1)
  )
})

test_that("predict says a propensity model's own vector offset has no value for new rows", {
  for (route in offRoutes(list(), list(group.by = quote(g)))) {
    for (given in list(
      list(args.trt = quote(list(offset = offVector))),
      list(offset.trt = quote(offVector))
    )) {
      fit <- offCall(c(route, given, list(keepTrees = TRUE)))
      expect_error(
        predict(fit, offData, type = "p.score"),
        "the propensity model's 'offset' was given as 'offVector', .* refit with it as a column of 'data'"
      )
    }
  }
})

test_that("each row's two outcomes have its own offset under subset and with missing responses", {
  gone <- c(3L, 9L, 20L)
  whole <- offData
  whole$y[gone] <- NA
  for (d in list(offData, whole)) {
    d$less <- d$y - d$off
    d$lessBoth <- d$y - d$off - 2 * d$x2 * d$z
    for (rows in list(seq_len(offN), 11:offN, c(TRUE, FALSE))) {
      kept <- seq_len(offN)[rows]
      z <- d$z[kept]
      own <- d$off[kept]
      ## differs between the rows, so that no row can take another's
      slope <- 2 * d$x2[kept]
      for (reads in c(FALSE, TRUE)) {
        for (route in list(
          list(),
          list(method.trt = "glm"),
          ## its default sd.control is taken from the outcome less the offset
          list(method.rsp = "bcf")
        )) {
          if (identical(route$method.rsp, "bcf") && anyNA(d$y)) {
            next
          }
          shared <- c(route, list(data = quote(d), subset = quote(kept)))
          fit <- offCall(c(
            shared,
            list(
              offset.rsp = if (reads) quote(off + 2 * x2 * z) else quote(off)
            )
          ))
          less <- offCall(c(
            shared,
            list(response = if (reads) quote(lessBoth) else quote(less))
          ))
          at <- function(type, z) {
            draws <- bartCause::extract(less, type, sample = "all")
            draws + rep(own + if (reads) slope * z else 0, each = nrow(draws))
          }
          expect_equal(
            bartCause::extract(fit, "mu.obs", sample = "all"),
            at("mu.obs", z),
            ignore_attr = TRUE
          )
          expect_equal(
            bartCause::extract(fit, "mu.cf", sample = "all"),
            at("mu.cf", 1 - z),
            ignore_attr = TRUE
          )
        }
      }
    }
  }
})

test_that("one number is every row's offset on the stan4bart routes", {
  skip_if_not_installed("stan4bart")
  whole <- offData
  whole$y[c(3L, 9L)] <- NA
  five <- 5
  for (route in list(
    list(group.by = quote(g)),
    list(parametric = quote(x2), confounders = quote(x1)),
    list(group.by = quote(g), data = quote(whole)),
    list(group.by = quote(g), subset = quote(x2 > -1))
  )) {
    route$keepTrees <- TRUE
    every <- offCall(c(route, list(offset.rsp = quote(rep(5, offN)))))
    for (given in list(5, quote(five))) {
      one <- offCall(c(route, list(offset.rsp = given)))
      expect_equal(surfacesOf(one), surfacesOf(every))
      expect_equal(
        predict(one, offData[1:7, ], type = "mu.1"),
        predict(every, offData[1:7, ], type = "mu.1", offset = 5)
      )
    }
  }
  x <- as.matrix(offData[c("x1", "x2")])
  bare <- offFit(
    response = quote(offData$y),
    treatment = quote(offData$z),
    confounders = quote(x),
    data = NULL,
    group.by = quote(offData$g),
    offset.rsp = 5
  )
  expect_s3_class(bare, "bartcFit")
})

test_that("an offset for the test rows is refused in every spelling", {
  for (name in c("offset.test", "offset_test", "offset.t", "offset_te")) {
    given <- structure(list(quote(rep(0, offN))), names = name)
    message <- paste0("'", name, "' is not an argument of 'bartc'")
    for (route in list(list(), list(group.by = quote(g)))) {
      route$offset.rsp <- quote(off)
      expect_error(offCall(c(route, given)), message, fixed = TRUE)
      expect_error(
        offCall(c(
          route,
          list(args.rsp = as.call(c(list(quote(list)), given)))
        )),
        message,
        fixed = TRUE
      )
    }
  }
})

test_that("bcf reads an offset of the treatment without data", {
  z <- offData$z
  x1 <- offData$x1
  x2 <- offData$x2
  y <- 100 * z + rnorm(offN, 0, 0.1)
  x <- cbind(x1, x2)
  small <- offSmall
  small$n.trees <- NULL
  bcfFit <- function(...) {
    eval(
      as.call(c(list(quote(bartCause::bcf)), list(...), small)),
      parent.frame()
    )
  }
  for (fit in list(
    bcfFit(quote(y ~ x1 + x2), treatment = quote(z), offset = quote(100 * z)),
    bcfFit(quote(x), quote(y), treatment = quote(z), offset = quote(100 * z)),
    bcfFit(
      quote(x),
      quote(y),
      treatment = quote(z),
      offset = quote(100 * z),
      subset = quote(11:60)
    )
  )) {
    icate <- bartCause::extract(fit, "icate")
    expect_true(all(abs(icate - 100) < 5))
    expect_equal(
      icate,
      bartCause::extract(fit, "mu.1") - bartCause::extract(fit, "mu.0"),
      ignore_attr = TRUE
    )
  }
})

test_that("predict reads a glm propensity model's own offset on the new rows", {
  skip_if_not_installed("lme4")
  fewer <- offData[1:7, ]
  half <- offData$off / 4
  scale <- 4
  offData$row <- seq_len(offN)
  byGroup <- list(g = c(a = 0, b = 0.1, c = 0.2, d = 0.3))
  for (route in offRoutes(
    list(),
    list(group.by = quote(g), use.ranef = FALSE),
    list(group.by = quote(g))
  )) {
    glmFit <- function(given) {
      suppressWarnings(suppressMessages(offCall(c(
        route,
        list(
          method.trt = "glm",
          args.trt = bquote(list(offset = .(given))),
          keepTrees = TRUE
        )
      ))))
    }
    for (given in list(
      quote(off / 4),
      quote(off / scale),
      quote(off / 4 + byGroup$g[g])
    )) {
      fit <- glmFit(given)
      expect_equal(
        predict(fit, offData, type = "p.score"),
        fit$p.score,
        ignore_attr = TRUE,
        tolerance = 1e-6
      )
      expect_equal(
        predict(fit, fewer, type = "p.score"),
        fit$p.score[1:7],
        ignore_attr = TRUE,
        tolerance = 1e-6
      )
      expect_identical(ncol(predict(fit, fewer, type = "mu.1")), 7L)
    }
    ## a column newdata lacks is not looked for where the fit was made
    fit <- glmFit(quote(off / scale))
    off <- offData$off[1:7]
    expect_error(
      predict(fit, fewer[names(fewer) != "off"], type = "p.score"),
      paste0(
        "the propensity model's 'offset' was given as 'off/scale', which cannot be evaluated on the rows of ",
        "'newdata'; refit with it as a column of 'data' that 'newdata' has as well"
      ),
      fixed = TRUE
    )
    for (given in list(
      quote(half),
      quote(half + 0 * x1),
      quote(ifelse(x1 > 0, half, 0)),
      quote(half[row]),
      quote(offData$off)
    )) {
      fit <- glmFit(given)
      for (rows in list(offData, fewer)) {
        for (type in c("p.score", "mu.1")) {
          expect_error(
            predict(fit, rows, type = type),
            paste0(
              "the propensity model's 'offset' was given as '",
              deparse(given),
              "', which has one value for each training row and none for the rows of 'newdata'; refit with it as a ",
              "column of 'data' that 'newdata' has as well"
            ),
            fixed = TRUE
          )
        }
      }
    }
  }
})

test_that("a prefix of 'offset' in an args list is the offset", {
  full <- offFit(offset.rsp = quote(off))
  listed <- list(offs = offVector)
  for (given in list(quote(list(offs = off)), quote(listed))) {
    expect_warning(short <- offFit(args.rsp = given), NA)
    expect_equal(surfacesOf(short), surfacesOf(full))
  }
  for (method in c("bart", "glm")) {
    expect_identical(
      offFit(
        args.trt = quote(list(offse = off / 4)),
        method.trt = method
      )$p.score,
      offFit(
        args.trt = quote(list(offset = off / 4)),
        method.trt = method
      )$p.score
    )
  }
})

test_that("a forwarded offset is shown as it was written", {
  forward <- function(...) {
    bartCause::bartc(y, z, x1 + x2, data = offData, ...)
  }
  outer <- function(keepCall, group) {
    hidden <- offVector
    rest <- c(
      offSmall,
      list(keepTrees = TRUE, keepCall = keepCall),
      if (group) list(group.by = quote(g))
    )
    lapply(
      list(quote(hidden * 1), quote(off + hidden), quote(hidden)),
      function(o) {
        eval(
          as.call(c(list(quote(forward), offset.rsp = o), rest)),
          parent.frame(2L)
        )
      }
    )
  }
  for (group in c(
    FALSE,
    if (requireNamespace("stan4bart", quietly = TRUE)) TRUE
  )) {
    for (keepCall in c(TRUE, FALSE)) {
      fits <- outer(keepCall, group)
      shown <- c(
        if (keepCall) {
          "as 'hidden * 1', which"
        } else {
          "as a numeric vector, which"
        },
        "as 'off + hidden', which",
        "as 'hidden', which"
      )
      for (i in seq_along(fits)) {
        expect_error(
          if (group) {
            predict(
              fits[[i]],
              offData[1:7, ],
              type = "mu.1",
              group.by = offData$g[1:7]
            )
          } else {
            predict(fits[[i]], offData[1:7, ], type = "mu.1")
          },
          shown[i],
          fixed = TRUE
        )
      }
    }
  }
})

test_that("bcf says so where the response less its offset does not vary", {
  small <- offSmall
  small$n.trees <- NULL
  for (given in list(quote(y), quote(1e200 * x1))) {
    cl <- as.call(c(
      list(quote(bartCause::bcf), quote(y ~ x1 + x2), quote(offData)),
      list(treatment = quote(z), offset = given),
      small
    ))
    expect_error(
      eval(cl),
      "check the offset, or give 'sd.control'",
      fixed = TRUE
    )
  }
})

test_that("bartc without arguments asks for the treatment", {
  expect_error(bartc(), "'treatment' variable must be specified", fixed = TRUE)
})

test_that("'offset' and a part of either argument's name stop, naming both", {
  for (name in c(
    "offset",
    "off",
    "o",
    "offset.",
    "offset.r",
    "offset.tr",
    "offset.treat",
    "offset.rps",
    "offset_rsp",
    "offsets"
  )) {
    message <- paste0(
      "'",
      name,
      "' is not an argument of 'bartc': give the outcome's offset as 'offset.rsp', ",
      "or the treatment model's as 'offset.trt'"
    )
    values <- list(quote(off), quote(list(zero = off)), NULL)
    ## one that is NULL is no offset
    for (value in if (name == "offset") values[-3L] else values) {
      given <- structure(list(value), names = name)
      expect_error(offCall(given), message, fixed = TRUE)
    }
  }
  forward <- function(...) {
    bartCause::bartc(y, z, x1 + x2, data = offData, ...)
  }
  expect_error(forward(offset = off), "'offset' is not an argument of 'bartc'")
  ## after the dots, so that no argument before them moves or is matched by a
  ## part of the names
  arguments <- names(formals(bartCause::bartc))
  expect_true(all(
    match(c("offset.rsp", "offset.trt"), arguments) > match("...", arguments)
  ))
})

test_that("an 'offset' or 'offset.test' that is NULL is no offset", {
  effect <- function(fit) extract(fit, "icate")
  plain <- effect(offFit())
  for (name in c("offset", "offset.test")) {
    own <- eval(call(
      "function",
      as.pairlist(structure(alist(NULL, ... = ), names = c(name, "..."))),
      as.call(c(
        alist(bartCause::bartc, y, z, x1 + x2, data = offData),
        structure(list(as.name(name)), names = name),
        list(quote(...))
      ))
    ))
    dots <- function(...) bartCause::bartc(y, z, x1 + x2, data = offData, ...)
    null <- structure(list(NULL), names = name)
    unset <- structure(list(quote(if (FALSE) off)), names = name)
    expect_warning(fit <- offCall(null), NA)
    expect_equal(effect(fit), plain)
    expect_false(name %in% names(fit$call))
    expect_equal(effect(offCall(unset)), plain)
    expect_equal(effect(do.call(own, offSmall)), plain)
    expect_equal(effect(do.call(dots, c(null, offSmall))), plain)
    ## the offset of either model is still read
    expect_equal(
      effect(offCall(c(null, list(offset.rsp = quote(off))))),
      effect(offFit(offset.rsp = quote(off)))
    )
    ## any other value stops, also where it cannot be read
    refused <- paste0("'", name, "' is not an argument of 'bartc'")
    given <- structure(list(offVector), names = name)
    expect_error(do.call(own, c(given, offSmall)), refused, fixed = TRUE)
    for (value in list(0, quote(off), quote(notAVariable))) {
      given <- structure(list(value), names = name)
      expect_error(offCall(given), refused, fixed = TRUE)
    }
    ## a column of data is read first, as the fits read it
    off <- NULL
    given <- structure(list(quote(off)), names = name)
    expect_error(offCall(given), refused, fixed = TRUE)
    rm(off)
  }
  ## a function's own argument is evaluated once
  count <- 0L
  own <- function(offset) {
    offFit(offset = quote(offset))
  }
  own({
    count <- count + 1L
    NULL
  })
  expect_identical(count, 1L)
})

test_that("each offset is given once, by its argument or its args list", {
  for (method.trt in c("glm", "none")) {
    expect_error(
      offFit(
        offset.rsp = quote(off),
        args.rsp = quote(list(offset = off)),
        method.trt = method.trt
      ),
      "the outcome's offset is given twice, as 'offset.rsp' and as 'offset' in 'args.rsp'; give one of them",
      fixed = TRUE
    )
    expect_error(
      offFit(
        offset.trt = quote(off),
        args.trt = quote(list(off = off)),
        method.trt = method.trt
      ),
      "the treatment model's offset is given twice, as 'offset.trt' and as 'offset' in 'args.trt'; give one of them",
      fixed = TRUE
    )
  }
  ## NULL gives none, so the other is the one given
  nothing <- NULL
  same <- c(surfaces, "p.score")
  both <- offFit(offset.rsp = quote(off), offset.trt = quote(off / 4))
  expect_false(isTRUE(all.equal(both$p.score, offFit()$p.score)))
  for (none in list(NULL, quote(nothing))) {
    listed <- as.call(list(quote(list), offset = none))
    expect_identical(
      surfacesOf(
        offFit(
          offset.rsp = quote(off),
          args.rsp = listed,
          offset.trt = quote(off / 4),
          args.trt = listed
        ),
        same
      ),
      surfacesOf(both, same)
    )
    expect_equal(
      surfacesOf(
        offCall(list(
          offset.rsp = none,
          args.rsp = quote(list(offset = off)),
          offset.trt = none,
          args.trt = quote(list(offset = off / 4))
        )),
        same
      ),
      surfacesOf(both, same)
    )
  }
})

test_that("a function's own arguments are read for the offsets as for weights.rsp", {
  direct <- list(
    weights.rsp = offFit(weights.rsp = quote(abs(off) + 1)),
    offset.rsp = offFit(offset.rsp = quote(abs(off) + 1)),
    offset.trt = offFit(offset.trt = quote(abs(off) + 1))
  )
  same <- c(surfaces, "p.score")
  for (name in names(direct)) {
    fitWith <- function(value) {
      eval(
        as.call(c(
          list(quote(bartCause::bartc), quote(y), quote(z), quote(x1 + x2)),
          structure(list(quote(offData), value), names = c("data", name)),
          offSmall
        )),
        parent.frame()
      )
    }
    byArgument <- function(value) fitWith(quote(value))
    expect_equal(
      surfacesOf(byArgument(abs(offData$off) + 1), same),
      surfacesOf(direct[[name]], same)
    )
    expect_error(byArgument(), "argument \"value\" is missing")
    expect_equal(surfacesOf(byArgument(NULL), same), surfacesOf(offFit(), same))
    byDots <- function(...) {
      bartCause::bartc(y, z, x1 + x2, data = offData, ...)
    }
    scale <- 1
    dots <- as.call(c(
      list(quote(byDots)),
      structure(list(quote(abs(off) + scale)), names = name),
      offSmall
    ))
    expect_equal(surfacesOf(eval(dots), same), surfacesOf(direct[[name]], same))
  }
})

test_that("a propensity model's offset is checked and cut to subset as the outcome's is", {
  holed <- replace(offVector / 4, c(4L, 7L), NA)
  for (method.trt in c("bart", "glm")) {
    for (listed in c(FALSE, TRUE)) {
      fitWith <- function(value, ...) {
        offCall(c(
          if (listed) {
            list(args.trt = as.call(list(quote(list), offset = value)))
          } else {
            list(offset.trt = value)
          },
          list(method.trt = method.trt, ...)
        ))
      }
      label <- if (listed) "'offset' in 'args.trt'" else "'offset.trt'"
      expect_error(
        fitWith(1:3),
        paste0(
          label,
          " must be one number or have one value for each row (60), but its length is 3"
        ),
        fixed = TRUE
      )
      expect_error(
        fitWith(quote(list(zero = off))),
        paste0(label, " must be one number or a numeric vector with one value"),
        fixed = TRUE
      )
      expect_error(
        fitWith(quote(holed)),
        paste0(label, " is missing at rows 4, 7; give every row a value"),
        fixed = TRUE
      )
      expect_error(
        fitWith(quote(off / 0)),
        paste0(label, " must be finite, which rows 1, 2, 3, 4, 5 and 55 more"),
        fixed = TRUE
      )
      whole <- fitWith(quote(off / 4), subset = quote(-c(4, 7)))
      expect_equal(
        fitWith(quote(holed), subset = quote(-c(4, 7)))$p.score,
        whole$p.score
      )
      expect_length(whole$p.score, offN - 2L)
    }
  }
})

test_that("one number is every row's offset in each propensity model", {
  skip_if_not_installed("lme4")
  one <- 1
  fewer <- offData[1:7, ]
  for (route in offRoutes(
    list(),
    list(method.trt = "glm"),
    list(method.trt = "glm", group.by = quote(g)),
    list(method.trt = "glm", confounders = quote(.), data = quote(offDot)),
    list(group.by = quote(g))
  )) {
    offDot <- offData[c("y", "z", "x1", "x2")]
    route$keepTrees <- TRUE
    fitWith <- function(value) {
      suppressWarnings(suppressMessages(offCall(c(
        route,
        list(offset.trt = value)
      ))))
    }
    every <- fitWith(quote(rep(1, offN)))
    for (value in list(1, quote(one))) {
      fit <- fitWith(value)
      expect_equal(fit$p.score, every$p.score, ignore_attr = TRUE)
      ## the rows need no treatment to be scored
      expect_equal(
        colMeans(rbind(predict(
          fit,
          fewer[names(fewer) != "z"],
          type = "p.score"
        ))),
        fit$p.score[1:7],
        ignore_attr = TRUE,
        tolerance = 1e-6
      )
    }
  }
})

test_that("offset.trt is reported unused where no propensity model is fit", {
  none <- offFit(method.trt = "none")
  expect_warning(
    fit <- offFit(method.trt = "none", offset.trt = quote(off)),
    "arguments not used: 'offset.trt' (method.trt = \"none\" fits no propensity model)",
    fixed = TRUE
  )
  expect_identical(surfacesOf(fit), surfacesOf(none))
  scores <- pnorm(offData$x1 / 2)
  expect_warning(
    offFit(method.trt = quote(scores), offset.trt = quote(off)),
    "arguments not used: 'offset.trt' (the propensity scores are given, so no propensity model is fit)",
    fixed = TRUE
  )
  expect_warning(offFit(method.trt = "none", offset.trt = NULL), NA)
})

test_that("a list is refused by offset.rsp, naming args.rsp", {
  for (value in list(
    quote(list(zero = off, positive = off)),
    quote(list(positive = off)),
    quote(both)
  )) {
    both <- list(zero = offVector, positive = offVector)
    expect_error(
      offFit(offset.rsp = value),
      paste0(
        "'offset.rsp' must be one number or a numeric vector with one value for each row; an offset for each part ",
        "of a family = \"hurdle.lognormal\" fit is given as args.rsp = list(offset = list(zero = , positive = ))"
      ),
      fixed = TRUE
    )
  }
})

test_that("an offset() term stops before any fit, however the equation is given", {
  y <- offData$y
  z <- offData$z
  x1 <- offData$x1
  x2 <- offData$x2
  off <- offVector
  x <- cbind(x1 = x1, x2 = x2)
  dotted <- offData[c("y", "z", "x1", "x2", "off")]
  message <- function(name) {
    paste0(
      "'",
      name,
      "' has an offset() term, which does not say which model it is for: give the outcome's offset as ",
      "'offset.rsp', or the treatment model's as 'offset.trt'"
    )
  }
  ## a fit would say so, by its message or by an argument it does not take
  refused <- function(expr, name) {
    expect_error(
      eval(
        as.call(c(as.list(expr), n.trees = "none", verbose = FALSE)),
        parent.frame()
      ),
      message(name),
      fixed = TRUE
    )
  }
  held <- quote(x1 + offset(off))
  written <- "x1 + offset(off)"
  oneSided <- ~ x1 + offset(off)
  framed <- stats::model.frame(~ x1 + offset(off), offData)
  forward <- function(...) bartCause::bartc(...)
  twice <- function(...) forward(...)
  own <- function(rhs, ...) bartCause::bartc(y, z, rhs, ...)
  ownTwice <- function(x, ...) own(x, ...)
  for (expr in list(
    quote(bartc(y, z, x1 + offset(off), data = offData)),
    quote(bartc(y, z, offset(off), data = offData)),
    quote(bartc(y, z, x1 + stats::offset(off), data = offData)),
    quote(bartc(y, z, x1 * (x2 - offset(2 * off)), data = offData)),
    quote(bartc(y, z, . + offset(off), data = dotted)),
    quote(bartc(y, z, ~ x1 + offset(off), data = offData)),
    quote(bartc(y, z, oneSided, data = offData)),
    quote(bartc(y, z, held, data = offData)),
    quote(bartc(y, z, written, data = offData)),
    quote(bartc(y, z, "x1 + offset(off)", data = offData)),
    quote(bartc(y, z, x1 + offset(off), data = offData, method.trt = "none")),
    quote(bartc(y, z, x1 + offset(off), data = offData, method.rsp = "bcf")),
    quote(bartc(y, z, x1 + offset(off), x2, data = offData)),
    quote(bartc(y, z, x1 + offset(off))),
    quote(bartc(y, z, framed)),
    quote(bartc(y, z, as.matrix(framed))),
    quote(forward(y, z, x1 + offset(off), data = offData)),
    quote(forward(y, z, x1 + offset(off))),
    quote(twice(y, z, x1 + offset(off))),
    quote(twice(y, z, held, data = offData)),
    quote(own(x1 + offset(off))),
    quote(own(held, data = offData)),
    quote(ownTwice(x1 + offset(off))),
    quote(own(paste("x1 +", "offset(off)"), data = offData)),
    quote(bartc(y, z, stats::reformulate("offset(off)"), data = offData))
  )) {
    refused(expr, "confounders")
  }
  ownEquation <- function(equation, ...) {
    bartCause::bartc(y, z, x1, equation, ...)
  }
  for (expr in list(
    quote(bartc(y, z, x1, x2 + offset(off), data = offData)),
    quote(bartc(y, z, x1, x2 + (1 | g) + offset(off), data = offData)),
    quote(bartc(y, z, x1, held, data = offData)),
    quote(bartc(y, z, x1, written, data = offData)),
    quote(bartc(y, z, x1, framed)),
    quote(forward(y, z, x1, x2 + offset(off), data = offData)),
    quote(ownEquation(x2 + offset(off)))
  )) {
    refused(expr, "parametric")
  }
  ## neither a column nor a variable of the name is a term, nor is a term that
  ## calls it
  offset <- x1
  named <- offData
  named$offset <- off
  for (expr in list(
    quote(offFit(confounders = quote(x1 + offset), data = quote(named))),
    quote(offFit(confounders = quote(x1 + I(offset * 2)), data = quote(named)))
  )) {
    expect_s3_class(eval(expr), "bartcFit")
  }
})

test_that("predict reads a forwarded offset of the propensity model as a direct one", {
  skip_if_not_installed("lme4")
  fewer <- offData[1:7, ]
  forward <- function(...) {
    bartCause::bartc(y, z, x1 + x2, data = offData, ...)
  }
  for (route in offRoutes(
    list(),
    list(method.trt = "glm"),
    list(method.trt = "glm", group.by = quote(g)),
    list(group.by = quote(g))
  )) {
    rest <- c(route, list(keepTrees = TRUE), offSmall)
    fitWith <- function(fn, value) {
      hidden <- 4
      own <- offVector / hidden
      suppressWarnings(suppressMessages(eval(as.call(c(
        list(fn),
        if (identical(fn, quote(bartCause::bartc))) {
          list(quote(y), quote(z), quote(x1 + x2), data = quote(offData))
        },
        list(offset.trt = value),
        rest
      )))))
    }
    ## the function's own variable is read where it was written
    fit <- fitWith(quote(forward), quote(off / hidden))
    direct <- fitWith(quote(bartCause::bartc), quote(off / hidden))
    expect_equal(fit$p.score, direct$p.score)
    expect_equal(
      predict(fit, fewer, type = "p.score"),
      predict(direct, fewer, type = "p.score")
    )
    for (value in list(quote(own), quote(own + off), quote(own * 1))) {
      fit <- fitWith(quote(forward), value)
      expect_error(
        predict(fit, fewer, type = "p.score"),
        paste0(
          "the propensity model's 'offset' was given as '",
          deparse(value),
          "', which has one value for each training row"
        ),
        fixed = TRUE
      )
    }
  }
})

hurdleData <- offData
set.seed(12L)
hurdleData$amount <- ifelse(
  rnorm(offN) > 0.3 * hurdleData$x1 + hurdleData$off / 2,
  exp(hurdleData$x2 / 2 + 0.3 * hurdleData$z + hurdleData$off / 4),
  0
)
hurdleArgs <- function(...) {
  list(
    response = quote(amount),
    data = quote(hurdleData),
    family = "hurdle.lognormal",
    ...
  )
}

test_that("args.rsp's offset gives each part of a hurdle fit its own", {
  same <- c(surfaces, "p.score")
  one <- offCall(hurdleArgs(offset.rsp = quote(off / 4)))
  none <- offCall(hurdleArgs())
  given <- function(offset, ...) {
    offCall(hurdleArgs(
      args.rsp = as.call(list(quote(list), offset = offset)),
      ...
    ))
  }
  ## a part left out, or NULL, has none
  expect_identical(
    surfacesOf(given(quote(list(positive = off / 4))), same),
    surfacesOf(one, same)
  )
  expect_identical(
    surfacesOf(given(quote(list(zero = NULL, positive = off / 4))), same),
    surfacesOf(one, same)
  )
  expect_identical(
    surfacesOf(given(quote(list())), same),
    surfacesOf(none, same)
  )
  expect_equal(
    surfacesOf(given(quote(list(zero = 0))), same),
    surfacesOf(none, same)
  )

  ## each way of giving the values is the same fit, as is dbarts's own
  both <- given(quote(list(zero = off / 2, positive = off / 4)))
  expect_false(isTRUE(all.equal(both$mu.hat.obs, one$mu.hat.obs)))
  halved <- offVector / 2
  parts <- list(zero = offVector / 2, positive = offVector / 4)
  for (offset in list(
    quote(list(zero = halved, positive = offVector / 4)),
    quote(parts),
    quote(list(positive = off / 4, zero = offVector / 2))
  )) {
    expect_equal(surfacesOf(given(offset), same), surfacesOf(both, same))
  }
  args <- list(offset = parts)
  expect_equal(
    surfacesOf(offCall(hurdleArgs(args.rsp = quote(args))), same),
    surfacesOf(both, same)
  )
  forward <- function(...) {
    bartCause::bartc(amount, z, x1 + x2, data = hurdleData, ...)
  }
  forwarded <- eval(as.call(c(
    list(quote(forward), args.rsp = quote(list(offset = parts))),
    family = "hurdle.lognormal",
    offSmall
  )))
  expect_equal(surfacesOf(forwarded, same), surfacesOf(both, same))

  frame <- hurdleData
  frame$ps <- both$p.score
  other <- frame
  other$z <- 1 - other$z
  set.seed(offSmall$seed)
  seeds <- replicate(2L, sample.int(.Machine$integer.max, 1L))
  direct <- do.call(
    dbarts::bart,
    c(
      list(
        amount ~ x1 + x2 + ps + z,
        data = frame,
        test = other,
        offset = quote(list(zero = off / 2, positive = off / 4)),
        family = "hurdle.lognormal",
        combineChains = FALSE,
        seed = seeds[2L]
      ),
      offSmall[setdiff(names(offSmall), "seed")]
    )
  )
  expect_equal(both$fit.rsp$zero$yhat.train, direct$zero$yhat.train)
  expect_equal(both$fit.rsp$zero$yhat.test, direct$zero$yhat.test)
  expect_equal(both$fit.rsp$positive$yhat.test, direct$positive$yhat.test)
})

test_that("a hurdle part's offset is read at both treatments and on new rows", {
  fitWith <- function(offset, ...) {
    offCall(c(
      list(...),
      list(
        response = quote(amount),
        args.rsp = as.call(list(quote(list), offset = offset)),
        family = "hurdle.lognormal",
        keepTrees = TRUE
      ),
      if (!"data" %in% ...names()) list(data = quote(hurdleData))
    ))
  }
  holed <- hurdleData
  holed$amount[c(3L, 8L)] <- NA
  for (route in list(
    list(),
    list(data = quote(holed)),
    list(subset = quote(x1 > -1)),
    list(group.by = quote(g), use.ranef = FALSE)
  )) {
    fit <- do.call(
      fitWith,
      c(list(quote(list(zero = off / 2 + z, positive = off / 4 - z))), route),
      quote = TRUE
    )
    rows <- if (is.null(route$subset)) {
      hurdleData
    } else {
      hurdleData[hurdleData$x1 > -1, ]
    }
    for (type in c("mu.0", "mu.1", "icate")) {
      expect_equal(
        if (is.null(route$group.by)) {
          predict(fit, rows, type = type)
        } else {
          predict(fit, rows, group.by = rows$g, type = type)
        },
        extract(fit, type = type, sample = "all"),
        ignore_attr = TRUE
      )
    }
  }

  ## a vector has no values for new rows, which predict asks for by part
  fit <- fitWith(quote(list(zero = offVector / 2, positive = offVector / 4)))
  fewer <- hurdleData[1:7, ]
  asks <- "the zero part's offset: .* was given as 'offVector/2', .* give predict offset = list\\(zero = , positive = \\)"
  expect_error(predict(fit, fewer, type = "mu"), asks)
  expect_error(predict(fit, fewer, type = "mu", offset = 1), asks)
  expect_equal(
    predict(
      fit,
      fewer,
      type = "icate",
      offset = list(zero = fewer$off / 2, positive = fewer$off / 4)
    ),
    extract(fit, type = "icate")[, 1:7],
    ignore_attr = TRUE
  )
  expect_error(
    predict(fit, fewer, type = "mu", offset = list(zero = 1:2, positive = 1)),
    "the zero part's 'offset' must be one number or have one value for each row of 'newdata' (7)",
    fixed = TRUE
  )
  expect_error(
    predict(fit, fewer, type = "mu", offset = list(1, 2)),
    "has elements named 'zero' and 'positive'"
  )
  plain <- offFit(keepTrees = TRUE)
  expect_error(
    predict(plain, fewer, type = "mu", offset = list(zero = 1)),
    "'offset' must be one number or have one value"
  )
})

test_that("a hurdle part's offset is checked before any fit", {
  refused <- function(offset, message, ...) {
    expect_error(
      offCall(hurdleArgs(
        args.rsp = as.call(list(quote(list), offset = offset)),
        n.trees = "none",
        ...
      )),
      message,
      fixed = TRUE
    )
  }
  holed <- replace(offVector, 4L, NA)
  part <- "the zero part's 'offset' in 'args.rsp' "
  refused(
    quote(list(zero = 1:3)),
    paste0(part, "must be one number or have one value for each row (60)")
  )
  refused(
    quote(list(positive = off, zero = holed)),
    paste0(part, "is missing at row 4")
  )
  refused(quote(list(zero = off / 0)), paste0(part, "must be finite"))
  refused(quote(list(off)), "has elements named 'zero' and 'positive'")
  refused(quote(list(zero = off, rest = 1)), "has elements named 'zero'")
  for (method.rsp in c("p.weight", "tmle")) {
    if (method.rsp == "tmle") {
      skip_if_not_installed("tmle")
    }
    expect_s3_class(
      offCall(hurdleArgs(
        args.rsp = quote(list(offset = list(zero = off / 2))),
        method.rsp = method.rsp
      )),
      "bartcFit"
    )
  }
  expect_error(
    offFit(args.rsp = quote(list(offset = list(zero = off)))),
    "an offset for each part of a family = \"hurdle.lognormal\" fit",
    fixed = TRUE
  )
})

test_that("looking for an offset() term evaluates no argument ahead of the fits", {
  y <- offData$y
  z <- offData$z
  x <- as.matrix(offData[c("x1", "x2")])
  seen <- list()
  ## the random numbers as they were where each evaluation began
  noisy <- function(value) {
    seen[[length(seen) + 1L]] <<- .Random.seed
    stats::runif(1L)
    warning("one value was not a number")
    value
  }
  dots <- function(...) bartCause::bartc(y, z, ...)
  own <- function(rhs, ...) bartCause::bartc(y, z, rhs, ...)
  nested <- function(rhs, ...) own(rhs, ...)
  here <- environment()
  run <- function(expr, method.trt) {
    seen <<- list()
    warned <- character()
    fit <- withCallingHandlers(
      eval(
        as.call(c(as.list(expr), method.trt = method.trt, offSmall)),
        here
      ),
      warning = function(w) {
        warned <<- c(warned, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    list(fit = fit, warned = warned)
  }
  set.seed(offSmall$seed)
  sample.int(.Machine$integer.max, 1L)
  drawn <- .Random.seed
  for (method.trt in c("bart", "none")) {
    fits <- list()
    for (expr in list(
      quote(dots(noisy(x))),
      quote(own(noisy(x))),
      quote(nested(noisy(x)))
    )) {
      given <- run(expr, method.trt)
      expect_identical(given$warned, "one value was not a number")
      ## the fit that first reads the confounders has drawn its seed by then
      expect_length(seen, 1L)
      expect_identical(seen[[1L]], drawn)
      fits <- c(fits, list(surfacesOf(given$fit)))
    }
    expect_identical(fits[[2L]], fits[[1L]])
    expect_identical(fits[[3L]], fits[[1L]])
  }
  ## each of the two fits reads what is written in the call itself
  run(quote(bartCause::bartc(y, z, noisy(x))), "bart")
  expect_length(seen, 2L)
})

test_that("a function's argument given as offset.trt is evaluated once, as the propensity fit reads it", {
  evaluated <- 0L
  noisy <- function(value) {
    evaluated <<- evaluated + 1L
    warning("one value was not a number")
    value
  }
  own <- function(given, ...) {
    bartCause::bartc(y, z, x1 + x2, data = offData, offset.trt = given, ...)
  }
  fitOwn <- function(expr, method.trt) {
    eval(
      as.call(c(list(quote(own), expr), method.trt = method.trt, offSmall)),
      parent.frame()
    )
  }
  for (method.trt in c("bart", "glm")) {
    evaluated <- 0L
    expect_warning(
      fit <- fitOwn(quote(noisy(offVector / 4)), method.trt),
      "one value was not a number"
    )
    expect_identical(evaluated, 1L)
    expect_equal(
      fit$p.score,
      offFit(offset.trt = quote(off / 4), method.trt = method.trt)$p.score
    )
  }
  evaluated <- 0L
  expect_warning(fitOwn(quote(noisy(offVector)), "none"), "offset.trt")
  expect_identical(evaluated, 0L)
})

test_that("an offset.trt beside bare vectors is read where it is written", {
  y <- offData$y
  z <- offData$z
  x <- as.matrix(offData[c("x1", "x2")])
  onVectors <- function(...) bartCause::bartc(y, z, x, ...)
  own <- function(given, ...) bartCause::bartc(y, z, x, offset.trt = given, ...)
  held <- function(...) {
    mine <- offVector / 4
    bartCause::bartc(y, z, x, offset.trt = mine, ...)
  }
  for (route in offRoutes(
    list(method.trt = "bart"),
    list(method.trt = "glm"),
    list(method.trt = "bart", group.by = quote(offData$g)),
    list(method.trt = "glm", group.by = quote(offData$g))
  )) {
    run <- function(expr) {
      eval(as.call(c(as.list(expr), route, offSmall)), parent.frame())$p.score
    }
    direct <- run(quote(bartCause::bartc(y, z, x, offset.trt = offVector / 4)))
    expect_equal(run(quote(onVectors(offset.trt = offVector / 4))), direct)
    expect_equal(run(quote(own(offVector / 4))), direct)
    expect_equal(run(quote(held())), direct)
  }
  fit <- eval(as.call(c(
    list(quote(onVectors), offset.trt = quote(offVector)),
    method.trt = "glm",
    keepTrees = TRUE,
    offSmall
  )))
  expect_error(
    predict(fit, x[1:3, ], type = "p.score"),
    "was given as 'offVector'",
    fixed = TRUE
  )
})

test_that("an args list that cannot use a column says how to give the offset", {
  forward <- function(...) {
    bartCause::bartc(y, z, x1 + x2, data = offData, ...)
  }
  viaList <- function(given, ...) forward(args.rsp = given, ...)
  fitWith <- function(expr) {
    eval(as.call(c(as.list(expr), offSmall)), parent.frame())
  }
  message <- function(list, instead) {
    paste0(
      "'",
      list,
      "' can use 'off', a column of 'data', only where its list() is written in the call to 'bartc' itself; ",
      instead
    )
  }
  for (expr in list(
    quote(forward(args.rsp = list(offset = off))),
    quote(viaList(list(offset = off / 2))),
    quote(forward(args.rsp = c(list(offset = off))))
  )) {
    expect_error(
      fitWith(expr),
      message("args.rsp", "give the offset as 'offset.rsp'"),
      fixed = TRUE
    )
  }
  expect_error(
    fitWith(quote(forward(args.trt = list(offset = off)))),
    message("args.trt", "give the offset as 'offset.trt'"),
    fixed = TRUE
  )
  onHurdle <- function(...) {
    bartCause::bartc(
      amount,
      z,
      x1 + x2,
      data = hurdleData,
      family = "hurdle.lognormal",
      ...
    )
  }
  viaParts <- function(parts, ...) {
    onHurdle(args.rsp = list(offset = parts), ...)
  }
  for (expr in list(
    quote(onHurdle(args.rsp = list(offset = list(zero = off)))),
    quote(viaParts(list(zero = off)))
  )) {
    expect_error(
      fitWith(expr),
      message("args.rsp", "give each part's offset as a vector"),
      fixed = TRUE
    )
  }
  ## another variable that is not found is R's to report, as is another argument
  expect_error(
    fitWith(quote(forward(args.rsp = list(offset = nowhere)))),
    "object 'nowhere' not found",
    fixed = TRUE
  )
  expect_error(
    fitWith(quote(forward(args.rsp = list(k = off)))),
    "object 'off' not found",
    fixed = TRUE
  )
})

test_that("a misspelled offset in an args list stops, naming the argument", {
  whose <- c(rsp = "outcome's", trt = "treatment model's")
  given <- list(offset.rsp = quote(off), offset.trt = quote(off), offsets = 1)
  held <- list(offset.rsp = offVector)
  for (model in names(whose)) {
    argName <- paste0("args.", model)
    for (name in names(given)) {
      written <- as.call(c(list(quote(list)), given[name]))
      expect_error(
        offCall(structure(list(written), names = argName)),
        paste0(
          "'",
          name,
          "' is not an argument in '",
          argName,
          "': give the ",
          whose[[model]],
          " offset as 'offset.",
          model,
          "', or as 'offset' in '",
          argName,
          "'"
        ),
        fixed = TRUE
      )
    }
    expect_error(
      offCall(structure(list(quote(held)), names = argName)),
      paste0("'offset.rsp' is not an argument in '", argName, "'"),
      fixed = TRUE
    )
  }
})

test_that("an outcome's offset set by the treatment and held at both warns once", {
  full <- offData
  full$held <- 2 * full$z
  heldVector <- full$held
  ## one value for each treatment on the rows modeled alone
  full$part <- ifelse(full$x1 > 0, full$held, full$off)
  ## one value for one treatment alone
  full$arm <- ifelse(full$z == 1, 2, full$off)
  full$other <- ifelse(full$z == 1, full$off, 2)
  fitted <- function(...) offFit(..., data = quote(full))
  routes <- offRoutes(
    list(method.trt = "bart"),
    list(method.trt = "none"),
    list(method.rsp = "bcf"),
    list(method.rsp = "p.weight"),
    list(method.trt = "none", response = quote(yb)),
    list(method.trt = "none", treatment = quote(zf)),
    list(method.trt = "none", treatment = quote(z == 1)),
    list(method.trt = "none", group.by = quote(g))
  )
  for (route in routes) {
    fitRoute <- function(...) do.call(fitted, lapply(c(route, ...), enquote))
    withHeldWarning(fitRoute(offset.rsp = quote(held)))
    ## an offset of each row's own, one number, or one with a further part
    for (given in alist(off, 2, rep(2, offN), held + x1, arm, other)) {
      expect_warning(fitRoute(offset.rsp = given), NA)
    }
  }
  for (treatment in alist(z, zl)) {
    withHeldWarning(fitted(
      offset.rsp = quote(heldVector),
      treatment = treatment,
      method.trt = "none"
    ))
  }
  withHeldWarning(fitted(offset.rsp = quote(part), subset = quote(x1 > 0)))
  expect_warning(fitted(offset.rsp = quote(part)), NA)
  ## one written with the treatment is read at both, and the propensity
  ## model's has no part in the effect
  expect_warning(fitted(offset.rsp = quote(2 * z)), NA)
  expect_warning(fitted(offset.trt = quote(held / 10)), NA)

  small <- offSmall[names(offSmall) != "n.trees"]
  bcfOf <- function(offset, ...) {
    eval(as.call(c(
      alist(bartCause::bcf, y ~ x1 + x2, full, treatment = z),
      offset = offset,
      ...,
      small
    )))
  }
  x <- as.matrix(full[c("x1", "x2")])
  withHeldWarning(bcfOf(quote(held)), "'offset' is")
  withHeldWarning(bcfOf(quote(part), subset = quote(x1 > 0)), "'offset' is")
  withHeldWarning(
    do.call(
      bartCause::bcf,
      c(list(x, full$y, treatment = full$z, offset = heldVector), small)
    ),
    "'offset' is"
  )
  for (given in alist(off, 2, part, arm, other, 2 * z)) {
    expect_warning(bcfOf(given), NA)
  }

  ## a hurdle fit's parts are named in one warning
  held <- 2 * hurdleData$z
  hurdleOf <- function(offset) {
    offFit(
      response = quote(amount),
      data = quote(hurdleData),
      family = "hurdle.lognormal",
      method.trt = "none",
      args.rsp = call("list", offset = offset)
    )
  }
  withHeldWarning(
    hurdleOf(quote(list(zero = held / 4, positive = held))),
    paste(
      "the zero part's 'offset' in 'args.rsp' and",
      "the positive part's 'offset' in 'args.rsp' are each"
    ),
    "args.rsp = list(offset = list(zero = 2 * z, positive = 2 * z))"
  )
  withHeldWarning(
    hurdleOf(quote(list(zero = z / 2, positive = held))),
    "the positive part's 'offset' in 'args.rsp' is",
    "args.rsp = list(offset = list(positive = 2 * z))"
  )
  ## muted by its class where it is right
  expect_warning(
    suppressWarnings(
      fitted(offset.rsp = quote(held), method.trt = "none"),
      classes = "bartCauseHeldOffsetWarning"
    ),
    NA
  )
})

test_that("the offset is fit when written as the warning of a held one says", {
  full <- offData
  full$held <- 2 * full$z
  y <- full$y
  held <- full$held
  x <- as.matrix(full[c("x1", "x2")])
  hurdleData$held <- held
  z <- full$z
  small <- offSmall[names(offSmall) != "n.trees"]
  bart <- offSmall
  bart$method.trt <- "none"
  ## each call that warns, and the same one written so
  bartcCalls <- alist(
    bartc(y, zf, x1 + x2, data = full, offset.rsp = held),
    bartc(y, zl, x1 + x2, data = full, offset.rsp = held),
    bartc(y, z == 1, x1 + x2, data = full, offset.rsp = held),
    bartc(y, z, x, offset.rsp = held),
    bartc(y, full$z, x, offset.rsp = held),
    bartc(y, z, x1 + x2, data = full, args.rsp = list(offset = held)),
    bartc(y, z, x1 + x2, data = full, offset.rsp = held, method.rsp = "bcf"),
    bartc(y, z, x1 + x2, data = full, offset.rsp = held, subset = x1 > 0),
    bartc(yb, z, x1 + x2, data = full, offset.rsp = held)
  )
  for (expr in bartcCalls) {
    given <- as.call(c(as.list(expr), bart))
    inList <- !is.null(expr[["args.rsp"]])
    label <- if (inList) "'offset' in 'args.rsp' is" else "'offset.rsp' is"
    withHeldWarning(eval(given), label)
    if (inList) {
      given[["args.rsp"]] <- NULL
    }
    given[["offset.rsp"]] <- quote(2 * z)
    given[[3L]] <- quote(z)
    if (is.null(given[["data"]])) {
      given[[4L]] <- quote(x1 + x2)
      given[["data"]] <- quote(full)
    }
    expect_warning(fit <- eval(given), NA)
    expect_s3_class(fit, "bartcFit")
  }
  parts <- quote(bartc(
    amount,
    z,
    x1 + x2,
    data = hurdleData,
    family = "hurdle.lognormal",
    args.rsp = list(offset = list(zero = held / 4))
  ))
  parts <- as.call(c(as.list(parts), bart))
  withHeldWarning(
    eval(parts),
    "the zero part's 'offset' in 'args.rsp' is",
    "args.rsp = list(offset = list(zero = 2 * z))"
  )
  parts[["args.rsp"]] <- quote(list(offset = list(zero = 2 * z)))
  expect_warning(fit <- eval(parts), NA)
  expect_s3_class(fit, "bartcFit")
  ## a part that does not warn is not named, and is kept
  parts[["args.rsp"]] <- quote(list(
    offset = list(zero = held / 4, positive = x1)
  ))
  withHeldWarning(
    eval(parts),
    "the zero part's 'offset' in 'args.rsp' is",
    "args.rsp = list(offset = list(zero = 2 * z))"
  )
  parts[["args.rsp"]] <- quote(list(offset = list(zero = 2 * z, positive = x1)))
  expect_warning(fit <- eval(parts), NA)
  expect_s3_class(fit, "bartcFit")

  bcfCalls <- alist(
    bcf(x, y, treatment = z, offset = held),
    bcf(x, y, treatment = full$z, offset = held),
    bcf(y ~ x1 + x2, full, treatment = z, offset = held),
    bcf(y ~ x1 + x2, full, treatment = z == 1, offset = held),
    bcf(y ~ x, treatment = z, offset = held)
  )
  for (expr in bcfCalls) {
    given <- as.call(c(as.list(expr), small))
    withHeldWarning(eval(given), "'offset' is")
    given[["offset"]] <- quote(2 * z)
    given[["treatment"]] <- quote(z)
    expect_warning(fit <- eval(given), NA)
    ## and is read at both treatments
    expect_equal(fit$offset.effect, rep(2, offN))
  }
})

## the outcome is 100 times the treatment plus 'off'; the treated are fewer than
## the untreated and in no order
treatedData <- offData[c("x1", "x2")]
treatedData$z <- as.integer(seq_len(offN) %in% sample.int(offN, 22L))
treatedData$zf <- factor(c("no", "yes")[treatedData$z + 1L])
treatedData$dose <- treatedData$z * rep_len(1:2, offN)
treatedData$off <- 5 * offData$off
treatedData$y <- 100 * treatedData$z + treatedData$off + rnorm(offN, 0, 0.1)
## an effect of a short fit, whose error is that of its few draws
expect_near <- function(effect, want, info) {
  expect_lt(abs(effect - want), 5, label = paste("the error of", info))
}
## 'expr' with each call to fit, which takes the names of bcf's arguments, written
## as one to 'which', bartc or bcf
fitWith <- function(expr, which) {
  if (!is.call(expr)) {
    return(expr)
  }
  if (which == "bartc" && "offset" %in% names(expr)) {
    names(expr) <- sub("^offset$", "offset.rsp", names(expr))
  }
  if (!identical(expr[[1L]], quote(fit))) {
    for (i in seq_along(expr)) {
      if (is.call(expr[[i]])) {
        expr[[i]] <- fitWith(expr[[i]], which)
      }
    }
    return(expr)
  }
  given <- as.list(expr)[-1L]
  if ("data" %not_in% names(given)) {
    given$data <- quote(full)
  }
  if (!any(c("treatment", "") %in% names(given))) {
    given$treatment <- quote(z)
  }
  small <- offSmall
  if (which == "bcf") {
    small$n.trees <- NULL
    return(as.call(c(quote(bcf), quote(y ~ x1 + x2), given, small)))
  }
  head <- alist(bartc, y, confounders = x1 + x2, method.trt = "none")
  as.call(c(head, given, small))
}
treatedFrame <- function(which) {
  env <- list2env(as.list(treatedData), parent = environment(treatedFrame))
  expr <- quote({
    full <- treatedData
    copy <- z
    odd <- seq_along(z) %% 2L == 1L
    other <- c(seq_along(z)[-(1:8)], 1:8)
    beside <- seq_along(z) + c(1L, -1L)
    known <- 100 * z + off
    held <- 100 * z
    m <- lm(y ~ z + off)
    h <- function(v) 100 * v
    ofZ <- function() 100 * z + off
    given <- function(o) fit(offset = o)
    deep <- function(...) given(...)
    forced <- function(o) {
      force(o)
      runif(1L)
      fit(offset = o)
    }
    dots <- function(...) fit(...)
    chosen <- function(flag, a, b) fit(offset = if (flag) a else b)
    asBoth <- function(trt, o) fit(treatment = trt, offset = o)
    scaled <- function(trt, by) fit(treatment = trt, offset = by * trt + off)
    ofData <- function(d) fit(offset = 100 * d$z + d$off, data = d)
    ofModel <- function(m) given(predict(m, full))
    stored <- function(d) {
      o <- 100 * d$z + d$off
      fit(offset = o)
    }
  })
  eval(fitWith(expr, which), env)
  env
}

test_that("an offset is worked out at both treatments, however it is written", {
  ## the effect of each, and the warnings: of one number for each group ("held")
  ## or of the treatment of many rows ("shared")
  forms <- alist(
    fit(offset = off) ~ 100,
    fit(offset = full$off) ~ 100,
    fit(offset = 100 * z + off) ~ 100,
    fit(offset = 100 * full$z + off) ~ 100,
    fit(offset = 100 * copy + off) ~ 100,
    fit(offset = 100 * (zf == "yes") + off) ~ 100,
    fit(offset = with(full, 100 * z + off)) ~ 100,
    fit(offset = 100 * z + off, treatment = z == 1) ~ 100,
    fit(offset = 100 * full$z + off, treatment = full$z) ~ 100,
    fit(offset = 100 * (dose > 0) + off, treatment = dose > 0) ~ 100,
    ## a function of the user's own, and one that reads the treatment itself
    fit(offset = h(z) + off) ~ 100,
    fit(offset = ofZ()) ~ 100,
    ## centered, among rows that are every other one of the data
    fit(offset = 100 * (z - mean(z)) + off) ~ 100,
    fit(offset = 100 * (z - mean(z[odd])) + off, subset = odd) ~ 100,
    fit(offset = 100 * full$z[odd] + off, data = full[odd, ]) ~ 100,
    ## random numbers
    fit(offset = 100 * z + rnorm(offN) + off) ~ 100,
    given(100 * z + rnorm(offN) + off) ~ 100,
    forced(100 * z + rnorm(offN) + off) ~ 100,
    ## through functions
    given(100 * z + off) ~ 100,
    deep(100 * full$z + off) ~ 100,
    dots(treatment = z, offset = 100 * z + off) ~ 100,
    asBoth(full$z, 100 * full$z + off) ~ 100,
    scaled(z, 100) ~ 100,
    scaled(z, 100 * z) ~ 100,
    chosen(TRUE, 100 * z + off, stop("not needed")) ~ 100,
    chosen(FALSE, 100 * z, off) ~ 100,
    ofData(full[order(full$off), ]) ~ 100,
    given(data.frame(a = 100 * z + off)[, 1]) ~ 100,
    given(predict(m, full)) ~ 100,
    ofModel(m) ~ 100,
    ## numbers computed before the call
    fit(offset = known) ~ 0,
    stored(full) ~ 0,
    fit(offset = held) ~ c(0, held = 1),
    given(held) ~ c(0, held = 1),
    ## the treatment of many rows: a model, a mean, and that of a row 8 away or of
    ## the other of a pair
    fit(offset = fitted(lm(y ~ z + off))) ~ c(0, shared = 1),
    ofModel(lm(y ~ z + off, full)) ~ c(0, shared = 1),
    fit(offset = off + mean(y[z == 0])) ~ c(100, shared = 1),
    fit(offset = off + 0.1 * z[other]) ~ c(100, shared = 1),
    fit(offset = off + 0.1 * z[beside]) ~ c(100, shared = 1)
  )
  says <- c(
    held = "is one number for all treated rows and another for all untreated",
    shared = "uses the treatment of many rows at once, as a mean or a model fit"
  )
  for (which in c("bartc", "bcf")) {
    env <- treatedFrame(which)
    for (form in forms) {
      info <- paste(which, deparse(form[[2L]])[1L])
      want <- eval(form[[3L]])
      warned <- character()
      fit <- withCallingHandlers(
        eval(fitWith(form[[2L]], which), env),
        bartCauseHeldOffsetWarning = function(w) {
          warned <<- c(warned, conditionMessage(w))
          invokeRestart("muffleWarning")
        }
      )
      effect <- mean(extract(fit, "icate"))
      expect_near(effect, want[[1L]], info)
      expected <- says[names(want)[-1L]]
      expect_length(warned, length(expected))
      expect_true(
        all(mapply(grepl, expected, warned, fixed = TRUE)),
        info = info
      )
    }
    ## nothing of the user's is written to
    expect_identical(env$full, treatedData)
    expect_identical(env$z, treatedData$z)
    ## the doses of the treated say nothing of what the untreated would have had
    expect_error(
      eval(
        fitWith(quote(fit(offset = 10 * dose, treatment = dose > 0)), which),
        env
      ),
      "uses 'dose', which the treatment is made from, and the other treatment does not say what 'dose' would be; make the treatment a 0/1 column of 'data'",
      fixed = TRUE
    )
  }
})

test_that("the '...' of a function can name columns that are nowhere else", {
  outer <- new.env(parent = baseenv())
  outer$treatedData <- treatedData
  outer$fits <- eval(
    quote(list(
      bartc = function(...) {
        bartCause::bartc(y, z, x1, data = treatedData, method.trt = "none", ...)
      },
      bcf = function(...) {
        bartCause::bcf(y ~ x1, treatedData, treatment = z, ...)
      }
    )),
    outer
  )
  small <- within(offSmall, rm(n.trees))
  for (call in alist(
    fits$bartc(offset.rsp = 100 * z + off),
    fits$bcf(offset = 100 * z + off)
  )) {
    fit <- eval(as.call(c(as.list(call), small)), outer)
    expect_near(mean(extract(fit, "icate")), 100, deparse(call)[1L])
  }
})

test_that("bartc's offset is worked out at both treatments on each route and in its lists", {
  env <- treatedFrame("bartc")
  eval(
    quote({
      yna <- replace(y, c(2L, 7L), NA)
      forward <- function(...) bartc(y, z, x1 + x2, data = full, ...)
      viaList <- function(a, ...) forward(args.rsp = a, ...)
      viaOffset <- function(o, ...) forward(args.rsp = list(offset = o), ...)
    }),
    env
  )
  effect <- function(expr) {
    fit <- eval(as.call(c(as.list(expr), method.trt = "none", offSmall)), env)
    mean(extract(fit, "icate"))
  }
  calls <- alist(
    bartc(y, zf, x1, data = full, offset.rsp = 100 * (zf == "yes") + off),
    bartc(y, z, x1, data = full, offset.rsp = h(z) + off, method.rsp = "bcf"),
    bartc(yna, z, x1, data = full, offset.rsp = h(z) + off),
    bartc(y, z, cbind(x1, x2), offset.rsp = 100 * z + off),
    bartc(y, z, x1, data = full, args.rsp = list(offset = 100 * full$z + off)),
    forward(args.rsp = list(offset = 100 * z + off)),
    forward(args.rsp = c(list(off = 100 * z + off))),
    viaList(modifyList(list(k = 2), list(off = 100 * z + off))),
    viaList(alist(offset = 100 * z + off)),
    viaOffset(100 * z + off)
  )
  for (expr in calls) {
    expect_near(effect(expr), 100, deparse(expr)[1L])
  }
  ## so short a fit by stan4bart is not near the truth: the offset's part of the
  ## effect is what it adds to that of the same numbers held
  if (requireNamespace("stan4bart", quietly = TRUE)) {
    expr <- quote(bartc(NULL, z, x2, x1, data = full))
    for (response in alist(y, yna)) {
      expr[[2L]] <- response
      expr$offset.rsp <- quote(known)
      held <- effect(expr)
      for (offset in alist(100 * z + off, 100 * full$z + off, h(z) + off)) {
        expr$offset.rsp <- offset
        expect_equal(effect(expr) - held, 100, info = deparse(offset))
      }
    }
  }

  ## a part of a hurdle fit, by the column and by other ways to write it
  z <- hurdleData$z
  direct <- offCall(hurdleArgs(
    method.trt = "none",
    args.rsp = quote(list(offset = list(zero = 0, positive = z / 2)))
  ))
  for (given in alist(
    list(offset = list(zero = 0, positive = hurdleData$z / 2)),
    c(list(offset = list(zero = 0, positive = z / 2)))
  )) {
    fit <- offCall(hurdleArgs(method.trt = "none", args.rsp = given))
    expect_equal(surfacesOf(fit), surfacesOf(direct))
  }
})

test_that("an offset is read no more than needed, and as one reading leaves things", {
  env <- treatedFrame("bcf")
  reads <- 0L
  env$count <- function(v) {
    reads <<- reads + 1L
    v
  }
  run <- function(expr) {
    reads <<- 0L
    set.seed(5)
    fit <- eval(fitWith(expr, "bcf"), env)
    list(extract(fit, "icate"), runif(1L))
  }
  for (expr in alist(
    fit(offset = count(off)),
    fit(offset = count(full$off)),
    given(count(off))
  )) {
    run(expr)
    expect_identical(reads, 1L, info = deparse(expr))
  }
  ## what the offset leaves unread is not evaluated
  run(quote(chosen(TRUE, 100 * z + off, count(z))))
  expect_identical(reads, 0L)
  ## the random numbers of an offset are those of its first reading
  random <- run(quote(fit(offset = 100 * z + rnorm(offN))))
  set.seed(5)
  env$e <- rnorm(offN)
  after <- runif(1L)
  expect_identical(random[[2L]], after)
  expect_identical(random[[1L]], run(quote(fit(offset = 100 * z + e)))[[1L]])

  ## and one read before the fit leaves them alone
  random <- run(quote(forced(100 * z + rnorm(offN))))
  set.seed(5)
  rnorm(offN)
  runif(1L)
  expect_identical(random[[2L]], runif(1L))
  ## and the fit's own are those of 'seed'
  env$zero <- numeric(offN)
  expect_identical(
    run(quote(fit(offset = zero)))[[1L]],
    run(quote(fit()))[[1L]]
  )

  ## a binding that is active, and one that is locked, stay so
  makeActiveBinding("now", function() treatedData$z, env)
  lockBinding("z", env)
  run(quote(fit(offset = 100 * now + 0 * z)))
  expect_true(bindingIsActive("now", env))
  expect_true(bindingIsLocked("z", env))
})

test_that("the outcome's offset has a value at the treatment not given", {
  part <- treatedData
  untreated <- which(part$z == 0)[1L]
  part$if.treated <- replace(part$off, untreated, NA)
  for (fit in list(
    quote(bartc(y, z, x1, data = part, method.trt = "none")),
    quote(bcf(y ~ x1, part, treatment = z))
  )) {
    name <- if (identical(fit[[1L]], quote(bcf))) "offset" else "offset.rsp"
    fit[[name]] <- quote(ifelse(z == 1, if.treated, off))
    expect_error(
      eval(fit),
      paste0(
        "'",
        name,
        "' at the treatment not given is missing at row ",
        untreated
      ),
      fixed = TRUE
    )
  }
})

test_that("predict stops where it compares treatments and the offset is of the fit's rows", {
  fitOf <- function(offset) {
    offFit(
      data = quote(treatedData),
      method.trt = "none",
      keepTrees = TRUE,
      offset.rsp = offset
    )
  }
  rows <- treatedData[1:5, ]
  fit <- fitOf(quote(100 * treatedData$z + off))
  for (type in c("icate", "ite")) {
    for (offset in list(NULL, 0)) {
      expect_error(
        predict(fit, rows, type = type, offset = offset),
        "the fit's 'offset.rsp' differs between the treatments and is known only for the rows of the fit",
        fixed = TRUE
      )
    }
  }
  expect_error(predict(fit, rows, type = "mu.1"), "give predict an 'offset'")
  expect_equal(dim(predict(fit, rows, type = "mu.1", offset = 1)), c(6L, 5L))
  fit <- fitOf(quote(100 * z + off))
  expect_equal(
    predict(fit, rows, type = "icate"),
    extract(fit, "icate")[, 1:5],
    ignore_attr = TRUE
  )
})

test_that("the variables an offset reads leave out a function's own arguments", {
  read <- function(expr) bartCause:::variablesRead(expr)
  expect_identical(read(quote(d$z + x@y[, 1])), c("d", "x"))
  expect_identical(read(quote(stats::fitted(m) + d$f(o))), c("m", "d", "o"))
  expect_identical(
    read(quote(sapply(o, function(z, k = u) z * w))),
    c("o", "u", "w")
  )
  expect_identical(read(quote(z + (function(z) z)(2))), "z")
  expect_identical(read(quote(..1)), "..1")
  expect_identical(read(2), character())

  ## on bare vectors, where the treatment's name cannot be set
  vectors <- list(x = as.matrix(offData[c("x1", "x2")]), y = offData$y)
  z <- offData$z
  fitOwn <- function(offset) {
    eval(as.call(c(
      alist(bartCause::bartc, vectors$y, z, vectors$x, method.trt = "none"),
      offset.rsp = offset,
      offSmall
    )))
  }
  expect_equal(
    extract(fitOwn(quote(sapply(offVector, function(z) z))), "icate"),
    extract(fitOwn(quote(offVector)), "icate")
  )

  ## predict reads the columns that a function in a propensity offset names
  fit <- offFit(
    method.trt = "glm",
    offset.trt = quote(sapply(x2, function(v) v / 4) + sapply(1, function(z) z))
  )
  expect_length(predict(fit, offData[1:5, ], type = "p.score"), 5L)
})

test_that("offset_type reaches stan4bart where it fits the outcome, and stops elsewhere", {
  refused <- "'offset_type' is not an argument of 'bartc'"
  for (route in list(
    list(),
    list(group.by = quote(g), use.ranef = FALSE),
    list(method.rsp = "bcf")
  )) {
    expect_error(
      offCall(c(route, offset.rsp = quote(off), offset_type = "fixef")),
      refused,
      fixed = TRUE
    )
  }

  skip_if_not_installed("stan4bart")
  ## the names that begin with 'offset' are all known here: a new one would stop
  fits <- list(dbarts::bart, dbarts::dbartsControl, stan4bart::stan4bart)
  named <- unlist(lapply(fits, function(fit) names(formals(fit))))
  expect_setequal(
    grep("^offset", named, value = TRUE),
    c("offset", "offset.test", "offset_test", "offset_type")
  )
  forward <- function(...) {
    bartCause::bartc(y, z, x1 + x2, data = offData, group.by = g, ...)
  }
  as <- function(type) {
    surfacesOf(
      offFit(
        group.by = quote(g),
        offset.rsp = quote(off),
        offset_type = type
      ),
      surfaces
    )
  }
  fixef <- as("fixef")
  expect_false(isTRUE(all.equal(fixef, as("default"))))
  expect_equal(
    surfacesOf(
      offFit(
        group.by = quote(g),
        offset.rsp = quote(off),
        args.rsp = quote(list(offset_type = "fixef"))
      ),
      surfaces
    ),
    fixef
  )
  expect_equal(
    surfacesOf(
      eval(as.call(c(
        list(quote(forward), offset.rsp = quote(off), offset_type = "fixef"),
        offSmall
      ))),
      surfaces
    ),
    fixef
  )
})

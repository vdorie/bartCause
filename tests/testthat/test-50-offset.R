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
  asIn = "offset.rsp = 2 * z",
  made = FALSE
) {
  warned <- list()
  value <- withCallingHandlers(expr, warning = function(w) {
    warned[[length(warned) + 1L]] <<- w
    invokeRestart("muffleWarning")
  })
  ofBCF <- startsWith(label, "'offset' is")
  expect_identical(
    vapply(warned, conditionMessage, ""),
    paste0(
      label,
      if (made) {
        " taken from something made with the treatment, such as a data frame or a fitted model. "
      } else {
        " one number for all treated rows and another for all untreated rows. "
      },
      "Each row keeps its own number under both treatments, so the effect does ",
      "not include ",
      if (made) "what the treatment adds to the offset" else "the difference",
      ". If that is intended, ignore this warning. ",
      "Otherwise write the offset with the treatment in the call to '",
      if (ofBCF) "bcf" else "bartc",
      "' itself, as in treatment = z, ",
      if (ofBCF) "offset = 2 * z" else asIn,
      if (!ofBCF) ", where z is a 0/1 column of 'data'",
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
  ## it cannot be read where setting the treatment's column does not change it
  refusal <- "'offset.rsp' uses the treatment, so its value is needed at both treatments"
  expect_error(
    offFit(offset.rsp = quote(as.integer(zf)), treatment = quote(zf)),
    refusal
  )
  expect_error(
    offFit(offset.rsp = quote(3 * z), treatment = quote(z > 0)),
    refusal
  )
  expect_error(
    offFit(
      response = quote(offData$y),
      treatment = quote(offData$z),
      confounders = quote(offData[c("x1", "x2")]),
      data = NULL,
      offset.rsp = quote(2 * offData$z)
    ),
    refusal
  )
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

test_that("bcf reads an offset of the treatment without data, and refuses one it cannot", {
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
  expect_error(
    bcfFit(
      quote(y ~ x1 + x2),
      treatment = quote(offData$z),
      offset = quote(100 * offData$z)
    ),
    "'offset' uses the treatment, .* must then be given by its name"
  )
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

test_that("an offset of the treatment forwarded through dots is fit as the direct call is, or refused", {
  full <- offData
  full$y <- 100 * full$z + rnorm(offN, 0, 0.1)
  part <- full[c("x1", "x2", "y")]
  env <- list2env(as.list(full[c("x1", "x2", "y", "z")]))
  env$x <- as.matrix(full[c("x1", "x2")])
  env$full <- full
  env$part <- part
  small <- offSmall
  small$n.trees <- NULL
  fitWith <- function(expr, more = small) {
    eval(as.call(c(as.list(expr), more)), env)
  }
  wrap <- function(name, body) {
    assign(name, eval(call("function", as.pairlist(alist(... = )), body)), env)
    environment(env[[name]]) <- env
  }
  effect <- function(fit) mean(bartCause::extract(fit, "icate"))

  inBCF <- "at both treatments; write both in the call to 'bcf' itself"
  heads <- list(
    formula = quote(bartCause::bcf(y ~ x1 + x2)),
    matrix = quote(bartCause::bcf(x, y)),
    data = quote(bartCause::bcf(y ~ x1 + x2, full)),
    outside = quote(bartCause::bcf(y ~ x1 + x2, part))
  )
  for (head in heads) {
    both <- as.call(c(
      as.list(head),
      alist(treatment = z, offset = 100 * z)
    ))
    expect_equal(effect(fitWith(both)), 100, tolerance = 0.01)

    wrap("both", as.call(c(as.list(head), quote(...))))
    wrap("twice", quote(both(...)))
    for (forwarded in list(
      quote(both(treatment = z, offset = 100 * z)),
      quote(both(treatment = full$z, offset = 100 * full$z)),
      quote(twice(treatment = z, offset = 100 * z))
    )) {
      expect_error(fitWith(forwarded), inBCF, fixed = TRUE)
    }
    ## one of the two forwarded, the other in the function's own call
    wrap(
      "treatmentOnly",
      as.call(c(as.list(head), list(offset = quote(100 * z), quote(...))))
    )
    wrap(
      "offsetOnly",
      as.call(c(as.list(head), list(treatment = quote(z), quote(...))))
    )
    expect_error(
      fitWith(quote(treatmentOnly(treatment = z))),
      inBCF,
      fixed = TRUE
    )
    expect_error(
      fitWith(quote(offsetOnly(offset = 100 * z))),
      inBCF,
      fixed = TRUE
    )

    ## one that does not name the treatment is fit as the direct call fits it
    direct <- as.call(c(as.list(head), alist(treatment = z, offset = 2 * x1)))
    expect_identical(
      bartCause::extract(
        fitWith(quote(both(treatment = z, offset = 2 * x1))),
        "icate"
      ),
      bartCause::extract(fitWith(direct), "icate")
    )
  }
})

test_that("bartc fits a forwarded offset of the treatment as the direct call does, or refuses it", {
  full <- offData
  full$y <- 100 * full$z + rnorm(offN, 0, 0.1)
  part <- full[c("x1", "x2", "y")]
  y <- full$y
  z <- full$z
  x <- as.matrix(full[c("x1", "x2")])
  inData <- function(...) {
    bartc(y, confounders = x1 + x2, data = full, method.trt = "none", ...)
  }
  outside <- function(...) {
    bartc(y, confounders = x1 + x2, data = part, method.trt = "none", ...)
  }
  noData <- function(...) bartc(y, confounders = x, method.trt = "none", ...)
  fitWith <- function(expr) {
    eval(as.call(c(as.list(expr), offSmall)), parent.frame())
  }
  expect_identical(
    extract(
      fitWith(quote(inData(treatment = z, offset.rsp = 100 * z))),
      "icate"
    ),
    extract(
      fitWith(quote(bartc(
        y,
        z,
        x1 + x2,
        data = full,
        method.trt = "none",
        offset.rsp = 100 * z
      ))),
      "icate"
    )
  )
  message <- "a 0/1 or logical column of the data frame given as 'data'"
  for (forwarded in list(
    quote(outside(treatment = z, offset.rsp = 100 * z)),
    quote(noData(treatment = z, offset.rsp = 100 * z))
  )) {
    expect_error(fitWith(forwarded), message, fixed = TRUE)
  }
  for (forwarded in list(
    quote(inData(treatment = z, args.rsp = list(offset = 100 * z))),
    quote(outside(treatment = z, args.rsp = list(off = 100 * z))),
    quote(noData(treatment = z, args.rsp = list(offset = 100 * z)))
  )) {
    expect_error(
      fitWith(forwarded),
      "'offset' in 'args.rsp' uses the treatment, so its value is needed at both treatments; give it as 'offset.rsp' instead",
      fixed = TRUE
    )
  }
  expect_s3_class(
    fitWith(quote(inData(
      treatment = z,
      args.rsp = list(offset = 2 * full$x1)
    ))),
    "bartcFit"
  )
  expect_s3_class(
    fitWith(quote(outside(treatment = z, offset.rsp = 2 * x1))),
    "bartcFit"
  )
  expect_s3_class(
    fitWith(quote(noData(treatment = z, offset.rsp = 2 * full$x1))),
    "bartcFit"
  )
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
  refused(
    quote(list(zero = 2 * (z == 1))),
    paste0(part, "uses the treatment"),
    treatment = quote(z == 1)
  )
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

test_that("an offset written with the treatment that arrives as values stops, saying how to write it", {
  z <- offData$z
  viaList <- function(given, ...) {
    bartCause::bartc(
      y,
      z,
      x1 + x2,
      data = offData,
      method.trt = "none",
      args.rsp = given,
      ...
    )
  }
  viaOffset <- function(given, ...) {
    bartCause::bartc(
      y,
      z,
      x1 + x2,
      data = offData,
      method.trt = "none",
      offset.rsp = given,
      ...
    )
  }
  asDefault <- function(trt, given = 2 * trt, ...) viaOffset(given, ...)
  forward <- function(...) bartCause::bartc(...)
  makeList <- function(value) list(offset = value)
  fitWith <- function(expr) {
    eval(as.call(c(as.list(expr), offSmall)), parent.frame())
  }
  needed <- "uses the treatment, so its value is needed at both treatments; "
  for (args in list(
    quote(c(list(offset = 2 * z))),
    quote((list(offset = 2 * z))),
    quote(I(list(offset = 2 * z))),
    quote(utils::modifyList(list(k = 2), list(off = 2 * z))),
    quote(makeList(2 * z))
  )) {
    direct <- as.call(list(
      quote(bartCause::bartc),
      quote(y),
      quote(z),
      quote(x1 + x2),
      data = quote(offData),
      method.trt = "none",
      args.rsp = args
    ))
    forwarded <- direct
    forwarded[[1L]] <- quote(forward)
    for (expr in list(direct, forwarded, call("viaList", args))) {
      expect_error(
        fitWith(expr),
        paste0(
          "'offset' in 'args.rsp' ",
          needed,
          "give it as 'offset.rsp' instead"
        ),
        fixed = TRUE
      )
    }
  }
  expect_error(
    fitWith(quote(viaList(list(offset = 2 * z)))),
    "give it as 'offset.rsp' instead",
    fixed = TRUE
  )
  for (expr in list(quote(viaOffset(2 * z)), quote(asDefault(z)))) {
    expect_error(
      fitWith(expr),
      paste0(
        "'offset.rsp' ",
        needed,
        "write it in the call to 'bartc' itself"
      ),
      fixed = TRUE
    )
  }

  ## a variable holding values, and an expression without the treatment, are
  ## plain vectors
  effect <- function(fit) extract(fit, "icate")
  heldVector <- 2 * z
  heldList <- list(offset = heldVector)
  plain <- effect(withHeldWarning(fitWith(quote(viaOffset(heldVector)))))
  inList <- "'offset' in 'args.rsp' is"
  for (expr in list(
    quote(fitWith(quote(viaList(heldList)))),
    quote(fitWith(quote(viaList(list(offset = heldVector))))),
    quote(offFit(args.rsp = quote(heldList), method.trt = "none"))
  )) {
    expect_equal(effect(withHeldWarning(eval(expr), inList)), plain)
  }
  ## and a quoted element is still an expression
  expect_equal(
    effect(fitWith(quote(viaList(alist(offset = 2 * z))))),
    effect(offFit(offset.rsp = quote(2 * z), method.trt = "none"))
  )
})

test_that("a hurdle part written with the treatment that arrives as values stops", {
  z <- hurdleData$z
  forward <- function(...) {
    bartCause::bartc(amount, z, x1 + x2, data = hurdleData, ...)
  }
  viaPart <- function(given, ...) {
    forward(args.rsp = list(offset = list(zero = 0, positive = given)), ...)
  }
  hurdleFit <- function(expr) {
    eval(
      as.call(c(
        as.list(expr),
        method.trt = "none",
        family = "hurdle.lognormal",
        offSmall
      )),
      parent.frame()
    )
  }
  for (expr in list(
    quote(forward(args.rsp = list(offset = list(positive = 2 * z)))),
    quote(forward(args.rsp = c(list(offset = list(positive = 2 * z))))),
    quote(viaPart(2 * z)),
    quote(bartCause::bartc(
      amount,
      z,
      x1 + x2,
      data = hurdleData,
      args.rsp = list(offset = c(list(positive = 2 * z)))
    ))
  )) {
    expect_error(
      hurdleFit(expr),
      paste0(
        "the positive part's 'offset' in 'args.rsp' uses the treatment, so its value is needed at both treatments; ",
        "write args.rsp = list(offset = list( )) in the call to 'bartc' itself"
      ),
      fixed = TRUE
    )
  }
  heldParts <- list(positive = 2 * z)
  expect_s3_class(
    withHeldWarning(
      hurdleFit(quote(forward(args.rsp = list(offset = heldParts)))),
      "the positive part's 'offset' in 'args.rsp' is",
      "args.rsp = list(offset = list(positive = 2 * z))"
    ),
    "bartcFit"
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

test_that("bcf stops where an offset written with the treatment arrives as values", {
  full <- offData
  full$y <- 100 * full$z + rnorm(offN, 0, 0.1)
  y <- full$y
  z <- full$z
  x <- as.matrix(full[c("x1", "x2")])
  small <- offSmall
  small$n.trees <- NULL
  own <- function(given, ...) {
    bartCause::bcf(y ~ x1 + x2, full, treatment = z, offset = given, ...)
  }
  onVectors <- function(given, ...) {
    bartCause::bcf(x, y, treatment = z, offset = given, ...)
  }
  asBoth <- function(trt, given, ...) {
    bartCause::bcf(y ~ x1 + x2, full, treatment = trt, offset = given, ...)
  }
  scaled <- function(trt, by, ...) {
    bartCause::bcf(y ~ x1 + x2, full, treatment = trt, offset = by * trt, ...)
  }
  forward <- function(...) own(...)
  fitWith <- function(expr) {
    eval(as.call(c(as.list(expr), small)), parent.frame())
  }
  for (expr in list(
    quote(own(100 * z)),
    quote(onVectors(100 * z)),
    quote(asBoth(z, 100 * z)),
    quote(asBoth(full$z, 100 * full$z)),
    quote(forward(100 * z)),
    quote(scaled(z, 100 * z))
  )) {
    expect_error(
      fitWith(expr),
      "'offset' uses the treatment, so its value is needed at both treatments; write both in the call to 'bcf' itself",
      fixed = TRUE
    )
  }
  ## a held vector and the z of full$z are plain vectors, the same at both
  ## treatments, and a function's own name for the treatment is read at each
  effect <- function(expr) mean(bartCause::extract(fitWith(expr), "icate"))
  held <- 100 * z
  for (expr in list(
    quote(own(held)),
    quote(own(100 * full$z)),
    quote(bartCause::bcf(y ~ x1 + x2, full, treatment = z, offset = held))
  )) {
    expect_lt(abs(withHeldWarning(effect(expr), "'offset' is")), 5)
  }
  expect_equal(effect(quote(scaled(z, 100))), 100, tolerance = 0.05)
})

test_that("the outcome's offset meets a treatment that a function was given", {
  full <- offData
  full$y <- 100 * full$z + rnorm(offN, 0, 0.1)
  z <- full$z
  fitWith <- function(expr) {
    eval(
      as.call(c(as.list(expr), method.trt = "none", offSmall)),
      parent.frame()
    )
  }
  effect <- function(expr) mean(extract(fitWith(expr), "icate"))
  ownTreatment <- function(trt, ...) {
    bartc(y, trt, x1 + x2, data = full, offset.rsp = 100 * trt, ...)
  }
  otherName <- function(trt, ...) {
    bartc(y, trt, x1 + x2, data = full, offset.rsp = 100 * z, ...)
  }
  own <- function(given, ...) {
    bartc(y, z, x1 + x2, data = full, offset.rsp = given, ...)
  }
  expect_equal(effect(quote(ownTreatment(z))), 100, tolerance = 0.05)
  expect_error(
    fitWith(quote(otherName(z))),
    "'offset.rsp' uses the treatment, so its value is needed at both treatments",
    fixed = TRUE
  )
  ## the z of full$z is not the treatment's name
  expect_lt(abs(withHeldWarning(effect(quote(own(100 * full$z))))), 5)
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
  for (given in list(quote(heldVector), quote(2 * full$z))) {
    withHeldWarning(fitted(offset.rsp = given, method.trt = "none"))
    withHeldWarning(fitted(
      offset.rsp = given,
      treatment = quote(zl),
      method.trt = "none"
    ))
  }
  withHeldWarning(fitted(offset.rsp = quote(part), subset = quote(x1 > 0)))
  expect_warning(fitted(offset.rsp = quote(part)), NA)
  ## one written with the treatment is read at both, and the propensity
  ## model's has no part in the effect
  expect_warning(fitted(offset.rsp = quote(2 * z)), NA)
  expect_warning(fitted(offset.rsp = quote(held * (z == z))), NA)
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
  ## bcf's stop is met by a call that writes both itself, and says the rest
  expect_error(
    eval(as.call(c(
      alist(bcf, y ~ x1 + x2, full, treatment = z == 1, offset = 2 * z),
      small
    ))),
    "write both in the call to 'bcf' itself, the treatment by its name, as in treatment = z, offset = 2 * z",
    fixed = TRUE
  )
})

## 'fits' for bartc and bcf: the outcome is 100 times the treatment and 'off',
## and each function of the same name gives both fits the same offset
treatedData <- offData
treatedData$off <- 5 * treatedData$off
treatedData$y <- 100 * treatedData$z + treatedData$off + rnorm(offN, 0, 0.1)
treatedFits <- list(
  bartc = list(
    ofData = function(dat, ...) {
      bartc(y, z, x1 + x2, data = dat, offset.rsp = dat$off, ...)
    },
    ofModel = function(dat, m, ...) {
      bartc(
        y,
        z,
        x1 + x2,
        data = dat,
        offset.rsp = predict(m, dat) + dat$off,
        ...
      )
    },
    given = function(o, ...) {
      bartc(y, z, x1 + x2, data = treatedData, offset.rsp = o, ...)
    },
    onVectors = function(z, t, ...) bartc(y, t, x, offset.rsp = z, ...),
    chosenZ = function(a, z, t, ...) {
      bartc(y, t, x, offset.rsp = if (length(a) > 1L) a else z, ...)
    },
    asBoth = function(trt, o, ...) {
      bartc(y, trt, x1 + x2, data = treatedData, offset.rsp = o, ...)
    },
    scaled = function(trt, by, ...) {
      bartc(y, trt, x1 + x2, data = treatedData, offset.rsp = by * trt, ...)
    },
    chosen = function(flag, a, b, ...) {
      bartc(
        y,
        z,
        x1 + x2,
        data = treatedData,
        offset.rsp = if (flag) a else b,
        ...
      )
    }
  ),
  bcf = list(
    ofData = function(dat, ...) {
      bcf(y ~ x1 + x2, dat, treatment = z, offset = dat$off, ...)
    },
    ofModel = function(dat, m, ...) {
      bcf(
        y ~ x1 + x2,
        dat,
        treatment = z,
        offset = predict(m, dat) + dat$off,
        ...
      )
    },
    given = function(o, ...) {
      bcf(y ~ x1 + x2, treatedData, treatment = z, offset = o, ...)
    },
    onVectors = function(z, t, ...) bcf(x, y, treatment = t, offset = z, ...),
    asBoth = function(trt, o, ...) {
      bcf(y ~ x1 + x2, treatedData, treatment = trt, offset = o, ...)
    },
    scaled = function(trt, by, ...) {
      bcf(y ~ x1 + x2, treatedData, treatment = trt, offset = by * trt, ...)
    },
    chosen = function(flag, a, b, ...) {
      bcf(
        y ~ x1 + x2,
        treatedData,
        treatment = z,
        offset = if (flag) a else b,
        ...
      )
    }
  )
)
## a frame with the variables of 'treatedData', where the functions of 'which'
## are defined and take their settings from fitTreated
treatedFrame <- function(which) {
  env <- list2env(as.list(treatedData), parent = environment(treatedFrame))
  env$x <- as.matrix(treatedData[c("x1", "x2")])
  env$trt <- env$z
  env$full <- treatedData
  for (name in names(treatedFits[[which]])) {
    fn <- treatedFits[[which]][[name]]
    environment(fn) <- env
    env[[name]] <- fn
  }
  env
}
fitTreated <- function(expr, which, env = treatedFrame(which)) {
  small <- c(offSmall, method.trt = "none")
  if (which == "bcf") {
    small <- offSmall[names(offSmall) != "n.trees"]
  }
  eval(as.call(c(as.list(expr), small)), env)
}

test_that("an offset taken from a data frame or a model made with the treatment is fit", {
  define <- quote({
    twoDeep <- function(dat, ...) given(dat$off, ...)
    applied <- function(dats, ...) lapply(dats, ofData, ...)[[1L]]
    called <- function(...) {
      do.call(ofData, list(quote(data.frame(y, z, x1, x2, off)), ...))
    }
    otherZ <- function(...) {
      z <- off
      given(1 * z, ...)
    }
    inList <- function(dat, ...) {
      bartc(y, z, x1 + x2, data = dat, args.rsp = list(offset = dat$off), ...)
    }
    ofFormula <- function(dat, ...) {
      given(fitted(lm(off ~ copy, transform(dat, copy = off))), ...)
    }
    formulaDeep <- function(d, ...) ofFormula(d, ...)
    mapped <- function(values, v, ...) {
      given(sapply(values, function(v) v), ...)
    }
    named <- function(z, ...) given(identity(z), ...)
    fittedDeep <- function(m, ...) given(fitted(m), ...)
    first <- function(a, b) a
    notNeeded <- function(a, b, ...) given(first(a, b), ...)
    bothOf <- function(trt, d, ...) asBoth(trt, d$off, ...)
    rows <- seq_along(z)
  })
  calls <- alist(
    ofData(full),
    ofData(data.frame(y, z, x1, x2, off)),
    ofData(subset(full, z < 2)),
    ofData(transform(full, z = as.integer(z))),
    ofData(full[full$z < 2, ]),
    twoDeep(data.frame(y, z, x1, x2, off)),
    applied(list(data.frame(y, z, x1, x2, off))),
    called(),
    ofModel(full, lm(0 * off ~ x1 + x2, full, subset = z == 0)),
    ## another variable of the treatment's name
    otherZ(),
    onVectors(off, z),
    onVectors(off, trt),
    ## the variables a function in the offset names its arguments by
    given(sapply(off, function(z) z)),
    given(off + (function(a, z = 0) z)(1)),
    mapped(off, 100 * z),
    ofFormula(data.frame(y, z, x1, x2, off)),
    ofFormula(as.data.frame(cbind(y, z, x1, x2, off))),
    ofFormula(transform(full, z = as.integer(z))),
    ofFormula(subset(full, z < 2)),
    ofFormula(full[full$z == z, ]),
    formulaDeep(subset(data.frame(z, off), z < 2)),
    ## a part of a data frame that is one, however it is written
    ofFormula(data.frame(z, off)[rows, ]),
    ofFormula(data.frame(z, off)[rows, , drop = FALSE]),
    ofFormula(data.frame(z, off)[rows, c("z", "off")]),
    ofFormula(full[full$z == z, , drop = FALSE]),
    ofFormula(subset(full, z < 2)[rows, ]),
    ofFormula(transform(full, z = 1 * z)[rows, ]),
    ofFormula(within(data.frame(off, z), w <- z)[rows, ]),
    ofFormula(as.data.frame(cbind(off, z))[rows, ]),
    ofFormula(cbind(data.frame(off), z = z)),
    formulaDeep(merge(data.frame(rows, off), data.frame(rows, z), sort = TRUE)),
    fittedDeep(lm(off ~ copy, data.frame(off, copy = off, z))),
    ## what the offset did not read, as its evaluation stops
    notNeeded(off, data.frame(off, z, w = stop("not needed"))),
    notNeeded(off, transform(full, w = no.such.variable * z)),
    notNeeded(off, subset(full, z < 2, no.such.column)),
    notNeeded(off, stop("not needed") + 100 * z),
    ## a function's own z, given values that are not the treatment's
    named(off + 0)
  )
  for (which in names(treatedFits)) {
    env <- treatedFrame(which)
    eval(define, env)
    if (which == "bartc") {
      calls <- c(calls, quote(inList(data.frame(y, z, x1, x2, off))))
    } else {
      calls <- calls[-length(calls)]
    }
    for (expr in calls) {
      expect_equal(
        mean(extract(fitTreated(expr, which, env), "icate")),
        100,
        tolerance = 0.05,
        info = paste(which, deparse(expr)[1L])
      )
    }
  }
  ## without a warning
  for (which in names(treatedFits)) {
    env <- treatedFrame(which)
    eval(define, env)
    ## bcf takes no treatment that is a factor
    coded <- if (which == "bartc") {
      alist(
        bothOf(zf, data.frame(off, zf)),
        bothOf(zf, data.frame(off, w = zf))
      )
    }
    for (expr in c(
      coded,
      alist(
        ofFormula(data.frame(y, z, x1, x2, off)),
        ofFormula(data.frame(z, off)[rows, , drop = FALSE]),
        ofFormula(subset(full, z < 2)),
        ## a column with the treatment coded otherwise, or with other rows of it
        ofFormula(data.frame(off, z = factor(z))),
        ofFormula(data.frame(off, w = factor(z, labels = c("no", "yes")))),
        ofFormula(data.frame(off, w = as.character(z))),
        ofFormula(data.frame(off, z)[order(off, z), ]),
        fittedDeep(lm(off ~ copy, data.frame(off, copy = off, z))),
        notNeeded(off, data.frame(off, z, w = stop("not needed"))),
        bothOf(full$z, data.frame(off, w = full$z)),
        bothOf(z == 1, data.frame(off, z)),
        bothOf(1 - z, data.frame(off, w = 1 - z)),
        named(off + 0)
      )
    )) {
      expect_warning(
        fitTreated(expr, which, env),
        NA,
        info = paste(which, deparse(expr)[1L])
      )
    }
  }
})

test_that("a data frame made in a call to a function is the same at both treatments", {
  define <- quote({
    column <- function(d, ...) given(d$a, ...)
    within1 <- function(d, ...) given(with(d, a), ...)
    summed <- function(d, ...) given(rowSums(d), ...)
    asMatrix <- function(d, ...) given(as.matrix(d)[, 1L], ...)
    fittedOf <- function(m, ...) given(fitted(m), ...)
    predicted <- function(m, ...) given(predict(m, full), ...)
    evaluated <- function(f, ...) given(eval(f[[2L]], full), ...)
    ofTrees <- function(m, ...) given(colMeans(m$yhat.train), ...)
    framed <- function(f, ...) given(model.frame(f, full)[[1L]], ...)
    unlisted <- function(d, ...) given(unlist(d, use.names = FALSE), ...)
    deep <- function(d, ...) unlisted(identity(d), ...)
  })
  ## the effect of 'expr', which warns that the offset is held
  effect <- function(expr, which) {
    env <- treatedFrame(which)
    eval(define, env)
    fit <- withHeldWarning(
      fitTreated(expr, which, env),
      if (which == "bcf") "'offset' is" else "'offset.rsp' is",
      made = TRUE
    )
    mean(extract(fit, "icate"))
  }
  for (which in names(treatedFits)) {
    for (expr in alist(
      column(data.frame(a = 100 * z + off)),
      column(cbind(data.frame(off), a = 100 * z + off)),
      column(structure(list(a = 100 * z + off), class = "ofMine")),
      unlisted(data.frame(a = 100 * z + off)),
      unlisted(data.frame(a = 100 * z + off)[seq_along(z), , drop = FALSE]),
      deep(data.frame(a = 100 * z + off)[seq_along(z), , drop = FALSE]),
      within1(identity(data.frame(a = 100 * z + off))),
      summed(identity(data.frame(a = 100 * z + off))),
      asMatrix(identity(data.frame(a = 100 * z + off))),
      fittedOf(lm(I(100 * z + off) ~ z + off)),
      fittedOf(lm(y ~ ., data.frame(y, z, off))),
      fittedOf(glm(y ~ z + off)),
      predicted(lm(y ~ z + off)),
      evaluated(~ 100 * z + off),
      framed(I(100 * z + off) ~ 1),
      ## the treatment under another name in the model's data
      fittedOf(lm(y ~ w + off, data.frame(y, off, w = z))),
      fittedOf(lm(y ~ w + off, transform(full, w = z))),
      fittedOf(glm(y ~ w + off, data = transform(full, w = factor(z)))),
      ofTrees(dbarts::bart(
        y ~ .,
        data.frame(y, z, off),
        n.trees = 20L,
        n.samples = 5L,
        n.burn = 50L,
        n.chains = 1L,
        n.threads = 1L,
        seed = 1L,
        verbose = FALSE
      )),
      ## a column that can be an offset of the treatment, and one of its name
      column(data.frame(a = 100 * z + off, w = 2 * z)),
      unlisted(data.frame(z = 100 * z + off))
    )) {
      expect_lt(abs(effect(expr, which)), 5)
    }
    ## a model or a data frame that the treatment did not change gives the
    ## warning too, and a fit that is right
    for (expr in alist(
      fittedOf(lm(off ~ copy + z, transform(full, copy = off))),
      unlisted(data.frame(a = off)[z < 2, , drop = FALSE]),
      column(within(data.frame(a = off, z), rm(z)))
    )) {
      expect_equal(effect(expr, which), 100, tolerance = 0.05)
    }
  }

  ## in an args list, and where another part is read at both treatments
  z <- treatedData$z
  off <- treatedData$off
  held <- function(m, ...) {
    bartc(
      y,
      z,
      x1 + x2,
      data = treatedData,
      args.rsp = list(offset = fitted(m)),
      ...
    )
  }
  both <- function(m, ...) {
    bartc(
      y,
      z,
      x1 + x2,
      data = treatedData,
      offset.rsp = 50 * z + fitted(m),
      ...
    )
  }
  expr <- c(alist(lm(50 * z + off ~ z + off), method.trt = "none"), offSmall)
  withHeldWarning(
    eval(as.call(c(quote(held), expr))),
    "'offset' in 'args.rsp' is",
    made = TRUE
  )
  withHeldWarning(eval(as.call(c(quote(both), expr))), made = TRUE)
  ofPart <- function(m, ...) {
    bartc(
      amount,
      z,
      x1 + x2,
      data = hurdleData,
      family = "hurdle.lognormal",
      args.rsp = list(offset = list(zero = 0.1, positive = fitted(m))),
      ...
    )
  }
  expr[[1L]] <- quote(lm(x1 ~ z + x2, hurdleData))
  withHeldWarning(
    eval(as.call(c(quote(ofPart), expr))),
    "the positive part's 'offset' in 'args.rsp' is",
    "args.rsp = list(offset = list(positive = 2 * z))",
    made = TRUE
  )
})

test_that("an argument that an offset does not need is looked at once and leaves the fit as it was", {
  first <- function(a, b) a
  outer <- function(a, b, ...) inner(a, first(b, z), ...)
  ownZ <- function(a, z, ...) given(first(a, z), ...)
  inner <- function(a, b, ...) given(first(a, b), ...)
  given <- function(o, ...) {
    bartc(
      y,
      z,
      x1 + x2,
      data = treatedData,
      offset.rsp = o,
      method.trt = "none",
      ...
    )
  }
  small <- offSmall[names(offSmall) != "seed"]
  off <- treatedData$off
  z <- treatedData$z
  looks <- 0L
  look <- function(value) {
    looks <<- looks + 1L
    value
  }
  drawsOf <- function(expr) {
    looks <<- 0L
    set.seed(5)
    fit <- eval(as.call(c(as.list(expr), small)))
    list(extract(fit, "icate"), runif(1L))
  }
  plain <- drawsOf(quote(inner(off, 1)))
  for (expr in alist(
    inner(off, look(data.frame(z, w = rnorm(offN)))),
    inner(off, look(stop("not needed") + z)),
    ownZ(off, look(rnorm(offN))),
    outer(off, look(data.frame(z, w = rnorm(offN)))),
    outer(
      off,
      look({
        rnorm(1L)
        stop("not needed")
        z
      })
    )
  )) {
    expect_identical(drawsOf(expr), plain, info = deparse(expr)[1L])
    expect_identical(looks, 1L, info = deparse(expr)[1L])
  }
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

test_that("an offset of the treatment's values under its name stops through any function", {
  define <- quote({
    twoDeep <- function(o, ...) given(o, ...)
    ofColumn <- function(o, ...) given(identity(o), ...)
    columnDeep <- function(o, ...) ofColumn(identity(o), ...)
    j <- 1
    threeDeep <- function(...) twoDeep(...)
    bothDeep <- function(tt, o, ...) asBoth(tt, o, ...)
    applied <- function(values, ...) lapply(values, given, ...)[[1L]]
    times <- function(a, ...) given(a * z, ...)
    called <- function(...) do.call(given, list(quote(100 * z), ...))
    localName <- function(...) {
      zz <- z
      asBoth(zz, 100 * zz, ...)
    }
    named <- function(z, ...) given(identity(z), ...)
    ownZ <- function(z, ...) given(100 * z + off, ...)
    notNeeded <- function(a, b, ...) given(first(a, b), ...)
    first <- function(a, b) a
  })
  calls <- alist(
    given(100 * z),
    given(I(100 * z)),
    given(ifelse(z == 1, 100, 0)),
    given(100 * (z == 1) + off),
    twoDeep(100 * z),
    threeDeep(100 * z),
    asBoth(z, 100 * z),
    asBoth(trt, 100 * trt),
    asBoth(full$z, 100 * full$z),
    bothDeep(z, 100 * z),
    applied(list(100 * z)),
    times(100),
    called(),
    localName(),
    chosen(TRUE, 100 * z, off),
    chosen(FALSE, off, 100 * z),
    given(subset(100 * z, x1 < Inf)),
    ## a column taken out of a data frame is what the frame has there
    given(data.frame(a = 100 * z + off)[, 1]),
    given(within(data.frame(z), a <- 100 * z)[, "a"]),
    ofColumn(data.frame(a = 100 * z + off)[, 1]),
    columnDeep(data.frame(a = 100 * z + off)[, 1]),
    columnDeep(data.frame(a = 100 * z + off)[, j]),
    columnDeep(data.frame(a = 100 * z + off, b = off)[, -2]),
    columnDeep(data.frame(a = 100 * z + off)[, 1, drop = TRUE]),
    ## and so are the rows of a data frame of one column, a vector
    columnDeep(data.frame(a = 100 * z + off)[seq_along(z), ]),
    columnDeep(subset(data.frame(a = 100 * z), z < 2)[seq_along(z), ]),
    columnDeep(as.data.frame(100 * z + off)[seq_along(z), ]),
    named(100 * z),
    notNeeded(off, 100 * z),
    ## a function's own z that has the treatment coded otherwise
    named(full$z - 0.5),
    named(2 * full$z),
    named(-full$z),
    ownZ(full$z - 0.5),
    ownZ(2 * full$z),
    ownZ(-full$z),
    ownZ(factor(full$z, labels = c("no", "yes")) == "yes"),
    given((100 * z)[seq_along(z)]),
    given(sapply(seq_along(off), function(i) 100 * z[i])),
    given(sapply(off, function(o, by = z) 100 * by[1L]) * z),
    scaled(z, 100 * z)
  )
  for (which in names(treatedFits)) {
    env <- treatedFrame(which)
    eval(define, env)
    for (expr in calls) {
      expect_error(
        fitTreated(expr, which, env),
        "uses the treatment, so its value is needed at both treatments",
        fixed = TRUE,
        info = paste(which, deparse(expr)[1L])
      )
    }
  }
})

test_that("an offset is compared with a treatment given through '...'", {
  ## the treatment is a column alone here, or a variable alone
  full <- treatedData
  names(full)[names(full) == "z"] <- "zc"
  onDots <- function(...) bartc(...)
  onValues <- function(o, ...) bartc(..., offset.rsp = o)
  z <- treatedData$z
  x <- as.matrix(treatedData[c("x1", "x2")])
  y <- treatedData$y
  effect <- function(expr) {
    expr <- as.call(c(as.list(expr), offSmall, method.trt = "none"))
    mean(extract(eval(expr, parent.frame()), "icate"))
  }
  for (expr in expression(
    onDots(y, zc, x1 + x2, data = full, offset.rsp = off),
    onDots(y, zc, x1 + x2, data = full, offset.rsp = full$off),
    onValues(full$off, y, zc, x1 + x2, data = full),
    onValues(full$off, y, z, x)
  )) {
    expect_equal(effect(expr), 100, tolerance = 0.05, info = deparse(expr))
  }
  for (expr in expression(
    onValues(100 * z, y, z, x),
    onValues(100 * z, y, z, x1 + x2, data = treatedData)
  )) {
    expect_error(effect(expr), "uses the treatment", fixed = TRUE)
  }
})

test_that("looking for the treatment in an offset evaluates no argument that the fit does not", {
  define <- quote({
    made <- character()
    make <- function(name, value) {
      made <<- c(made, name)
      warning("made ", name)
      runif(1L)
      value
    }
    unread <- function(a, b, ...) chosen(TRUE, a, b, ...)
    first <- function(a, b) a
    notNeeded <- function(a, b, ...) given(first(a, b), ...)
    columnDeep <- function(dat, ...) given(first(dat$off), ...)
  })
  for (which in names(treatedFits)) {
    env <- treatedFrame(which)
    eval(define, env)
    ## the arguments the fit reads, each once, and the warnings they give
    for (case in list(
      list(quote(given(make("o", off))), "o"),
      list(quote(given(make("o", 0 * z + off))), "o"),
      list(quote(ofData(make("dat", data.frame(y, z, x1, x2, off)))), "dat"),
      list(quote(asBoth(make("trt", z), off)), "trt"),
      ## what a function in the offset does not need is left alone
      list(quote(notNeeded(make("a", off), make("b", x1))), "a"),
      ## unless it names the treatment: whether it is a data frame is looked at
      list(
        quote(notNeeded(make("a", off), make("b", data.frame(off, z)))),
        c("a", "b")
      ),
      list(
        quote(columnDeep(make("dat", data.frame(z, off)[seq_along(z), ]))),
        "dat"
      ),
      list(quote(onVectors(make("o", off), make("t", trt))), c("t", "o"))
    )) {
      info <- paste(which, deparse(case[[1L]])[1L])
      env$made <- character()
      warned <- character()
      result <- withCallingHandlers(
        tryCatch(fitTreated(case[[1L]], which, env), error = conditionMessage),
        warning = function(w) {
          warned <<- c(warned, conditionMessage(w))
          invokeRestart("muffleWarning")
        }
      )
      expect_true(setequal(env$made, case[[2L]]), info = info)
      expect_identical(anyDuplicated(env$made), 0L, info = info)
      expect_identical(
        grep("^made", warned, value = TRUE),
        paste("made", env$made),
        info = info
      )
    }
  }
  ## bcf evaluates the offset itself once: it can read a connection
  evaluations <- 0L
  scaled <- function(by) {
    bcf(
      y ~ x1 + x2,
      treatedData,
      treatment = z,
      offset = {
        evaluations <<- evaluations + 1L
        by * off
      },
      n.samples = 5L,
      n.burn = 5L,
      n.chains = 1L,
      n.threads = 1L,
      verbose = FALSE
    )
  }
  scaled(1)
  expect_identical(evaluations, 1L)
  ## an argument that bartc's offset leaves unread is not evaluated to look for
  ## the treatment, and is no part of the offset
  env <- treatedFrame("bartc")
  eval(define, env)
  expect_error(
    fitTreated(quote(unread(100 * z, make("b", off))), "bartc", env),
    "uses the treatment",
    fixed = TRUE
  )
  expect_identical(env$made, character())
  for (expr in alist(
    unread(off, 100 * z),
    chosen(TRUE, off, 100 * z),
    chosen(FALSE, 100 * z, off),
    chosenZ(off, 100 * trt, z)
  )) {
    expect_equal(
      mean(extract(fitTreated(expr, "bartc", env), "icate")),
      100,
      tolerance = 0.05,
      info = deparse(expr)
    )
  }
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

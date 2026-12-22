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
      expect_equal(own[same], given[same])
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
        fits[[i]][surfaces],
        fits[[1L]][surfaces],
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
  expect_identical(null[surfaces], none[surfaces])
  shifted <- offFit(offset.rsp = 2)
  every <- offFit(offset.rsp = quote(rep(2, offN)))
  expect_identical(shifted[surfaces], every[surfaces])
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
  expect_equal(within[surfaces], direct[surfaces])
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
  expect_equal(within[surfaces], direct[surfaces])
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
      expect_equal(one[surfaces], every[surfaces])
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
    expect_equal(short[surfaces], full[surfaces])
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

  inBCF <- "written, as the offset is, in the call to bcf itself"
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
  for (name in c("offset", "off", "o", "offset.", "offset.r", "offset.tr")) {
    message <- paste0(
      "'",
      name,
      "' is not an argument of 'bartc': give the outcome's offset as 'offset.rsp', ",
      "or the treatment model's as 'offset.trt'"
    )
    for (value in list(quote(off), quote(list(zero = off)), NULL)) {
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
      offFit(
        offset.rsp = quote(off),
        args.rsp = listed,
        offset.trt = quote(off / 4),
        args.trt = listed
      )[same],
      both[same]
    )
    expect_equal(
      offCall(list(
        offset.rsp = none,
        args.rsp = quote(list(offset = off)),
        offset.trt = none,
        args.trt = quote(list(offset = off / 4))
      ))[same],
      both[same]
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
    expect_equal(byArgument(abs(offData$off) + 1)[same], direct[[name]][same])
    expect_error(byArgument(), "argument \"value\" is missing")
    expect_equal(byArgument(NULL)[same], offFit()[same])
    byDots <- function(...) {
      bartCause::bartc(y, z, x1 + x2, data = offData, ...)
    }
    scale <- 1
    dots <- as.call(c(
      list(quote(byDots)),
      structure(list(quote(abs(off) + scale)), names = name),
      offSmall
    ))
    expect_equal(eval(dots)[same], direct[[name]][same])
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
  expect_identical(fit[surfaces], none[surfaces])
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
      eval(as.call(c(as.list(expr), n.trees = "none")), parent.frame()),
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
    quote(ownTwice(x1 + offset(off)))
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
  ## calls it, and looking leaves the random numbers as they were
  offset <- x1
  named <- offData
  named$offset <- off
  for (expr in list(
    quote(offFit(confounders = quote(x1 + offset), data = quote(named))),
    quote(offFit(confounders = quote(x1 + I(offset * 2)), data = quote(named)))
  )) {
    expect_s3_class(eval(expr), "bartcFit")
  }
  set.seed(3L)
  bartCause:::refuseOffsetTerm(
    quote(bartc(y, z, matrix(rnorm(120L), 60L))),
    environment(),
    environment()
  )
  after <- runif(1L)
  set.seed(3L)
  expect_identical(after, runif(1L))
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
  expect_identical(given(quote(list(positive = off / 4)))[same], one[same])
  expect_identical(
    given(quote(list(zero = NULL, positive = off / 4)))[same],
    one[same]
  )
  expect_identical(given(quote(list()))[same], none[same])
  expect_equal(given(quote(list(zero = 0)))[same], none[same])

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
    expect_equal(given(offset)[same], both[same])
  }
  args <- list(offset = parts)
  expect_equal(offCall(hurdleArgs(args.rsp = quote(args)))[same], both[same])
  forward <- function(...) {
    bartCause::bartc(amount, z, x1 + x2, data = hurdleData, ...)
  }
  forwarded <- eval(as.call(c(
    list(quote(forward), args.rsp = quote(list(offset = parts))),
    family = "hurdle.lognormal",
    offSmall
  )))
  expect_equal(forwarded[same], both[same])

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

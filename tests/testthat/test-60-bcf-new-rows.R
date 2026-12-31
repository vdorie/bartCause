## predict for a Bayesian causal forest at new rows, from bcf() and from bartc()

forestData <- local({
  set.seed(60)
  n <- 70L
  data <- data.frame(
    x1 = runif(n, 0.5, 2),
    x2 = rnorm(n),
    g = factor(rep_len(c("a", "b", "c"), n)),
    w = runif(n, 0.5, 1.5)
  )
  data$score <- pnorm(data$x2 / 2)
  data$z <- rep_len(c(0, 1, 1, 0, 1), n)
  data$zf <- factor(c("no", "yes")[1 + data$z])
  data$y <- data$x1 + data$z * (1 + data$x2) + rnorm(n, sd = 0.3)
  data$b <- as.integer(data$y > median(data$y))
  data$x2[4L] <- NA
  data
})
forestNew <- local({
  set.seed(61)
  data <- data.frame(
    x1 = runif(6L, 0.5, 2),
    x2 = c(NA, rnorm(5L)),
    g = factor(c("c", "a", "b", "c", "c", "a")),
    w = runif(6L, 0.5, 1.5),
    score = runif(6L),
    z = c(1, 0, 0, 1, 1, 0)
  )
  data$zf <- factor(c("no", "yes")[1 + data$z])
  rownames(data) <- letters[1:6]
  data
})

## 'expr', a call to bcf or bartc, as a small fit that keeps its trees
forestFit <- function(expr, env = parent.frame(), n.chains = 2L) {
  small <- alist(
    n.trees = 12L,
    n.trees.treatment = 8L,
    n.samples = 6L,
    n.burn = 4L,
    n.threads = 1L,
    seed = 5L,
    verbose = FALSE,
    keepTrees = TRUE
  )
  small$n.chains <- n.chains
  if (expr[[1L]] != "bcf" && !identical(expr$method.rsp, "bcf")) {
    small$n.trees.treatment <- NULL
  }
  small <- small[names(small) %in% setdiff(names(small), names(expr))]
  expr[names(small)] <- small
  suppressMessages(eval(expr, env))
}

## The draws at 'rows', which have every column of the design, with each at the
## treatment 'z', from the saved trees of each forest and the amplitudes:
## draws x rows, one chain after another, before any link
byHand <- function(fit, rows, z, offset = 0) {
  rows[[fit$name.trt]] <- z
  n <- nrow(rows)
  forests <- fit$fit$predictForests(rows)
  n.draws <- length(forests) / (2L * n)
  dim(forests) <- c(n, 2L, n.draws)
  glue <- extract(fit, "glue", combineChains = TRUE)
  t(vapply(
    seq_len(n.draws),
    function(i) {
      b <- unname(glue[i, c("b.0", "b.1")])[1 + z]
      fit$response.shift +
        fit$response.scale *
          (glue[i, "a"] * forests[, 1L, i] + b * forests[, 2L, i]) +
        offset
    },
    numeric(n)
  ))
}

forestCalls <- list(
  plain = quote(bcf(y ~ x1 + x2 + g, forestData, treatment = z)),
  all = quote(bcf(
    y ~ log(x1) + poly(w, 2) + x2,
    forestData,
    treatment = z,
    p.score = score,
    offset = w / 2,
    weights = w,
    moderators = c("log(x1)", "x2")
  )),
  binary = quote(bcf(
    b ~ log(x1) + poly(w, 2) + x2,
    forestData,
    treatment = z,
    p.score = score,
    offset = w / 2,
    moderators = "x2"
  )),
  logistic = quote(bcf(
    b ~ x1 + g,
    forestData,
    treatment = z,
    family = "logistic"
  )),
  treated = quote(bcf(
    y ~ x1 + I(z * x2),
    forestData,
    treatment = z,
    offset = z * w
  ))
)
forestTypes <- eval(formals(bartCause:::predict.bartBCF)$type)

test_that("predict of a bcf fit at its own rows is what extract gives", {
  for (name in names(forestCalls)) {
    for (n.chains in 1:2) {
      fit <- forestFit(forestCalls[[name]], n.chains = n.chains)
      for (type in forestTypes) {
        for (combine in c(TRUE, FALSE)) {
          expect_equal(
            unname(predict(fit, forestData, type, combineChains = combine)),
            extract(fit, type, combineChains = combine),
            tolerance = 1e-10,
            info = paste(name, n.chains, type, combine)
          )
        }
      }
    }
  }
  ## the chains are laid out as the fit's own
  split <- forestFit(quote(bcf(
    y ~ x1,
    forestData,
    treatment = z,
    combineChains = FALSE
  )))
  expect_equal(dim(predict(split, forestNew)), c(2L, 6L, 6L))
})

test_that("predict of a bcf fit at new rows is worked out from its saved trees by hand", {
  n <- nrow(forestNew)
  z <- forestNew$z
  for (name in setdiff(names(forestCalls), "treated")) {
    fit <- forestFit(forestCalls[[name]])
    offset <- if (is.null(fit$call$offset)) 0 else forestNew$w / 2
    link <- switch(
      fit$family,
      gaussian = identity,
      probit = pnorm,
      logistic = plogis
    )
    at <- function(z) byHand(fit, forestNew, z, offset)
    expected <- list(
      mu.obs = link(at(z)),
      mu.cf = link(at(1 - z)),
      mu.1 = link(at(rep(1, n))),
      mu.0 = link(at(rep(0, n))),
      icate = link(at(rep(1, n))) - link(at(rep(0, n)))
    )
    for (type in names(expected)) {
      predicted <- predict(fit, forestNew, type)
      expect_equal(
        unname(predicted),
        expected[[type]],
        tolerance = 1e-10,
        info = paste(name, type)
      )
      expect_identical(colnames(predicted), rownames(forestNew))
    }
    forests <- fit$fit$predictForests(forestNew)
    for (i in 1:2) {
      expect_equal(
        unname(predict(
          fit,
          forestNew,
          c("mu", "tau")[i],
          combineChains = FALSE
        )),
        aperm(forests[, i, , ], 3:1),
        tolerance = 1e-10,
        info = name
      )
    }
  }
})

test_that("a term and an offset that read the treatment are worked out at each treatment on new rows", {
  fit <- forestFit(forestCalls$treated)
  at <- function(z) {
    rows <- forestNew
    rows[["I(z * x2)"]] <- z * rows$x2
    byHand(fit, rows, z, z * rows$w)
  }
  one <- rep(1, 6L)
  lacks <- forestNew[names(forestNew) != "z"]
  expect_equal(
    unname(predict(fit, lacks, "icate")),
    at(one) - at(0 * one),
    tolerance = 1e-10
  )
  expect_equal(
    unname(predict(fit, lacks, treatment = forestNew$z)),
    at(forestNew$z),
    tolerance = 1e-10
  )
  ## each forest's fits are then those at a treatment
  expect_error(predict(fit, lacks, "mu"), "needs the treatment")
  expect_equal(
    predict(fit, lacks, "tau", treatment = forestNew$z),
    predict(fit, forestNew, "tau")
  )
})

test_that("predict of a bcf fit takes the treatment, the scores and the offset as arguments", {
  fit <- forestFit(quote(bcf(
    y ~ x1 + g,
    forestData,
    treatment = z,
    p.score = forestData$score,
    offset = forestData$w
  )))
  bare <- forestNew[c("x1", "g")]
  given <- function(...) {
    predict(fit, bare, ..., p.score = forestNew$score, offset = forestNew$w)
  }
  rows <- cbind(bare, ps = forestNew$score)
  expect_identical(fit$name.p.score, "ps")
  expect_equal(
    unname(given(treatment = forestNew$z)),
    byHand(fit, rows, forestNew$z, forestNew$w),
    tolerance = 1e-10
  )
  expect_equal(given(treatment = 1), given(type = "mu.1"))
  expect_equal(
    predict(fit, rows, "mu.0", offset = forestNew$w),
    given(type = "mu.0")
  )
  expect_error(
    predict(fit, bare, "mu.1", offset = 0),
    "the fit has a propensity score, and predict needs those of the new rows"
  )
  expect_error(
    predict(fit, rows, "icate"),
    "the fit's 'offset' has no value for the rows of 'newdata'"
  )
  for (z in list(NULL, 2, c(NA, 1, 1, 1, 1, 1))) {
    expect_error(given(treatment = z), "needs the treatment of every new row")
  }
  expect_error(given(treatment = c(0, 1)), "one value for each row")
  expect_warning(given(type = "mu.1", treatment = 1), "'treatment'")
  expect_error(predict(fit, rows, "sigma"), "type must be in")

  ## a treatment written as an expression is worked out in newdata
  fit <- forestFit(quote(bcf(y ~ x1, forestData, treatment = zf == "yes")))
  expect_error(
    predict(fit, forestNew["x1"]),
    "add 'zf' to 'newdata', which the treatment is computed from"
  )
  expect_equal(
    predict(fit, forestNew[c("x1", "zf")]),
    predict(fit, forestNew["x1"], treatment = forestNew$z)
  )

  ## a matrix of confounders
  x <- as.matrix(forestData[c("x1", "w")])
  fit <- forestFit(quote(bcf(x, forestData$y, treatment = forestData$z)))
  expect_equal(
    unname(predict(fit, x, "icate")),
    extract(fit, "icate"),
    tolerance = 1e-10
  )
})

test_that("the effect of a causal forest needs the scores of new rows only where it depends on them", {
  asks <- "predict needs those of the new rows"
  rows <- forestData[names(forestData) != "score"]
  ## with a 0/1 response the effect is a difference of probabilities, which the
  ## prognostic forest and so the scores are part of
  binary <- forestFit(quote(bcf(
    b ~ x1 + score,
    forestData,
    treatment = z,
    p.score = score
  )))
  expect_error(predict(binary, rows, "icate"), asks)
  expect_equal(
    unname(predict(binary, rows, "icate", p.score = forestData$score)),
    extract(binary, "icate"),
    tolerance = 1e-10
  )
  expect_equal(
    unname(predict(binary, rows, "tau")),
    extract(binary, "tau"),
    tolerance = 1e-10
  )
  for (call in alist(
    bcf(y ~ x1 + g, forestData, treatment = z, p.score = score),
    bcf(y ~ x1, forestData, treatment = z, p.score = score, offset = z * w)
  )) {
    fit <- forestFit(call)
    for (type in c("icate", "tau")) {
      expect_equal(
        unname(predict(fit, rows, type)),
        extract(fit, type),
        tolerance = 1e-10
      )
    }
    for (type in c("mu.1", "mu")) {
      expect_error(predict(fit, rows, type), asks)
    }
  }
  ## a term made of the score or of the treatment makes the effect depend on it
  for (call in alist(
    bcf(y ~ x1 + I(score^2), forestData, treatment = z, p.score = score),
    bcf(y ~ x1 + I(z * x1), forestData, treatment = z, p.score = score)
  )) {
    fit <- forestFit(call)
    for (type in c("icate", "tau")) {
      expect_error(predict(fit, rows, type), asks)
    }
  }

  ## scores that bartc was given
  fitOf <- function(call) {
    call[c("data", "method.trt")] <- alist(forestData, forestData$score)
    forestFit(call)
  }
  fit <- fitOf(quote(bartc(y, z, x1, method.rsp = "bcf")))
  expect_equal(
    unname(predict(fit, rows, type = "icate")),
    extract(fit, "icate"),
    tolerance = 1e-10
  )
  ## the forest inside the fit, which does not know how its terms were made
  scored <- cbind(rows, forestData$score)
  names(scored)[ncol(scored)] <- fit$name.p.score
  expect_equal(
    unname(predict(fit$fit.rsp, scored, "icate")),
    extract(fit$fit.rsp, "icate"),
    tolerance = 1e-10
  )
  expect_error(predict(fit$fit.rsp, rows, "icate"), asks)
  none <- "no treatment model exists"
  expect_error(predict(fit, rows, type = "mu.1"), none)
  expect_error(predict(fit, rows, type = "ite"), none)
  for (call in alist(
    bartc(b, z, x1, method.rsp = "bcf"),
    bartc(y, z, x1 + I(z * w), method.rsp = "bcf"),
    bartc(y, z, x1, method.rsp = "bart")
  )) {
    expect_error(predict(fitOf(call), rows, type = "icate"), none)
  }
})

test_that("predict of a bcf fit treats missing values as predict of a bart fit does", {
  fit <- forestFit(forestCalls$plain)
  whole <- predict(fit, forestNew, "icate")
  expect_false(anyNA(whole))
  expect_equal(
    predict(fit, forestNew, "icate", na.action = na.omit),
    whole[, -1L]
  )
  padded <- predict(fit, forestNew, na.action = na.exclude)
  expect_true(all(is.na(padded[, 1L])))
  expect_equal(padded[, -1L], predict(fit, forestNew)[, -1L])
  expect_error(predict(fit, forestNew, na.action = na.fail), "'x2'")
  rows <- transform(forestNew, x1 = NA_real_)
  expect_error(predict(fit, rows), "'x1'")

  ## a column that the fit's own 'na.action' filled in
  fill <- function(x) {
    x$x2[is.na(x$x2)] <- 0
    x
  }
  fit <- forestFit(quote(bcf(
    y ~ x1 + I(z * x2),
    forestData,
    treatment = z,
    na.action = fill
  )))
  expect_equal(
    unname(predict(fit, fill(forestData), "icate")),
    extract(fit, "icate"),
    tolerance = 1e-10
  )
})

test_that("a causal forest needs its trees to predict, and keeps them when it is saved", {
  call <- quote(bcf(y ~ x1 + g, forestData, treatment = z, keepTrees = FALSE))
  fit <- forestFit(call)
  expect_null(fit$fit)
  message <- "fit with keepTrees = TRUE; pass keepTrees = TRUE to"
  expect_error(predict(fit, forestNew), paste(message, "bcf"))
  call$keepSampler <- TRUE
  sampler <- forestFit(call)
  expect_false(is.null(sampler$fit))
  expect_error(predict(sampler, forestNew), paste(message, "bcf"))
  bartcFit <- forestFit(quote(bartc(
    y,
    z,
    x1,
    data = forestData,
    method.rsp = "bcf",
    keepTrees = FALSE
  )))
  expect_error(predict(bartcFit, forestNew), paste(message, "bartc"))

  ## keeping them moves no draw
  call$keepSampler <- NULL
  call$keepTrees <- TRUE
  kept <- forestFit(call)
  expect_identical(extract(kept, "mu.cf"), extract(fit, "mu.cf"))
  file <- tempfile()
  on.exit(unlink(file))
  saveRDS(kept, file)
  expect_equal(predict(readRDS(file), forestNew), predict(kept, forestNew))
})

test_that("predict of a bartc fit by bcf is what extract gives at its own rows", {
  complete <- forestData[-4L, ]
  calls <- expression(
    bartc(y, z, x1 + x2 + g, data = forestData, offset.rsp = z * w),
    bartc(b, z, log(x1) + poly(w, 2) + x2, data = forestData),
    bartc(y, zf, x1 + g, data = forestData, method.trt = "none"),
    bartc(b, zf, x1 + I((zf == "yes") * w), data = forestData),
    bartc(y, z, x1 + x2, data = complete, method.trt = "glm"),
    bartc(
      y,
      z,
      x1 + x2,
      data = forestData,
      weights.rsp = w,
      group.by = g,
      use.ranef = FALSE,
      args.rsp = list(moderators = "x1")
    ),
    bartc(forestData$y, forestData$z, forestData[c("x1", "x2")])
  )
  for (call in as.list(calls)) {
    call$method.rsp <- "bcf"
    rows <- if (is.null(call$data)) forestData else eval(call$data)
    for (n.chains in 1:2) {
      fit <- forestFit(call, n.chains = n.chains)
      ## the forest inside the fit has the same effect
      expect_equal(
        extract(fit$fit.rsp, "icate"),
        extract(fit, "icate"),
        info = deparse1(call)
      )
      for (type in c("mu.0", "mu.1", "icate")) {
        for (combine in c(TRUE, FALSE)) {
          expect_equal(
            unname(predict(fit, rows, type = type, combineChains = combine)),
            extract(fit, type, combineChains = combine),
            tolerance = 1e-10,
            info = paste(deparse1(call), n.chains, type, combine)
          )
        }
      }
    }
    if (!is.null(call$data)) {
      expect_equal(
        unname(predict(fit, rows)),
        extract(fit, "mu.obs"),
        tolerance = 1e-10,
        info = deparse1(call)
      )
    }
  }
})

test_that("predict of a bartc fit by bcf at new rows is worked out by hand and laid out as by bart", {
  for (response in alist(y, b)) {
    call <- bquote(bartc(
      .(response),
      zf,
      log(x1) + poly(w, 2) + x2,
      data = forestData,
      offset.rsp = w / 2,
      args.rsp = list(moderators = "x2")
    ))
    fits <- lapply(c(bart = "bart", bcf = "bcf"), function(method) {
      call$method.rsp <- method
      if (method == "bart") {
        call$args.rsp <- NULL
      }
      forestFit(call)
    })
    fit <- fits$bcf
    rows <- forestNew
    rows[[fit$name.p.score]] <- colMeans(predict(fit, rows, type = "p.score"))
    ## the design of a bartc fit has each term as a column
    rows[["log(x1)"]] <- log(rows$x1)
    rows[["poly(w, 2)"]] <- predict(poly(forestData$w, 2), rows$w)
    link <- if (identical(response, quote(b))) pnorm else identity
    at <- function(z) link(byHand(fit$fit.rsp, rows, z, forestNew$w / 2))
    expected <- list(
      mu = at(forestNew$z),
      mu.0 = at(rep(0, 6L)),
      mu.1 = at(rep(1, 6L)),
      icate = at(rep(1, 6L)) - at(rep(0, 6L))
    )
    for (type in names(expected)) {
      expect_equal(
        unname(predict(fit, forestNew, type = type)),
        expected[[type]],
        tolerance = 1e-10,
        info = type
      )
    }
    ## the outcomes are the expected values with the noise of each draw
    set.seed(3)
    y.1 <- predict(fit, forestNew, type = "y.1", combineChains = FALSE)
    set.seed(3)
    mu.1 <- predict(fit, forestNew, type = "mu.1", combineChains = FALSE)
    drawn <- if (identical(response, quote(b))) {
      rbinom(length(mu.1), 1L, mu.1)
    } else {
      sigma <- extract(fit, "sigma", combineChains = FALSE)
      mu.1 + rnorm(length(mu.1)) * as.vector(sigma)
    }
    expect_equal(as.vector(y.1), as.vector(drawn))

    for (type in eval(formals(bartCause:::predict.bartcFit)$type)) {
      for (combine in c(TRUE, FALSE)) {
        shapes <- lapply(fits, function(fit) {
          x <- predict(fit, forestNew, type = type, combineChains = combine)
          list(dim(x), dimnames(x), typeof(x))
        })
        expect_identical(shapes$bcf, shapes$bart, info = type)
      }
    }
  }
})

test_that("a bartc fit by bcf asks for what a fit by bart asks for", {
  messageOf <- function(expr) tryCatch(expr, error = conditionMessage)
  bare <- forestNew[c("x1", "g")]
  held <- forestData$w
  for (call in expression(
    bartc(y, z, x1, data = forestData, method.trt = forestData$score),
    bartc(y, z, x1 + w, data = forestData, method.trt = "none"),
    bartc(y, z, x1, data = forestData, method.trt = "none"),
    bartc(y, z, x1, data = forestData, offset.rsp = held),
    bartc(y, z, x1, data = forestData, group.by = g, use.ranef = FALSE)
  )) {
    messages <- vapply(
      c("bart", "bcf"),
      function(method) {
        call$method.rsp <- method
        fit <- forestFit(call)
        rows <- if ("group.by" %in% names(call)) bare["x1"] else bare
        messageOf(predict(fit, rows, type = "mu"))
      },
      ""
    )
    expect_identical(messages[["bcf"]], messages[["bart"]])
  }
  ## what the other methods model has no individual effects
  fit <- forestFit(quote(bartc(
    y,
    z,
    x1,
    data = forestData,
    method.rsp = "p.weight"
  )))
  expect_error(predict(fit, bare, type = "icate"), "'bart' or 'bcf'")
})

test_that("a row missing the treatment that a type needs leaves by na.omit and na.exclude", {
  whole <- forestNew[names(forestNew) != "zf"]
  whole$x2[1L] <- 0
  lacks <- whole
  lacks$z[2L] <- NA
  for (name in names(forestCalls)) {
    for (n.chains in 1:2) {
      fit <- forestFit(forestCalls[[name]], n.chains = n.chains)
      ## a term or an offset made of the treatment makes each forest need it
      types <- c("mu.obs", "mu.cf", if (name == "treated") c("mu", "tau"))
      for (type in types) {
        for (combine in c(TRUE, FALSE)) {
          info <- paste(name, n.chains, type, combine)
          draws <- function(rows, ...) {
            predict(fit, rows, type, combineChains = combine, ...)
          }
          ## the rows of draws, which are their last dimension
          at <- function(x, rows) {
            if (length(dim(x)) == 2L) {
              x[, rows, drop = FALSE]
            } else {
              x[,, rows, drop = FALSE]
            }
          }
          kept <- at(draws(whole), -2L)
          expect_equal(draws(lacks, na.action = na.omit), kept, info = info)
          expect_equal(draws(lacks, na.action = "na.omit"), kept, info = info)
          expect_equal(
            draws(whole, treatment = lacks$z, na.action = na.omit),
            kept,
            info = info
          )
          placed <- draws(lacks, na.action = na.exclude)
          expect_equal(at(placed, -2L), kept, info = info)
          expect_true(all(is.na(at(placed, 2L))), info = info)
          expect_identical(
            length(draws(lacks[2L, ], na.action = na.omit)),
            0L,
            info = info
          )
          for (stops in list(
            quote(draws(lacks)),
            quote(draws(lacks, na.action = na.pass)),
            quote(draws(lacks, na.action = na.fail))
          )) {
            expect_error(eval(stops), "needs the treatment of every new row")
          }
        }
      }
    }
  }
})

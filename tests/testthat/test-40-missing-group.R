context("rows missing a group stan4bart fits")

set.seed(40)
mgN <- 80L
mgData <- data.frame(
  x1 = rnorm(mgN),
  x2 = rnorm(mgN),
  g = factor(rep_len(letters[1:5], mgN))
)
mgData$z <- rbinom(mgN, 1L, pnorm(0.5 * mgData$x1))
mgEffect <- c(-1.5, -0.5, 0, 0.5, 1.5)[as.integer(mgData$g)]
mgData$y <- mgData$x1 + mgData$z + mgEffect + rnorm(mgN, 0, 0.5)
mgData$yb <- rbinom(mgN, 1L, pnorm(0.5 * mgData$x1 + 0.8 * mgData$z + mgEffect))
mgMissing <- c(3L, 17L, 40L, 66L)
mgData$g[mgMissing] <- NA

mgFit <- function(response, ...) {
  eval(
    as.call(c(
      list(
        quote(bartc),
        as.name(response),
        quote(z),
        quote(x1 + x2),
        data = quote(mgData)
      ),
      list(...),
      list(
        n.samples = 20L,
        n.burn = 10L,
        n.trees = 10L,
        n.chains = 2L,
        n.threads = 1L,
        seed = 4L,
        verbose = FALSE
      )
    )),
    parent.frame()
  )
}

## The fit read with a new group's effects at 0, the population level: its
## kept draws replaced by those stan4bart gives without drawing a new group.
mgPopulationLevel <- function(fit) {
  newGroup <- fit$newGroup.rsp
  draws <- bartCause:::stan4bartTestDraws(
    fit$fit.rsp,
    fit$combineChains[["rsp"]]
  )
  newGroup$draws <- if (length(dim(draws)) > 2L) {
    draws[newGroup$rows, , , drop = FALSE]
  } else {
    draws[newGroup$rows, , drop = FALSE]
  }
  fit$newGroup.rsp <- newGroup
  fit
}

## The levels a fit gives the rows missing their group, by their row names.
mgOwnLevels <- paste0("new.g.", mgMissing)

mgRoutes <- list(
  group.by = list(group.by = quote(g)),
  parametric = list(parametric = quote((1 | g))),
  none = list(group.by = quote(g), method.trt = "none")
)

test_that("a row missing its group is fit at a group of its own, with estimates that every read agrees on", {
  skip_if_not_installed("stan4bart", "0.0-14")
  for (response in c("y", "yb")) {
    for (route in names(mgRoutes)) {
      info <- paste(response, route)
      fit <- do.call(mgFit, c(list(response), mgRoutes[[route]]), quote = TRUE)
      ## each row is in the training data, at a level no other row holds
      expect_equal(
        levels(fit$fit.rsp$reTrms$flist$g.group),
        c(letters[1:5], mgOwnLevels),
        info = info
      )
      expect_equal(
        as.character(fit$fit.rsp$reTrms$flist$g.group[mgMissing]),
        mgOwnLevels,
        info = info
      )
      expect_null(fit$newGroup.rsp, info = info)
      expect_equal(fit$groupColumns, c(g.group = "g"), info = info)
      ## the fit's own groups are the data's
      expect_identical(
        fit$group.by,
        if (route == "parametric") NULL else mgData$g,
        info = info
      )
      expect_equal(length(fitted(fit, "mu.obs")), mgN, info = info)
      expect_false(anyNA(extract(fit, "mu.obs")), info = info)
      expect_false(anyNA(extract(fit, "mu.cf")), info = info)
      expect_false(anyNA(summary(fit)$estimates), info = info)
      expect_identical(
        summary(fit)$estimates,
        summary(fit)$estimates,
        info = info
      )
      expect_identical(
        extract(fit, "icate"),
        extract(fit, "icate"),
        info = info
      )
      expect_identical(extract(fit, "pate"), extract(fit, "pate"), info = info)
      if (route != "none") {
        ## the treatment model fits the row at a group of its own too
        expect_equal(
          levels(fit$fit.trt$reTrms$flist$g.group),
          c(letters[1:5], mgOwnLevels),
          info = info
        )
        expect_null(fit$fit.trt$test, info = info)
        expect_equal(length(fit$p.score), mgN, info = info)
        expect_false(anyNA(fit$p.score), info = info)
        expect_identical(
          extract(fit, "p.score"),
          extract(fit, "p.score"),
          info = info
        )
      }
      ## a seeded fit is reproducible
      again <- do.call(
        mgFit,
        c(list(response), mgRoutes[[route]]),
        quote = TRUE
      )
      expect_identical(
        extract(fit, "icate"),
        extract(again, "icate"),
        info = info
      )
    }
  }
})

test_that("a row's response informs its own group's effect", {
  skip_if_not_installed("stan4bart", "0.0-14")
  ## the mean draw of each own group's intercept, from a fit of 'data'
  ownEffects <- function(response, data) {
    fit <- eval(call(
      "bartc",
      as.name(response),
      quote(z),
      quote(x1 + x2),
      data = quote(data),
      group.by = quote(g),
      method.trt = "none",
      n.samples = 100L,
      n.burn = 50L,
      n.trees = 10L,
      n.chains = 2L,
      n.threads = 1L,
      seed = 4L,
      verbose = FALSE
    ))
    ranef <- extract(fit$fit.rsp, "ranef")$g.group
    rowMeans(ranef[1L, mgOwnLevels, ])
  }
  ## a continuous response far above the rest lifts its row's group, far
  ## above the others
  high <- mgData
  high$y[mgMissing[1L]] <- high$y[mgMissing[1L]] + 20
  shift <- ownEffects("y", high) - ownEffects("y", mgData)
  expect_gt(shift[[1L]] - max(shift[-1L]), 10)
  ## a binary response of 1 lifts its group over one of 0
  ones <- zeros <- mgData
  ones$yb[mgMissing] <- 1L
  zeros$yb[mgMissing] <- 0L
  expect_gt(mean(ownEffects("yb", ones) - ownEffects("yb", zeros)), 0.3)
})

test_that("a row missing both its group and its response is drawn at a new group, the same draw at both treatments", {
  skip_if_not_installed("stan4bart", "0.0-14")
  d <- mgData
  d$y[c(3L, 5L)] <- NA
  d$yb[c(3L, 5L)] <- NA
  ## draws by row, a column a draw, the chains laid end to end: from
  ## stan4bart's rows first, and from bartc's rows last
  byRow <- function(x) if (length(dim(x)) > 2L) matrix(x, dim(x)[1L]) else x
  byColumn <- function(x) {
    if (length(dim(x)) > 2L) byRow(aperm(x, c(3L, 2L, 1L))) else t(x)
  }
  for (combineChains in c(FALSE, TRUE)) {
    for (route in names(mgRoutes)) {
      info <- paste(route, "combineChains", combineChains)
      fit <- eval(as.call(c(
        list(quote(bartc), quote(y), quote(z), quote(x1 + x2), data = quote(d)),
        mgRoutes[[route]],
        list(
          n.samples = 20L,
          n.burn = 10L,
          n.trees = 10L,
          n.chains = 2L,
          n.threads = 1L,
          seed = 4L,
          verbose = FALSE,
          combineChains = combineChains
        )
      )))
      expect_equal(which(fit$missingRows), c(3L, 5L), info = info)
      ## row 3 is at a new group, at its counterfactual test row and its
      ## trailing one; row 5 is in group e
      expect_equal(fit$newGroup.rsp$rows, c(3L, mgN + 1L), info = info)
      expect_false(
        "new.g.3" %in% levels(fit$fit.rsp$reTrms$flist$g.group),
        info = info
      )
      expect_equal(
        as.character(fit$fit.rsp$test$reTrms$flist$g.group[c(
          3L,
          mgN + 1L,
          mgN + 2L
        )]),
        c("new.g.3", "new.g.3", "e"),
        info = info
      )
      expect_false(anyNA(extract(fit, "mu.obs")), info = info)
      expect_false(anyNA(summary(fit)$estimates), info = info)
      expect_identical(extract(fit, "ite"), extract(fit, "ite"), info = info)
      expect_identical(extract(fit, "sate"), extract(fit, "sate"), info = info)
      ## each counterfactual row of a row in the fit is at the row's own group
      ## effect, the levels of the groups lined up with the fit's
      fitted <- !is.na(d$y)
      train <- byRow(extract(
        fit$fit.rsp,
        "indiv.ranef",
        sample = "train",
        combine_chains = combineChains
      ))
      test <- byRow(extract(
        fit$fit.rsp,
        "indiv.ranef",
        sample = "test",
        sample_new_levels = FALSE,
        combine_chains = combineChains
      ))
      expect_equal(test[which(fitted), ], train[which(fitted), ], info = info)
      ## a continuous response's group effect is added to the population level,
      ## so the row's change from it is the same at both treatments
      pop <- byRow(extract(
        fit$fit.rsp,
        sample = "test",
        sample_new_levels = FALSE,
        combine_chains = combineChains
      ))
      obs <- byColumn(extract(fit, "mu.obs", combineChains = combineChains))
      cf <- byColumn(extract(fit, "mu.cf", combineChains = combineChains))
      change <- obs[3L, ] - pop[mgN + 1L, ]
      expect_equal(unname(change), unname(cf[3L, ] - pop[3L, ]), info = info)
      expect_true(all(change != 0), info = info)
      ## so the row's effect is that at the population level, its expected
      ## outcome not
      atZero <- mgPopulationLevel(fit)
      expect_equal(extract(fit, "icate"), extract(atZero, "icate"), info = info)
      expect_true(
        all(extract(fit, "mu.obs")[, 3L] != extract(atZero, "mu.obs")[, 3L]),
        info = info
      )
      ## a read draws nothing
      set.seed(1L)
      state <- .Random.seed
      fit$mu.hat.cf
      expect_identical(.Random.seed, state, info = info)
    }
  }
  ## binary: the group's effect does not cancel inside the probit
  fit <- bartc(
    yb,
    z,
    x1 + x2,
    data = d,
    group.by = g,
    n.samples = 20L,
    n.burn = 10L,
    n.trees = 10L,
    n.chains = 2L,
    n.threads = 1L,
    seed = 4L,
    verbose = FALSE
  )
  atZero <- mgPopulationLevel(fit)
  ## a draw whose trees do not split on the treatment has no effect to differ:
  ## both arms are the same probability, so its icate is exactly 0 at any
  ## group effect (it happens in a short fit); the rest must differ, and every
  ## draw's own mean must
  hasEffect <- extract(atZero, "icate")[, 3L] != 0
  expect_true(any(hasEffect))
  expect_true(all(
    extract(fit, "icate")[hasEffect, 3L] !=
      extract(atZero, "icate")[hasEffect, 3L]
  ))
  expect_true(all(
    extract(fit, "mu.obs")[, 3L] != extract(atZero, "mu.obs")[, 3L]
  ))
  expect_identical(
    extract(fit, "icate")[, -3L],
    extract(atZero, "icate")[, -3L]
  )
  ## the observed response of a row missing only its group is its own
  y <- bartCause:::observedResponse(fit)
  expect_equal(y[-c(3L, 5L)], d$yb[-c(3L, 5L)])
  expect_true(all(is.na(y[c(3L, 5L)])))
})

test_that("refit of a fit with a row missing its group reads each row's own response", {
  skip_if_not_installed("stan4bart", "0.0-14")
  for (method in c("p.weight", "tmle")) {
    fit <- suppressWarnings(mgFit(
      "y",
      group.by = quote(g),
      method.rsp = method
    ))
    direct <- suppressWarnings(mgFit(
      "y",
      group.by = quote(g),
      method.rsp = method,
      commonSup.rule = "sd"
    ))
    refitted <- suppressWarnings(refit(fit, commonSup.rule = "sd"))
    expect_equal(
      summary(refitted)$estimates,
      summary(direct)$estimates,
      info = method
    )
  }
})

test_that("plot_support lays out a row missing its group", {
  skip_if_not_installed("stan4bart", "0.0-14")
  fit <- mgFit("y", group.by = quote(g), commonSup.rule = "sd")
  pdf(NULL)
  on.exit(dev.off())
  expect_silent(plot_support(fit))
})

test_that("a row missing its group is in no group's estimate, and in the total", {
  skip_if_not_installed("stan4bart", "0.0-14")
  fit <- mgFit("y", group.by = quote(g), group.effects = TRUE)
  estimates <- summary(fit)$estimates
  expect_equal(estimates$n, c(as.vector(table(mgData$g)), mgN))
  expect_false(anyNA(estimates))
  expect_false(anyNA(unlist(extract(fit, "cate"))))
  ## on the dbarts route too, where the total is made of the groups' estimates
  ## by their shares of the rows, or of the population weights
  fit <- mgFit(
    "y",
    group.by = quote(g),
    use.ranef = FALSE,
    group.effects = TRUE
  )
  expect_equal(summary(fit)$estimates$n, c(as.vector(table(mgData$g)), mgN))
  w <- rep_len(c(1, 2), mgN)
  fit <- mgFit(
    "y",
    group.by = quote(g),
    use.ranef = FALSE,
    group.effects = TRUE,
    weights = quote(w)
  )
  expect_false(anyNA(summary(fit)$estimates))
  fit <- mgFit(
    "y",
    group.by = quote(g),
    use.ranef = FALSE,
    group.effects = TRUE,
    method.rsp = "p.weight"
  )
  expect_false(anyNA(summary(fit)$estimates))
})

test_that("predict reads a missing group as a new group, the same draw under both treatments", {
  skip_if_not_installed("stan4bart", "0.0-14")
  newdata <- mgData[1:6, ]
  newdata$g[2L] <- NA
  inGroup <- newdata
  inGroup$g[c(2L, 3L)] <- "a"
  ## the group's effect cancels from a continuous effect; with no score among
  ## the confounders the rest of the row is the same in any group
  fit <- mgFit("y", group.by = quote(g), method.trt = "none", keepTrees = TRUE)
  expect_equal(
    predict(fit, newdata, type = "icate"),
    predict(fit, inGroup, type = "icate")
  )
  ## its expected outcome is drawn at a new group, where stan4bart's
  ## population level, its new groups' effects at 0, is not
  mu <- predict(fit, newdata, type = "mu")
  atZero <- predict(fit, newdata, type = "mu", sample_new_levels = FALSE)
  expect_false(anyNA(mu))
  expect_true(all(mu[, 2L] != atZero[, 2L]))
  expect_equal(mu[, -c(2L, 3L)], atZero[, -c(2L, 3L)])
  fit <- mgFit("y", group.by = quote(g), keepTrees = TRUE)
  expect_false(anyNA(predict(fit, newdata, type = "p.score")))
  expect_false(anyNA(predict(fit, newdata, type = "icate")))
})

test_that("the rows a stan4bart fit models are counted over the subset, read before any group is given", {
  skip_if_not_installed("stan4bart", "0.0-14")
  fit <- mgFit("y", group.by = quote(g), subset = quote(x2 > -1))
  kept <- mgData$x2 > -1
  expect_equal(length(fit$missingRows), sum(kept))
  expect_equal(
    levels(fit$fit.rsp$reTrms$flist$g.group),
    c(letters[1:5], mgOwnLevels[mgMissing %in% which(kept)])
  )
  expect_false(anyNA(summary(fit)$estimates))
  ## a subset that reads the group leaves its missing rows out
  for (route in names(mgRoutes)) {
    fit <- do.call(
      mgFit,
      c(list("y", subset = quote(!is.na(g))), mgRoutes[[route]]),
      quote = TRUE
    )
    expect_equal(length(fit$missingRows), mgN - length(mgMissing), info = route)
    ## no row modeled is missing its group, so the groups read the variable
    expect_null(fit$groupColumns, info = route)
    expect_equal(
      levels(fit$fit.rsp$reTrms$flist[["g"]]),
      letters[1:5],
      info = route
    )
    if (route != "none") {
      expect_equal(
        levels(fit$fit.trt$reTrms$flist[["g"]]),
        letters[1:5],
        info = route
      )
    }
  }
})

test_that("a grouping variable that is also a confounder keeps its missing value there, its groups a copy", {
  skip_if_not_installed("stan4bart", "0.0-14")
  newdata <- mgData[1:4, ]
  newdata$g[2L] <- NA
  for (method.trt in c("none", "bart")) {
    fit <- bartc(
      y,
      z,
      x1 + x2 + g,
      data = mgData,
      group.by = g,
      method.trt = method.trt,
      n.samples = 20L,
      n.burn = 10L,
      n.trees = 10L,
      n.chains = 2L,
      n.threads = 1L,
      seed = 4L,
      verbose = FALSE,
      keepTrees = TRUE
    )
    expect_equal(fit$groupColumns, c(g.group = "g"), info = method.trt)
    expect_false(anyNA(extract(fit, "icate")), info = method.trt)
    expect_false(anyNA(summary(fit)$estimates), info = method.trt)
    ## the BART part reads the missing value, the groups the copy's own group
    expect_true(
      all(is.na(as.matrix(fit$fit.rsp$bartData@x)[mgMissing, "g"])),
      info = method.trt
    )
    expect_equal(
      as.character(fit$fit.rsp$frame$g.group[mgMissing]),
      mgOwnLevels,
      info = method.trt
    )
    expect_false(anyNA(predict(fit, newdata, type = "mu")), info = method.trt)
    if (method.trt == "bart") {
      expect_true(all(is.na(as.matrix(fit$fit.trt$bartData@x)[mgMissing, "g"])))
      expect_equal(
        levels(fit$fit.trt$reTrms$flist$g.group),
        c(letters[1:5], mgOwnLevels)
      )
      expect_false(anyNA(fit$p.score))
      expect_false(anyNA(predict(fit, newdata, type = "p.score")))
    }
  }
  ## on the parametric route too
  fit <- bartc(
    y,
    z,
    x1 + x2 + g,
    data = mgData,
    parametric = (1 | g),
    n.samples = 20L,
    n.burn = 10L,
    n.trees = 10L,
    n.chains = 2L,
    n.threads = 1L,
    seed = 4L,
    verbose = FALSE,
    keepTrees = TRUE
  )
  expect_equal(fit$groupColumns, c(g.group = "g"))
  expect_false(anyNA(extract(fit, "icate")))
  expect_false(anyNA(predict(fit, newdata, type = "icate")))
  ## a '.' among the confounders reads the variable, not the copy
  dotData <- mgData[c("y", "z", "x1", "x2", "g")]
  fit <- bartc(
    y,
    z,
    .,
    data = dotData,
    group.by = g,
    method.trt = "none",
    n.samples = 20L,
    n.burn = 10L,
    n.trees = 10L,
    n.chains = 2L,
    n.threads = 1L,
    seed = 4L,
    verbose = FALSE
  )
  expect_equal(fit$groupColumns, c(g.group = "g"))
  expect_setequal(colnames(fit$fit.rsp$bartData@x), c("x1", "x2", "g", "z"))
  expect_false(anyNA(summary(fit)$estimates))
  ## with no row missing it the groups read the variable itself
  complete <- mgData[-mgMissing, ]
  fit <- bartc(
    y,
    z,
    x1 + x2 + g,
    data = complete,
    group.by = g,
    n.samples = 20L,
    n.burn = 10L,
    n.trees = 10L,
    n.chains = 2L,
    n.threads = 1L,
    seed = 4L,
    verbose = FALSE
  )
  expect_null(fit$groupColumns)
  expect_equal(names(fit$fit.rsp$reTrms$flist), "g")
  ## a covariate of the parametric equation still needs complete values
  expect_error(
    bartc(
      y,
      z,
      x1 + x2,
      data = mgData,
      parametric = g + (1 | g),
      method.trt = "none",
      n.samples = 20L,
      n.burn = 10L,
      verbose = FALSE
    ),
    "'g' is missing in 4 rows",
    fixed = TRUE
  )
})

test_that("the copy of a grouping variable takes a name no column of data holds", {
  skip_if_not_installed("stan4bart", "0.0-14")
  d <- mgData
  d$g.group <- rnorm(mgN)
  fit <- bartc(
    y,
    z,
    x1 + x2 + g.group,
    data = d,
    group.by = g,
    n.samples = 20L,
    n.burn = 10L,
    n.trees = 10L,
    n.chains = 2L,
    n.threads = 1L,
    seed = 4L,
    verbose = FALSE,
    keepTrees = TRUE
  )
  expect_equal(fit$groupColumns, c(g.group_ = "g"))
  expect_equal(names(fit$fit.rsp$reTrms$flist), "g.group_")
  expect_equal(
    levels(fit$fit.rsp$reTrms$flist[["g.group_"]]),
    c(letters[1:5], mgOwnLevels)
  )
  expect_equal(
    levels(fit$fit.trt$reTrms$flist[["g.group_"]]),
    c(letters[1:5], mgOwnLevels)
  )
  ## the BART parts read the column of data
  expect_equal(
    unname(as.matrix(fit$fit.rsp$bartData@x)[, "g.group"]),
    d$g.group
  )
  expect_equal(
    unname(as.matrix(fit$fit.trt$bartData@x)[, "g.group"]),
    d$g.group
  )
  newdata <- d[1:4, ]
  newdata$g[2L] <- NA
  expect_false(anyNA(predict(fit, newdata, type = "icate")))
  expect_false(anyNA(predict(fit, newdata, type = "p.score")))
})

test_that("the propensity model's parametric equation leaves out the terms that read the treatment", {
  skip_if_not_installed("stan4bart", "0.0-14")
  fitWith <- function(parametric, frame = quote(mgData), ...) {
    eval(as.call(c(
      list(
        quote(bartc),
        quote(y),
        quote(z),
        quote(x1 + x2),
        data = frame,
        parametric = parametric
      ),
      list(...),
      list(
        n.samples = 20L,
        n.burn = 10L,
        n.trees = 10L,
        n.chains = 2L,
        n.threads = 1L,
        seed = 4L,
        verbose = FALSE
      )
    )))
  }
  ## with a row missing its group
  for (parametric in list(quote(z + (1 | g)), quote((1 + z | g)))) {
    fit <- do.call(fitWith, list(parametric), quote = TRUE)
    info <- deparse(parametric)
    expect_equal(
      deparse(formula(fit$fit.trt)),
      "z ~ (1 | g.group) + bart(x1 + x2)",
      info = info
    )
    expect_equal(
      levels(fit$fit.trt$reTrms$flist$g.group),
      c(letters[1:5], mgOwnLevels),
      info = info
    )
    expect_false(anyNA(summary(fit)$estimates), info = info)
  }
  ## and on complete data, where the treatment had been a term of its own
  ## model; the scores are those of the equation without it
  complete <- mgData[-mgMissing, ]
  intercept <- fitWith(quote((1 | g)), quote(complete))
  for (parametric in list(quote(z + (1 | g)), quote((1 + z | g)))) {
    fit <- do.call(fitWith, list(parametric, quote(complete)), quote = TRUE)
    expect_identical(fit$p.score, intercept$p.score, info = deparse(parametric))
  }
  ## an equation of the treatment alone leaves the propensity model none
  fit <- fitWith(quote(z), quote(complete))
  expect_true(inherits(fit$fit.trt, "bart"))
  expect_identical(
    fit$p.score,
    bartc(
      y,
      z,
      x1 + x2,
      data = complete,
      n.samples = 20L,
      n.burn = 10L,
      n.trees = 10L,
      n.chains = 2L,
      n.threads = 1L,
      seed = 4L,
      verbose = FALSE
    )$p.score
  )
  fit <- fitWith(quote(z + (1 | g)), quote(complete), method.trt = "glm")
  expect_false("z" %in% all.vars(formula(fit$fit.trt)[[3L]]))
  ## the unit
  without <- function(e) {
    bartCause:::withoutTreatmentTerms(str2lang(e), function(e) {
      "z" %in% all.vars(e)
    })
  }
  expect_identical(without("z * x2 + (1 + x1 | g)"), quote(x2 + (1 + x1 | g)))
  expect_identical(without("0 + z + x2 + (0 + z | g) + (1 | z)"), quote(0 + x2))
  expect_identical(without("(1 + z || g) + (1 | h)"), quote((1 || g) + (1 | h)))
  expect_null(without("z"))
  e <- quote(x2 + (1 | g))
  expect_identical(without("x2 + (1 | g)"), e)
})

test_that("a row missing a grouping variable is given a level no row holds, named by the row", {
  frame <- data.frame(
    g = factor(c("a", NA, "new.g.2")),
    h = c("x", "y", NA),
    k = c(10, NA, 9),
    x = c(NA, 1, 2)
  )
  formula <- y ~ x + (1 | g) + (1 | h:k)
  result <- bartCause:::withNewGroups(frame, formula)
  expect_equal(as.character(result$g), c("a", "new.g.2.", "new.g.2"))
  expect_equal(result$h, c("x", "y", "new.h.3"))
  ## a number is no level a row could hold: the variable becomes a factor of
  ## its values, in their order
  expect_identical(
    result$k,
    factor(c("10", "new.k.2", "9"), levels = c("9", "10", "new.k.2"))
  )
  expect_identical(result$x, frame$x)
  ## nor any level of the fit's groups
  result <- bartCause:::withNewGroups(
    frame,
    formula,
    held = c("a", "new.g.2.", "7")
  )
  expect_equal(as.character(result$g), c("a", "new.g.2..", "new.g.2"))
  ## the row is named as data names it
  rownames(frame) <- c("r1", "r2", "r3")
  expect_equal(
    as.character(bartCause:::withNewGroups(frame, formula)$g),
    c("a", "new.g.r2", "new.g.2")
  )
  ## a variable read outside the groups too keeps its missing value
  expect_identical(bartCause:::withNewGroups(frame, y ~ g + (1 | g))$g, frame$g)
})

test_that("a numeric grouping variable puts a row missing it at a group of its own, not one of the data's", {
  skip_if_not_installed("stan4bart", "0.0-14")
  d <- mgData
  d$g <- as.integer(d$g)
  fit <- bartc(
    y,
    z,
    x1 + x2,
    data = d,
    parametric = (1 | g),
    n.samples = 20L,
    n.burn = 10L,
    n.trees = 10L,
    n.chains = 2L,
    n.threads = 1L,
    seed = 4L,
    verbose = FALSE,
    keepTrees = TRUE
  )
  expect_equal(
    levels(fit$fit.rsp$reTrms$flist$g.group),
    c(as.character(1:5), mgOwnLevels)
  )
  expect_equal(
    levels(fit$fit.trt$reTrms$flist$g.group),
    c(as.character(1:5), mgOwnLevels)
  )
  expect_false(anyNA(fit$p.score))
  ## predict puts a missing group at a new group, drawn anew at each call
  newdata <- d[1:2, ]
  newdata$g <- c(1L, NA)
  inGroup2 <- newdata
  inGroup2$g[2L] <- 2L
  set.seed(1)
  first <- predict(fit, newdata, type = "mu")
  second <- predict(fit, newdata, type = "mu")
  expect_true(all(first[, 2L] != second[, 2L]))
  expect_identical(first[, 1L], second[, 1L])
  expect_true(all(first[, 2L] != predict(fit, inGroup2, type = "mu")[, 2L]))
  p.score <- predict(fit, newdata, type = "p.score")
  expect_true(all(
    p.score[, 2L] != predict(fit, inGroup2, type = "p.score")[, 2L]
  ))
})

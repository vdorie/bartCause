context("rows missing a group stan4bart fits")

set.seed(40)
mgN <- 80L
mgData <- data.frame(x1 = rnorm(mgN), x2 = rnorm(mgN), g = factor(rep_len(letters[1:5], mgN)))
mgData$z <- rbinom(mgN, 1L, pnorm(0.5 * mgData$x1))
mgEffect <- c(-1.5, -0.5, 0, 0.5, 1.5)[as.integer(mgData$g)]
mgData$y  <- mgData$x1 + mgData$z + mgEffect + rnorm(mgN, 0, 0.5)
mgData$yb <- rbinom(mgN, 1L, pnorm(0.5 * mgData$x1 + 0.8 * mgData$z + mgEffect))
mgMissing <- c(3L, 17L, 40L, 66L)
mgData$g[mgMissing] <- NA

mgFit <- function(response, ...)
  eval(as.call(c(list(quote(bartc), as.name(response), quote(z), quote(x1 + x2), data = quote(mgData)), list(...),
                 list(n.samples = 20L, n.burn = 10L, n.trees = 10L, n.chains = 2L, n.threads = 1L, seed = 4L,
                      verbose = FALSE))),
       parent.frame())

## The fit read with a new group's effects at 0, the population level: its
## kept draws replaced by those stan4bart gives without drawing a new group.
mgPopulationLevel <- function(fit) {
  newGroup <- fit$newGroup.rsp
  draws <- bartCause:::stan4bartTestDraws(fit$fit.rsp, fit$combineChains[["rsp"]])
  newGroup$draws <- if (length(dim(draws)) > 2L) draws[newGroup$rows, , , drop = FALSE] else draws[newGroup$rows, , drop = FALSE]
  fit$newGroup.rsp <- newGroup
  fit
}

mgRoutes <- list(group.by = list(group.by = quote(g)), parametric = list(parametric = quote((1 | g))),
                 none = list(group.by = quote(g), method.trt = "none"))

test_that("a row missing its group is kept, with estimates on every row that every read agrees on", {
  skip_if_not_installed("stan4bart", "0.0-14")
  for (response in c("y", "yb")) for (route in names(mgRoutes)) {
    info <- paste(response, route)
    fit <- do.call(mgFit, c(list(response), mgRoutes[[route]]), quote = TRUE)
    expect_equal(which(fit$newGroup.rsp$missing), mgMissing, info = info)
    expect_equal(length(fitted(fit, "mu.obs")), mgN, info = info)
    expect_false(anyNA(extract(fit, "mu.obs")), info = info)
    expect_false(anyNA(extract(fit, "mu.cf")), info = info)
    expect_false(anyNA(summary(fit)$estimates), info = info)
    ## the draws at a new group are made once, so reading again gives the same numbers
    expect_identical(summary(fit)$estimates, summary(fit)$estimates, info = info)
    expect_identical(extract(fit, "icate"), extract(fit, "icate"), info = info)
    expect_identical(extract(fit, "pate"), extract(fit, "pate"), info = info)
    expect_identical(fitted(fit, "mu.obs"), fitted(fit, "mu.obs"), info = info)
    if (route != "none") {
      ## the treatment model scores the row at a new group too
      expect_equal(length(fit$p.score), mgN, info = info)
      expect_false(anyNA(fit$p.score), info = info)
      expect_identical(which(fit$newGroup.trt$missing), mgMissing, info = info)
      expect_identical(extract(fit, "p.score"), extract(fit, "p.score"), info = info)
    }
    ## and a read draws nothing
    set.seed(1L)
    state <- .Random.seed
    fit$mu.hat.cf
    expect_identical(.Random.seed, state, info = info)
    ## a seeded fit is reproducible
    again <- do.call(mgFit, c(list(response), mgRoutes[[route]]), quote = TRUE)
    expect_identical(extract(fit, "icate"), extract(again, "icate"), info = info)
  }
})

test_that("a row missing its group is drawn at a new group, the same draw under both treatments", {
  skip_if_not_installed("stan4bart", "0.0-14")
  for (route in names(mgRoutes)) {
    ## continuous: the group's effect cancels from a row's effect, which is then
    ## that at the population level, while its expected outcomes are not
    fit <- do.call(mgFit, c(list("y"), mgRoutes[[route]]), quote = TRUE)
    atZero <- mgPopulationLevel(fit)
    expect_equal(extract(fit, "icate")[, mgMissing], extract(atZero, "icate")[, mgMissing], info = route)
    expect_equal(extract(fit, "cate"), extract(atZero, "cate"), info = route)
    expect_true(all(extract(fit, "mu.obs")[, mgMissing] != extract(atZero, "mu.obs")[, mgMissing]), info = route)
    ## binary: the group's effect does not cancel inside the probit
    fit <- do.call(mgFit, c(list("yb"), mgRoutes[[route]]), quote = TRUE)
    atZero <- mgPopulationLevel(fit)
    expect_true(all(extract(fit, "icate")[, mgMissing] != extract(atZero, "icate")[, mgMissing]), info = route)
    ## and the rows with a group are untouched
    expect_identical(extract(fit, "icate")[, -mgMissing], extract(atZero, "icate")[, -mgMissing], info = route)
  }
})

test_that("each row missing its group is given the draws of its own test rows", {
  skip_if_not_installed("stan4bart", "0.0-14")
  k <- length(mgMissing)
  ## draws by row, a column a draw, the chains laid end to end: from
  ## stan4bart's rows first, and from bartc's rows last
  byRow <- function(x) if (length(dim(x)) > 2L) matrix(x, dim(x)[1L]) else x
  byColumn <- function(x) if (length(dim(x)) > 2L) byRow(aperm(x, c(3L, 2L, 1L))) else t(x)
  for (combineChains in c(FALSE, TRUE)) {
    fit <- mgFit("y", group.by = quote(g), combineChains = combineChains)
    info <- paste("combineChains", combineChains)
    ## the response's test rows: every row with the treatment flipped, then the
    ## rows missing their group at the treatment they got. A continuous
    ## response's group effect is added to the population level, so a row's
    ## change from it is the same at both treatments and is the row's own.
    pop <- byRow(extract(fit$fit.rsp, sample = "test", sample_new_levels = FALSE, combine_chains = combineChains))
    obs <- byColumn(extract(fit, "mu.obs", combineChains = combineChains))
    cf <- byColumn(extract(fit, "mu.cf", combineChains = combineChains))
    change <- obs[mgMissing, ] - pop[mgN + seq_len(k), ]
    expect_equal(unname(change), unname(cf[mgMissing, ] - pop[mgMissing, ]), info = info)
    expect_true(all(change != 0), info = info)
    expect_true(all(apply(change, 2L, function(x) length(unique(x))) == k), info = info)
    ## the propensity model's test rows are the rows missing their group, in
    ## order, and their draws are those rows' scores
    expect_equal(unname(fit$fit.trt$bartData@x.test[, "x1"]), mgData$x1[mgMissing], info = info)
    expect_identical(unname(byColumn(fit$samples.p.score)[mgMissing, ]), unname(byRow(fit$newGroup.trt$draws)),
                     info = info)
  }
})

test_that("a row missing its group and its response is predicted at a new group", {
  skip_if_not_installed("stan4bart", "0.0-14")
  d <- mgData
  d$y[c(3L, 5L)] <- NA
  fit <- bartc(y, z, x1 + x2, data = d, group.by = g, n.samples = 20L, n.burn = 10L, n.trees = 10L, n.chains = 2L,
               n.threads = 1L, seed = 4L, verbose = FALSE)
  expect_equal(which(fit$missingRows), c(3L, 5L))
  expect_equal(which(fit$newGroup.rsp$missing), mgMissing)
  expect_false(anyNA(extract(fit, "mu.obs")))
  expect_false(anyNA(summary(fit)$estimates))
  expect_identical(extract(fit, "ite"), extract(fit, "ite"))
  ## the observed response of a row missing only its group is its own
  y <- bartCause:::observedResponse(fit)
  expect_equal(y[-c(3L, 5L)], d$y[-c(3L, 5L)])
  expect_true(all(is.na(y[c(3L, 5L)])))
  expect_identical(extract(fit, "sate"), extract(fit, "sate"))
})

test_that("refit of a fit with a row missing its group reads each row's own response", {
  skip_if_not_installed("stan4bart", "0.0-14")
  for (method in c("p.weight", "tmle")) {
    fit <- suppressWarnings(mgFit("y", group.by = quote(g), method.rsp = method))
    direct <- suppressWarnings(mgFit("y", group.by = quote(g), method.rsp = method, commonSup.rule = "sd"))
    refitted <- suppressWarnings(refit(fit, commonSup.rule = "sd"))
    expect_equal(summary(refitted)$estimates, summary(direct)$estimates, info = method)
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
  fit <- mgFit("y", group.by = quote(g), use.ranef = FALSE, group.effects = TRUE)
  expect_equal(summary(fit)$estimates$n, c(as.vector(table(mgData$g)), mgN))
  w <- rep_len(c(1, 2), mgN)
  fit <- mgFit("y", group.by = quote(g), use.ranef = FALSE, group.effects = TRUE, weights = quote(w))
  expect_false(anyNA(summary(fit)$estimates))
  fit <- mgFit("y", group.by = quote(g), use.ranef = FALSE, group.effects = TRUE, method.rsp = "p.weight")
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
  expect_equal(predict(fit, newdata, type = "icate"), predict(fit, inGroup, type = "icate"))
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

test_that("the rows a stan4bart fit models are counted over the subset", {
  skip_if_not_installed("stan4bart", "0.0-14")
  fit <- mgFit("y", group.by = quote(g), subset = quote(x2 > -1))
  kept <- mgData$x2 > -1
  expect_equal(length(fit$missingRows), sum(kept))
  expect_equal(which(fit$newGroup.rsp$missing), which(seq_len(mgN)[kept] %in% mgMissing))
  expect_false(anyNA(summary(fit)$estimates))
})

test_that("a missing group that is also a confounder is refused before any fit, naming it", {
  skip_if_not_installed("stan4bart", "0.0-14")
  ## the rows missing it are out of the fit, so the BART part learns no route
  ## for its missing value
  message <- paste0("'g' is missing in 4 rows, which the model reads as a group and as a confounder or covariate")
  for (method.trt in c("none", "bart")) {
    expect_error(bartc(y, z, x1 + x2 + g, data = mgData, group.by = g, method.trt = method.trt, n.samples = 20L,
                       n.burn = 10L, n.trees = 10L, n.chains = 2L, n.threads = 1L, seed = 4L, verbose = FALSE),
                 message, fixed = TRUE, info = method.trt)
  }
  expect_error(bartc(y, z, x1 + x2, data = mgData, parametric = g + (1 | g), method.trt = "none", n.samples = 20L,
                     n.burn = 10L, verbose = FALSE),
               "'g' is missing in 4 rows", fixed = TRUE)
  ## the rows left out with subset fit, and predict leaves the BART part to
  ## refuse a missing value it has no route for
  fit <- bartc(y, z, x1 + x2 + g, data = mgData, group.by = g, subset = !is.na(g), n.samples = 20L, n.burn = 10L,
               n.trees = 10L, n.chains = 2L, n.threads = 1L, seed = 4L, verbose = FALSE, keepTrees = TRUE)
  expect_false(anyNA(summary(fit)$estimates))
  for (type in c("mu", "p.score"))
    expect_error(predict(fit, mgData[1:4, ], type = type), "test predictors have missing values in 'g'", fixed = TRUE,
                 info = type)
})

test_that("the propensity model's parametric equation leaves out the terms that read the treatment", {
  skip_if_not_installed("stan4bart", "0.0-14")
  fitWith <- function(parametric, frame = quote(mgData), ...)
    eval(as.call(c(list(quote(bartc), quote(y), quote(z), quote(x1 + x2), data = frame, parametric = parametric),
                   list(...), list(n.samples = 20L, n.burn = 10L, n.trees = 10L, n.chains = 2L, n.threads = 1L,
                                   seed = 4L, verbose = FALSE))))
  ## with a row missing its group
  for (parametric in list(quote(z + (1 | g)), quote((1 + z | g)))) {
    fit <- do.call(fitWith, list(parametric), quote = TRUE)
    info <- deparse(parametric)
    expect_equal(deparse(formula(fit$fit.trt)), "z ~ (1 | g) + bart(x1 + x2)", info = info)
    expect_identical(which(fit$newGroup.trt$missing), mgMissing, info = info)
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
  expect_identical(fit$p.score, bartc(y, z, x1 + x2, data = complete, n.samples = 20L, n.burn = 10L, n.trees = 10L,
                                      n.chains = 2L, n.threads = 1L, seed = 4L, verbose = FALSE)$p.score)
  fit <- fitWith(quote(z + (1 | g)), quote(complete), method.trt = "glm")
  expect_false("z" %in% all.vars(formula(fit$fit.trt)[[3L]]))
  ## the unit
  without <- function(e) bartCause:::withoutTreatmentTerms(str2lang(e), "z")
  expect_identical(without("z * x2 + (1 + x1 | g)"), quote(x2 + (1 + x1 | g)))
  expect_identical(without("0 + z + x2 + (0 + z | g) + (1 | z)"), quote(0 + x2))
  expect_identical(without("(1 + z || g) + (1 | h)"), quote((1 || g) + (1 | h)))
  expect_null(without("z"))
  e <- quote(x2 + (1 | g))
  expect_identical(without("x2 + (1 | g)"), e)
})

test_that("a row missing a grouping variable is given a level no row holds", {
  frame <- data.frame(g = factor(c("a", NA, "new.g.2")), h = c("x", "y", NA), k = c(1, NA, 3), x = c(NA, 1, 2))
  formula <- y ~ x + (1 | g) + (1 | h:k)
  expect_equal(bartCause:::rowsMissingGroup(frame, formula), c(FALSE, TRUE, TRUE))
  result <- bartCause:::withNewGroups(frame, formula)
  expect_equal(as.character(result$g), c("a", "new.g.2.", "new.g.2"))
  expect_equal(result$h, c("x", "y", "new.h.3"))
  expect_equal(result$k, c(1, 4, 3))
  expect_identical(result$x, frame$x)
  ## nor any level of the fit's groups
  result <- bartCause:::withNewGroups(frame, formula, held = c("a", "new.g.2.", "7"))
  expect_equal(as.character(result$g), c("a", "new.g.2..", "new.g.2"))
  expect_equal(result$k, c(1, 8, 3))
})

test_that("a numeric grouping variable puts a row missing it at a new group, not one of the fit's", {
  skip_if_not_installed("stan4bart", "0.0-14")
  d <- mgData
  d$g <- as.integer(d$g)
  ## the propensity model's test rows are the missing ones alone, numbered
  ## among every row it models
  fit <- bartc(y, z, x1 + x2, data = d, parametric = (1 | g), n.samples = 20L, n.burn = 10L, n.trees = 10L,
               n.chains = 2L, n.threads = 1L, seed = 4L, verbose = FALSE, keepTrees = TRUE)
  expect_identical(which(fit$newGroup.trt$missing), mgMissing)
  expect_false(anyNA(fit$p.score))
  expect_false(any(fit$fit.trt$test$reTrms$flist$g %in% levels(fit$fit.trt$reTrms$flist$g)))
  ## predict numbers a missing group above the fit's, drawn anew at each call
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
  expect_true(all(p.score[, 2L] != predict(fit, inGroup2, type = "p.score")[, 2L]))
})

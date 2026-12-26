context(
  "predict puts group.by in its own factor beside another grouping factor"
)

set.seed(53)
pgN <- 120L
pgData <- data.frame(
  x = rnorm(pgN),
  g = factor(rep_len(letters[1:4], pgN))
)
## more, as many and fewer groups than g
pgData$k10 <- factor(rep_len(rep(1:10, each = 4L), pgN))
pgData$k4 <- factor(rep_len(rep(1:4, each = 4L), pgN))
pgData$k2 <- factor(rep_len(rep(1:2, each = 4L), pgN))
pgData$s <- as.character(pgData$g)
pgData$gMissing <- replace(pgData$g, 1:3, NA)
pgData$z <- rbinom(pgN, 1L, pnorm(0.5 * pgData$x))
pgData$y <- pgData$x +
  pgData$z +
  c(-4, -2, 2, 4)[pgData$g] +
  rnorm(10L)[pgData$k10] +
  rnorm(pgN, 0, 0.5)

## rows of groups the fit has, then rows of groups it has not
pgNew <- pgData[1:12, ]
pgGroups <- c(as.character(pgNew$g[1:8]), "e", "f", "e", "f")

pgFit <- function(k, ...) {
  parametric <- call("(", call("|", 1, as.name(k)))
  eval(
    as.call(c(
      list(
        quote(bartc),
        quote(y),
        quote(z),
        quote(x),
        data = quote(pgData),
        parametric = parametric
      ),
      list(...),
      list(
        n.samples = 10L,
        n.burn = 10L,
        n.trees = 5L,
        n.chains = 2L,
        n.threads = 1L,
        seed = 3L,
        verbose = FALSE,
        keepTrees = TRUE
      )
    )),
    parent.frame()
  )
}

## stan4bart's own predictions at rows that hold 'groups' under 'name', the
## name the fit gave group.by's factor; a new group's effects are zero
pgTruth <- function(model, rows, name, groups, ...) {
  rows[[name]] <- groups
  aperm(
    predict(
      model,
      rows,
      combine_chains = FALSE,
      sample_new_levels = FALSE,
      ...
    ),
    c(3L, 2L, 1L)
  )
}

expectOwnGroups <- function(fit, name, groups, info, new = pgNew) {
  p.score <- predict(
    fit,
    new,
    group.by = groups,
    type = "p.score",
    combineChains = FALSE,
    sample_new_levels = FALSE
  )
  expect_equal(
    unname(p.score),
    unname(pgTruth(fit$fit.trt, new, name, groups)),
    info = info
  )
  rows <- new
  rows$ps <- apply(p.score, 3L, mean)
  mu <- predict(
    fit,
    new,
    group.by = groups,
    type = "mu",
    combineChains = FALSE,
    sample_new_levels = FALSE
  )
  expect_equal(
    unname(mu),
    unname(pgTruth(fit$fit.rsp, rows, name, groups)),
    info = info
  )
}

test_that("predict agrees with stan4bart whether the other factor has more, as many or fewer groups", {
  skip_if_not_installed("stan4bart", "0.0-14")
  for (k in c("k10", "k4", "k2")) {
    fit <- pgFit(k, group.by = quote(g))
    expectOwnGroups(fit, "g", pgGroups, k)
    ## the other factor is read from newdata
    other <- pgNew
    other[[k]] <- factor("1", levels = levels(pgData[[k]]))
    expectOwnGroups(fit, "g", pgGroups, k, new = other)
  }
})

test_that("group.by is found under whatever name the fit gave it", {
  skip_if_not_installed("stan4bart", "0.0-14")
  pgByValue <- pgData$g
  forms <- list(
    expression = list(quote(factor(s)), "gg"),
    value = list(quote(pgByValue), "gg"),
    missing = list(quote(gMissing), "gMissing.group")
  )
  for (form in names(forms)) {
    fit <- pgFit("k10", group.by = forms[[form]][[1L]])
    name <- forms[[form]][[2L]]
    expect_true(name %in% names(fit$fit.rsp$reTrms$flist), info = form)
    expectOwnGroups(fit, name, pgGroups, form)
  }
  ## a group.by that the confounders also read, and one that another term does
  for (shared in list(
    list(quote(x + g), quote((1 | k10))),
    list(quote(x), quote((0 + x | g) + (1 | k2)))
  )) {
    fit <- eval(as.call(list(
      quote(bartc),
      quote(y),
      quote(z),
      shared[[1L]],
      data = quote(pgData),
      group.by = quote(g),
      parametric = shared[[2L]],
      n.samples = 10L,
      n.burn = 10L,
      n.trees = 5L,
      n.chains = 2L,
      n.threads = 1L,
      seed = 3L,
      verbose = FALSE,
      keepTrees = TRUE
    )))
    ## the confounder is the column that group.by is put in
    new <- pgNew
    new$g <- factor(pgNew$g, levels = levels(pgData$g))
    expectOwnGroups(fit, "g", new$g, deparse1(shared[[2L]]), new = new)
  }
})

test_that("predict with a glm treatment model puts group.by in its own factor", {
  skip_if_not_installed("stan4bart", "0.0-14")
  skip_if_not_installed("lme4")
  for (k in c("k10", "k4", "k2")) {
    fit <- suppressMessages(pgFit(k, group.by = quote(g), method.trt = "glm"))
    rows <- pgNew
    rows$g <- rev(pgNew$g)
    expect_equal(
      unname(predict(fit, pgNew, group.by = rows$g, type = "p.score")),
      unname(predict(fit$fit.trt, rows, type = "response")),
      info = k
    )
  }
})

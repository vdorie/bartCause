context(
  "predict puts new rows' groups in a fit that has group.by as a fixed effect"
)

set.seed(55)
fgN <- 100L
fgData <- data.frame(
  x = rnorm(fgN),
  g = factor(rep_len(letters[1:4], fgN)),
  a = factor(rep_len(c(1L, 1L, 1L, 1L, 1L, 2L, 2L, 2L, 2L, 2L), fgN)),
  k = factor(rep_len(rep(1:5, each = 4L), fgN))
)
fgData$s <- as.character(fgData$g)
fgData[["my g"]] <- fgData$g
fgData$z <- rbinom(fgN, 1L, pnorm(0.5 * fgData$x))
fgData$y <- fgData$x + fgData$z + 2 * as.integer(fgData$g) + rnorm(fgN, 0, 0.5)
fgNew <- fgData[1:8, ]

fgFit <- function(group.by, parametric, method.trt) {
  suppressMessages(eval(
    as.call(c(
      list(
        quote(bartc),
        quote(y),
        quote(z),
        quote(x),
        data = quote(fgData),
        group.by = group.by,
        use.ranef = FALSE,
        method.trt = method.trt
      ),
      if (!is.null(parametric)) list(parametric = parametric),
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
  ))
}

## a model's own predictions at rows that hold 'groups' under 'name'
fgTruth <- function(model, rows, name, groups) {
  rows[[name]] <- groups
  if (inherits(model, "glm") || inherits(model, "merMod")) {
    return(predict(model, rows, type = "response"))
  }
  if (inherits(model, "stan4bartFit")) {
    return(aperm(
      predict(model, rows, combine_chains = FALSE),
      c(3L, 2L, 1L)
    ))
  }
  predict(model, rows, combineChains = FALSE)
}

expectFixedGroups <- function(fit, name, groups, info) {
  p.score <- predict(
    fit,
    fgNew,
    group.by = groups,
    type = "p.score",
    combineChains = FALSE
  )
  expect_equal(
    unname(p.score),
    unname(fgTruth(fit$fit.trt, fgNew, name, groups)),
    info = info
  )
  rows <- fgNew
  rows$ps <- if (length(dim(p.score)) > 1L) {
    apply(p.score, 3L, mean)
  } else {
    p.score
  }
  expect_equal(
    unname(predict(
      fit,
      fgNew,
      group.by = groups,
      type = "mu",
      combineChains = FALSE
    )),
    unname(fgTruth(fit$fit.rsp, rows, name, groups)),
    info = info
  )
}

test_that("predict beside a parametric equation agrees with the models' own, whatever group.by is", {
  skip_if_not_installed("stan4bart", "0.0-14")
  skip_if_not_installed("lme4")
  fgByValue <- fgData$g
  forms <- list(
    list(quote(g), "g"),
    list(quote(`my g`), "my g"),
    list(quote(factor(s)), "factor(s)"),
    list(quote(fgByValue), "fgByValue"),
    list(quote(interaction(g, a)), "interaction(g, a)")
  )
  for (parametric in list(quote(x), quote((1 | k)))) {
    for (method.trt in c("bart", "glm")) {
      for (form in forms) {
        info <- paste(deparse1(parametric), method.trt, form[[2L]])
        fit <- fgFit(form[[1L]], parametric, method.trt)
        values <- eval(form[[1L]], fgData)
        ## other rows' groups than the ones that newdata holds
        groups <- values[c(3:10)]
        expectFixedGroups(fit, form[[2L]], groups, info)
        expect_error(
          predict(fit, fgNew, group.by = c("e", as.character(groups[-1L]))),
          "has a level not present in the training data: 'e'. Recode it",
          fixed = TRUE,
          info = info
        )
      }
    }
  }
})

test_that("passed groups are used where group.by is written as a call and there is no parametric equation", {
  for (method.trt in c("bart", "glm")) {
    fit <- fgFit(quote(factor(s)), NULL, method.trt)
    groups <- factor(fgData$s)[3:10]
    other <- fgNew
    other$s <- as.character(groups)
    for (type in c("mu", "p.score")) {
      expect_equal(
        unname(predict(fit, fgNew, group.by = groups, type = type)),
        unname(predict(fit, other, type = type)),
        info = paste(method.trt, type)
      )
    }
  }
})

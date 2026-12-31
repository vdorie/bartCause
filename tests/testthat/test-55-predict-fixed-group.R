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
fgData$r <- rep_len(c("p", "q", "u"), fgN)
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
        newLevel <- c("e", as.character(groups[-1L]))
        expect_error(
          predict(fit, fgNew, group.by = newLevel),
          "in 'group.by' has a level not present in the training data: 'e'",
          fixed = TRUE,
          info = info
        )
        ## groups read from a column of newdata are said to be in 'newdata'
        if (form[[2L]] == "g") {
          rows <- fgNew
          rows$g <- newLevel
          expect_error(
            predict(fit, rows),
            "in 'newdata' has a level not present in the training data: 'e'",
            fixed = TRUE,
            info = info
          )
        }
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

## every type that reads the groups, against the models' own predictions at rows
## that hold 'groups' under 'name' and each treatment
expectAtTreatments <- function(fit, name, groups, info) {
  new <- fgNew
  p.score <- predict(
    fit,
    new,
    group.by = groups,
    type = "p.score",
    combineChains = FALSE
  )
  expect_equal(
    unname(p.score),
    unname(fgTruth(fit$fit.trt, new, name, groups)),
    info = info
  )
  new$ps <- if (length(dim(p.score)) > 1L) {
    apply(p.score, 3L, mean)
  } else {
    p.score
  }
  at <- function(z) {
    new$z <- z
    fgTruth(fit$fit.rsp, new, name, groups)
  }
  types <- list(
    mu = fgTruth(fit$fit.rsp, new, name, groups),
    icate = at(1L) - at(0L)
  )
  for (type in names(types)) {
    expect_equal(
      unname(predict(
        fit,
        fgNew,
        group.by = groups,
        type = type,
        combineChains = FALSE
      )),
      unname(types[[type]]),
      info = paste(info, type)
    )
  }
}

fgConfounded <- function(confounders, group.by, ..., data) {
  suppressMessages(eval(
    as.call(c(
      list(
        quote(bartc),
        quote(y),
        quote(z),
        confounders,
        data = data,
        group.by = group.by,
        ...
      ),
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

test_that("the groups go into group.by's column where the confounders read it too", {
  skip_if_not_installed("stan4bart", "0.0-14")
  skip_if_not_installed("lme4")
  forms <- list(
    list(quote(x + g), quote(g), "g", quote(fgData)),
    list(quote(g + x), quote(g), "g", quote(fgData)),
    list(
      quote(.),
      quote(g),
      "g",
      quote(fgData[c("y", "z", "x", "g")])
    ),
    list(quote(x + r), quote(factor(r)), "factor(r)", quote(fgData)),
    list(
      quote(.),
      quote(factor(r)),
      "factor(r)",
      quote(fgData[c("y", "z", "x", "r")])
    )
  )
  for (form in forms) {
    for (method.trt in c("bart", "glm")) {
      for (parametric in list(NULL, quote(x))) {
        info <- paste(deparse1(form[[1L]]), form[[3L]], method.trt)
        arguments <- list(
          form[[1L]],
          form[[2L]],
          use.ranef = FALSE,
          method.trt = method.trt,
          data = form[[4L]]
        )
        if (!is.null(parametric)) {
          arguments$parametric <- parametric
          info <- paste(info, "parametric")
        }
        fit <- do.call(fgConfounded, arguments, quote = TRUE)
        groups <- eval(form[[2L]], fgData)[3:10]
        ## '.' can read the group twice, which lm says of each prediction
        withCallingHandlers(
          expectAtTreatments(fit, form[[3L]], groups, info),
          warning = function(w) {
            if (grepl("rank-deficient fit", conditionMessage(w))) {
              invokeRestart("muffleWarning")
            }
          }
        )
      }
    }
  }
  ## and with an intercept for each group
  for (method.trt in c("bart", "glm")) {
    fit <- fgConfounded(
      quote(x + g),
      quote(g),
      method.trt = method.trt,
      data = quote(fgData)
    )
    expectAtTreatments(fit, "g", fgData$g[3:10], paste("ranef", method.trt))
  }
})

test_that("group.by given by value is a column as a written one is", {
  skip_if_not_installed("stan4bart", "0.0-14")
  for (parametric in list(NULL, quote(x))) {
    arguments <- list(
      quote(x),
      fgData$g,
      use.ranef = FALSE,
      method.trt = "bart",
      data = quote(fgData)
    )
    arguments$parametric <- parametric
    fit <- do.call(fgConfounded, arguments, quote = TRUE)
    ## "g" is a column of the data's own
    expectAtTreatments(fit, "gg", fgData$g[3:10], "by value")
  }
})

test_that("group.by written as a term of an equation is one column with it", {
  skip_if_not_installed("stan4bart", "0.0-14")
  skip_if_not_installed("lme4")
  muffled <- "rank-deficient|numerically 0 or 1"
  for (written in list(
    quote(factor(r)),
    quote(as.integer(g)),
    quote(interaction(g, a)),
    quote((g == "a"))
  )) {
    ## a term is named without its parentheses
    name <- sub("^[(](.*)[)]$", "\\1", deparse1(written))
    groups <- eval(written, fgData)[3:10]
    ## numbers are a predictor in the equation and groups in group.by
    if (is.numeric(groups)) {
      name <- deparse1(call("factor", written))
      groups <- factor(groups)
    }
    placements <- list(
      list(confounders = call("+", quote(x), written)),
      list(confounders = quote(x), parametric = written),
      ## an operand of an interaction, which dbarts takes in 'parametric' alone
      list(confounders = quote(x), parametric = call(":", quote(x), written))
    )
    for (placement in placements) {
      for (method.trt in c("bart", "glm")) {
        info <- paste(
          name,
          deparse1(placement$confounders),
          deparse1(placement$parametric),
          method.trt
        )
        arguments <- c(
          list(placement$confounders, written),
          placement[-1L],
          list(
            use.ranef = FALSE,
            method.trt = method.trt,
            data = quote(fgData)
          )
        )
        ## x:factor(r) has a column for each product, which lm can find short
        ## of rank, and can set a probability at 0 or 1
        withCallingHandlers(
          {
            fit <- do.call(fgConfounded, arguments, quote = TRUE)
            expectAtTreatments(fit, name, groups, info)
          },
          warning = function(w) {
            if (grepl(muffled, conditionMessage(w))) {
              invokeRestart("muffleWarning")
            }
          }
        )
      }
    }
  }
  ## the term counts once: the draws are those of the same term of a column
  data <- fgData
  data$q <- factor(data$r)
  for (method.trt in c("bart", "glm")) {
    written <- fgConfounded(
      quote(x + factor(r)),
      quote(factor(r)),
      use.ranef = FALSE,
      method.trt = method.trt,
      data = quote(data)
    )
    column <- fgConfounded(
      quote(x + q),
      quote(q),
      use.ranef = FALSE,
      method.trt = method.trt,
      data = quote(data)
    )
    for (part in c("mu.hat.obs", "mu.hat.cf", "p.score")) {
      expect_identical(
        unname(written[[part]]),
        unname(column[[part]]),
        info = paste(method.trt, part)
      )
    }
  }
})

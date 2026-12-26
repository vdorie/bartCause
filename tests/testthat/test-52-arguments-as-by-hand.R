context("arguments that are read as the same call written by hand reads them")

set.seed(20)
handN <- 60L
handData <- data.frame(x1 = rnorm(handN), x2 = rnorm(handN))
handData$z <- rep_len(0:1, handN)
handData$g <- rep_len(1:4, handN)
handData$y <- handData$x1 + handData$z + rnorm(handN)
## what a caller has beside the data, and it as columns
handBeside <- data.frame(
  v = rnorm(handN),
  o = rnorm(handN),
  w = 1 + runif(handN)
)
handWhole <- cbind(handData, handBeside)

handFit <- function(expr, env = parent.frame()) {
  force(env)
  args <- list(
    n.samples = 6L,
    n.burn = 4L,
    n.chains = 1L,
    n.threads = 1L,
    n.trees = 7L,
    verbose = FALSE,
    seed = 3L
  )
  suppressMessages(suppressWarnings(eval(as.call(c(as.list(expr), args)), env)))
}
handDraws <- function(fit) {
  if (inherits(fit, "bartBCF")) {
    return(lapply(unclass(fit)[c("mu.hat.obs", "mu.hat.cf")], as.vector))
  }
  list(
    as.vector(extract(fit, "mu.obs", "all")),
    as.vector(extract(fit, "mu.cf", "all")),
    as.vector(fit$p.score)
  )
}
## 'expr' fits what 'byHand' does
expect_by_hand <- function(expr, byHand, env = parent.frame()) {
  force(env)
  expect_equal(
    handDraws(handFit(expr, env)),
    handDraws(handFit(byHand)),
    info = paste(deparse(expr), collapse = "")
  )
}

test_that("predict reads a confounder that is the caller's variable from newdata", {
  v <- handBeside$v
  rates <- list(v = v)
  new <- handWhole[c(31:60, 1:30), ]
  row.names(new) <- NULL
  forward <- function(...) bartc(...)
  types <- c("mu.0", "mu.1", "icate", "p.score")
  predicted <- function(fit, new) {
    lapply(types, function(type) {
      if (type != "p.score" || !identical(fit$method.trt, "none")) {
        as.vector(predict(fit, new, type = type))
      }
    })
  }
  routes <- alist(
    bart = bartc(y, z, x1 + v),
    expression = bartc(y, z, x1 + exp(v)),
    glm = bartc(y, z, x1 + v, method.trt = "glm"),
    none = bartc(y, z, x1 + v, method.trt = "none"),
    subset = bartc(y, z, x1 + v, subset = 1:50),
    forwarded = forward(y, z, x1 + v),
    parametric = bartc(y, z, x1, parametric = v, method.trt = "glm")
  )
  if (
    !requireNamespace("stan4bart", quietly = TRUE) ||
      !requireNamespace("lme4", quietly = TRUE)
  ) {
    routes$parametric <- NULL
  }
  for (route in names(routes)) {
    expr <- routes[[route]]
    expr$keepTrees <- TRUE
    expr$data <- quote(handData)
    fit <- handFit(expr)
    expr$data <- quote(handWhole)
    byHand <- handFit(expr)
    expect_equal(handDraws(fit), handDraws(byHand), info = route)
    for (rows in list(1:60, 1:7)) {
      expect_equal(
        predicted(fit, new[rows, ]),
        predicted(byHand, new[rows, ]),
        info = route
      )
    }
    ## the values of the rows that were fit are not those of new rows
    for (rows in list(1:60, 1:7)) {
      expect_error(
        predict(fit, new[rows, names(new) != "v"], type = "mu.1"),
        "the fit's 'v' has no value for the rows of 'newdata'; add a column 'v'",
        fixed = TRUE
      )
    }
  }
  ## a term that new rows cannot have
  held <- handFit(quote(
    bartc(y, z, x1 + rates$v, data = handData, keepTrees = TRUE)
  ))
  expect_error(
    predict(held, new, type = "mu.1"),
    "'rates$v' has no value for the rows of 'newdata'; refit with it as a col",
    fixed = TRUE
  )
  ## a propensity model that does not read it needs none
  own <- handFit(quote(bartc(
    y,
    z,
    x1 + v,
    data = handData,
    args.trt = list(confounders = x1),
    keepTrees = TRUE
  )))
  expect_length(
    predict(own, handData, type = "p.score", combineChains = TRUE),
    6L * handN
  )
  ## one number is every row's
  k <- 2
  scaled <- handFit(quote(
    bartc(y, z, x1 + I(k * x2), data = handData, keepTrees = TRUE)
  ))
  expect_equal(
    predict(scaled, handData, type = "mu.1"),
    extract(scaled, "mu.1", "all"),
    check.attributes = FALSE
  )
})

test_that("a name that with() and its like find is that in a forwarded argument too", {
  o2 <- handBeside$o
  w2 <- handBeside$w
  rates <- list(o = o2, w = w2)
  ## of the same names, and not what the call means
  o <- rev(o2)
  w <- rev(w2)
  k <- rev(o2)
  forward <- function(...) {
    o <- 5
    bartc(...)
  }
  forwardBCF <- function(...) bcf(...)
  offsets <- alist(
    with(list(o = o2), 0 * x1 + o),
    with(rates, 0 * x1 + o),
    with(expr = 0 * x1 + o, data = rates),
    eval(quote(0 * x1 + o), list(o = o2)),
    evalq(0 * x1 + o, rates),
    within(list(k = 0 * x1), u <- k + o2)$u,
    transform(data.frame(k = 0 * x1), u = k + o2)$u,
    with(list(k = 0 * x1), sapply(seq_along(k), function(i) k[i] + o2[i]))
  )
  for (offset in offsets) {
    for (argument in c("offset.rsp", "offset.trt")) {
      expr <- quote(forward(y, z, x1, data = handData))
      expr[[argument]] <- offset
      byHand <- quote(bartc(y, z, x1, data = handWhole))
      byHand[[argument]] <- quote(o)
      expect_by_hand(expr, byHand)
    }
    expr <- quote(forwardBCF(y ~ x1, handData, treatment = z))
    expr$offset <- offset
    expect_by_hand(
      expr,
      quote(bcf(y ~ x1, handWhole, treatment = z, offset = o))
    )
  }
  expect_by_hand(
    quote(forward(
      y,
      z,
      x1,
      data = handData,
      weights = with(rates, w + 0 * x1),
      subset = with(rates, o < 1 & x1 < 5)
    )),
    quote(bartc(y, z, x1, data = handWhole, weights = w, subset = o < 1))
  )
  ## Recall
  again <- function(more, ...) {
    if (more) {
      o <- o2
      Recall(FALSE, offset.trt = 0 * x1 + o, subset = o < 1, ...)
    } else {
      bartc(y, z, x1, data = handData, ...)
    }
  }
  expect_by_hand(
    quote(again(TRUE)),
    quote(bartc(y, z, x1, data = handWhole, offset.trt = o, subset = o < 1))
  )
})

test_that("a formula with no left side is its right side", {
  v <- handBeside$v
  held <- ~ x1 + v
  heldList <- list(confounders = ~x1)
  forward <- function(...) bartc(...)
  byHand <- quote(bartc(y, z, x1 + v, data = handWhole))
  for (expr in alist(
    bartc(y, z, ~ x1 + v, data = handData),
    bartc(y, z, held, data = handData),
    bartc(y, z, "~ x1 + v", data = handData),
    bartc(y, z, reformulate(c("x1", "v")), data = handData),
    forward(y, z, ~ x1 + v, data = handData),
    forward(y, z, held, data = handData)
  )) {
    expect_by_hand(expr, byHand)
  }
  expect_by_hand(
    quote(bartc(y, z, ~., data = handData[c("y", "z", "x1", "x2")])),
    quote(bartc(y, z, ., data = handData[c("y", "z", "x1", "x2")]))
  )
  expect_by_hand(
    quote(bartc(y, z, ~ x1 + v, data = handData, method.rsp = "bcf")),
    quote(bartc(y, z, x1 + v, data = handWhole, method.rsp = "bcf"))
  )
  for (expr in alist(
    bartc(y, z, x1 + x2, data = handData, args.trt = list(confounders = ~x1)),
    bartc(y, z, x1 + x2, data = handData, args.trt = heldList)
  )) {
    expect_by_hand(
      expr,
      quote(bartc(
        y,
        z,
        x1 + x2,
        data = handData,
        args.trt = list(confounders = x1)
      ))
    )
  }
  twoSided <- y ~ x1
  for (expr in alist(
    bartc(y, z, y ~ x1, data = handData),
    bartc(y, z, twoSided, data = handData),
    forward(y, z, twoSided, data = handData)
  )) {
    expect_error(
      handFit(expr),
      "a formula given as 'confounders' must have no left side, as in ~ x1 + x2",
      fixed = TRUE
    )
  }
  expect_error(
    handFit(quote(bartc(y, z, x1, parametric = y ~ x2, data = handData))),
    "a formula given as 'parametric' must have no left side",
    fixed = TRUE
  )
  expect_error(
    handFit(quote(bartc(handData$y, handData$z, ~ handData$x1))),
    "a formula given as 'confounders' needs 'data'",
    fixed = TRUE
  )
  skip_if_not_installed("stan4bart")
  skip_if_not_installed("lme4")
  expect_by_hand(
    quote(bartc(y, z, x1, parametric = ~ x2 + (1 | g), data = handData)),
    quote(bartc(y, z, x1, parametric = x2 + (1 | g), data = handData))
  )
})

test_that("one row of a value for each row is its vector", {
  for (argument in c("offset.rsp", "offset.trt", "weights", "weights.rsp")) {
    expr <- quote(bartc(y, z, x1, data = handWhole, method.trt = "glm"))
    byHand <- expr
    byHand[[argument]] <- quote(w)
    values <- alist(t(w), cbind(w), t(w + 0 * x1))
    if (requireNamespace("Matrix", quietly = TRUE)) {
      values <- c(values, quote(Matrix::Matrix(w, nrow = 1L)))
    }
    for (value in values) {
      expr[[argument]] <- value
      expect_by_hand(expr, byHand)
    }
    for (value in alist(rbind(w, w), t(w[1:7]))) {
      expr[[argument]] <- value
      expect_error(handFit(expr), "must be (one number or )?a numeric vector")
    }
  }
  for (argument in c("offset", "weights")) {
    expr <- byHand <- quote(bcf(y ~ x1, handWhole, treatment = z))
    byHand[[argument]] <- quote(w)
    expr[[argument]] <- quote(t(w))
    expect_by_hand(expr, byHand)
  }
  ## predict does not take the row for a number that belongs to every row
  w <- handBeside$w
  fit <- handFit(quote(
    bartc(y, z, x1, data = handData, offset.rsp = t(w), keepTrees = TRUE)
  ))
  expect_error(
    predict(fit, handData, type = "mu.1"),
    "'offset.rsp' has no value for the rows of 'newdata'",
    fixed = TRUE
  )
  expect_equal(
    predict(fit, handData, type = "mu.1", offset = t(w)),
    predict(fit, handData, type = "mu.1", offset = w)
  )
  skip_if_not_installed("stan4bart")
  skip_if_not_installed("lme4")
  expect_by_hand(
    quote(bartc(y, z, x1, data = handData, group.by = g, weights.rsp = t(w))),
    quote(bartc(y, z, x1, data = handWhole, group.by = g, weights.rsp = w))
  )
})

test_that("a list of data is fit as its data frame is", {
  asList <- as.list(handData)
  asFrame <- as.data.frame(asList)
  v <- handBeside$v
  forward <- function(...) bartc(...)
  routes <- alist(
    bart = bartc(y, z, x1 + x2, data = on),
    one = bartc(y, z, x1, data = on),
    glm = bartc(y, z, x1 + x2, data = on, method.trt = "glm"),
    none = bartc(y, z, x1 + x2, data = on, method.trt = "none"),
    dot = bartc(y, z, ., data = on),
    beside = bartc(y, z == 1, x1 + v, data = on),
    forwarded = forward(y, z, x1 + x2, data = on),
    arguments = bartc(
      y,
      z,
      x1 + x2,
      data = on,
      subset = x1 > -1,
      offset.rsp = z * x2,
      offset.trt = x2,
      weights = exp(x1)
    ),
    group = bartc(y, z, x1, data = on, group.by = g, use.ranef = FALSE),
    bcfMethod = bartc(y, z, x1 + x2, data = on, method.rsp = "bcf"),
    na.action = bartc(y, z, log(3 + x1), data = on, na.action = function(d) {
      d[order(d$y), ]
    }),
    bcf = bcf(y ~ x1 + x2, on, treatment = z, offset = z * x2),
    parametric = bartc(y, z, x1, parametric = x2 + (1 | g), data = on)
  )
  if (
    !requireNamespace("stan4bart", quietly = TRUE) ||
      !requireNamespace("lme4", quietly = TRUE)
  ) {
    routes$parametric <- NULL
  }
  fitOn <- function(expr, on) handFit(expr)
  for (route in names(routes)) {
    expect_equal(
      handDraws(fitOn(routes[[route]], asList)),
      handDraws(fitOn(routes[[route]], asFrame)),
      info = route
    )
  }
  ## a matrix is one variable, and what is no column is not among them
  withMatrix <- c(
    asList,
    list(m = as.matrix(handData[c("x1", "x2")]), k = 2, unused = 1:7)
  )
  expect_by_hand(
    quote(bartc(y, z, m, data = withMatrix)),
    quote(bartc(
      handData$y,
      handData$z,
      as.matrix(handData[c("x1", "x2")])
    ))
  )
  expect_by_hand(
    quote(bartc(y, z, x1 + I(k * x2), data = withMatrix)),
    quote(bartc(y, z, x1 + I(2 * x2), data = handData))
  )
})

test_that("an element that lapply hands on is its value, whatever the data's columns are", {
  data <- cbind(handData, X = 1, i = 2, dots = 3)
  forward <- function(...) bartc(...)
  settings <- list(
    n.samples = 6L,
    n.burn = 4L,
    n.chains = 1L,
    n.threads = 1L,
    n.trees = 7L,
    verbose = FALSE,
    seed = 3L
  )
  outcomes <- list(handData$y, handData$x2 - handData$z)
  byHand <- lapply(1:2, function(j) {
    onHand <- transform(handData, y = outcomes[[j]])
    handDraws(handFit(quote(bartc(y, z, x1, data = onHand))))
  })
  quietly <- function(expr) suppressMessages(suppressWarnings(expr))
  for (f in list(forward, bartc)) {
    fits <- quietly(do.call(
      lapply,
      c(alist(outcomes, f, z, x1, data = data), settings)
    ))
    expect_equal(lapply(fits, handDraws), byHand)
    fits <- quietly(do.call(
      sapply,
      c(alist(outcomes, f, z, x1, data = data, simplify = FALSE), settings)
    ))
    expect_equal(lapply(fits, handDraws), byHand)
  }
  ## an equation among them reads the columns
  v <- handBeside$v
  fits <- quietly(do.call(
    lapply,
    c(
      alist(alist(x1 + v, ~x2), forward, response = y, treatment = z),
      alist(data = data),
      settings
    )
  ))
  expect_equal(
    lapply(fits, handDraws),
    list(
      handDraws(handFit(quote(bartc(y, z, x1 + v, data = handWhole)))),
      handDraws(handFit(quote(bartc(y, z, x2, data = handWhole))))
    )
  )
})

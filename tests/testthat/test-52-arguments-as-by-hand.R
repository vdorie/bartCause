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

handLoud <- function(expr, env = parent.frame()) {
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
  eval(as.call(c(as.list(expr), args)), env)
}
handFit <- function(expr, env = parent.frame()) {
  force(env)
  suppressMessages(suppressWarnings(handLoud(expr, env)))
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
    handDraws(handFit(byHand, env)),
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

test_that("a confounder is read where the call or the formula says, in the rows at the other treatment too", {
  v2 <- handBeside$v
  rates <- list(v = v2, k = 2)
  ## of the same name, and not what the calls below mean
  v <- 5 * rev(v2)
  k <- 9
  forward <- function(...) {
    v <- 100 + seq_len(handN)
    k <- 7
    bartc(...)
  }
  make <- function() {
    v <- v2
    ~ x1 + v
  }
  held <- make()
  heldList <- list(confounders = held)
  onFormula <- function(equation, ...) {
    v <- rev(v2)
    bartc(y, z, equation, data = handData, ...)
  }
  byHand <- quote(bartc(y, z, x1 + v, data = handWhole))
  for (expr in alist(
    ## the variables of a formula
    bartc(y, z, held, data = handData),
    bartc(y, z, make(), data = handData),
    bartc(y, z, held, data = as.list(handData)),
    forward(y, z, held, data = handData),
    forward(y, z, make(), data = handData),
    onFormula(held),
    ## the elements of a list
    bartc(y, z, x1 + with(rates, v), data = handData),
    bartc(y, z, x1 + with(list(v = v2), v + 0 * x1), data = handData),
    bartc(y, z, x1 + eval(quote(v), rates), data = handData),
    bartc(y, z, x1 + evalq(v, rates), data = handData),
    bartc(y, z, x1 + within(list(a = v2), v <- a)$v, data = handData),
    forward(y, z, x1 + with(rates, v), data = handData),
    forward(y, z, ~ x1 + eval(quote(v), rates), data = handData)
  )) {
    expect_by_hand(expr, byHand)
    ## as are the rows that a subset leaves
    expr$subset <- byHand$subset <- quote(x2 > -1)
    expect_by_hand(expr, byHand)
    byHand$subset <- NULL
  }
  own <- list(
    list(
      quote(bartc(y, z, x2, data = handData, args.trt = heldList)),
      quote(bartc(
        y,
        z,
        x2,
        data = handData,
        args.trt = list(confounders = held)
      )),
      quote(bartc(
        y,
        z,
        x2,
        data = handData,
        args.trt = list(confounders = x1 + with(rates, v))
      )),
      quote(bartc(
        y,
        z,
        x2,
        data = handWhole,
        args.trt = list(confounders = x1 + v)
      ))
    ),
    list(
      quote(bartc(y, z, x2, data = handData, args.rsp = heldList)),
      quote(bartc(
        y,
        z,
        x2,
        data = handData,
        args.rsp = list(confounders = x1 + with(rates, v))
      )),
      quote(bartc(
        y,
        z,
        x2,
        data = handWhole,
        args.rsp = list(confounders = x1 + v)
      ))
    )
  )
  for (calls in own) {
    for (expr in calls[-length(calls)]) {
      expect_by_hand(expr, calls[[length(calls)]])
    }
  }
  ## new rows have the column that the list's element is made of, and a number
  new <- handWhole[c(9:1, 20:30), ]
  for (expr in alist(
    bartc(y, z, x1 + with(rates, k * x2), data = handData, keepTrees = TRUE),
    forward(y, z, x1 + with(rates, k * x2), data = handData, keepTrees = TRUE)
  )) {
    fit <- handFit(expr)
    byHand <- handFit(quote(
      bartc(y, z, x1 + I(2 * x2), data = handData, keepTrees = TRUE)
    ))
    expect_equal(handDraws(fit), handDraws(byHand))
    for (type in c("mu.0", "p.score")) {
      expect_equal(
        predict(fit, new, type = type),
        predict(byHand, new, type = type),
        check.attributes = FALSE
      )
    }
  }
  fit <- handFit(quote(
    bartc(y, z, x1 + with(rates, v), data = handData, keepTrees = TRUE)
  ))
  expect_error(
    predict(fit, new, type = "mu.1"),
    "'with(rates, v)' has no value for the rows of 'newdata'; refit with it",
    fixed = TRUE
  )
  expect_error(
    handFit(quote(bartc(y, z, x1 + with(rates, k * z), data = handData))),
    "'with(rates, k * z)' reads the treatment and a value that is not a column",
    fixed = TRUE
  )
  ## it is an error for lm too, whatever is of that name here
  environment(held) <- baseenv()
  expect_error(
    handFit(quote(bartc(y, z, held, data = handData))),
    "object 'v' not found",
    fixed = TRUE
  )
  skip_if_not_installed("stan4bart")
  skip_if_not_installed("lme4")
  held <- make()
  for (expr in alist(
    bartc(y, z, x2, parametric = held, data = handData),
    bartc(y, z, x2, parametric = x1 + with(rates, v), data = handData)
  )) {
    expect_by_hand(
      expr,
      quote(bartc(y, z, x2, parametric = x1 + v, data = handWhole))
    )
  }
})

test_that("predict reads a group that is the caller's variable from newdata", {
  groups <- handData$g
  ofList <- list(groups = groups)
  forward <- function(...) {
    groups <- 1
    bartc(...)
  }
  own <- handData[names(handData) != "g"]
  whole <- cbind(own, groups = groups)
  new <- whole[c(9:1, 20:30), ]
  new$groups <- rev(new$groups)
  lacking <- new[names(new) != "groups"]
  predicted <- function(fit, new, ...) {
    lapply(c("mu.1", "p.score"), function(type) {
      as.vector(predict(fit, new, type = type, ...))
    })
  }
  for (route in c("bart", "glm")) {
    for (group in alist(groups, factor(groups))) {
      for (expr in alist(
        bartc(y, z, x1, data = own),
        forward(y, z, x1, data = own)
      )) {
        expr <- as.call(c(
          as.list(expr),
          group.by = group,
          use.ranef = FALSE,
          method.trt = route,
          keepTrees = TRUE
        ))
        byHand <- expr
        byHand[[1L]] <- quote(bartc)
        byHand$data <- quote(whole)
        fit <- handFit(expr)
        byHand <- handFit(byHand)
        expect_equal(handDraws(fit), handDraws(byHand))
        expect_equal(predicted(fit, new), predicted(byHand, new))
        expect_equal(
          predicted(fit, lacking, group.by = eval(group, new)),
          predicted(byHand, new)
        )
      }
    }
  }
  expect_by_hand(
    quote(forward(
      y,
      z,
      x1,
      data = own,
      group.by = with(ofList, groups),
      use.ranef = FALSE
    )),
    quote(bartc(
      y,
      z,
      x1,
      data = whole,
      group.by = groups,
      use.ranef = FALSE
    ))
  )
  skip_if_not_installed("stan4bart")
  skip_if_not_installed("lme4")
  for (data in alist(own, whole)) {
    expr <- quote(bartc(
      y,
      z,
      x1,
      parametric = (1 | groups),
      data = whole,
      keepTrees = TRUE
    ))
    byHand <- handFit(expr)
    expr$data <- data
    fit <- handFit(expr)
    expect_equal(handDraws(fit), handDraws(byHand))
    expect_equal(predicted(fit, new), predicted(byHand, new))
    ## new rows without one are what they are where it is a column of the data
    messages <- vapply(
      list(fit, byHand),
      function(fit) {
        tryCatch(
          suppressWarnings(predict(fit, lacking, type = "mu.1")),
          error = conditionMessage
        )
      },
      ""
    )
    expect_equal(messages[1L], messages[2L])
  }
})

test_that("data written as an expression is evaluated once", {
  times <- 0L
  forward <- function(...) bartc(...)
  counted <- function(data) {
    times <<- times + 1L
    data
  }
  v <- handBeside$v
  for (expr in alist(
    bartc(y, z, x1 + x2, data = counted(handData)),
    bartc(y, z, x1 + v, data = counted(handData)),
    bartc(y, z, x1 + x2, data = counted(as.list(handData))),
    forward(y, z, x1 + x2, data = counted(handData))
  )) {
    times <- 0L
    handFit(expr)
    expect_equal(times, 1L, info = deparse1(expr))
  }
  fit <- handFit(quote(
    bartc(y, z, x1 + x2, data = handData[sample(handN), ])
  ))
  rows <- match(fit$data.rsp@y, handData$y)
  expect_equal(as.vector(fit$trt), handData$z[rows])
  expect_equal(as.vector(fit$data.rsp@x[, "x1"]), handData$x1[rows])
})

test_that("a function that finds an element of a list is read where it was written", {
  v2 <- handBeside$v
  rates <- list(v = v2, k = 2, o = handBeside$o, w = handBeside$w)
  ## of the same names, and not what the calls mean
  v <- o <- 5 * rev(v2)
  k <- 9
  `%in1%` <- function(data, expr) {
    eval(substitute(expr), data, parent.frame())
  }
  within1 <- function(data, expr) eval(substitute(expr), data, parent.frame())
  forward <- function(...) {
    v <- o <- w <- 100 + seq_len(handN)
    k <- 7
    bartc(...)
  }
  forwardTwice <- function(...) {
    v <- k <- 1
    forward(...)
  }
  ## a formula made where there are others
  make <- function(equation) {
    v <- 200 + seq_len(handN)
    k <- 11
    environment(equation) <- environment()
    equation
  }
  byHand <- quote(bartc(y, z, x1 + v, data = handWhole))
  equations <- alist(
    x1 + rates %in1% v,
    x1 + within1(rates, v + 0 * x1),
    make(~ x1 + rates %in1% v),
    make(~ x1 + within1(rates, v)),
    make(~ x1 + with(rates, v)),
    ## a function of a package, given the expression already quoted
    x1 + base::eval(quote(v), rates),
    make(~ x1 + base::eval(quote(v), rates))
  )
  for (equation in equations) {
    for (bartcOf in alist(bartc, forward, forwardTwice)) {
      expr <- byHand
      expr[[1L]] <- bartcOf
      expr[[4L]] <- equation
      expr$data <- quote(handData)
      expect_by_hand(expr, byHand)
    }
  }
  ## a number that it finds is read on new rows
  new <- handWhole[c(9:1, 20:30), ]
  fit <- handFit(quote(forward(
    y,
    z,
    x1 + within1(rates, k * x2),
    data = handData,
    keepTrees = TRUE
  )))
  scaled <- handFit(quote(
    bartc(y, z, x1 + I(2 * x2), data = handData, keepTrees = TRUE)
  ))
  expect_equal(handDraws(fit), handDraws(scaled))
  expect_equal(
    predict(fit, new, type = "mu.0"),
    predict(scaled, new, type = "mu.0"),
    check.attributes = FALSE
  )
  ## the arguments that are values, with a column of the data in them
  for (argument in c("offset.rsp", "offset.trt", "weights.rsp")) {
    expr <- quote(forward(y, z, x1, data = handData))
    expr[[argument]] <- quote(rates %in1% (w + 0 * x1))
    byHand <- quote(bartc(y, z, x1, data = handWhole))
    byHand[[argument]] <- quote(w)
    expect_by_hand(expr, byHand)
  }
  ## with() and eval() are known to find it so, beside the treatment too
  for (offset in alist(with(rates, z * o), eval(quote(z * o), rates))) {
    for (bartcOf in alist(bartc, forward, forwardTwice)) {
      expr <- quote(bartc(y, z, x1, data = handData))
      expr[[1L]] <- bartcOf
      expr$offset.rsp <- offset
      expect_by_hand(
        expr,
        quote(bartc(y, z, x1, data = handWhole, offset.rsp = z * o))
      )
    }
  }
  for (expr in alist(
    forward(y, z, x1 + within1(rates, v * z), data = handData),
    forward(y, z, x1, data = handData, offset.rsp = rates %in1% (o * z))
  )) {
    expect_error(
      handFit(expr),
      "reads the treatment and a value that is not a column of 'data'",
      fixed = TRUE
    )
  }
  ## a function that has no name of its own to find stays a term
  knots <- 0
  expr <- quote(
    bartc(y, z, x1 + splines::ns(x2, knots = knots), data = handData)
  )
  fit <- handFit(expr)
  expect_null(fit$besideData$args.rsp$read)
  expect_null(fit$besideData$args.rsp$held)
})

test_that("a confounder that draws random numbers has one value for each row", {
  forward <- function(...) bartc(...)
  for (expr in alist(
    bartc(y, z, x1 + rnorm(60), data = handData),
    forward(y, z, x1 + jitter(x2), data = handData)
  )) {
    fits <- lapply(1:2, function(i) {
      set.seed(i)
      handFit(expr)
    })
    data <- fits[[1L]]$data.rsp
    expect_equal(
      as.vector(data@x[, 2L]),
      as.vector(data@x.test[, 2L]),
      info = deparse1(expr)
    )
    ## the call's own seed decides it
    expect_equal(handDraws(fits[[1L]]), handDraws(fits[[2L]]))
  }
})

test_that("a formula without data has the terms that it has with it", {
  whole <- handWhole
  whole$total <- whole$x1 + whole$x2
  y <- whole$y
  z <- whole$z
  x1 <- whole$x1
  x2 <- whole$x2
  v <- whole$v
  g <- whole$g
  X <- cbind(x1 = x1, x2 = x2)
  levels3 <- whole$levels3 <- factor(rep_len(letters[1:3], handN))
  frame <- data.frame(x1, levels3)
  held <- ~ x1 + x2
  heldList <- list(confounders = held)
  make <- function() {
    x1 <- whole$x2
    ~ x1 + v
  }
  forward <- function(...) {
    x1 <- seq_len(handN)
    bartc(...)
  }
  compare <- function(calls, byHand) {
    for (expr in calls) {
      expect_by_hand(expr, byHand)
    }
  }
  for (method.trt in c("bart", "glm", "none")) {
    compare(
      alist(
        bartc(y, z, ~ x1 + x2, method.trt = method.trt),
        bartc(y, z, held, method.trt = method.trt),
        bartc(y, z, reformulate(c("x1", "x2")), method.trt = method.trt),
        forward(y, z, ~ x1 + x2, method.trt = method.trt),
        forward(y, z, held, method.trt = method.trt)
      ),
      quote(bartc(y, z, x1 + x2, data = whole, method.trt = method.trt))
    )
  }
  compare(alist(bartc(y, z, make())), quote(bartc(y, z, x2 + v, data = whole)))
  compare(
    alist(bartc(y, z, ~ x1 + x2, subset = x1 > 0)),
    quote(bartc(y, z, x1 + x2, subset = x1 > 0, data = whole))
  )
  ## what has no ~ stays its value, a sum here
  compare(
    alist(
      bartc(y, z, x1 + x2, args.trt = heldList),
      bartc(y, z, x1 + x2, args.trt = list(confounders = ~ x1 + x2))
    ),
    quote(
      bartc(y, z, total, args.trt = list(confounders = x1 + x2), data = whole)
    )
  )
  expect_error(
    handFit(quote(bartc(y, z, ~.))),
    "'.' in formula and no 'data' argument",
    fixed = TRUE
  )
  short <- 1:7
  expect_error(handFit(quote(bartc(y, z, ~ x1 + short))), "short")
  ## a message names what the call has
  whole$x2[3L] <- NA
  expect_error(
    handFit(quote(bartc(y, z, whole$x2 + 0, na.action = na.fail))),
    "'whole$x2 + 0' is missing in 1 row",
    fixed = TRUE
  )
  whole$x2 <- x2
  expect_error(
    handFit(quote(bartc(y, z, ~ x1 + offset(v)))),
    "'confounders' has an offset() term",
    fixed = TRUE
  )
  skip_if_not_installed("stan4bart")
  skip_if_not_installed("lme4")
  compare(
    alist(bartc(y, z, ~ x1 + x2, parametric = ~ v + (1 | g))),
    quote(bartc(y, z, x1 + x2, parametric = v + (1 | g), data = whole))
  )
  compare(
    alist(bartc(y, z, X, parametric = ~v)),
    quote(bartc(y, z, x1 + x2, parametric = v, data = whole))
  )
  compare(
    alist(bartc(y, z, frame, parametric = ~v)),
    quote(bartc(y, z, x1 + levels3, parametric = v, data = whole))
  )
})

test_that("predict reads a variable of the caller's from newdata, or stops", {
  own <- handData[c("y", "z", "x1", "x2")]
  whole <- cbind(
    own,
    v = handBeside$v,
    g = handData$g,
    o = handBeside$o
  )
  v <- whole$v
  g <- whole$g
  o <- whole$o
  predicted <- function(fit, new, ...) {
    lapply(c("mu.1", "p.score"), function(type) {
      set.seed(3L)
      as.vector(predict(fit, new, type = type, ...))
    })
  }
  ## values that are not those of the rows that were fit
  new <- lapply(c(handN, 9L), function(n) {
    set.seed(5L)
    data.frame(
      x1 = stats::rnorm(n),
      x2 = stats::rnorm(n),
      v = stats::rnorm(n, 0, 2),
      g = sample(unique(g), n, TRUE),
      o = stats::rnorm(n)
    )
  })
  cases <- list(
    list(what = "v", quote(bartc(y, z, x1 + v, data = own))),
    list(
      what = "o",
      quote(bartc(y, z, x1, data = own, offset.rsp = o, offset.trt = o))
    ),
    list(
      what = "o",
      quote(
        bartc(
          y,
          z,
          x1,
          data = own,
          args.rsp = list(confounders = x1 + offset(o))
        )
      )
    ),
    list(
      what = "g",
      quote(bartc(y, z, x1, data = own, group.by = g, use.ranef = FALSE))
    )
  )
  if (
    requireNamespace("stan4bart", quietly = TRUE) &&
      requireNamespace("lme4", quietly = TRUE)
  ) {
    cases <- c(
      cases,
      list(
        list(what = "v", quote(bartc(y, z, x1, data = own, parametric = v))),
        list(
          what = "g",
          quote(bartc(y, z, x1, data = own, parametric = x2 + (1 | g)))
        ),
        list(what = "g", quote(bartc(y, z, x1, data = own, group.by = g)))
      )
    )
  }
  for (case in cases) {
    expr <- case[[2L]]
    expr$keepTrees <- TRUE
    byHand <- expr
    byHand$data <- quote(whole)
    fit <- handFit(expr)
    byHand <- handFit(byHand)
    for (rows in new) {
      expect_equal(predicted(fit, rows), predicted(byHand, rows))
      ## one that was a column of the fit's data is not the caller's either
      for (one in list(fit, byHand)) {
        expect_error(
          predict(one, rows[names(rows) != case$what], type = "mu.1"),
          case$what
        )
      }
    }
  }
  ## an offset given is used in the place of a variable's
  fit <- handFit(quote(
    bartc(y, z, x1, data = own, offset.rsp = o, keepTrees = TRUE)
  ))
  rows <- new[[2L]]
  expect_equal(
    predict(fit, rows, type = "mu.1", offset = rows$o),
    predict(fit, rows, type = "mu.1")
  )
  if (requireNamespace("Matrix", quietly = TRUE)) {
    expr <- quote(bartc(
      y,
      z,
      x1,
      data = own,
      offset.rsp = x2,
      keepTrees = TRUE
    ))
    byHand <- handFit(expr)
    expr$offset.rsp <- quote(Matrix::Matrix(x2))
    fit <- handFit(expr)
    expect_equal(
      predict(fit, rows, type = "mu.1"),
      predict(byHand, rows, type = "mu.1")
    )
  }
})

test_that("an argument that assigns is evaluated apart from the caller's variables", {
  data <- handData
  o <- handBeside$o
  w <- handBeside$w
  s <- i <- 9
  before <- list(o = o, w = w, s = s, i = i)
  forward <- function(...) bartc(...)
  ## of the same names, and not what the calls mean
  forwardAround <- function(...) {
    o <- w <- s <- 100 + seq_len(handN)
    bartc(...)
  }
  ## each argument that assigns, with one that does not
  rows <- list(
    offset.rsp = alist(
      local({
        o <- 2 * o
        o + 0 * x1
      }),
      2 * o
    ),
    offset.rsp = alist(
      {
        o <- 2 * o
        o + 0 * x1
      },
      2 * o
    ),
    offset.rsp = alist(z * (o <- 2 * o), z * (2 * o)),
    offset.rsp = alist(
      local({
        o <- 2 * o
        o * z
      }),
      2 * o * z
    ),
    offset.rsp = alist(
      {
        o[o < 0] <- 0
        o + 0 * x1
      },
      pmax(o, 0)
    ),
    offset.rsp = alist(
      {
        s <- 0 * x1
        for (i in 1:3) {
          s <- s + i * o
        }
        s
      },
      6 * o
    ),
    offset.trt = alist(
      {
        o <- 2 * o
        o + 0 * x1
      },
      2 * o
    ),
    weights = alist(
      {
        w <- 2 * w
        w + 0 * x1
      },
      2 * w
    ),
    subset = alist(
      {
        o <- -o
        o + 0 * x1 < 1
      },
      -o < 1
    ),
    response = alist(
      {
        o <- 2 * o
        y + o
      },
      y + 2 * o
    ),
    confounders = alist(
      {
        o <- 2 * o
        o + 0 * x1
      },
      I(2 * o)
    )
  )
  callOf <- function(row, which, bartcOf, data) {
    expr <- quote(bartc(response = y, treatment = z, confounders = x1))
    expr[[1L]] <- bartcOf
    expr$data <- data
    expr[[names(rows)[row]]] <- rows[[row]][[which]]
    expr
  }
  for (row in seq_along(rows)) {
    byHand <- callOf(row, 2L, quote(bartc), quote(handWhole))
    for (bartcOf in alist(bartc, forward, forwardAround)) {
      expect_by_hand(callOf(row, 1L, bartcOf, quote(data)), byHand)
      expect_identical(
        list(o = o, w = w, s = s, i = i),
        before,
        info = paste(names(rows)[row], row, deparse(bartcOf))
      )
    }
  }
  ## an entry of a list, and bcf's own argument
  offset <- rows[[2L]][[1L]]
  expect_by_hand(
    bquote(forward(
      y,
      z,
      x1,
      data = data,
      args.rsp = list(offset = .(offset))
    )),
    quote(bartc(y, z, x1, data = handWhole, offset.rsp = 2 * o))
  )
  forwardBcf <- function(...) bcf(...)
  expect_by_hand(
    bquote(forwardBcf(y ~ x1, data, treatment = z, offset = .(offset))),
    quote(bcf(y ~ x1, handWhole, treatment = z, offset = 2 * o))
  )
  expect_identical(list(o = o, w = w, s = s, i = i), before)

  ## without data
  y <- handData$y
  z <- handData$z
  x1 <- handData$x1
  for (row in which(names(rows) != "confounders")) {
    byHand <- callOf(row, 2L, quote(bartc), NULL)
    for (bartcOf in alist(bartc, forward)) {
      expect_by_hand(callOf(row, 1L, bartcOf, NULL), byHand)
      expect_identical(
        list(o = o, w = w, s = s, i = i),
        before,
        info = paste(names(rows)[row], row, deparse(bartcOf))
      )
    }
  }
  expect_identical(y, handData$y)
})

test_that("an offset that draws random numbers has one value for each row at both treatments", {
  forward <- function(...) bartc(...)
  offsets <- function(expr) {
    fit <- handFit(expr)
    list(is = fit$data.rsp@offset, other = fit$data.rsp@offset.test)
  }
  direct <- quote(
    bartc(y, z, x1, data = handData, offset.rsp = rnorm(60) + z)
  )
  of <- offsets(direct)
  expect_equal(of$is - of$other, 2 * handData$z - 1)
  forwarded <- direct
  forwarded[[1L]] <- quote(forward)
  expect_equal(offsets(forwarded), of)
  for (offset in alist(rnorm(60) * z, rnorm(60) + x2)) {
    direct$offset.rsp <- forwarded$offset.rsp <- offset
    expect_by_hand(forwarded, direct)
  }
})

test_that("a term that indexes the caller's variable by the data's rows needs that variable's rows", {
  data <- handData
  v <- handBeside$v
  o <- handBeside$o
  k <- 2
  rates <- list(v = v, o = o, k = 2)
  nest <- list(a = list(o = o))
  around <- new.env()
  around$o <- o
  across <- rbind(a = o)
  pick <- function(x) o[seq_along(x)]
  model <- lm(y ~ x2, handData)
  forward <- function(...) {
    v <- o <- 100 + seq_len(handN)
    k <- 9
    bartc(...)
  }
  ## rows that are left out are left out of it, at the other treatment too
  data$x2[c(4L, 9L)] <- NA
  whole <- handWhole
  whole$x2 <- data$x2
  for (term in alist(
    v[seq_along(x1)],
    rep_len(v, length(x1)),
    rates$v[seq_along(x1)],
    I(v[seq_along(x1)] * z)
  )) {
    byHand <- quote(bartc(y, z, x1 + x2 + v, data = whole, na.action = na.omit))
    if ("z" %in% all.vars(term)) {
      byHand[[4L]] <- quote(x1 + x2 + I(v * z))
    }
    for (bartcOf in alist(bartc, forward)) {
      expr <- byHand
      expr[[1L]] <- bartcOf
      expr[[4L]] <- bquote(x1 + x2 + .(term))
      expr$data <- quote(data)
      expect_by_hand(expr, byHand)
    }
  }
  expect_error(
    handFit(quote(
      bartc(y, z, x1 + x2 + I(rates$v[seq_along(x1)] * z), data = data)
    )),
    "reads the treatment and a value that is not a column of 'data'",
    fixed = TRUE
  )

  new <- handWhole[c(31:60, 1:30), ]
  new$o <- new$o + 1
  new$v <- new$v + 1
  row.names(new) <- NULL
  predicted <- function(fit, new) as.vector(predict(fit, new, type = "mu.1"))
  fitOf <- function(bartcOf, argument, value, data) {
    expr <- quote(bartc(y, z, x1, data = data, keepTrees = TRUE))
    expr[[1L]] <- bartcOf
    expr$data <- data
    expr[[argument]] <- if (argument == "confounders") {
      expr[[4L]] <- NULL
      bquote(x1 + I(.(value)))
    } else {
      value
    }
    handFit(expr, parent.frame())
  }
  lacking <- names(new) %not_in% c("v", "o")
  for (argument in c("offset.rsp", "confounders")) {
    for (bartcOf in alist(bartc, forward)) {
      ## a variable is read from new rows
      for (value in alist(
        o[seq_along(x1)],
        head(o, length(x1)),
        ifelse(x1 > 0, o, 0),
        k * o + x1,
        vapply(seq_along(x1), function(i) o[i] + x1[i], 0)
      )) {
        info <- paste(argument, deparse(bartcOf), deparse(value))
        fit <- fitOf(bartcOf, argument, value, quote(handData))
        byHand <- fitOf(quote(bartc), argument, value, quote(handWhole))
        expect_equal(handDraws(fit), handDraws(byHand), info = info)
        for (rows in list(1:60, 1:7)) {
          expect_equal(
            predicted(fit, new[rows, ]),
            predicted(byHand, new[rows, ]),
            info = info
          )
          expect_error(
            predicted(fit, new[rows, lacking]),
            "has no value for the rows of 'newdata'",
            info = info
          )
        }
      }
      ## what else holds the rows that were fit is on no other
      for (value in alist(
        rates$o[seq_along(x1)],
        ifelse(x1 > 0, nest$a$o, 0),
        ifelse(x1 > 0, around$o, 0),
        ifelse(x1 > 0, across["a", ], 0)
      )) {
        fit <- fitOf(bartcOf, argument, value, quote(handData))
        expect_error(
          predicted(fit, new),
          "has no value for the rows of 'newdata'",
          info = paste(argument, deparse(bartcOf), deparse(value))
        )
      }
      ## and what holds none is
      for (value in alist(
        cumsum(x1) * k,
        (x1 - mean(x1)) * coef(model)[2L],
        rates$k * x1,
        ## nor is a function of the user's asked what it holds
        pick(x1)
      )) {
        fit <- fitOf(bartcOf, argument, value, quote(handData))
        expect_length(predicted(fit, new[lacking]), 6L * handN)
      }
    }
  }
})

test_that("an argument that was not given can be assigned in what is handed on", {
  forward <- function(...) bartc(...)
  scaled <- function(by) {
    handFit(quote(forward(
      y,
      z,
      x1,
      data = handData,
      offset.rsp = {
        by <- 2
        by * x1
      }
    )))
  }
  byHand <- quote(bartc(y, z, x1, data = handData, offset.rsp = 2 * x1))
  expect_equal(handDraws(scaled()), handDraws(handFit(byHand)))
})

test_that("a term with a function written out in it is put on the rows of the fit", {
  data <- handData
  data$x2[c(4L, 9L)] <- NA
  whole <- handWhole
  whole$x2 <- data$x2
  rates <- list(v = handBeside$v)
  forward <- function(...) bartc(...)
  reorder <- function(object, ...) {
    object[rev(which(stats::complete.cases(object))), , drop = FALSE]
  }
  rows <- alist(
    omit = bartc(y, z, x2, data = data, na.action = na.omit),
    subset = bartc(y, z, x1, data = data, subset = g < 4),
    own = bartc(y, z, x2, data = data, na.action = reorder)
  )
  for (term in alist(
    mapply(function(a, b) a + b, 0 * x1, rates$v),
    mapply(function(a, b) a + b, 0 * x1, rates$v[seq_along(x1)]),
    sapply(rates$v[seq_along(x1)], function(p) {
      p
    })
  )) {
    for (expr in rows) {
      byHand <- expr
      byHand[[4L]] <- call("+", expr[[4L]], quote(v))
      byHand$data <- quote(whole)
      expr[[4L]] <- call("+", expr[[4L]], term)
      expect_by_hand(expr, byHand)
      expr[[1L]] <- quote(forward)
      expect_by_hand(expr, byHand)
    }
  }
  ## a name that a function assigns is its own, whatever the caller has of it
  a <- b <- lm(y ~ x1, handData)
  data$t <- whole$t <- data$x1 + 1
  term <- quote(vapply(
    x1,
    function(a) {
      b <- a
      b + 1
    },
    0
  ))
  for (bartcOf in alist(bartc, forward)) {
    for (expr in rows) {
      for (argument in c("offset.rsp", "group.by")) {
        expr[[1L]] <- bartcOf
        byHand <- expr
        byHand[[1L]] <- quote(bartc)
        expr[[argument]] <- bquote(z * .(term))
        byHand[[argument]] <- quote(z * t)
        if (argument == "group.by") {
          expr[[argument]] <- bquote(.(term) > 1)
          byHand[[argument]] <- quote(t > 1)
          expr$use.ranef <- byHand$use.ranef <- FALSE
        }
        expect_by_hand(expr, byHand)
        expr[[argument]] <- NULL
      }
    }
  }
  ## a treatment written so is the one in an offset
  expr <- quote(bartc(
    y,
    vapply(z, function(a) a + 0, 0),
    x1,
    data = data,
    offset.rsp = v * vapply(z, function(a) a + 0, 0)
  ))
  expr <- eval(parse(text = deparse(call("quote", expr)), keep.source = TRUE))
  v <- handBeside$v
  fit <- handFit(expr)
  of <- (fit$data.rsp@offset - fit$data.rsp@offset.test) * (2 * data$z - 1)
  expect_equal(of, v)
})

test_that("each form of a term that reads the caller's variables is fit and predicted as by hand", {
  ## one row for each state, so that the tables are as long as the data
  n <- 50L
  set.seed(4)
  complete <- data.frame(x1 = rnorm(n), x2 = rnorm(n), z = rep_len(0:1, n))
  complete$y <- complete$x1 + complete$z + rnorm(n)
  complete$id <- sample(n)
  complete$state <- state.abb[complete$id]
  complete$fst <- factor(complete$state)
  complete$letter <- substr(complete$state, 1L, 1L)
  data <- complete
  data$x2[c(4L, 9L)] <- NA

  ## tables, which new rows do not need
  abb <- state.abb
  area <- log(state.area)
  region <- state.region
  num <- rnorm(n)
  pop <- setNames(rnorm(n), state.abb)
  M <- cbind(a = rnorm(n), b = num)
  rownames(M) <- state.abb
  tabl <- data.frame(abb = abb, area = area)
  rate <- setNames(rnorm(26L), LETTERS)
  same <- list(num = num)
  model <- lm(y ~ x2, complete)
  k <- 2
  ## and what has a value for each row, some of it repeated
  v <- rnorm(n)
  one <- rep(1.5, n)
  block <- rep(0:1, each = n / 2)
  rates <- list(v = v, one = one, block = block)
  nest <- list(a = list(v = v))
  around <- list2env(list(v = v, block = block))
  across <- rbind(a = v)
  objects <- new.env()
  Held <- methods::setClass(
    "Held",
    methods::representation(value = "numeric"),
    where = objects
  )
  object <- Held(value = v)

  isTable <- alist(
    area[match(state, abb)],
    log(state.area)[match(state, state.abb)],
    state.area[match(state, state.abb)] / 1e5,
    pop[match(state, names(pop))],
    pop[match(state, abb)],
    region[match(state, abb)],
    tabl$area[match(state, tabl$abb)],
    sapply(state, function(s) area[abb == s]),
    vapply(id, function(i) num[i], 0),
    pop[state],
    unname(pop[state]),
    pop[as.character(fst)],
    rate[letter],
    num[id],
    num[51 - id],
    num[id] * x1,
    num[match(num[id], num)],
    M[id, 1],
    M[state, "b"],
    M[cbind(id, 2)],
    same$num[id],
    x1 - mean(v),
    one[id] * x1,
    coef(model)[2] * x1,
    sapply(x1, function(v) v + 1)
  )
  ## each with what it is by hand; 't' is num[id]
  isRead <- list(
    alist(v[seq_along(x1)], v),
    alist(rep_len(v, length(x1)), v),
    alist(head(v, length(x1)), v),
    alist(ifelse(x1 > 0, v[seq_along(x1)], 0), ifelse(x1 > 0, v, 0)),
    alist(vapply(seq_along(x1), function(i) v[i] + x1[i], 0), v + x1),
    alist(k * v + x1, 2 * v + x1),
    alist(one[seq_along(x1)] * x1, one * x1),
    alist(block[seq_along(x1)], block),
    alist(v[seq_along(x1)] + num[id], v + t)
  )
  isHeld <- list(
    alist(rates$v[seq_along(x1)], v),
    alist(rates$one[seq_along(x1)] * x1, one * x1),
    alist(rates$block[seq_along(x1)], block),
    alist(ifelse(x1 > 0, nest$a$v, 0), ifelse(x1 > 0, v, 0)),
    alist(ifelse(x1 > 0, around$v, 0), ifelse(x1 > 0, v, 0)),
    alist(ifelse(x1 > 0, around$block, 0), ifelse(x1 > 0, block, 0)),
    alist(ifelse(x1 > 0, across["a", ], 0), ifelse(x1 > 0, v, 0)),
    alist(object@value[seq_along(x1)], v),
    alist(mapply(function(a, b) a + b, x1, rates$v), x1 + v),
    alist(sapply(rates$v[seq_along(x1)], function(p) p), v)
  )
  terms <- c(
    lapply(isTable, function(term) {
      list(term = term, value = eval(term, complete), needs = "none")
    }),
    lapply(isRead, function(of) {
      list(term = of[[1L]], hand = of[[2L]], needs = "column")
    }),
    lapply(isHeld, function(of) {
      list(term = of[[1L]], hand = of[[2L]], needs = "refit")
    })
  )

  forward <- function(...) {
    abb <- area <- num <- pop <- M <- v <- one <- block <- rates <- NULL
    bartc(...)
  }
  reorder <- function(object, ...) {
    object[rev(which(stats::complete.cases(object))), , drop = FALSE]
  }
  fitOf <- function(bartcOf, argument, term, data, na.action) {
    expr <- quote(bartc(y, z, x1 + x2, keepTrees = TRUE))
    expr[[1L]] <- bartcOf
    if (argument == "confounders") {
      ## arithmetic is a term of its own in I()
      if (is.call(term) && deparse(term[[1L]]) %in% c("+", "-", "*", "/")) {
        term <- call("I", term)
      }
      expr[[4L]] <- bquote(x1 + x2 + .(term))
    } else {
      expr[[argument]] <- term
    }
    expr$data <- data
    expr$na.action <- na.action
    tryCatch(handFit(expr, parent.frame()), error = conditionMessage)
  }
  predicted <- function(fit, new) {
    tryCatch(
      as.vector(predict(fit, new, type = "mu.1")),
      error = conditionMessage
    )
  }
  rows <- c(3L, 30L, 12L, 41L, 8L, 22L, 17L)
  new <- complete[rows, ]
  for (of in terms) {
    ## new rows have other values than those that were fit
    beside <- data.frame(v = v, one = one, block = block, num = num, pop = pop)
    besideNew <- data.frame(
      v = v[rows] + 1,
      one = 2,
      block = 1 - block[rows],
      num = num[rows] - 1,
      pop = pop[rows] + 2
    )
    valueOn <- function(data, beside, rows) {
      if (of$needs == "none") {
        return(
          if (is.factor(of$value)) of$value[rows] else unname(of$value[rows])
        )
      }
      eval(of$hand, c(data, beside, list(t = num[data$id])))
    }
    value <- valueOn(complete, beside, seq_len(n))
    whole <- cbind(data, value = value)
    completeWhole <- cbind(complete, value = value)
    newWhole <- cbind(new, value = valueOn(new, besideNew, rows))
    actions <- alist(na.fail, na.omit, reorder)
    actions <- actions[c(TRUE, TRUE, of$needs == "column")]
    for (argument in c("confounders", if (is.numeric(value)) "offset.rsp")) {
      for (na.action in actions) {
        isWhole <- identical(na.action, quote(na.fail))
        byHand <- fitOf(
          quote(bartc),
          argument,
          quote(value),
          if (isWhole) quote(completeWhole) else quote(whole),
          na.action
        )
        for (bartcOf in alist(bartc, forward)) {
          info <- paste(
            c(argument, na.action, bartcOf, of$term),
            collapse = " "
          )
          fit <- fitOf(
            bartcOf,
            argument,
            of$term,
            if (isWhole) quote(complete) else quote(data),
            na.action
          )
          if (is.character(fit)) {
            fail(paste(info, fit))
            next
          }
          expect_equal(handDraws(fit), handDraws(byHand), info = info)
          is <- predicted(byHand, newWhole)
          if (of$needs == "none") {
            expect_equal(predicted(fit, new), is, info = info)
          } else {
            expect_match(
              predicted(fit, new),
              "has no value for the rows of 'newdata'",
              info = info
            )
          }
          if (of$needs == "column") {
            asked <- intersect(names(besideNew), all.vars(of$hand))
            newRows <- cbind(new, besideNew[asked])
            expect_equal(predicted(fit, newRows), is, info = info)
          }
        }
      }
    }
  }
})

test_that("a table or a number is read from new rows that have a column of its name", {
  n <- 50L
  set.seed(4)
  data <- data.frame(x1 = rnorm(n), x2 = rnorm(n), z = rep_len(0:1, n))
  data$y <- data$x1 + data$z + rnorm(n)
  data$id <- sample(n)
  data$state <- state.abb[data$id]
  num <- rnorm(n)
  v <- rnorm(n)
  abb <- state.abb
  area <- log(state.area)
  tabl <- list(area = area)
  k <- 2
  forward <- function(...) {
    num <- v <- abb <- area <- tabl <- k <- NULL
    bartc(...)
  }
  new <- data[n:1, ]
  row.names(new) <- NULL
  other <- new
  other$num <- rev(num) + 1
  other$v <- v + 1
  other$area <- area / 2
  other$k <- 3
  terms <- alist(
    num[id],
    x1 - mean(v),
    k * x1,
    area[match(state, abb)],
    tabl$area[id] + num[id],
    sapply(state, function(s) area[abb == s]),
    vapply(id, function(i) num[i], 0)
  )
  predicted <- function(fit, new) as.vector(predict(fit, new, type = "mu.1"))
  for (term in terms) {
    valueOn <- function(rows) unname(eval(term, rows, environment(forward)))
    whole <- cbind(data, value = valueOn(data))
    ## a confounder that is no column is the fits' own to read
    isColumn <- as.character(term[[1L]]) %in% c("sapply", "vapply")
    for (argument in c("offset.rsp", if (isColumn) "confounders")) {
      callOf <- function(bartcOf, term, data) {
        expr <- quote(bartc(y, z, x1 + x2, keepTrees = TRUE))
        expr[[1L]] <- bartcOf
        expr$data <- data
        if (argument == "confounders") {
          expr[[4L]] <- bquote(x1 + x2 + .(term))
        } else {
          expr[[argument]] <- term
        }
        expr
      }
      byHand <- handFit(callOf(quote(bartc), quote(value), quote(whole)))
      for (bartcOf in alist(bartc, forward)) {
        info <- paste(c(argument, bartcOf, term), collapse = " ")
        fit <- handFit(callOf(bartcOf, term, quote(data)))
        expect_equal(handDraws(fit), handDraws(byHand), info = info)
        for (rows in list(new, other)) {
          expect_equal(
            predicted(fit, rows),
            predicted(byHand, cbind(rows, value = valueOn(rows))),
            info = info
          )
        }
      }
    }
  }
  ## and what has to be in them, where the offset assigns or is handed on whole
  for (term in alist(
    {
      v <- 2 * v
      v + x1
    },
    matrix(v) * k
  )) {
    whole <- cbind(data, value = as.vector(eval(term, data, new.env())))
    byHand <- handFit(quote(
      bartc(y, z, x1, data = whole, offset.rsp = value, keepTrees = TRUE)
    ))
    rows <- cbind(other, value = as.vector(eval(term, other)))
    for (bartcOf in alist(bartc, forward)) {
      expr <- quote(bartc(y, z, x1, data = data, keepTrees = TRUE))
      expr[[1L]] <- bartcOf
      expr$offset.rsp <- term
      fit <- handFit(expr)
      expect_equal(handDraws(fit), handDraws(byHand))
      expect_equal(predicted(fit, other), predicted(byHand, rows))
      expect_error(
        predicted(fit, new),
        "'offset.rsp' has no value for the rows of 'newdata', which lacks 'v'",
        fixed = TRUE
      )
    }
  }
})

test_that("a variable read both as itself and as a table is that of the new rows in both places", {
  n <- 50L
  set.seed(4)
  data <- data.frame(x1 = rnorm(n), x2 = rnorm(n), z = rep_len(0:1, n))
  data$y <- data$x1 + data$z + rnorm(n)
  data$id <- sample(n)
  num <- rnorm(n)
  forward <- function(...) {
    num <- NULL
    bartc(...)
  }
  new <- transform(data[1:7, ], id = 7:1)
  other <- cbind(new, num = rnorm(7L))
  predicted <- function(fit, new) as.vector(predict(fit, new, type = "mu.1"))
  for (term in alist(
    I(num + num[id]),
    I(num[id] + num[seq_along(x1)]),
    num + num[id]
  )) {
    valueOn <- function(rows) as.vector(eval(call("I", term), rows))
    ## two terms are each of them
    isTwo <- identical(term[[1L]], quote(`+`))
    whole <- cbind(data, value = valueOn(data), num = num)
    whole$looked <- num[data$id]
    newWhole <- cbind(other, value = valueOn(other))
    newWhole$looked <- other$num[other$id]
    for (argument in c("confounders", "offset.rsp")) {
      callOf <- function(bartcOf, term, data) {
        expr <- quote(bartc(y, z, x1 + x2, keepTrees = TRUE))
        expr[[1L]] <- bartcOf
        if (argument == "confounders") {
          expr[[4L]] <- bquote(x1 + x2 + .(term))
        } else {
          expr[[argument]] <- term
        }
        expr$data <- data
        expr
      }
      asColumn <- if (isTwo && argument == "confounders") {
        quote(num + looked)
      } else {
        quote(value)
      }
      byHand <- handFit(callOf(quote(bartc), asColumn, quote(whole)))
      for (bartcOf in alist(bartc, forward)) {
        info <- paste(c(argument, bartcOf, term), collapse = " ")
        fit <- handFit(callOf(bartcOf, term, quote(data)))
        expect_equal(handDraws(fit), handDraws(byHand), info = info)
        expect_error(
          predicted(fit, new),
          "has no value for the rows of 'newdata'.*'num'",
          info = info
        )
        expect_equal(
          predicted(fit, other),
          predicted(byHand, newWhole),
          info = info
        )
      }
    }
  }
})

## data whose controls alone have g of 5, and new rows of it, whose first have no
## id; 'v' has a value for each row that is fit
rowsData <- local({
  set.seed(4)
  n <- 50L
  data <- data.frame(x1 = rnorm(n), x2 = rnorm(n), g = rep_len(1:5, n))
  data$z <- ifelse(data$g == 5, 0, rep_len(0:1, n))
  data$y <- data$x1 + data$z + rnorm(n)
  data$id <- sample(n)
  data
})
rowsNew <- transform(rowsData[50:1, ], id = replace(id, 1:3, NA), v = x2 + 1)
row.names(rowsNew) <- NULL
rowsV <- rowsData$x2^2
rowsWhole <- cbind(rowsData, v = rowsV)

## the calls with 'term' at each place that a model of the analysis reads it
callsWith <- function(term) {
  if (is.call(term) && identical(term[[1L]], quote(`+`))) {
    term <- call("I", term)
  }
  confounders <- bquote(x1 + x2 + .(term))
  calls <- list(
    bart = list(confounders = confounders, method.trt = "bart"),
    glm = list(confounders = confounders, method.trt = "glm"),
    offset = list(offset.rsp = term, method.trt = "none"),
    glmOffset = list(offset.trt = term, method.trt = "glm"),
    list = list(args.rsp = call("list", offset = term), method.trt = "none")
  )
  if (
    requireNamespace("stan4bart", quietly = TRUE) &&
      requireNamespace("lme4", quietly = TRUE)
  ) {
    slope <- bquote(x1 + (0 + .(term) | g))
    calls <- c(
      calls,
      list(
        parametric = list(parametric = term, method.trt = "bart"),
        slope = list(parametric = slope, method.trt = "none"),
        glmer = list(
          confounders = confounders,
          group.by = quote(g),
          method.trt = "glm"
        )
      )
    )
  }
  lapply(calls, function(arguments) {
    if (is.null(arguments$confounders)) {
      arguments$confounders <- quote(x1 + x2)
    }
    arguments$keepTrees <- TRUE
    as.call(c(quote(bartc), quote(y), quote(z), arguments))
  })
}
rowsFit <- function(call, data, env = parent.frame()) {
  call$data <- data
  handFit(call, env)
}
rowsPredicted <- function(fit, new) {
  types <- c("mu.1", if (!is.null(fit$fit.trt)) "p.score")
  lapply(types, function(type) {
    set.seed(3L)
    ## a term that is another's values leaves glm a design of lower rank
    suppressWarnings(as.vector(predict(fit, new, type = type)))
  })
}

test_that("a value for each row that was fit is asked for or refused at predict, however it is found", {
  outside <- c("v", "named")
  on.exit(rm(list = outside, envir = globalenv()))
  assign("v", rowsV, globalenv())
  assign("named", "v", globalenv())
  tv <- t(rowsV)
  days <- as.POSIXlt(as.Date("2020-01-01") + rowsData$id)
  layers <- array(rowsV, c(50L, 1L, 1L))
  terms <- alist(
    v = get("v", mode = "numeric"),
    v = get(named),
    v = cumsum(v),
    layers = layers[, 1, 1],
    days = days$yday,
    ifelse(x1 > 0, globalenv()$v, 0),
    ifelse(x1 > 0, get("v", globalenv()), 0),
    ifelse(x1 > 0, tv[1, ], 0),
    x1 + rep(0:1, each = 25)
  )
  if (requireNamespace("Matrix", quietly = TRUE)) {
    stored <- methods::as(rowsV, "sparseVector")
    terms <- c(terms, alist(stored = as.vector(stored)))
  }
  for (i in seq_along(terms)) {
    calls <- callsWith(terms[[i]])
    values <- eval(terms[[i]], rowsData)
    byHand <- callsWith(quote(value))
    whole <- cbind(rowsData, value = values)
    name <- names(terms)[i]
    for (where in names(calls)) {
      info <- paste(where, deparse1(terms[[i]]))
      fit <- rowsFit(calls[[where]], quote(rowsData))
      expect_equal(
        handDraws(fit),
        handDraws(rowsFit(byHand[[where]], quote(whole))),
        info = info
      )
      for (rows in list(rowsNew, rowsNew[1:7, ])) {
        expect_error(
          rowsPredicted(fit, rows[names(rows) != "v"]),
          paste0("has no value for the rows of 'newdata'.*", name),
          info = info
        )
      }
    }
  }
})

test_that("a function of the user's is run on the new rows and believed, but not what is written beside it", {
  v <- rowsV
  own <- function(x) ifelse(x > 0, rep_len(rowsV, length(x)), 0)
  kept <- list(own = own)
  places <- c("offset", "glmOffset", "list", "parametric", "slope")
  lacks <- rowsNew[names(rowsNew) != "v"]
  for (term in alist(own(x1), kept$own(x1), sapply(x1, own))) {
    calls <- callsWith(term)
    byHand <- callsWith(quote(value))
    whole <- cbind(rowsData, value = eval(term, rowsData))
    for (where in intersect(names(calls), places)) {
      info <- paste(where, deparse1(term))
      fit <- rowsFit(calls[[where]], quote(rowsData))
      column <- rowsFit(byHand[[where]], quote(whole))
      expect_equal(handDraws(fit), handDraws(column), info = info)
      expect_equal(
        rowsPredicted(fit, lacks),
        rowsPredicted(column, cbind(lacks, value = eval(term, lacks))),
        info = info
      )
    }
  }
  calls <- callsWith(quote(I(own(x1) * v)))
  for (where in intersect(names(calls), places)) {
    fit <- rowsFit(calls[[where]], quote(rowsData))
    for (rows in list(lacks, lacks[1:7, ])) {
      expect_error(rowsPredicted(fit, rows), "'v'", info = where)
    }
  }
})

test_that("what a function of the user's is given is believed with it", {
  scaled <- function(x, by) (x - mean(by)) / sd(by)
  rankAmong <- function(x, by) ecdf(by)(x)
  lookUp <- function(g, table) unname(table[as.character(g)])
  lookIn <- function(g, table) table$value[match(g, table$g)]
  hinges <- function(x, k) vapply(x, function(u) sum(pmax(u - k, 0)), 0)
  byName <- stats::setNames(rowsV, seq_along(rowsV))
  byRow <- data.frame(g = rev(seq_along(rowsV)), value = rowsV)
  knots <- sort(rowsV)
  new <- transform(rowsNew, id = rowsData$id)
  for (term in alist(
    scaled(x1, rowsData$x1),
    rankAmong(x1, rowsData$x1),
    lookUp(id, byName),
    lookIn(id, byRow),
    hinges(x1, knots),
    (function(x, by) x - mean(by))(x1, rowsData$x1)
  )) {
    calls <- callsWith(term)
    byHand <- callsWith(quote(value))
    whole <- cbind(rowsData, value = eval(term, rowsData))
    for (where in names(calls)) {
      info <- paste(where, deparse1(term))
      fit <- rowsFit(calls[[where]], quote(rowsData))
      column <- rowsFit(byHand[[where]], quote(whole))
      expect_equal(handDraws(fit), handDraws(column), info = info)
      for (rows in list(new, new[1:7, ])) {
        expect_equal(
          rowsPredicted(fit, rows),
          rowsPredicted(column, cbind(rows, value = eval(term, rows))),
          info = info
        )
      }
    }
  }
})

test_that("a call given as an equation is run once to see whether it gives one", {
  runs <- 0L
  counted <- function(x) {
    runs <<- runs + 1L
    x
  }
  skip_if_not_installed("stan4bart")
  fit <- rowsFit(
    quote(bartc(y, z, x2, parametric = counted(x1), method.trt = "none")),
    quote(rowsData)
  )
  expect_lte(runs, 4L)
  ## and one that does is still read as it
  made <- function() {
    runs <<- runs + 1L
    ~x1
  }
  expect_equal(
    handDraws(rowsFit(quote(bartc(y, z, x2, made())), quote(rowsData))),
    handDraws(rowsFit(quote(bartc(y, z, x2, x1)), quote(rowsData)))
  )
})

test_that("a confounder that calls a function of the user's is a column of what it gives, on new rows too", {
  v <- rowsV
  sq <- function(x) x^2
  own <- function(x) x * rep_len(v, length(x))
  kept <- list(own = own)
  level <- function(x) factor(ifelse(x > 0.5, "hi", ifelse(x < 0, "lo", "mid")))
  both <- function(x) cbind(a = x, b = x^2)
  lacks <- rowsNew[names(rowsNew) != "v"]
  scaling <- poly(sq(rowsData$x1), 2)
  onNew <- function(term, rows) {
    if (term[[1L]] == "poly") {
      ## its constants are those of the rows that were fit
      return(predict(scaling, sq(rows$x1)))
    }
    eval(term, rows)
  }
  calls <- alist(
    bart = bartc(y, z, x2 + TERM),
    glm = bartc(y, z, x2 + TERM, method.trt = "glm"),
    bcf = bartc(y, z, x2 + TERM, method.trt = "none", method.rsp = "bcf"),
    rsp = bartc(y, z, x2, args.rsp = list(confounders = x2 + TERM)),
    trt = bartc(y, z, x2, args.trt = list(confounders = x2 + TERM))
  )
  for (term in alist(
    sq(x1),
    own(x1),
    kept$own(x1),
    log(sq(x1) + 1),
    sapply(x1, sq),
    poly(sq(x1), 2),
    level(x1),
    both(x1)
  )) {
    whole <- rowsData
    whole$value <- eval(term, rowsData)
    for (where in names(calls)) {
      info <- paste(where, deparse1(term))
      withTerm <- function(term) {
        call <- eval(bquote(substitute(.(calls[[where]]), list(TERM = term))))
        call$keepTrees <- if (where != "bcf") TRUE
        call
      }
      fit <- rowsFit(withTerm(term), quote(rowsData))
      byHand <- rowsFit(withTerm(quote(value)), quote(whole))
      expect_equal(handDraws(fit), handDraws(byHand), info = info)
      if (where == "bcf") {
        next
      }
      for (rows in list(lacks, lacks[7:1, ])) {
        withValue <- rows
        withValue$value <- onNew(term, rows)
        expect_equal(
          rowsPredicted(fit, rows),
          rowsPredicted(byHand, withValue),
          info = info
        )
      }
    }
  }
  fit <- rowsFit(quote(bartc(y, z, sq(x1) + both(x1))), quote(rowsData))
  expect_true(all(
    c("sq(x1)", "both(x1).a", "both(x1).b") %in% colnames(fit$data.rsp@x)
  ))
  ## in both equations of a model it is one column, whichever list has it
  whole <- cbind(rowsData, value = sq(rowsData$x1))
  withValue <- cbind(lacks[7:1, ], value = sq(lacks$x1[7:1]))
  for (expr in if (requireNamespace("stan4bart", quietly = TRUE)) {
    alist(
      bartc(y, z, x2 + TERM, parametric = TERM),
      bartc(y, z, x2, parametric = TERM, args.trt = list(confounders = TERM)),
      bartc(y, z, x2 + TERM, parametric = x1 + (0 + TERM | g)),
      bartc(y, z, x2, args.rsp = list(confounders = TERM, parametric = TERM))
    )
  }) {
    expr$keepTrees <- TRUE
    withTerm <- function(term) {
      eval(bquote(substitute(.(expr), list(TERM = term))))
    }
    fit <- rowsFit(withTerm(quote(sq(x1))), quote(rowsData))
    byHand <- rowsFit(withTerm(quote(value)), quote(whole))
    expect_equal(handDraws(fit), handDraws(byHand), info = deparse1(expr))
    expect_equal(
      rowsPredicted(fit, lacks[7:1, ]),
      rowsPredicted(byHand, withValue),
      info = deparse1(expr)
    )
  }
  ## what the formula names beside the function is still asked for
  fit <- rowsFit(
    quote(bartc(y, z, x2 + I(own(x1) * v), keepTrees = TRUE)),
    quote(rowsData)
  )
  expect_error(rowsPredicted(fit, lacks), "'v'")
  ## one that gives a value for each row that was fit says so on others
  shift <- function(x, by) by + x[1L]
  other <- v
  fit <- rowsFit(
    quote(bartc(y, z, x2 + shift(x1, other), keepTrees = TRUE)),
    quote(rowsData)
  )
  for (type in c("mu", "p.score")) {
    expect_error(
      predict(fit, lacks[7:1, ], type = type),
      "^'shift\\(x1, other\\)' gives 50 values for 7 rows$"
    )
  }
})

test_that("the effect of a confounder that has the treatment in a function of the user's is that worked out by hand", {
  v <- rowsV
  times <- function(x, z) x * v * z
  x <- with(rowsData, cbind(x1^2, x1 * v * z, z))
  flipped <- with(rowsData, cbind(x1^2, x1 * v * (1 - z), 1 - z))
  sq <- function(x) x^2
  for (term in alist(I(times(x1, 1) * z), times(x1, z))) {
    fit <- rowsFit(
      bquote(bartc(y, z, sq(x1) + .(term), method.trt = "none")),
      quote(rowsData)
    )
    ## the response model's own settings, on the columns made above
    direct <- fit$fit.rsp$call
    direct$formula <- x
    direct$data <- rowsData$y
    direct$test <- flipped
    direct <- suppressWarnings(suppressMessages(eval(direct)))
    observed <- extract(direct, "ev", combineChains = TRUE)
    other <- extract(direct, "ev", sample = "test", combineChains = TRUE)
    sign <- rep(2 * rowsData$z - 1, each = nrow(observed))
    expect_equal(
      as.vector(extract(fit, "icate", "all")),
      as.vector((observed - other) * sign),
      info = deparse1(term)
    )
  }
})

test_that("a value for each row that was fit, which none of them reads, is asked for by the new rows that do", {
  v <- rowsV
  kept <- list(v = rowsV)
  across <- t(rowsV)
  asked <- "'v' has one value for each training row and none for new rows; add a column 'v' to the new rows"
  terms <- alist(
    v = ifelse(is.na(id), v, x1),
    v = ifelse(is.na(id), sapply(seq_along(x1), function(i) v[i]), x1),
    kept = ifelse(is.na(id), kept$v, x1),
    across = ifelse(is.na(id), across[1, ], x1)
  )
  lacks <- rowsNew[names(rowsNew) != "v"]
  for (i in seq_along(terms)) {
    calls <- callsWith(terms[[i]])
    for (where in names(calls)) {
      info <- paste(where, deparse1(terms[[i]]))
      fit <- rowsFit(calls[[where]], quote(rowsData))
      byHand <- rowsFit(callsWith(quote(x1 + 0))[[where]], quote(rowsData))
      name <- names(terms)[i]
      for (rows in list(lacks, lacks[1:7, ])) {
        expect_error(
          rowsPredicted(fit, rows),
          if (name == "v") asked else paste0("'", name, "' has values for the"),
          fixed = TRUE,
          info = info
        )
      }
      ## the rows that do not read it need nothing
      expect_equal(
        rowsPredicted(fit, lacks[4:9, ]),
        rowsPredicted(byHand, lacks[4:9, ]),
        info = info
      )
      if (name == "v") {
        read <- rowsNew
        read$term <- ifelse(is.na(read$id), read$v, read$x1)
        whole <- cbind(rowsData, term = rowsData$x1 + 0)
        byHand <- rowsFit(callsWith(quote(term))[[where]], quote(whole))
        expect_equal(
          rowsPredicted(fit, rowsNew),
          rowsPredicted(byHand, read),
          info = info
        )
      }
    }
  }
})

test_that("a value for each row that only the rows at the other treatment read is theirs", {
  v <- rowsV
  term <- quote(ifelse(z == 1 & g == 5, v, x1))
  ## the treatment model reads no treatment
  calls <- callsWith(term)
  calls <- calls[intersect(names(calls), c("bart", "offset", "list", "slope"))]
  for (where in names(calls)) {
    call <- calls[[where]]
    call$method.trt <- "none"
    fit <- rowsFit(call, quote(rowsData))
    byHand <- rowsFit(call, quote(rowsWhole))
    expect_equal(handDraws(fit), handDraws(byHand), info = where)
    expect_error(
      rowsPredicted(fit, rowsNew[names(rowsNew) != "v"]),
      "'v'",
      info = where
    )
    expect_equal(
      rowsPredicted(fit, rowsNew),
      rowsPredicted(byHand, rowsNew),
      info = where
    )
  }
})

test_that("a treatment and groups written with the caller's variables are read as the fit read them", {
  v <- rowsV
  k <- 1
  lacks <- rowsNew[names(rowsNew) != "v"]
  asked <- "'v' has one value for each training row"
  ofGroup <- quote(bartc(y, z, x1, data = rowsData, method.trt = "none"))
  ofGroup$use.ranef <- FALSE
  ofTreatment <- quote(
    bartc(y, confounders = x1, data = rowsData, method.trt = "none")
  )
  predicted <- function(fit, rows) as.vector(predict(fit, rows, type = "mu"))
  for (reads in c(TRUE, FALSE)) {
    ofGroup$group.by <- if (reads) {
      quote(ifelse(is.na(id), v > 1, g > k))
    } else {
      quote(ifelse(is.na(id), FALSE, v > g / 5))
    }
    ofTreatment$treatment <- if (reads) {
      quote(ifelse(is.na(id), v > 0, x2 > k - 1))
    } else {
      quote(x2 > v - k)
    }
    for (call in list(ofGroup, ofTreatment)) {
      call$keepTrees <- TRUE
      fit <- handFit(call)
      byHand <- call
      byHand$data <- quote(rowsWhole)
      byHand <- handFit(byHand)
      is <- predicted(byHand, rowsNew)
      expect_equal(predicted(fit, rowsNew), is)
      for (rows in list(lacks, lacks[1:7, ])) {
        expect_error(
          predicted(fit, rows),
          if (reads) asked else "by = .* v > g/5|'v', which the treatment"
        )
      }
      ## one number is the fit's
      k <- 5
      expect_equal(predicted(fit, rowsNew), is)
      k <- 1
    }
  }
})

test_that("an offset given to predict replaces one that some new row cannot evaluate, for every row", {
  v <- rowsV
  fit <- handFit(quote(bartc(
    y,
    z,
    x1,
    data = rowsData,
    offset.rsp = ifelse(is.na(id), v, x2),
    method.trt = "none",
    keepTrees = TRUE
  )))
  predicted <- function(rows, ...) {
    predict(fit, rows, type = "mu.1", ...)
  }
  rows <- transform(rowsNew[1:4, ], id = c(NA, 2:4), v = NULL)
  whole <- transform(rows, id = 1:4)
  own <- rep(rows$x2, each = nrow(predicted(whole)))
  expect_equal(predicted(whole, offset = 1), predicted(whole) + 1)
  expect_equal(predicted(rows, offset = 1), predicted(whole) - own + 1)
  expect_error(
    predicted(rows),
    "'v' .*give predict an 'offset' to use in its place"
  )
})

test_that("a number that a confounder of a glm propensity model reads is the fit's", {
  k <- 2
  call <- quote(bartc(y, z, x1 + I(x2 * k), data = rowsData, keepTrees = TRUE))
  call$method.trt <- "glm"
  fit <- handFit(call)
  is <- predict(fit, rowsNew, type = "p.score")
  k <- 3
  expect_equal(predict(fit, rowsNew, type = "p.score"), is)
  expect_equal(
    predict(fit, cbind(rowsNew, k = 2), type = "p.score"),
    is
  )
  expect_false(isTRUE(all.equal(
    predict(fit, cbind(rowsNew, k = 3), type = "p.score"),
    is
  )))
})

test_that("values that repeat do not make a table of a variable", {
  for (n in c(2:7, 60L)) {
    set.seed(n)
    data <- data.frame(x = rnorm(n), id = sample(n))
    for (v in list(
      rnorm(n),
      rep_len(0:1, n),
      rep(0:1, c(n %/% 2L, n - n %/% 2L)),
      replace(numeric(n), n, 1),
      rep(1, n),
      rep_len(c("a", "b"), n),
      factor(rep_len(c("a", "b"), n))
    )) {
      env <- environment()
      info <- paste(n, paste(head(v), collapse = " "))
      is <- variableRoles(quote(v[id]), data, env)
      expect_identical(is$beside, character(), info = info)
      expect_identical(is$tables, "v", info = info)
      for (expr in alist(
        v[seq_along(x)],
        v[rev(seq_along(x))],
        ifelse(x > -Inf, v[seq_along(x)], 0)
      )) {
        is <- variableRoles(expr, data, env)
        expect_identical(is$beside, "v", info = paste(info, deparse(expr)))
        expect_length(is$tables, 0L)
      }
    }
  }
})

test_that("predict needs no treatment for an offset that is written with it", {
  fit <- handFit(quote(
    bartc(y, z, x1, data = handData, offset.rsp = z * x2, keepTrees = TRUE)
  ))
  for (type in c("mu.0", "mu.1")) {
    expect_equal(
      predict(fit, handData[c("x1", "x2")], type = type),
      predict(fit, handData, type = type)
    )
  }
})

test_that("a term of all the rows has its values from before rows are left out, at both treatments", {
  v <- handBeside$v
  data <- transform(handData, x3 = x2, yLost = y)
  data$x3[c(4L, 9L, 34L)] <- NA
  data$yLost[c(5L, 18L)] <- NA
  terms <- alist(
    I(x1 - mean(x1)),
    scale(x1)[, 1L],
    cut(x1, 4L),
    ave(x1, g),
    as.numeric(factor(g)),
    rank(x1),
    v[rank(x1)],
    v[order(x2)],
    v[rev(seq_along(x1))],
    vapply(seq_along(x1), function(i) mean(v[seq_len(i)]), 0),
    I(z * (x1 - mean(x1))),
    I(z * scale(x1)),
    I(z * poly(x1, 1)),
    ifelse(z == 1, scale(x1), 0),
    I(z * x1 / sd(x1)),
    I(if (sd(x1) > 0) z * x1 else z),
    I(z * v / sd(v))
  )
  ## the part of each of the last seven without the treatment
  parts <- alist(
    x1 - mean(x1),
    as.vector(scale(x1)),
    poly(x1, 1)[, 1L],
    as.vector(scale(x1)),
    x1 / sd(x1),
    x1,
    v / sd(v)
  )
  calls <- alist(
    subset = bartc(y, z, x3, data = data, subset = x1 > 0 & g != 2),
    na.omit = bartc(y, z, x3, data = data, na.action = na.omit),
    lost = bartc(yLost, z, x3, data = data, subset = x1 > -1)
  )
  for (term in terms) {
    byHand <- quote(h)
    data$h <- eval(term, data)
    if ("z" %in% all.vars(term)) {
      data$h <- eval(parts[[1L]], data)
      parts <- parts[-1L]
      byHand <- quote(I(z * h))
    }
    for (expr in calls) {
      as <- expr
      expr[[4L]] <- bquote(x3 + .(term))
      as[[4L]] <- bquote(x3 + .(byHand))
      expect_by_hand(expr, as)
    }
  }
  ## a part, or a term, that reads a caller's v that another makes a column
  data$h1 <- v
  data$h2 <- data$x1 / sd(v)
  for (expr in calls) {
    as <- expr
    expr[[4L]] <- quote(x3 + v + I(x1 / sd(v)))
    as[[4L]] <- quote(x3 + h1 + h2)
    expect_by_hand(expr, as)
  }
  ## a part of several numbers, which predict computes on the new rows
  cuts <- quantile(data$x1, 1:3 / 4)
  new <- transform(handWhole[1:7, ], x1 = rev(x1))
  for (terms in list(
    alist(
      findInterval(z * x1, quantile(x1, 1:3 / 4)),
      findInterval(z * x1, cuts)
    ),
    alist(
      as.numeric(cut(z * x1, c(-9, quantile(x1, 1:3 / 4), 9))),
      as.numeric(cut(z * x1, c(-9, cuts, 9)))
    )
  )) {
    for (expr in calls) {
      as <- expr
      expr[[4L]] <- bquote(x3 + .(terms[[1L]]))
      as[[4L]] <- bquote(x3 + .(terms[[2L]]))
      expect_by_hand(expr, as)
    }
    all <- bquote(bartc(y, z, x2 + .(terms[[1L]]), data = data))
    all$keepTrees <- TRUE
    omit <- all
    omit$na.action <- quote(na.omit)
    expect_equal(
      predict(handFit(omit), new, type = "mu.1"),
      predict(handFit(all), new, type = "mu.1")
    )
  }
  ## what a row's own values give, or poly keeps, needs no column
  fit <- handFit(quote(bartc(
    y,
    z,
    log(x1) + poly(x2, 2),
    data = data,
    subset = x1 > 0,
    method.trt = "glm"
  )))
  expect_identical(
    names(coef(fit$fit.trt)),
    c("(Intercept)", "log(x1)", paste0("poly(x2, 2)", 1:2))
  )
  ## new rows have their own
  fit <- handFit(quote(bartc(
    y,
    z,
    x2 + I(x1 - mean(x1)) + v[order(x2)],
    data = data,
    subset = x1 > 0,
    keepTrees = TRUE
  )))
  new <- transform(handWhole[1:7, ], x1 = rev(x1), v = v + 1)
  data$h1 <- data$x1 - mean(data$x1)
  data$h2 <- v[order(data$x2)]
  byHand <- handFit(quote(bartc(
    y,
    z,
    x2 + h1 + h2,
    data = data,
    subset = x1 > 0,
    keepTrees = TRUE
  )))
  newByHand <- transform(new, h1 = x1 - mean(x1), h2 = v[order(x2)])
  for (type in c("mu.0", "icate")) {
    expect_equal(
      predict(fit, new, type = type),
      predict(byHand, newByHand, type = type)
    )
  }
  expect_error(
    predict(fit, new[names(new) != "v"], type = "mu.0"),
    "the fit's 'v' has no value for the rows of 'newdata'",
    fixed = TRUE
  )
  fit <- handFit(quote(bartc(
    y,
    z,
    x2 + I(poly(x1, 2)[, 2L]),
    data = data,
    subset = x1 > 0,
    keepTrees = TRUE
  )))
  expect_error(
    predict(fit, new[1L, ], type = "mu.0"),
    "'degree' must be less than number of unique points",
    fixed = TRUE
  )

  skip_if_not_installed("lme4")
  skip_if_not_installed("stan4bart")
  for (term in alist(
    I(x1 - mean(x1)),
    I(z * (x1 - mean(x1))),
    I(z * scale(x1)),
    I(z * x1 / sd(x1))
  )) {
    data$h <- as.vector(switch(
      deparse1(term),
      "I(z * scale(x1))" = scale(data$x1),
      "I(z * x1/sd(x1))" = data$x1 / sd(data$x1),
      data$x1 - mean(data$x1)
    ))
    expr <- quote(bartc(yLost, z, x2, data = data, subset = x1 > -1))
    as <- expr
    expr$parametric <- term
    as$parametric <- if ("z" %in% all.vars(term)) quote(I(z * h)) else quote(h)
    expect_by_hand(expr, as)
  }
})

test_that("a cut at the mean is that of all the rows whatever the na.action leaves", {
  data <- handData
  data$h <- as.numeric(data$x1 > mean(data$x1))
  dropOutliers <- function(object, ...) {
    object[object$x1 < quantile(object$x1, 0.8), , drop = FALSE]
  }
  expect_by_hand(
    quote(bartc(
      y,
      z,
      x1 + as.numeric(x1 > mean(x1)),
      data = data,
      na.action = dropOutliers
    )),
    quote(bartc(y, z, x1 + h, data = data, na.action = dropOutliers))
  )
})

test_that("a term that reads the treatment of other rows stops", {
  data <- transform(handData, l = z == 1, yLost = y)
  data$yLost[c(5L, 18L)] <- NA
  data$f <- factor(ifelse(data$l, "treated", "control"))
  says <- "its value in a row depends on the treatment of other rows, as mean("
  refused <- function(expr) expect_error(handFit(expr), says, fixed = TRUE)
  for (term in alist(
    I((z - mean(z)) * x1),
    I(z - mean(z)),
    I((z - mean(z)) * x1 + rnorm(length(z))),
    rank(z * x1),
    ave(z, g > 2),
    ave(x1, z)
  )) {
    refused(bquote(bartc(y, z, x1 + .(term), data = data)))
    refused(bquote(bartc(y, z, x1 + .(term), data = data[data$x1 > 0, ])))
  }
  refused(quote(bartc(y, l, I((l - mean(l)) * x1), data = data)))
  refused(quote(bartc(
    y,
    f,
    x2 + I(((f == "treated") - mean(f == "treated")) * x1),
    data = data
  )))
  refused(quote(bartc(
    y,
    z == 1,
    I(((z == 1) - mean(z == 1)) * x1),
    data = data,
    subset = x1 > 0
  )))
  ## what is the same whoever else is treated is a term like any other
  for (term in alist(
    factor(z),
    interaction(z, g),
    I(z * x1 + rnorm(60)),
    I(z * x1 / max(z)),
    I(z * x1 / sd(x1))
  )) {
    fit <- handFit(bquote(bartc(
      y,
      z,
      x1 + .(term),
      data = data,
      na.action = na.omit
    )))
    expect_s3_class(fit, "bartcFit")
  }
  expect_by_hand(
    quote(bartc(y, z, x1 + scale(z, scale = FALSE), data = data)),
    bquote(bartc(y, z, x1 + I(z - .(mean(data$z))), data = data))
  )

  skip_if_not_installed("lme4")
  skip_if_not_installed("stan4bart")
  refused(quote(bartc(
    yLost,
    z,
    x2,
    parametric = I((z - mean(z)) * x1),
    data = data
  )))
})

test_that("a table with labels that are also the name of a column is looked up in", {
  data <- transform(handData, g = factor(letters[g]), b = x2)
  tab <- data.frame(value = c(0.1, 0.4, 2, 1), g = letters[1:4])
  data$h <- tab$value[data$g]
  expect_by_hand(
    quote(bartc(y, z, x1 + tab$value[g], data = data)),
    quote(bartc(y, z, x1 + h, data = data))
  )
})

test_that("a term has its values from before an 'na.action' leaves rows out, whichever these are", {
  n <- 80L
  data <- data.frame(visits = rep_len(0:4, n), x1 = rnorm(n))
  data$site <- letters[data$visits + 1L]
  data$z <- rbinom(n, 1L, 0.4)
  data$y <- 3 * data$visits + 2 * data$z + rnorm(n, 0, 0.3)
  ## those with no visits are the ones left out
  data$dose <- ifelse(data$visits == 0, -1, 1 + abs(data$x1))
  data$age <- ifelse(data$visits == 0, 10, 30)
  data$h <- data$visits - min(data$visits)
  data$s <- as.integer(factor(data$site))
  kept <- data[data$dose > 0, ]
  forms <- alist(
    bartc(y, z, I(visits - min(visits)) + log(dose), data = data),
    bartc(y, z, as.integer(factor(site)) + log(dose), data = data),
    bartc(
      y,
      z,
      log(dose) + I(visits - min(visits)),
      data = data,
      method.trt = "glm"
    ),
    bartc(
      y,
      z,
      log(dose),
      data = data,
      args.rsp = list(confounders = I(visits - min(visits)) + log(dose))
    )
  )
  hands <- alist(
    bartc(y, z, h + log(dose), data = kept),
    bartc(y, z, s + log(dose), data = kept),
    bartc(y, z, log(dose) + h, data = kept, method.trt = "glm"),
    bartc(
      y,
      z,
      log(dose),
      data = kept,
      args.rsp = list(confounders = h + log(dose))
    )
  )
  complete <- function(d) d[complete.cases(d), ]
  for (i in seq_along(forms)) {
    for (action in list(na.omit, na.exclude, complete)) {
      expr <- forms[[i]]
      expr$na.action <- action
      expect_by_hand(expr, hands[[i]])
    }
  }
  adults <- function(d) d[d$age >= 18, ]
  expect_by_hand(
    quote(bartc(
      y,
      z,
      I(visits - min(visits)) + age,
      data = data,
      na.action = adults
    )),
    quote(bartc(y, z, h + age, data = data, subset = age >= 18))
  )
  expect_by_hand(
    quote(bartc(
      y,
      z,
      I(visits - min(visits)),
      data = data,
      subset = visits > 0,
      na.action = na.pass
    )),
    quote(bartc(y, z, h, data = kept))
  )
  ## what stays the same on the rows left keeps its name in a glm
  fit <- handFit(quote(bartc(
    y,
    z,
    log(dose) + I(x1^2),
    data = data,
    method.trt = "glm",
    na.action = na.omit
  )))
  expect_identical(names(coef(fit$fit.trt))[-1L], c("log(dose)", "I(x1^2)"))
  ## and predict works the term out on its own rows, as without an 'na.action'
  whole <- forms[[1L]]
  whole[[4L]] <- quote(I(visits - min(visits)) + dose)
  whole$keepTrees <- TRUE
  omit <- whole
  omit$na.action <- quote(na.omit)
  expect_equal(
    predict(handFit(omit), data, type = "mu.1"),
    predict(handFit(whole), data, type = "mu.1")
  )
})

## groups that are in both arms, and 'h', what paste(z, g) has
handGrouped <- transform(
  handData,
  g = rep(1:4, each = 2, length.out = handN),
  arm = factor(c("none", "drug")[z + 1], c("none", "drug"))
)
handGrouped$h <- paste(handGrouped$z, handGrouped$g)

test_that("a group.by that reads the treatment is what the same term of an equation is", {
  skip_if_not_installed("lme4")
  skip_if_not_installed("stan4bart")
  data <- handGrouped
  data$x2[c(4L, 9L)] <- NA
  data$arm <- handGrouped$arm
  forward <- function(...) bartc(...)
  for (group in alist(paste(z, g), interaction(z, g), paste(arm, g))) {
    for (use.ranef in c(TRUE, FALSE)) {
      term <- if (use.ranef) bquote((1 | .(group))) else group
      forms <- alist(
        bartc(y, z, x1, data = handGrouped),
        forward(y, z, x1, data = handGrouped, method.trt = "glm"),
        bartc(y, z, x1, data = handGrouped, subset = x2 > -1),
        bartc(y, z, x1 + x2, data = data, na.action = na.omit)
      )
      for (expr in forms) {
        if ("arm" %in% all.vars(group)) {
          expr[[3L]] <- quote(arm)
        }
        as <- expr
        expr$parametric <- quote(x3)
        expr$group.by <- group
        expr$use.ranef <- use.ranef
        as$parametric <- bquote(x3 + .(term))
        expr$data <- bquote(transform(.(expr$data), x3 = x1^2))
        as$data <- expr$data
        expect_by_hand(expr, as)
      }
    }
  }
})

test_that("a group.by that reads the treatment is at both in every response model, and not in the scores", {
  data <- handGrouped
  others <- transform(data, z = 1 - z, h = paste(1 - z, g))
  for (method.rsp in c("bart", "p.weight", "bcf")) {
    fit <- handFit(bquote(bartc(
      y,
      z,
      x1,
      data = data,
      method.trt = "glm",
      method.rsp = .(method.rsp),
      group.by = paste(z, g),
      use.ranef = FALSE,
      group.effects = TRUE
    )))
    scores <- glm(z ~ x1, family = binomial, data = data)
    expect_equal(unname(fit$p.score), unname(fitted(scores)))
    expect_identical(levels(fit$group.by), sort(unique(data$h)))
    ## the same trees, fit with the groups in a column
    column <- handFit(bquote(bartc(
      y,
      z,
      x1,
      data = data,
      method.trt = fit$p.score,
      method.rsp = .(method.rsp),
      group.by = h,
      use.ranef = FALSE,
      keepTrees = TRUE
    )))
    expect_equal(handDraws(fit)[[1L]], handDraws(column)[[1L]])
    if (method.rsp != "bcf") {
      new <- others
      new[[column$name.p.score]] <- fit$p.score
      expect_equal(
        handDraws(fit)[[2L]],
        as.vector(predict(column$fit.rsp, new))
      )
    }
  }
  expect_message(
    handLoud(quote(bartc(
      y,
      z,
      x1,
      data = data,
      group.by = paste(z, g),
      use.ranef = FALSE
    ))),
    "does not have 'g'",
    fixed = TRUE
  )
})

test_that("without data a group.by that reads the treatment is at both", {
  x1 <- handGrouped$x1
  y <- handGrouped$y
  z <- handGrouped$z
  g <- handGrouped$g
  expect_by_hand(
    quote(bartc(y, z, x1, group.by = paste(z, g), use.ranef = FALSE)),
    quote(bartc(
      y,
      z,
      x1,
      data = handGrouped,
      group.by = paste(z, g),
      use.ranef = FALSE
    ))
  )
})

test_that("predict works a group.by that reads the treatment out at both", {
  routes <- if (
    requireNamespace("lme4", quietly = TRUE) &&
      requireNamespace("stan4bart", quietly = TRUE)
  ) {
    c(FALSE, TRUE)
  } else {
    FALSE
  }
  for (use.ranef in routes) {
    for (method.trt in c("bart", "glm")) {
      info <- paste(use.ranef, method.trt)
      fit <- handFit(bquote(bartc(
        y,
        z,
        x1,
        data = handGrouped,
        method.trt = .(method.trt),
        group.by = paste(z, g),
        use.ranef = .(use.ranef),
        keepTrees = TRUE
      )))
      ## the treatment of the new rows is not read
      new <- handGrouped[c("x1", "g")]
      for (type in c("mu.0", "mu.1", "icate")) {
        expect_equal(
          as.vector(predict(fit, new, type = type)),
          as.vector(extract(fit, type, "all")),
          info = paste(info, type)
        )
      }
      scores <- predict(fit, new, type = "p.score")
      if (is.matrix(scores)) {
        scores <- colMeans(scores)
      }
      expect_equal(unname(scores), unname(fit$p.score), info = info)
      ## groups that are given change nothing, and one warning says so
      warnings <- capture_warnings(
        given <- predict(fit, new, group.by = rev(new$g), type = "icate")
      )
      expect_length(warnings, 1L)
      expect_match(
        warnings,
        "'group.by' (the fit's group.by reads the treatment",
        fixed = TRUE,
        info = info
      )
      expect_identical(given, predict(fit, new, type = "icate"), info = info)
    }
  }
  fit <- handFit(quote(bartc(y, z, x1, data = handGrouped, keepTrees = TRUE)))
  expect_warning(
    predict(fit, handGrouped, group.by = handGrouped$g),
    "'group.by' (the model was fit without groups)",
    fixed = TRUE
  )
  fit <- handFit(quote(bartc(
    y,
    z,
    x1,
    data = handGrouped,
    group.by = g,
    use.ranef = FALSE,
    keepTrees = TRUE
  )))
  expect_silent(predict(fit, handGrouped, group.by = handGrouped$g))
})

test_that("what reads a factor treatment has its labels, at both treatments", {
  data <- transform(handData, l = z == 1, yLost = y)
  data$yLost[c(5L, 18L)] <- NA
  data$arm <- ifelse(data$l, "treated", "control")
  data$f <- factor(data$arm)
  ## a level that no row modeled has
  data$three <- factor(
    replace(data$arm, data$x2 > 1.5, "low"),
    levels = c("low", "control", "treated")
  )
  new <- data[1:7, ]
  new$x1 <- new$x1 + 0.1
  forms <- alist(
    bartc(y, l, x2 + I(l * x1), data = data),
    bartc(y, l, x2 + ifelse(l, x1, 0), data = data, method.trt = "glm"),
    bartc(y, l, x2 + I(l * (x1 - mean(x1))), data = data, subset = x1 > -1),
    bartc(yLost, l, x2 + I(l * x1), data = data, na.action = na.omit),
    bartc(y, l, x2, data = data, args.rsp = list(confounders = I(l * x1))),
    bartc(y, l, x1, data = data, weights = ifelse(l, 2, 3 + x2)),
    bartc(
      y,
      l,
      x1,
      data = data,
      group.by = ifelse(l, 1 + (x2 > 0), 1),
      use.ranef = FALSE
    ),
    bartc(y, l, x1, data = data, offset.rsp = 2 * l * x1)
  )
  if (
    requireNamespace("lme4", quietly = TRUE) &&
      requireNamespace("stan4bart", quietly = TRUE)
  ) {
    forms <- c(
      forms,
      alist(
        bartc(yLost, l, x2, parametric = I(l * x1), data = data),
        bartc(y, l, x1, data = data, group.by = ifelse(l, g, 1))
      )
    )
  }
  swapped <- function(e, treatment, read) {
    e <- swapTerms(e, list(list(from = quote(l), to = read)))
    e$treatment <- treatment
    as.call(as.list(e))
  }
  named <- function(e) match.call(bartc, e)
  here <- environment()
  drawsOf <- function(expr, rows = NULL) {
    if (!is.null(rows)) {
      expr$subset <- rows
    }
    expr$keepTrees <- TRUE
    if (is.null(expr$method.trt)) {
      expr$method.trt <- "none"
    }
    fit <- handFit(expr, here)
    set.seed(5)
    c(
      handDraws(fit),
      list(
        summary(fit)$estimates,
        as.vector(predict(fit, new, type = "mu")),
        as.vector(predict(fit, new, type = "icate"))
      )
    )
  }
  for (form in lapply(forms, named)) {
    label <- deparse1(form)
    asLogical <- drawsOf(form)
    expect_equal(
      drawsOf(swapped(form, quote(f), quote((f == "treated")))),
      asLogical,
      info = label
    )
    expect_equal(
      drawsOf(swapped(form, quote(factor(arm)), quote((arm == "treated")))),
      asLogical,
      info = label
    )
  }
  rows <- quote(three != "low")
  expect_equal(
    drawsOf(
      swapped(named(forms[[1L]]), quote(three), quote((three == "treated"))),
      rows
    ),
    drawsOf(named(forms[[1L]]), rows)
  )
  expect_by_hand(
    quote(bartc(
      y,
      f,
      x1 + scale(f == "treated", scale = FALSE),
      data = data
    )),
    quote(bartc(y, l, x1 + scale(l, scale = FALSE), data = data))
  )
  ## and it is no number
  isNoNumber <- function(call, text) {
    expect_error(
      handFit(call),
      paste0(
        "'",
        text,
        "' has no value: the treatment 'f' is a factor, which is not a number; ",
        "write f == \"treated\" for 1 if treated and 0 if not"
      ),
      fixed = TRUE
    )
  }
  for (term in alist(
    I(f * x1),
    I((f - mean(f)) * x1),
    ifelse(f, x1, 0),
    pmax(f * x1, 0, na.rm = TRUE),
    cbind(f * x1, x2)
  )) {
    isNoNumber(
      bquote(bartc(y, f, x2 + .(term), data = data)),
      deparse1(term)
    )
  }
  isNoNumber(quote(bartc(y, f, x1, data = data, weights = 1 + f)), "1 + f")
  isNoNumber(
    quote(bartc(y, f, x1, data = data, offset.rsp = f * x1)),
    "offset.rsp"
  )
})

test_that("a term is of the variables that the treatment is made of, as they are", {
  data <- transform(handData, l = z == 1)
  data$arm <- ifelse(data$l, "treated", "control")
  data$f <- factor(data$arm)
  data$ordered <- factor(data$arm, ordered = TRUE)
  data$labels <- factor(data$z)
  data$dose <- 10 * data$z
  data$k <- data$z + 1
  data$gf <- factor(data$g)
  ## codes that are not 1 and 2, by a level that is not in use
  data$unused <- factor(data$arm, c("none", "control", "treated"))
  data$three <- factor(
    replace(data$arm, data$x2 > 1.5, "low"),
    levels = c("low", "control", "treated")
  )
  rows <- 1:7
  isL <- quote(bartc(y, l, x2 + I(l * x1), data = data))
  drawsOf <- function(expr, env = parent.frame()) {
    expr$keepTrees <- !identical(expr$method.rsp, "bcf")
    expr$method.trt <- "none"
    fit <- handFit(expr, env)
    if (!expr$keepTrees) {
      return(handDraws(fit))
    }
    predicted <- lapply(c("mu", "icate"), function(type) {
      unname(predict(fit, data[rows, ], type = type))
    })
    ## the fit has the rows of 'subset' alone
    if (is.null(expr$subset)) {
      for (i in 1:2) {
        own <- unname(extract(fit, c("mu.obs", "icate")[i]))
        expect_equal(predicted[[i]], own[, rows], info = deparse1(expr))
      }
    }
    c(handDraws(fit), lapply(predicted, as.vector))
  }
  ofTerms <- drawsOf(isL)
  for (form in alist(
    bartc(y, factor(dose), x2 + ifelse(dose > 5, x1, 0), data = data),
    bartc(y, factor(z), x2 + I(z * x1), data = data),
    bartc(y, factor(l), x2 + I(l * x1), data = data),
    bartc(y, factor(l), x2 + ifelse(!l, 0, x1), data = data),
    bartc(y, factor(k), x2 + I((k - 1) * x1), data = data),
    bartc(
      y,
      factor(arm, labels = 0:1),
      x2 + I((arm != "control") * x1),
      data = data
    ),
    bartc(y, ordered, x2 + I((ordered >= "treated") * x1), data = data),
    bartc(y, unused, x2 + I((as.integer(unused) == 3) * x1), data = data),
    bartc(y, unused, x2 + I((unused == levels(unused)[3]) * x1), data = data),
    bartc(
      y,
      labels,
      x2 + I(as.numeric(as.character(labels)) * x1),
      data = data
    ),
    bartc(y, f, x2 + I((get("f") == "treated") * x1), data = data),
    bartc(y, z == 1, x2 + I(z * x1), data = data),
    bartc(y, z != 0, x2 + I((z == 1) * x1), data = data),
    bartc(y, l == TRUE, x2 + I(l * x1), data = data),
    bartc(y, k - 1, x2 + I((k == 2) * x1), data = data),
    bartc(
      y,
      arm == "treated",
      x2 + ifelse(arm == "control", 0, x1),
      data = data
    ),
    bartc(y, dose > 5, x2 + I(dose / 10 * x1), data = data)
  )) {
    expect_equal(drawsOf(form), ofTerms, info = deparse1(form))
  }
  expect_by_hand(quote(bartc(y, data$z == 1, x2 + I(z * x1), data = data)), isL)
  three <- quote(
    bartc(
      y,
      three,
      x2 + I((as.integer(three) == 3) * x1),
      data = data,
      subset = three != "low"
    )
  )
  ofRows <- isL
  ofRows$subset <- quote(three != "low")
  names(ofRows)[2:4] <- names(three)[2:4] <- c(
    "response",
    "treatment",
    "confounders"
  )
  expect_equal(drawsOf(three), drawsOf(ofRows))
  three$confounders <- quote(x2 + I((three == levels(three)[3]) * x1))
  expect_equal(drawsOf(three), drawsOf(ofRows))
  ## the names of the functions that a call reads are the caller's
  mine <- function() {
    factor <- function(...) stop("not this one")
    c <- 3
    drawsOf(
      quote(bartc(y, f, x2 + I((f == "treated") * x1), data = data)),
      environment()
    )
  }
  expect_equal(mine(), ofTerms)
  ## another argument
  others <- alist(
    offset.rsp = 2 * l * x1,
    weights = 1 + l,
    group.by = factor(l):gf,
    subset = l | x1 > 0
  )
  for (i in seq_along(others)) {
    for (treatment in alist(f, z == 1)) {
      read <- if (is.symbol(treatment)) quote((f == "treated")) else quote(z)
      form <- quote(bartc(y, l, x1, data = data, use.ranef = FALSE))
      form[[names(others)[i]]] <- others[[i]]
      as <- form
      as[[3L]] <- treatment
      as[[names(others)[i]]] <- if (names(others)[i] != "group.by") {
        swapTerms(others[[i]], list(list(from = quote(l), to = read)))
      } else if (is.symbol(treatment)) {
        quote(f:gf)
      } else {
        quote(factor(z):gf)
      }
      expect_equal(
        handDraws(handFit(as)),
        handDraws(handFit(form)),
        info = deparse1(as)
      )
    }
  }
  ## one that arms share is no treatment, and one of other rows stops
  data$dose <- data$dose + data$g / 10
  expect_by_hand(
    quote(bartc(y, dose > 5, x1 + dose, data = data, method.trt = "none")),
    quote(bartc(y, l, x1 + dose, data = data, method.trt = "none"))
  )
  expect_error(
    handFit(quote(bartc(y, z == 1, I((z - mean(z)) * x1), data = data))),
    "'I((z - mean(z)) * x1)' cannot be worked out at the other treatment",
    fixed = TRUE
  )
  ## the columns have the names that were written
  fit <- handFit(quote(bartc(
    y,
    f,
    x2 + I((f == "treated") * x1),
    data = data,
    args.rsp = list(
      split.probs = c("I((f == \"treated\") * x1)" = 5, f = 2, .default = 1)
    )
  )))
  expect_identical(
    setdiff(colnames(fit$data.rsp@x), "ps"),
    c("x2", "I((f == \"treated\") * x1)", "f")
  )
  expect_identical(fit$name.trt, "f")
})

test_that("a number of newdata that is a label of the treatment is that label", {
  data <- handData
  data$reversed <- factor(data$z, levels = 1:0)
  data$k <- factor(data$z + 1)
  for (treatment in alist(reversed, k)) {
    fit <- handFit(bquote(
      bartc(y, .(treatment), x1 + x2, data = data, keepTrees = TRUE)
    ))
    name <- as.character(treatment)
    new <- data[1:7, ]
    own <- predict(fit, new, type = "mu")
    expect_equal(unname(own), unname(extract(fit, "mu.obs"))[, 1:7])
    for (as in list(as.character, function(x) as.numeric(as.character(x)))) {
      new[[name]] <- as(data[[name]][1:7])
      expect_equal(predict(fit, new, type = "mu"), own, info = name)
    }
  }
  ## others are 0 and 1
  new$k <- data$z[1:7]
  expect_equal(predict(fit, new, type = "mu"), own)

  skip_if_not_installed("lme4")
  skip_if_not_installed("stan4bart")
  ## and what a group reads
  data$gf <- factor(data$g)
  data$f <- factor(data$z, labels = c("c", "t"))
  for (group in alist(paste(f, g), interaction(f, g), f:gf)) {
    fit <- handFit(bquote(bartc(
      y,
      f,
      x1 + x2,
      data = data,
      group.by = .(group),
      method.trt = "none",
      keepTrees = TRUE
    )))
    for (given in list(data$z, data$z == 1, as.character(data$f))) {
      expect_equal(
        unname(predict(fit, transform(data, f = given), type = "mu")),
        unname(extract(fit, "mu.obs")),
        info = deparse1(group)
      )
    }
  }
})

test_that("what a term or an argument names by a string is the caller's", {
  half <- function(a) stop("not this one")
  data <- transform(handData, l = z == 1)
  data$f <- factor(data$l, labels = c("c", "t"))
  fitBeside <- function(term) {
    val <- 0.5
    half <- function(a) a * val
    handFit(bquote(bartc(
      y,
      z,
      x2 + .(term),
      data = data,
      method.trt = "none",
      keepTrees = TRUE
    )))
  }
  for (term in alist(
    I(z * x1 * get("val")),
    I(z * sapply(x1, "half")),
    I(do.call("half", list(z * x1)))
  )) {
    fit <- fitBeside(term)
    byHand <- handFit(quote(
      bartc(y, z, x2 + I(z * x1 / 2), data = data, method.trt = "none")
    ))
    expect_equal(handDraws(fit), handDraws(byHand), info = deparse1(term))
    expect_equal(
      unname(predict(fit, data[1:9, ], type = "icate")),
      unname(extract(byHand, "icate"))[, 1:9],
      info = deparse1(term)
    )
  }
  expect_by_hand(
    quote(bartc(y, f, x2, data = data, subset = get("f") == "t" | x1 > 0)),
    quote(bartc(y, f, x2, data = data, subset = l | x1 > 0))
  )
  expect_by_hand(
    quote(bartc(y, f, x2, data = data, weights = 1 + (get("f") == "t"))),
    quote(bartc(y, f, x2, data = data, weights = 1 + l))
  )
  expect_by_hand(
    quote(bartc(
      y,
      f,
      x2,
      data = data,
      group.by = paste(get("f"), g > 2),
      use.ranef = FALSE
    )),
    quote(bartc(
      y,
      f,
      x2,
      data = data,
      group.by = paste(f, g > 2),
      use.ranef = FALSE
    ))
  )
})

test_that("individual effects on new rows are the difference of the two treatments'", {
  new <- handData[1:9, ]
  new$x1 <- new$x1 + 0.1
  new$g[2:3] <- c(9L, NA)
  effects <- function(expr, byGroup = FALSE) {
    expr$method.trt <- "none"
    expr$keepTrees <- TRUE
    fit <- handFit(expr)
    ## a new group's effects are drawn once
    at <- lapply(c("icate", "mu.1", "mu.0"), function(type) {
      set.seed(5)
      predict(fit, new, type = type)
    })
    expect_equal(at[[1L]], at[[2L]] - at[[3L]], info = deparse1(expr))
    ## and a new group's intercept is in both
    if (exists(".Random.seed", globalenv(), inherits = FALSE)) {
      old <- get(".Random.seed", globalenv())
      on.exit(assign(".Random.seed", old, globalenv()))
      rm(".Random.seed", envir = globalenv())
    }
    if (!byGroup) {
      expect_equal(predict(fit, new, type = "icate"), at[[1L]])
    }
  }
  terms <- alist(
    cumsum(x1),
    rank(x1),
    scale(x1),
    I(z * scale(x1)),
    I(x1 / sd(x1))
  )
  for (term in terms) {
    effects(bquote(bartc(y, z, x2 + .(term), data = handData)))
  }
  effects(quote(bartc(
    y,
    z,
    x2,
    data = handData,
    offset.rsp = z * cumsum(x1)
  )))
  effects(quote(bartc(
    y,
    z,
    x2 + cumsum(x1),
    data = handData,
    family = "student"
  )))

  skip_if_not_installed("lme4")
  skip_if_not_installed("stan4bart")
  effects(quote(bartc(
    y,
    z,
    x2,
    parametric = cumsum(x1),
    data = handData
  )))
  effects(quote(bartc(
    y,
    z,
    x2 + cumsum(x1),
    data = handData,
    group.by = g
  )))
  effects(
    quote(bartc(y, z, x2, parametric = x1 + (1 | g:z), data = handData)),
    byGroup = TRUE
  )
})

test_that("a term that needs both treatments among the rows has them in newdata", {
  terms <- alist(
    I((z - min(z)) * x1),
    I(c(0, 1)[factor(z)] * x1),
    I(as.integer(factor(z)) * x1),
    as.integer(interaction(z, x1 > 0)),
    I(z / max(z) * x1),
    I((z == max(z)) * x1),
    I(match(z, sort(unique(z))) * x1),
    I((rank(z, ties.method = "min") > 1) * x1)
  )
  forms <- lapply(terms, function(term) {
    bquote(bartc(y, z, x2 + .(term), data = handData))
  })
  if (
    requireNamespace("lme4", quietly = TRUE) &&
      requireNamespace("stan4bart", quietly = TRUE)
  ) {
    forms <- c(
      forms,
      lapply(terms[1:4], function(term) {
        bquote(bartc(y, z, x2, parametric = .(term), data = handData))
      })
    )
  }
  for (form in forms) {
    form$method.trt <- "none"
    form$keepTrees <- TRUE
    fit <- handFit(form)
    for (type in c("icate", "mu")) {
      own <- unname(extract(fit, if (type == "mu") "mu.obs" else type))
      ## several rows, and those of one treatment, but not one. That one twice has
      ## both treatments, but not both values of x1 > 0
      expect_error(
        predict(fit, handData[4L, ], type = type),
        "it reads all of the rows, and there is one; give newdata more rows, or the row twice if it reads only the treatment of the others",
        fixed = TRUE
      )
      isOfTreatment <- "interaction" %not_in% all.names(form)
      for (rows in c(
        list(1:10, c(2L, 4L, 6L)),
        if (isOfTreatment) list(c(4L, 4L))
      )) {
        expect_equal(
          unname(predict(fit, handData[rows, ], type = type)),
          own[, rows, drop = FALSE],
          info = deparse1(form)
        )
      }
    }
  }
})

test_that("a term follows the treatment as 'treatment' has it, and is a row's own in other words", {
  data <- transform(handData, l = z == 1)
  data$arm <- ifelse(data$l, "t", ifelse(data$x2 > 0, "p", "q"))
  data$own <- data$l * data$x1
  data$ten <- 10 * data$l
  expect_by_hand(
    quote(bartc(y, arm == "t", x2 + ifelse(arm == "t", x1, 0), data = data)),
    quote(bartc(y, l, x2 + I(l * x1), data = data))
  )
  expect_by_hand(
    quote(bartc(
      y,
      arm == "t",
      x2 + ifelse(arm != "t", 0, x1),
      data = data,
      method.trt = "none"
    )),
    quote(bartc(y, l, x2 + own, data = data, method.trt = "none"))
  )
  ## and so is a copy of the treatment under another name
  expect_by_hand(
    quote(bartc(y, z, x2 + I(l * x1), data = data)),
    quote(bartc(y, z, x2 + own, data = data))
  )
  ## a variable of 'treatment' with one value in each arm says it by itself
  expect_by_hand(
    quote(bartc(y, ten > 5, x2 + ifelse(ten != 10, 0, x1), data = data)),
    quote(bartc(y, l, x2 + I(l * x1), data = data))
  )
  expect_by_hand(
    quote(bartc(
      y,
      arm == "t",
      x2,
      data = data,
      offset.rsp = ifelse(arm != "t", 0, x1)
    )),
    quote(bartc(y, l, x2, data = data, offset.rsp = own))
  )

  ## a dose that no row of the fit has is the row's own, and each treatment has
  ## the dose that it had in the fit
  new <- data[1:7, ]
  new$ten[new$l] <- 7
  on <- function(call, new, type) {
    call$method.trt <- "none"
    call$keepTrees <- TRUE
    as.vector(predict(handFit(call), new, type = type))
  }
  for (forms in list(
    alist(
      bartc(y, ten > 5, x2 + I(ten * x1), data = data),
      bartc(y, l, x2 + tenth, data = data)
    ),
    alist(
      bartc(y, ten > 5, x2, data = data, offset.rsp = ten * x1),
      bartc(y, l, x2, data = data, offset.rsp = tenth)
    )
  )) {
    data$tenth <- data$ten * data$x1
    new$tenth <- new$ten * new$x1
    expect_equal(on(forms[[1L]], new, "mu"), on(forms[[2L]], new, "mu"))
    new$tenth <- 10 * new$x1
    expect_equal(on(forms[[1L]], new, "mu.1"), on(forms[[2L]], new, "mu.1"))
  }
})

test_that("a term with the treatment's name in it that is the same at both stops", {
  data <- transform(handData, l = z == 1, f = factor(z))
  refused <- function(expr, term, name = "z") {
    expect_error(
      handFit(expr),
      paste0(
        "'",
        term,
        "' has '",
        name,
        "' in it but is the same at both treatments; use the column '",
        name,
        "' itself, or, if this is not the treatment, make it a column of ",
        "'data' under another name"
      ),
      fixed = TRUE
    )
  }
  for (term in alist(
    I(data$z * x1),
    with(data, z * x1),
    I(data[["z"]] * x1),
    data$z,
    cut(data$z * x1, 3)
  )) {
    refused(bquote(bartc(y, z, x1 + .(term), data = data)), deparse1(term))
    refused(
      bquote(bartc(y, z == 1, ~ x1 + .(term), data = data)),
      deparse1(term)
    )
    refused(
      bquote(bartc(
        y,
        z,
        x1,
        data = data,
        args.rsp = list(confounders = x1 + .(term))
      )),
      deparse1(term)
    )
    formula <- eval(bquote(y ~ x1 + .(term)))
    refused(bquote(bcf(.(formula), data, treatment = z)), deparse1(term))
  }
  refused(
    quote(bartc(y, f, x1 + I((data$f == 1) * x1), data = data)),
    "I((data$f == 1) * x1)",
    "f"
  )
  for (term in alist(paste(data$z, g), with(data, z + g))) {
    refused(
      bquote(bartc(y, z, x1, data = data, group.by = .(term))),
      deparse1(term)
    )
  }
  ## a term with one value in the rows that are fit does not change with anything
  expect_error(
    handFit(quote(
      bartc(y, z, x1 + I(z * (g == 1)), data = data, subset = g != 1)
    )),
    NA
  )
  ## one that needs the other rows is said to
  refusedOthers <- "its value in a row depends on the treatment of other rows"
  expect_error(
    handFit(quote(bcf(y ~ x1 + ave(x1, z), data = data, treatment = z))),
    refusedOthers
  )
  ## the name of a function's own argument is not the treatment's
  expect_by_hand(
    quote(bartc(y, z, x1 + sapply(x2, function(z) z^2), data = data)),
    quote(bartc(y, z, x1 + I(x2^2), data = data))
  )
  skip_if_not_installed("lme4")
  skip_if_not_installed("stan4bart")
  for (term in alist(I(data$z * x1), with(data, z * x1))) {
    for (equation in alist(x1 + .(term), x1 + (1 + .(term) | g))) {
      equation <- eval(bquote(bquote(.(equation))))
      refused(
        bquote(bartc(y, z, x2, parametric = .(equation), data = data)),
        deparse1(term)
      )
    }
  }
})

test_that("what goes with the treatment and is not it is a row's own, in the data or out of it", {
  months <- ifelse(handData$z == 1, 12, 6)
  logMonths <- log(months)
  z0 <- handData$z
  data <- transform(handData, m = log(months), own = z0 * x1)
  for (term in alist(log(months), logMonths)) {
    expect_by_hand(
      bquote(bartc(y, z, x1 + .(term), data = handData)),
      quote(bartc(y, z, x1 + m, data = data))
    )
    expect_by_hand(
      bquote(bartc(y, z, x1, data = handData, offset.rsp = .(term))),
      quote(bartc(y, z, x1, data = data, offset.rsp = m))
    )
  }
  expect_by_hand(
    quote(bartc(y, z, x1 + I(z0 * x1), data = handData)),
    quote(bartc(y, z, x1 + own, data = data))
  )
  skip_if_not_installed("lme4")
  skip_if_not_installed("stan4bart")
  for (terms in list(
    alist(log(months), m),
    alist(logMonths, m),
    alist(I(z0 * x1), own)
  )) {
    expect_by_hand(
      bquote(bartc(
        y,
        z,
        x2,
        parametric = x1 + .(terms[[1L]]),
        data = handData
      )),
      bquote(bartc(y, z, x2, parametric = x1 + .(terms[[2L]]), data = data))
    )
  }
})

test_that("a term without a value at the treatment that a row did not get stops", {
  data <- handData
  data$xt <- ifelse(data$z == 1, data$x1, NA)
  data$xp <- ifelse(data$z == 1, abs(data$x1) + 0.1, -1)
  data$gt <- replace(data$xt, which(data$z == 1)[1:2], NA)
  stops <- function(call, says) {
    expect_error(handFit(call), says, fixed = TRUE)
  }
  says <- paste0(
    "' cannot be worked out at the other treatment: it has no value there in rows ",
    "1, 3, 5, 7, 9 and 25 more; change the data in those rows, or leave them out ",
    "with subset"
  )
  stops(
    quote(bartc(y, z, x2 + ifelse(z == 1, xt, 0), data = data)),
    paste0("'ifelse(z == 1, xt, 0)", says)
  )
  stops(
    quote(bartc(y, z, x2, data = data, offset.rsp = ifelse(z == 1, xt, 0))),
    "'offset.rsp' at the treatment a row did not get is missing at rows 1, 3, 5"
  )
  ## trees have a side for a missing value where the rows of the fit have one
  data$h <- ifelse(data$z == 1, data$gt, 0)
  fit <- handFit(quote(
    bartc(y, z, x2 + ifelse(z == 1, gt, 0), data = data, method.trt = "none")
  ))
  byHand <- handFit(quote(
    bartc(y, z, x2 + h, data = data, method.trt = "none", keepTrees = TRUE)
  ))
  other <- transform(data, h = ifelse(z == 1, 0, gt), z = 1 - z)
  expect_equal(extract(fit, "mu.obs"), extract(byHand, "mu.obs"))
  expect_equal(
    as.vector(extract(fit, "mu.cf")),
    as.vector(predict(byHand, other, type = "mu"))
  )

  skip_if_not_installed("lme4")
  skip_if_not_installed("stan4bart")
  for (term in alist(ifelse(z == 1, xt, 0), log(z * xp + (1 - z)))) {
    stops(
      bquote(bartc(y, z, x2, parametric = .(term), data = data)),
      paste0("'", deparse1(term), says)
    )
  }
  ## a group with one arm says nothing of the other
  data$g <- factor(data$g)
  for (form in alist(
    bartc(y, z, x2, parametric = interaction(z, g), data = data),
    bartc(y, z, x2 + interaction(z, g), parametric = x1, data = data)
  )) {
    stops(
      form,
      paste0(
        "'interaction(z, g)' cannot be worked out at the other treatment: it has ",
        "values there that no row of the fit has, '1.1', '0.2', '1.3', '0.4'"
      )
    )
  }
  ## its intercept is drawn for a new group
  expect_by_hand(
    quote(bartc(
      y,
      z,
      x2,
      parametric = (1 | interaction(z, g, lex.order = TRUE)),
      data = data
    )),
    quote(bartc(y, z, x2, parametric = (1 | z:g), data = data))
  )
})

test_that("a fit keeps no more of its caller than its terms read", {
  fitBeside <- function() {
    big <- runif(5e5)
    handFit(quote(bartc(
      y,
      z,
      x2 + I(z * x1),
      data = handData,
      method.trt = "none",
      keepCall = FALSE
    )))
  }
  expect_lt(length(serialize(fitBeside(), NULL)), 2e6)
})

test_that("a propensity score that no model has is refused as that", {
  fit <- handFit(quote(bartc(
    y,
    z,
    x2 + I(z * x1),
    data = handData,
    method.trt = "none",
    keepTrees = TRUE
  )))
  expect_error(
    predict(fit, handData[c("x1", "x2")], type = "p.score"),
    "predict(type = 'p.score', ...) requires method.trt to specify a model",
    fixed = TRUE
  )
})

test_that("the propensity model leaves out the confounders that read the treatment", {
  data <- transform(
    handData,
    arm = ifelse(z == 1, "drug", "none"),
    dose = z * 3 + x2^2 / 100,
    site = rep(1:2, each = handN / 2),
    limit = 1,
    gap = replace(rep_len(1, handN), 3, NA)
  )
  X <- cbind(x1 = data$x1, x2 = data$x2, z = data$z)
  pop <- data.frame(z = c(0.4, 3, 1, 2))
  pop$rate <- pop$z
  data$ofPop <- pop$z[data$g]
  data$f <- factor(data$arm)
  data$half <- ifelse(data$site == 1, data$z, 1 - data$z)
  cutoff <- 1
  held <- ~ x1 + x2 + I(z * x1)
  inList <- list(confounders = quote(x1 + x2 + ifelse(z == 1, x2, 0)))
  routes <- list(
    glm = list(method.trt = "glm"),
    bart = list(method.trt = "bart"),
    crossvalidated = list(method.trt = "bart", crossvalidate = "trt"),
    p.weight = list(method.trt = "bart", method.rsp = "p.weight"),
    bcf = list(method.trt = "glm", method.rsp = "bcf"),
    group = list(method.trt = "bart", group.by = quote(g), use.ranef = FALSE)
  )
  forms <- list(
    list(
      quote(bartc(y, z, x1 + x2 + I(z * x1), data = data)),
      quote(bartc(y, z, x1 + x2, data = data)),
      names(routes)
    ),
    list(
      quote(bartc(y, z, held, data = data)),
      quote(bartc(y, z, x1 + x2, data = data)),
      c("glm", "bart")
    ),
    list(
      quote(bartc(y, z, x1 + I(get("z") * x1), data = data)),
      quote(bartc(y, z, x1, data = data)),
      "bart"
    ),
    list(
      quote(bartc(y, z == 1, x1 + z, data = data)),
      quote(bartc(y, z == 1, x1, data = data)),
      c("glm", "bart")
    ),
    list(
      quote(bartc(y, f, x1 + ifelse(f == "drug", x1, 0), data = data)),
      quote(bartc(y, f, x1, data = data)),
      c("glm", "bart")
    ),
    list(
      quote(bartc(y, arm == "drug", x1 + arm, data = data)),
      quote(bartc(y, arm == "drug", x1, data = data)),
      "bart"
    ),
    list(
      quote(bartc(y, z, cbind(x1, x2, z * x1), data = data)),
      quote(bartc(y, z, cbind(x1, x2), data = data)),
      c("glm", "bart")
    ),
    ## a cutoff in the treatment is no variable of the rows
    list(
      quote(bartc(y, dose > cutoff, x1 + dose + I(x2 > cutoff), data = data)),
      quote(bartc(y, dose > cutoff, x1 + I(x2 > cutoff), data = data)),
      "bart"
    ),
    ## nor is one that is a column of the data
    list(
      quote(bartc(y, dose > limit, x1 + dose + x2, data = data)),
      quote(bartc(y, dose > limit, x1 + x2, data = data)),
      "bart"
    ),
    list(
      quote(bartc(y, dose > gap, x1 + dose, data = data, subset = !is.na(gap))),
      quote(bartc(y, dose > gap, x1, data = data, subset = !is.na(gap))),
      "bart"
    ),
    ## the matrix that the treatment is a column of is not the treatment
    list(
      quote(bartc(data$y, X[, 3], X[, 1:2])),
      quote(bartc(data$y, data$z, X[, 1:2])),
      c("glm", "bart")
    ),
    list(
      quote(bartc(data$y, X[, 3], cbind(x1 = X[, 1], b = X[, 3] * X[, 1]))),
      quote(bartc(data$y, data$z, cbind(x1 = data$x1))),
      "bart"
    ),
    ## nor is a column of another table with the name of the treatment
    list(
      quote(bartc(y, z, x1 + pop$rate[g] + x2, data = data)),
      quote(bartc(y, z, x1 + ofPop + x2, data = data)),
      c("glm", "bart")
    ),
    list(
      quote(bartc(data$y, data$z, cbind(x1 = data$x1, p = pop$z[data$g]))),
      quote(bartc(data$y, data$z, cbind(x1 = data$x1, p = data$ofPop))),
      "bart"
    ),
    ## nor is a function's own argument, which the model keeps
    list(
      quote(bartc(y, z, x1 + sapply(x2, function(z) z^2), data = data)),
      quote(bartc(y, z, x1 + I(x2^2), data = data)),
      "bart"
    ),
    ## the model of the scores has its own confounders
    list(
      quote(bartc(y, z, x1, data = data, args.trt = inList)),
      quote(bartc(
        y,
        z,
        x1,
        data = data,
        args.trt = list(confounders = x1 + x2)
      )),
      c("glm", "bart")
    ),
    list(
      quote(bartc(
        y,
        z,
        x1,
        data = data,
        args.trt = list(confounders = x1 * z + x2)
      )),
      quote(bartc(
        y,
        z,
        x1,
        data = data,
        args.trt = list(confounders = x1 + x2)
      )),
      "glm"
    ),
    ## what the call says of the column is the response model's alone
    list(
      quote(bartc(
        y,
        z,
        x1 + x2 + I(z * x1),
        data = data,
        split.probs = c("I(z * x1)" = 2, x1 = 3, .default = 1)
      )),
      quote(bartc(
        y,
        z,
        x1 + x2,
        data = data,
        split.probs = c(x1 = 3, .default = 1)
      )),
      "bart"
    ),
    list(
      quote(bartc(
        data$y,
        data$z == 1,
        cbind(x1 = data$x1, zx = data$z * data$x1)
      )),
      quote(bartc(data$y, data$z == 1, cbind(x1 = data$x1))),
      c("glm", "bart")
    )
  )
  new <- data[1:9, c("x1", "x2", "g", "ofPop")]
  new$p <- new$ofPop
  new$x1 <- new$x1 + 0.1
  for (form in forms) {
    for (route in form[[3L]]) {
      fits <- lapply(form[1:2], function(expr) {
        expr[names(routes[[route]])] <- routes[[route]]
        expr$keepTrees <- TRUE
        handFit(expr)
      })
      info <- paste(route, deparse1(form[[1L]]))
      expect_equal(fits[[1L]]$p.score, fits[[2L]]$p.score, info = info)
      scores <- lapply(fits, predict, new, type = "p.score")
      expect_equal(scores[[1L]], scores[[2L]], info = info)
    }
  }

  ## a function's own argument has the name of one of several variables that the
  ## treatment is computed from
  data$other <- data$z * data$site
  fits <- lapply(
    list(quote(function(site) site^2), quote(function(u) u^2)),
    function(ofRows) {
      handFit(bquote(bartc(
        y,
        other > 0 & site > 0,
        x1 + other + sapply(x2, .(ofRows)),
        data = data
      )))
    }
  )
  expect_equal(fits[[1L]]$p.score, fits[[2L]]$p.score)

  ## a variable that is only part of what the treatment is computed from is a
  ## confounder like another
  treatment <- quote(ifelse(site == 1, half, 1 - half))
  labelsOf <- function(confounders) {
    fit <- handFit(call(
      "bartc",
      quote(y),
      treatment,
      confounders,
      data = quote(data),
      method.trt = "glm"
    ))
    attr(terms(fit$fit.trt), "term.labels")
  }
  expect_equal(labelsOf(quote(x1 + site)), c("x1", "site"))
  expect_equal(labelsOf(quote(x1 + site + half)), "x1")
})

test_that("a confounder that the propensity model lacks with its term is named", {
  messagesOf <- function(confounders, ...) {
    said <- character()
    withCallingHandlers(
      bartc(
        y,
        z,
        confounders,
        data = handData,
        ...,
        n.samples = 6L,
        n.burn = 4L,
        n.chains = 1L,
        n.threads = 1L,
        n.trees = 7L,
        verbose = FALSE
      ),
      message = function(m) {
        said <<- c(said, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
    said
  }
  expect_match(
    messagesOf(~ x2 + I(z * x1)),
    "propensity score model does not have 'x1', since .* add it as a term"
  )
  expect_length(messagesOf(~ x1 + x2 + I(z * x1)), 0L)
  expect_length(messagesOf(~ x2 + I(z * x1), method.trt = "none"), 0L)
  expect_error(
    messagesOf(~ I(z * x1)),
    "the propensity score model has no confounders"
  )
  expect_error(
    bartc(y, z, data = handData, verbose = FALSE),
    "'confounders' variable must be specified"
  )
  ## without data as well, and only for what has a value for each row
  k <- 2
  y <- handData$y
  x2 <- handData$x2
  said <- capture_messages(handLoud(quote(bartc(
    y,
    handData$z,
    cbind(a = x2, b = handData$z * k * handData$x1)
  ))))
  expect_length(said, 1L)
  expect_match(said, "does not have 'x1', since")
  ## variables that together are the treatment
  data <- transform(handData, a = x1 > 0, b = z == (x1 > 0))
  said <- capture_messages(handLoud(quote(bartc(
    y,
    a == b,
    x2 + a + b,
    data = data
  ))))
  expect_length(said, 1L)
  expect_match(said, "leaves out 'a', 'b', since the treatment is computed")
  expect_length(messagesOf(~ I(z * x1), method.trt = "none"), 0L)
})

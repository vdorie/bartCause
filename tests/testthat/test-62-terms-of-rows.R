## What a term of a model may be: a sum given without data, a function of the
## user's, a term that goes by the other rows, and groups written with the
## treatment

rowsOf <- local({
  set.seed(71)
  n <- 60L
  data <- data.frame(
    x1 = rnorm(n),
    x2 = rnorm(n),
    age = runif(n, 20, 60),
    clinic = rep_len(1:5, n),
    z = rep_len(c(0, 1, 1, 0), n)
  )
  data$dose <- data$z * 7 + runif(n)
  data$y <- data$x1 + data$z + rnorm(n)
  data
})

fitTo <- function(expr, env = parent.frame()) {
  small <- list(
    n.samples = 6L,
    n.burn = 4L,
    n.chains = 1L,
    n.threads = 1L,
    n.trees = 7L,
    verbose = FALSE,
    seed = 3L
  )
  eval(as.call(c(as.list(expr), small)), env)
}

drawsTo <- function(fit) {
  if (inherits(fit, "bartBCF")) {
    return(lapply(unclass(fit)[c("mu.hat.obs", "mu.hat.cf")], as.vector))
  }
  list(
    as.vector(extract(fit, "mu.obs", "all")),
    as.vector(extract(fit, "mu.cf", "all")),
    as.vector(fit$p.score)
  )
}

## that 'expr' says nothing and fits what 'byHand' does
expectAs <- function(expr, byHand, env = parent.frame()) {
  force(env)
  info <- paste(deparse(expr), collapse = "")
  expect_silent(fit <- fitTo(expr, env))
  expect_equal(drawsTo(fit), drawsTo(fitTo(byHand, env)), info = info)
}

## the warnings and the messages of 'expr', and its value
saidBy <- function(expr) {
  said <- character()
  value <- withCallingHandlers(
    expr,
    warning = function(w) {
      said <<- c(said, conditionMessage(w))
      invokeRestart("muffleWarning")
    },
    message = function(m) {
      said <<- c(said, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  list(said = said, value = value)
}

hasMixed <- requireNamespace("stan4bart", quietly = TRUE) &&
  requireNamespace("lme4", quietly = TRUE)

test_that("a sum without data is of terms, and what is no sum is as it is given", {
  y <- rowsOf$y
  z <- rowsOf$z
  x1 <- rowsOf$x1
  x2 <- rowsOf$x2
  X <- cbind(x1 = x1, x2 = x2)
  d <- rowsOf
  byHand <- quote(bartc(y, z, x1 + x2, data = d))
  expectAs(quote(bartc(y, z, x1 + x2)), byHand)
  expectAs(quote(bartc(y, z, (x1 + x2))), byHand)
  expectAs(quote(bartc(y, z, ~ x1 + x2)), byHand)
  expectAs(quote(bartc(d$y, d$z, d$x1 + d$x2)), quote(bartc(y, z, ~ x1 + x2)))
  ## the sum of the two is asked for by name
  s <- x1 + x2
  expectAs(quote(bartc(y, z, I(x1 + x2) + x1)), quote(bartc(y, z, s + x1)))
  ## a matrix, a data frame, a vector and arithmetic without a +
  frame <- as.data.frame(X)
  expectAs(quote(bartc(y, z, X)), quote(bartc(y, z, frame)))
  m <- x1 * x2
  expectAs(quote(bartc(y, z, x1 * x2)), quote(bartc(y, z, m)))
  skip_if_not(hasMixed)
  expectAs(
    quote(bartc(y, z, X, parametric = x1 + x2, method.trt = "none")),
    quote(bartc(y, z, X, parametric = ~ x1 + x2, method.trt = "none"))
  )
})

test_that("groups written with the treatment are those that each row is in", {
  d <- rowsOf
  scores <- fitTo(quote(bartc(y, z, x1 + x2, data = d)))$p.score
  for (group in alist(paste(z, clinic), interaction(z, clinic, drop = TRUE))) {
    expr <- bquote(bartc(
      y,
      z,
      x1 + x2,
      data = d,
      group.by = .(group),
      use.ranef = FALSE
    ))
    ## the scores are without them
    fit <- suppressMessages(fitTo(expr))
    expect_equal(as.vector(fit$p.score), as.vector(scores))
    ## and a row has its own group at the other treatment
    d$own <- eval(group, d)
    expr$method.trt <- quote(scores)
    byHand <- expr
    byHand$group.by <- quote(own)
    expectAs(expr, byHand)
  }
  expr$method.trt <- byHand$method.trt <- "none"
  expr$keepTrees <- byHand$keepTrees <- TRUE
  expect_equal(
    predict(fitTo(expr), rowsOf[9:1, ], type = "icate"),
    predict(fitTo(byHand), d[9:1, ], type = "icate")
  )
  skip_if_not(hasMixed)
  d$own <- paste(d$z, d$clinic)
  expect_equal(
    drawsTo(suppressWarnings(fitTo(quote(bartc(
      y,
      z,
      x1,
      data = d,
      group.by = paste(z, clinic),
      method.trt = scores
    ))))),
    drawsTo(suppressWarnings(fitTo(quote(bartc(
      y,
      z,
      x1,
      data = d,
      group.by = own,
      method.trt = scores
    )))))
  )
})

test_that("the groups of a term change with the treatment, as any term does", {
  skip_if_not(hasMixed)
  d <- rowsOf
  d$z <- rep(0:1, length.out = nrow(d))
  d$g <- rep(1:3, each = 2L, length.out = nrow(d))
  other <- d
  other$z <- 1 - d$z
  for (group in alist(paste(z, g), interaction(z, g, lex.order = TRUE), z:g)) {
    byColumn <- if (identical(group, quote(z:g))) quote(paste(z, g)) else group
    d$own <- as.character(eval(byColumn, d))
    other$own <- as.character(eval(byColumn, other))
    fit <- suppressWarnings(fitTo(bquote(bartc(
      y,
      z,
      x1,
      parametric = x2 + (1 | .(group)),
      data = d,
      method.trt = "none",
      keepTrees = TRUE
    ))))
    byHand <- suppressWarnings(fitTo(quote(bartc(
      y,
      z,
      x1,
      parametric = x2 + (1 | own),
      data = d,
      method.trt = "none",
      keepTrees = TRUE
    ))))
    expect_equal(
      as.vector(extract(fit, "mu.obs")),
      as.vector(extract(byHand, "mu.obs"))
    )
    expect_equal(
      as.vector(extract(fit, "mu.cf")),
      as.vector(predict(byHand, other, type = "mu")),
      info = deparse(group)
    )
    expect_equal(
      as.vector(predict(fit, other, type = "mu")),
      as.vector(extract(fit, "mu.cf"))
    )
  }
  ## a term of the parametric part has to have a finite value at both
  for (term in alist(
    log(z),
    ifelse(z == 1, x2, NA),
    (1 | ifelse(z == 1, g, NA))
  )) {
    expr <- bquote(bartc(y, z, x1, parametric = .(term), data = d))
    expect_error(fitTo(expr), "cannot be worked out at the other treatment")
  }
})

test_that("a term can call the user's function, which the fit keeps", {
  d <- rowsOf
  d$bent <- pmax(d$x1 - 0.5, 0)
  fit <- local({
    knot <- 0.5
    bend <- function(x) pmax(x - knot, 0)
    d <- d
    fitTo(quote(bartc(
      y,
      z,
      x2 + bend(x1) + I(z * bend(x2)),
      data = d,
      method.trt = "none",
      keepTrees = TRUE
    )))
  })
  d$bentToo <- pmax(d$x2 - 0.5, 0)
  byHand <- fitTo(quote(bartc(
    y,
    z,
    x2 + bent + I(z * bentToo),
    data = d,
    method.trt = "none",
    keepTrees = TRUE
  )))
  expect_equal(drawsTo(fit), drawsTo(byHand))
  kept <- unserialize(serialize(fit, NULL))
  for (type in c("mu.0", "icate")) {
    expect_equal(
      predict(kept, rowsOf[1:9, ], type = type),
      predict(byHand, d[1:9, ], type = type)
    )
  }
})

test_that("a term that goes by the other rows is fit, and predict refuses it", {
  d <- rowsOf
  d$centered <- d$x1 - mean(d$x1)
  d$byAge <- cut(d$age, 4)
  held <- "predict() will not work for new rows: 'I(x1 - mean(x1))' depends on"
  routes <- list(
    quote(bartc(y, z, x2 + TERM, data = d)),
    quote(bartc(y, z, x2 + TERM, data = d, method.trt = "glm")),
    quote(bartc(y, z, x2 + TERM, data = d, method.rsp = "bcf")),
    quote(bcf(y ~ x2 + TERM, d, treatment = z))
  )
  if (hasMixed) {
    routes <- c(
      routes,
      list(quote(
        bartc(y, z, x2, parametric = TERM, data = d, method.trt = "none")
      ))
    )
  }
  put <- function(expr, term) {
    do.call(substitute, list(expr, list(TERM = term)))
  }
  for (route in routes) {
    expr <- put(route, quote(I(x1 - mean(x1))))
    expectAs(expr, put(route, quote(centered)))
    ## where the trees are kept, one warning says that predict will stop
    expr$keepTrees <- TRUE
    of <- saidBy(fitTo(expr))
    expect_length(of$said, 1L)
    expect_match(of$said, held, fixed = TRUE)
    expect_error(
      predict(of$value, d[1:5, ]),
      "'I(x1 - mean(x1))' can't be used with new rows",
      fixed = TRUE
    )
  }
  ## one of the treatment too, which has its part of the other rows' at both
  expr <- quote(bartc(y, z, x1 + I(z * (x1 - mean(x1))), data = d))
  byHand <- quote(bartc(y, z, x1 + I(z * centered), data = d))
  expect_equal(
    drawsTo(suppressMessages(fitTo(expr))),
    drawsTo(suppressMessages(fitTo(byHand)))
  )
  ## but not by the treatment of the other rows
  for (route in routes) {
    expect_error(
      fitTo(put(route, quote(I(z - mean(z))))),
      "its value in a row depends on the treatment of other rows",
      fixed = TRUE
    )
  }
})

test_that("group.by = cut(age, 4) is fit, and predict asks for the groups", {
  d <- rowsOf
  d$byAge <- cut(d$age, 4)
  expr <- quote(bartc(
    y,
    z,
    x1,
    data = d,
    group.by = cut(age, 4),
    use.ranef = FALSE,
    keepTrees = TRUE
  ))
  byHand <- expr
  byHand$group.by <- quote(byAge)
  fits <- lapply(list(expr, byHand), function(e) suppressWarnings(fitTo(e)))
  expect_equal(drawsTo(fits[[1L]]), drawsTo(fits[[2L]]))
  new <- d[1:7, ]
  expect_error(
    predict(fits[[1L]], new),
    "pass the new rows' groups as group.by",
    fixed = TRUE
  )
  expect_equal(
    predict(fits[[1L]], new, group.by = new$byAge),
    predict(fits[[2L]], new)
  )
})

test_that("a confounder that the treatment is computed from is named", {
  d <- rowsOf
  said <- function(expr) saidBy(fitTo(expr))$said
  leavesOut <- "leaves out 'dose', since the treatment is computed from it"
  for (expr in alist(
    bartc(y, dose > 5, x1 + dose, data = d),
    bartc(y, dose > 5, x1 + log(dose), data = d)
  )) {
    expect_match(said(expr), leavesOut, fixed = TRUE)
  }
  few <- d[c("y", "dose", "x1")]
  expect_length(said(quote(bartc(y, dose > 5, ., data = few))), 0L)
  expect_length(said(quote(bartc(y, z, x1, data = d))), 0L)
})

test_that("a term with the treatment in a part of it leaves the scores whole", {
  d <- rowsOf
  of <- saidBy(fitTo(quote(bartc(y, z, x1 + cbind(x2, z * age), data = d))))
  expect_match(of$said, "does not have 'x2', 'age', since it leaves out")
  expect_equal(
    as.vector(of$value$p.score),
    as.vector(fitTo(quote(bartc(y, z, x1, data = d)))$p.score)
  )
  ## without data it is a term too, and not the values of one treatment
  y <- d$y
  z <- d$z
  scores <- of$value$p.score
  for (term in alist(cbind(x2, z * age), cbind(d$x2, d$z * d$age))) {
    isPart <- !identical(term[[2L]], quote(x2))
    x2 <- d$x2
    age <- d$age
    expr <- bquote(bartc(y, z, .(term), method.trt = scores))
    if (isPart) {
      expr[[3L]] <- quote(d$z)
    }
    expect_equal(
      drawsTo(fitTo(expr)),
      drawsTo(fitTo(quote(
        bartc(y, z, cbind(x2, z * age), data = d, method.trt = scores)
      )))
    )
  }
})

test_that("a term that has no value at the other treatment stops the call", {
  d <- rowsOf
  d$late <- ifelse(d$z == 1, d$x2, NA)
  expect_error(
    fitTo(quote(bartc(y, z, x1 + ifelse(z == 1, late, 0), data = d))),
    "it has no value there in rows 1, 4, 5, 8, 9 and 25 more",
    fixed = TRUE
  )
  d$site <- ifelse(d$z == 1, "a", "b")
  expect_error(
    fitTo(quote(bartc(y, z, x1 + paste(z, site), data = d))),
    "it has values there that no row of the fit has, '1 b', '0 a'",
    fixed = TRUE
  )
  short <- 1:7
  expect_error(
    fitTo(quote(bartc(y, z, x1 + short, data = d))),
    "variable lengths differ (found for 'short')",
    fixed = TRUE
  )
})

test_that("an argument that draws random numbers is worked out once", {
  d <- rowsOf
  calls <- 0L
  some <- function(n) {
    calls <<- calls + 1L
    sample(n, 50L)
  }
  for (method in c("bart", "glm", "none")) {
    calls <- 0L
    fit <- fitTo(bquote(
      bartc(y, z, x1, data = d, subset = some(60L), method.trt = .(method))
    ))
    expect_identical(calls, 1L)
    rows <- as.integer(rownames(d)[match(fit$data.rsp@y, d$y)])
    expect_length(unique(rows), 50L)
    if (method == "bart") {
      expect_identical(d$z[rows], as.vector(fit$trt))
    }
  }
})

test_that("a '.' stops where two columns have one name", {
  d <- rowsOf[c("y", "z", "x1", "x2")]
  names(d)[4L] <- "x1"
  expect_error(
    fitTo(quote(bartc(y, z, ., data = d))),
    "duplicated name 'x1' in data frame using '.'",
    fixed = TRUE
  )
})

test_that("a forest reads its family from the rows that have weight", {
  d <- rowsOf
  d$b <- as.integer(d$y > 0)
  d$w <- rep_len(c(1, 1, 1, 0), 60L)
  for (expr in alist(
    bcf(b ~ x1, d, treatment = z, weights = w),
    bartc(b, z, x1, data = d, weights = w, weights.rsp = w, method.rsp = "bcf")
  )) {
    d$b[d$w == 0] <- 0L
    expect_true(all(abs(fitted(fitTo(expr), "mu.cf") - 0.5) <= 0.5))
    d$b[d$w == 0] <- 999L
    expect_error(
      fitTo(expr),
      "the response of a binary fit must be 0 or 1 in every row"
    )
  }
})

test_that("an argument that bart does not take is named as not used", {
  d <- rowsOf
  for (list in c("args.rsp", "args.trt")) {
    expr <- quote(bartc(y, z, x1, data = d))
    expr[[list]] <- quote(list(n.perturb.cuts = 2L))
    expect_warning(
      fitTo(expr),
      "arguments not used: 'n.perturb.cuts' (not an argument of dbarts::bart)",
      fixed = TRUE
    )
  }
})

test_that("a column of the confounders does not hide a variable of the caller's", {
  d <- rowsOf
  y <- d$y
  z <- d$z
  o <- d$age / 10
  w <- d$age
  g <- d$clinic
  ## the matrix has other things under these names, the treatment's too
  X <- cbind(o = d$x1, w = d$x2, g = d$dose, z = d$x1 * d$x2)
  U <- X
  colnames(U) <- c("a", "b", "c", "d")
  for (extra in list(
    quote(list(offset.rsp = o)),
    quote(list(offset.rsp = z * o)),
    quote(list(weights = w)),
    quote(list(weights.rsp = w, method.rsp = "p.weight")),
    quote(list(subset = g > 1)),
    quote(list(group.by = g, use.ranef = FALSE))
  )) {
    expr <- as.call(c(
      quote(bartc),
      quote(y),
      quote(z),
      quote(X),
      as.list(extra)[-1L]
    ))
    byHand <- expr
    byHand[[4L]] <- quote(U)
    expect_equal(
      drawsTo(suppressMessages(fitTo(expr))),
      drawsTo(suppressMessages(fitTo(byHand))),
      info = deparse(extra)
    )
  }
  ## new rows cannot say which of the two theirs is, so predict asks
  fit <- fitTo(quote(bartc(y, z, X, offset.rsp = o, keepTrees = TRUE)))
  expect_error(
    predict(fit, X, type = "mu.0"),
    "'offset.rsp' has no value for the rows of 'newdata'; give predict an 'off"
  )
  expect_equal(
    predict(fit, X, type = "mu.0", offset = o),
    extract(fit, "mu.0"),
    ignore_attr = TRUE
  )
})

test_that("one name for two things in two equations stops", {
  d <- rowsOf
  v <- d$x1
  own <- local({
    v <- d$x2
    ~ x1 + v
  })
  expect_error(
    fitTo(quote(
      bartc(y, z, x1 + v, data = d, args.trt = list(confounders = own))
    )),
    "'v' is one thing in one argument and another in the next",
    fixed = TRUE
  )
})

test_that("a function that is named by a string is the caller's, and predict stops", {
  d <- rowsOf
  fit <- local({
    knot <- 0.5
    bend <- function(x) max(x - knot, 0)
    d <- d
    suppressWarnings(fitTo(quote(bartc(
      y,
      z,
      x2 + I(z * sapply(x1, "bend")),
      data = d,
      method.trt = "none",
      keepTrees = TRUE
    ))))
  })
  d$bent <- pmax(d$x1 - 0.5, 0)
  byHand <- fitTo(quote(
    bartc(y, z, x2 + I(z * bent), data = d, method.trt = "none")
  ))
  expect_equal(drawsTo(fit), drawsTo(byHand))
  expect_error(
    predict(fit, rowsOf[1:9, ], type = "icate"),
    "can't be used with new rows; add its part without the treatment to 'data'"
  )
})

test_that("a number in a list given as data is a number", {
  d <- c(as.list(rowsOf), k = 5)
  expectAs(
    quote(bartc(y, z, x1 + I(k * x2), data = d)),
    quote(bartc(y, z, x1 + I(5 * x2), data = d))
  )
  expect_error(
    fitTo(quote(bartc(y, z, x1 + k, data = d))),
    "variable lengths differ (found for 'k')",
    fixed = TRUE
  )
})

test_that("a variable of the caller's stops where 'na.action' does not tell its rows", {
  d <- rowsOf
  held <- d$age
  sorted <- function(d) d[order(d$x1), ]
  lost <- function(d) {
    d <- sorted(d)
    row.names(d) <- NULL
    d
  }
  expr <- quote(bartc(y, z, x1, data = d, offset.rsp = z * held))
  expr$na.action <- quote(sorted)
  byHand <- quote(bartc(y, z, x1, data = sorted(d), offset.rsp = z * age))
  expectAs(expr, byHand)
  expr$na.action <- quote(lost)
  expect_error(fitTo(expr), "cannot tell which rows 'na.action' returned")
})

test_that("a part of the caller's data that the treatment is computed from is known", {
  d <- rowsOf
  d$trt <- d$z
  d$dose <- ifelse(d$z == 1, 5, 1) + abs(d$x2)
  m <- cbind(a = d$x1, t = d$z)
  y <- d$y
  x1 <- d$x1
  x2 <- d$x2
  trt <- d$z
  dose <- d$dose
  g <- d$clinic
  same <- function(expr, byHand) {
    said <- character()
    fit <- withCallingHandlers(fitTo(expr), message = function(m) {
      said <<- c(said, conditionMessage(m))
      invokeRestart("muffleMessage")
    })
    byHand <- suppressMessages(fitTo(byHand))
    expect_equal(drawsTo(fit), drawsTo(byHand), info = deparse1(expr))
    expect_equal(fit$p.score, byHand$p.score, info = deparse1(expr))
    paste(said, collapse = "")
  }
  plain <- quote(bartc(y, trt, x1 + I(trt * x1)))
  for (expr in alist(
    bartc(d$y, d$trt == 1, d$x1 + I(d$trt * d$x1)),
    bartc(d$y, d[["trt"]] > 0, d$x1 + I(d[["trt"]] * d$x1)),
    bartc(d$y, m[, "t"] == 1, m[, "a"] + I(m[, "t"] * m[, "a"])),
    bartc(d$y, with(d, trt), d$x1 + I(d$trt * d$x1)),
    bartc(d$y, with(d, trt == 1), d$x1 + I(d$trt * d$x1))
  )) {
    same(expr, plain)
  }
  same(
    quote(bartc(d$y, d$trt == 1, d$x1, offset.rsp = 0.5 * d$trt)),
    quote(bartc(y, trt == 1, x1, offset.rsp = 0.5 * trt))
  )
  said <- same(
    quote(bartc(d$y, d$dose > 4, d$x1 + d$dose)),
    quote(bartc(y, dose > 4, x1 + dose))
  )
  expect_match(said, "leaves out 'd$dose', since", fixed = TRUE)
  skip_if_not_installed("stan4bart", "0.0-14")
  same(
    quote(bartc(d$y, d$trt == 1, d$x1, group.by = paste(d$trt, d$clinic))),
    quote(bartc(y, trt == 1, x1, group.by = paste(trt, g)))
  )
})

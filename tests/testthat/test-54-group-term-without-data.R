context("a parametric equation with a group's term fits without data")

set.seed(54)
gtN <- 100L
gtData <- data.frame(
  x = rnorm(gtN),
  v = rnorm(gtN),
  k = factor(rep_len(1:5, gtN))
)
gtData$kNumber <- as.integer(gtData$k)
gtData$z <- rbinom(gtN, 1L, pnorm(0.5 * gtData$x))
gtData$y <- gtData$x + gtData$z + gtData$kNumber / 3 + rnorm(gtN, 0, 0.5)
gtX <- cbind(x = gtData$x)
y <- gtData$y
z <- gtData$z
v <- gtData$v
k <- gtData$k
kNumber <- gtData$kNumber
gtEquation <- quote(v + (1 | k))

gtFit <- function(..., method.trt) {
  suppressMessages(eval(
    as.call(c(
      list(quote(bartc), quote(y), quote(z), ...),
      list(
        method.trt = method.trt,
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

test_that("without data, a group's term is read as with data", {
  skip_if_not_installed("stan4bart", "0.0-14")
  skip_if_not_installed("lme4")
  forms <- list(
    quote((1 | k)),
    quote(v + (1 | k)),
    quote((1 | kNumber)),
    "(1 | k)",
    quote(gtEquation)
  )
  for (method.trt in c("bart", "glm")) {
    for (parametric in forms) {
      info <- paste(method.trt, deparse1(parametric))
      without <- gtFit(
        quote(gtX),
        parametric = parametric,
        method.trt = method.trt
      )
      with <- gtFit(
        quote(x),
        data = quote(gtData),
        parametric = parametric,
        method.trt = method.trt
      )
      expect_equal(
        unname(extract(without, "cate")),
        unname(extract(with, "cate")),
        info = info
      )
      new <- gtData[1:8, c("z", "v", "k", "kNumber", "x")]
      newWithout <- new[c("z", "v", "k", "kNumber")]
      newWithout$gtX <- gtX[1:8, , drop = FALSE]
      expect_equal(
        unname(predict(without, newWithout)),
        unname(predict(with, new)),
        info = info
      )
    }
  }
})

test_that("a bar inside a function is no group's term", {
  skip_if_not_installed("stan4bart", "0.0-14")
  fit <- gtFit(
    quote(gtX),
    parametric = quote(as.numeric(v > 0 | v < -1)),
    method.trt = "bart"
  )
  expect_equal(length(fit$fit.rsp$reTrms$flist), 0L)
})

test_that("a group's term that came through '...' is read where it was written", {
  skip_if_not_installed("stan4bart", "0.0-14")
  skip_if_not_installed("lme4")
  inner <- function(...) bartc(...)
  outer <- function(...) inner(...)
  for (parametric in list(quote((1 | k)), quote((1 | kNumber)))) {
    direct <- gtFit(quote(gtX), parametric = parametric, method.trt = "glm")
    for (wrapper in list(quote(inner), quote(outer))) {
      info <- paste(deparse1(wrapper), deparse1(parametric))
      call <- call(
        deparse1(wrapper),
        quote(y),
        quote(z),
        quote(gtX),
        parametric = parametric,
        method.trt = "glm",
        n.samples = 10L,
        n.burn = 10L,
        n.trees = 5L,
        n.chains = 2L,
        n.threads = 1L,
        seed = 3L,
        verbose = FALSE
      )
      expect_no_warning(through <- suppressMessages(eval(call)))
      expect_equal(
        unname(extract(through, "cate")),
        unname(extract(direct, "cate")),
        info = info
      )
      expect_equal(length(through$fit.rsp$reTrms$flist), 1L, info = info)
    }
  }
})

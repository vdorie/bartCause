context("data written as an expression")

set.seed(35)
deN <- 60L
deData <- data.frame(x = rnorm(deN), x2 = runif(deN))
deData$z <- rbinom(deN, 1L, pnorm(0.3 * deData$x))
deData$y <- 1 + deData$x + deData$z + rnorm(deN, 0, 0.3)
deData$y[c(3L, 20L)] <- NA

## a direct call, its arguments written as the expressions a user would write
deFit <- function(response, confounders, data, ...) {
  eval(
    as.call(c(
      list(
        quote(bartCause::bartc),
        response,
        quote(z),
        confounders,
        data = data
      ),
      list(
        verbose = FALSE,
        seed = 7L,
        n.samples = 20L,
        n.burn = 20L,
        n.trees = 10L,
        n.chains = 1L,
        n.threads = 1L
      ),
      list(...)
    )),
    parent.frame()
  )
}
deSumm <- function(fit) {
  list(
    est = as.vector(extract(fit, "cate")),
    trt = fit$trt,
    missing = fit$missingRows
  )
}

test_that("data given as d[rows, ] or subset(d, ...) fits as the same data held in a variable, on every treatment route", {
  kept <- deData[1:50, ]
  sub <- subset(deData, x > -1)
  for (method.trt in c("none", "glm", "bart")) {
    expect_equal(
      deSumm(deFit(
        quote(y),
        quote(x + x2),
        data = quote(deData[1:50, ]),
        method.trt = method.trt
      )),
      deSumm(deFit(
        quote(y),
        quote(x + x2),
        data = quote(kept),
        method.trt = method.trt
      ))
    )
    expect_equal(
      deSumm(deFit(
        quote(y),
        quote(x + x2),
        data = quote(subset(deData, x > -1)),
        method.trt = method.trt
      )),
      deSumm(deFit(
        quote(y),
        quote(x + x2),
        data = quote(sub),
        method.trt = method.trt
      ))
    )
  }
  fit <- deFit(
    quote(y),
    quote(x + x2),
    data = quote(deData[1:50, ]),
    method.trt = "none"
  )
  expect_true(any(fit$missingRows))
  expect_equal(fit$call$data, quote(deData[1:50, ]))
})

test_that("data given as an expression is read with a response given as an expression and with the propensity score as a covariate", {
  kept <- deData[1:50, ]
  expect_equal(
    deSumm(deFit(
      quote(y),
      quote(x + x2),
      data = quote(deData[1:50, ]),
      method.trt = "none",
      p.scoreAsCovariate = FALSE
    )),
    deSumm(deFit(
      quote(y),
      quote(x + x2),
      data = quote(kept),
      method.trt = "none",
      p.scoreAsCovariate = FALSE
    ))
  )
  expect_equal(
    deSumm(deFit(
      quote(y + 0),
      quote(x + x2),
      data = quote(deData[1:50, ]),
      method.trt = "none"
    )),
    deSumm(deFit(
      quote(y + 0),
      quote(x + x2),
      data = quote(kept),
      method.trt = "none"
    ))
  )
})

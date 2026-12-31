context("tmle where responses are missing")

set.seed(65)
n <- 120L
tmleData <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
tmleData$z <- rbinom(n, 1L, plogis(0.4 * tmleData$x1))
tmleData$full <- with(tmleData, x1 + x2 + z * (1 + x1) + rnorm(n, sd = 0.5))
tmleData$count <- rpois(n, with(tmleData, exp(0.3 * x1 + 0.4 * z)))
tmleData$is.read <- rbinom(n, 1L, with(tmleData, plogis(1 - x1 + 0.5 * z)))
tmleData$y <- replace(tmleData$full, tmleData$is.read == 0, NA)
tmleData$count.na <- replace(tmleData$count, tmleData$is.read == 0, NA)
tmleData$w <- replace(runif(n, 0.5, 2), c(1:6, 31:34), 0)
tmleData$g <- factor(rep(c("a", "b"), each = n / 2L))

tmleFit <- function(...) {
  call <- match.call(expand.dots = TRUE)
  call[[1L]] <- quote(bartCause::bartc)
  settings <- alist(
    treatment = z,
    confounders = x1 + x2,
    data = tmleData,
    method.trt = "glm",
    method.rsp = "tmle",
    seed = 3L,
    n.samples = 4L,
    n.burn = 5L,
    n.trees = 10L,
    n.chains = 1L,
    n.threads = 1L,
    verbose = FALSE
  )
  isNew <- !(names(settings) %in% names(call))
  call[names(settings)[isNew]] <- settings[isNew]
  suppressMessages(eval(call, parent.frame()))
}

test_that("the estimate is that of tmle::tmle called with Delta and pDelta1", {
  skip_on_cran()
  skip_if_not_installed("tmle")
  model <- glm(is.read ~ x1 + x2 + z, binomial, tmleData)
  chance <- sapply(0:1, function(arm) {
    predict(model, replace(tmleData, "z", arm), type = "response")
  })
  treated <- glm(z ~ x1 + x2, binomial, tmleData)
  for (estimand in c("ate", "att", "atc")) {
    fit <- tmleFit(y, estimand = estimand)
    mu <- lapply(c("mu.0", "mu.1"), function(type) {
      suppressWarnings(extract(fit, type, sample = "all"))
    })
    byHand <- sapply(1:4, function(i) {
      of <- tmle::tmle(
        Y = tmleData$y,
        A = tmleData$z,
        W = matrix(0, n, 1L),
        Delta = tmleData$is.read,
        Q = cbind(mu[[1L]][i, ], mu[[2L]][i, ]),
        g1W = pmin(pmax(fitted(treated), 0.025), 0.975),
        pDelta1 = chance
      )
      of <- of$estimates[[toupper(estimand)]]
      c(est = of$psi, se = sqrt(of$var.psi))
    })
    expect_equal(fit$est, t(byHand), label = estimand)
  }
})

test_that("the model of who has a response is of the kind that method.trt names", {
  stub <- function(Y, A, ...) {
    given <- list(...)
    if (is.null(given$pDelta1)) {
      stop("no pDelta1")
    }
    est <- list(psi = mean(given$pDelta1[, 1L]), var.psi = 1)
    list(estimates = list(ATE = est, ATT = est, ATC = est))
  }
  environment(stub) <- baseenv()
  local_mocked_bindings(
    getTMLEFunction = function(...) stub,
    .package = "bartCause"
  )
  averaged <- function(p) {
    if (is.null(dim(p))) p else apply(p, length(dim(p)), mean)
  }
  truth <- with(tmleData, plogis(1 - x1 + 0.5))
  scores <- plogis(0.4 * tmleData$x1)
  expectAt <- function(fit, isDrawn, label) {
    p <- fit$p.recorded
    expect_identical(names(p), c("ctl", "trt"), label = label)
    expect_equal(!is.null(dim(p$trt)), isDrawn, label = label)
    expect_equal(length(averaged(p$trt)), n, label = label)
    expect_gt(cor(averaged(p$trt), truth), 0.5)
    expect_equal(mean(fit$est[, "est"]), mean(p$ctl), label = label)
    expect_identical(refit(fit, n.threads = 1L)$est, fit$est, label = label)
  }
  expectAt(tmleFit(y), FALSE, "glm")
  bart <- tmleFit(y, method.trt = "bart", n.burn = 50L)
  expectAt(bart, TRUE, "bart")
  expectAt(tmleFit(y, method.trt = scores, n.burn = 50L), FALSE, "given")
  drawn <- matrix(scores, n, 4L)
  expectAt(tmleFit(y, method.trt = drawn, n.burn = 50L), TRUE, "drawn")

  ## no draw of the other two models moves
  other <- tmleFit(
    y,
    method.rsp = "p.weight",
    method.trt = "bart",
    n.burn = 50L
  )
  for (name in c("mu.hat.obs", "mu.hat.cf", "samples.p.score")) {
    expect_identical(bart[[name]], other[[name]], label = name)
  }

  said <- capture.output(tmleFit(y, verbose = TRUE))
  expect_equal(said[3L], "fitting model of missing responses via method 'glm'")
})

test_that("a weight of 0 in weights.rsp is a missing response, and one in weights is no row", {
  skip_if_not_installed("tmle")
  ofZero <- tmleFit(count, weights.rsp = is.read, family = "nbinom")
  ofNA <- tmleFit(count.na, family = "nbinom")
  expect_identical(ofZero$p.recorded, ofNA$p.recorded)
  expect_equal(
    mean(ofZero$est[, "est"]),
    mean(ofNA$est[, "est"]),
    tolerance = 0.3
  )

  fit <- tmleFit(y, weights = w)
  isIn <- tmleData$w > 0
  model <- glm(
    is.read ~ x1 + x2 + z,
    quasibinomial,
    tmleData,
    weights = w / mean(w)
  )
  chance <- predict(model, replace(tmleData, "z", 1), type = "response")
  expect_equal(fit$p.recorded$trt[isIn], unname(chance)[isIn])
  expect_true(all(is.na(fit$p.recorded$trt[!isIn])))

  ## with every missing response in a row of weight 0, nobody's is missing
  tmleData$w <- tmleData$is.read
  expect_null(tmleFit(y, weights = w)$p.recorded)
  expect_null(tmleFit(full)$p.recorded)
})

test_that("a chance of exactly 0 or 1 is one that tmle takes", {
  skip_if_not_installed("tmle")
  fit <- tmleFit(y, estimand = "att")
  fit$p.recorded$ctl[3:4] <- 1
  fit$p.recorded$trt[1:2] <- 0
  ## a glm of tmle's warns of fitted probabilities that are 0 or 1
  again <- suppressWarnings(refit(fit, n.threads = 1L))
  expect_true(all(is.finite(again$est)))
})

test_that("tmle stops where it cannot say what a missing response changes", {
  getTMLEFunction <- bartCause:::getTMLEFunction
  expect_error(
    getTMLEFunction(FALSE, TRUE, version = NULL),
    "needs the package tmle where a response is missing"
  )
  skip_if_not_installed("tmle")
  tmleData$y.trt <- replace(tmleData$full, tmleData$z == 0, NA)
  local({
    local_mocked_bindings(
      fitPropensity = function(...) stop("the treatment model was fit"),
      .package = "bartCause"
    )
    expect_error(
      tmleFit(y.trt),
      "cannot target the ate when no control row has a response",
      fixed = TRUE
    )
    ## the treatment model does not read x2, that of who has a response does
    tmleData$x2[1:3] <- NA
    expect_error(
      tmleFit(y, args.trt = list(confounders = quote(x1))),
      "needs a model of who has a response, .* 'x2' is missing in 3 rows; use"
    )
    tmleData$y.trt[tmleData$g == "a"] <- tmleData$full[tmleData$g == "a"]
    expect_error(
      tmleFit(y.trt, group.by = g, use.ranef = FALSE, group.effects = TRUE),
      "group 'b' lacks one among the rows with a response",
      fixed = TRUE
    )
  })
  old <- tmleFit(y)
  old$p.recorded <- NULL
  expect_error(refit(old, n.threads = 1L), "call bartc again")
})

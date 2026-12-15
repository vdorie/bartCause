context(
  "a weighted continuous fit warns about no weights nowhere in bartCause's own draws"
)

set.seed(41)
wnN <- 80L
wnData <- data.frame(
  x1 = rnorm(wnN),
  x2 = rnorm(wnN),
  g = factor(rep_len(letters[1:4], wnN)),
  w = runif(wnN, 0.5, 2)
)
wnData$z <- rbinom(wnN, 1L, pnorm(0.5 * wnData$x1))
wnData$y <- wnData$x1 + wnData$z + as.integer(wnData$g) / 3 + rnorm(wnN, 0, 0.5)
wnVector <- wnData$w

wnFit <- function(frame, weights, route) {
  eval(as.call(c(
    list(
      quote(bartc),
      quote(y),
      quote(z),
      quote(x1 + x2),
      data = quote(frame),
      weights.rsp = weights
    ),
    route,
    list(
      n.samples = 20L,
      n.burn = 10L,
      n.trees = 10L,
      n.chains = 2L,
      n.threads = 1L,
      seed = 4L,
      verbose = FALSE,
      keepTrees = TRUE
    )
  )))
}

test_that("weighted continuous fits, and bartCause's own draws from them, raise no warning on any route", {
  missing <- wnData
  missing$y[c(3L, 17L)] <- NA
  missing$g[c(5L, 9L)] <- NA
  routes <- list(list(), list(group.by = quote(g), use.ranef = FALSE))
  if (
    requireNamespace("stan4bart", quietly = TRUE) &&
      packageVersion("stan4bart") >= "0.0-14"
  ) {
    routes <- c(
      routes,
      list(list(group.by = quote(g)), list(parametric = quote(x2 + (1 | g))))
    )
  }
  for (route in routes) {
    for (weights in list(quote(w), quote(wnVector), quote(w * 2))) {
      for (frame in list(wnData, missing)) {
        info <- paste(names(route), deparse(weights), anyNA(frame$y))
        expect_warning(fit <- wnFit(frame, weights, route), NA, info = info)
        expect_warning(summary(fit), NA, info = info)
        for (type in c("icate", "mu.1", "y.cf", "pate")) {
          expect_warning(extract(fit, type), NA, info = paste(info, type))
        }
        newdata <- frame[1:6, ]
        for (type in c("mu", "y", "mu.0", "y.1", "icate")) {
          expect_warning(
            predict(
              fit,
              newdata,
              type = type,
              group.by = if (!is.null(route$group.by)) newdata$g
            ),
            NA,
            info = paste(info, type)
          )
        }
      }
    }
  }
})

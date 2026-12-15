context("noise of a counted Student t row inside an average")

## Exact quantiles of the average of w people's t noise, L(w) / w, at
## p = 0.75, 0.9, 0.975 and 0.995, one row per (nu, w), computed independently
## of the package's table: by Gil-Pelaez inversion of its characteristic
## function phi(s / w)^w with integrate(), and, at fewer than 1 degree of
## freedom and at counts of 1e-4 and below, by the same inversion moved onto
## the imaginary axis, with R's Bessel J and Y functions.
exactAverageQuantiles <- rbind(
  c(1.5, 0.25, 1.03926, 2.80888, 8.55202, 27.2234),
  c(1.5, 0.5, 0.962726, 2.5107, 7.233, 22.117),
  c(1.5, 1.5, 0.815452, 2.01271, 5.36897, 15.6626),
  c(1.5, 2.5, 0.741039, 1.78774, 4.62719, 13.2852),
  c(1.5, 10.5, 0.536323, 1.23011, 2.98163, 8.30511),
  c(1.5, 20, 0.454066, 1.02468, 2.43108, 6.71284),
  c(3, 0.25, 1.11347, 2.60672, 5.88297, 12.4271),
  c(3, 0.5, 0.938697, 2.09431, 4.36452, 8.56698),
  c(3, 1.5, 0.668737, 1.40316, 2.63056, 4.65399),
  c(3, 2.5, 0.55693, 1.14374, 2.06088, 3.49051),
  c(3, 10.5, 0.311936, 0.615583, 1.02426, 1.56257),
  c(3, 20, 0.234901, 0.458663, 0.745924, 1.09732),
  c(4, 0.25, 1.14396, 2.57093, 5.36396, 10.2711),
  c(4, 0.5, 0.936352, 2.01066, 3.88413, 6.8967),
  c(4, 1.5, 0.636789, 1.29563, 2.27311, 3.63462),
  c(4, 2.5, 0.519732, 1.03905, 1.76299, 2.70422),
  c(4, 10.5, 0.27736, 0.538032, 0.859226, 1.20938),
  c(4, 20, 0.205304, 0.395383, 0.621961, 0.854923),
  c(5, 0.25, 1.16666, 2.55383, 5.07132, 9.14586),
  c(5, 0.5, 0.93612, 1.96431, 3.62762, 6.07473),
  c(5, 1.5, 0.618433, 1.23759, 2.09686, 3.18064),
  c(5, 2.5, 0.498916, 0.983884, 1.6207, 2.37018),
  c(5, 10.5, 0.259716, 0.500139, 0.785789, 1.0745),
  c(5, 20, 0.190799, 0.365502, 0.568188, 0.76473),
  c(10, 0.25, 1.22879, 2.53474, 4.51163, 7.14624),
  c(10, 0.5, 0.939643, 1.88083, 3.17282, 4.7294),
  c(10, 1.5, 0.583469, 1.13438, 1.81263, 2.5253),
  c(10, 2.5, 0.460574, 0.888472, 1.39868, 1.91045),
  c(10, 10.5, 0.23053, 0.43989, 0.678202, 0.900772),
  c(10, 20, 0.167764, 0.319501, 0.49078, 0.648667),
  c(60, 0.25, 1.31908, 2.55089, 4.03149, 5.5251),
  c(60, 2.5, 0.431946, 0.822409, 1.2626, 1.66748),
  c(0.5, 1e-09, 0.707107, 2.17625, 8.98464, 45.0121),
  c(0.5, 1e-04, 0.707397, 2.17849, 9.02017, 45.7647),
  c(0.5, 0.25, 0.952602, 4.24468, 47.5907, 1059.67),
  c(0.5, 2.5, 2.76213, 22.5544, 398.992, 10223.1),
  c(0.9, 1e-09, 0.948683, 2.91975, 12.0542, 60.3901),
  c(0.9, 1e-04, 0.948755, 2.9203, 12.0628, 60.5667),
  c(0.9, 0.25, 0.990864, 3.1802, 14.5783, 85.6004),
  c(0.9, 2.5, 1.10932, 3.75677, 18.2358, 109.724),
  c(3, 1e-06, 1.73202, 5.33043, 22.0033, 110.158),
  c(60, 1e-06, 7.74245, 23.8127, 98.0022, 484.565)
)
exactProbs <- c(0.75, 0.9, 0.975, 0.995)

## The exact quantiles of L(w) / w at exactProbs: from the table above, a t's
## at a count of 1, and at 1 degree of freedom the Cauchy's at every count, as
## the average of Cauchy draws is a Cauchy of the same scale.
exactQuantiles <- function(nu, w) {
  if (nu == 1) {
    return(qcauchy(exactProbs))
  }
  if (w == 1) {
    return(qt(exactProbs, nu))
  }
  row <- exactAverageQuantiles[, 1L] == nu & exactAverageQuantiles[, 2L] == w
  exactAverageQuantiles[row, -(1:2)]
}

## Whether the draws 'x' of a symmetric noise fall within the exact quantiles
## 'q' at exactProbs as often as they should: the share of |x| <= q against
## 2 p - 1, within 4.5 binomial standard errors. Over the roughly 270 checks
## in this file a correct draw fails one with probability about 2e-3 under a
## fresh seed. At 1e5 draws the bound is 0.007 at the 0.75 point and 0.0014
## at the 0.995 point; a count of 10.5 drawn without its half person shifts
## the share at the 0.75 point by about 0.015 at 1 and 1.5 degrees of freedom.
expectCoverage <- function(x, q, info) {
  inside <- vapply(q, function(qp) mean(abs(x) <= qp), 0)
  level <- 2 * exactProbs - 1
  bound <- 4.5 * sqrt(level * (1 - level) / length(x))
  expect_true(
    all(abs(inside - level) <= bound),
    info = paste0(
      info,
      ": share ",
      paste(format(inside, digits = 4), collapse = " "),
      " for ",
      paste(level, collapse = " ")
    )
  )
}

n.draws <- 1e5L

test_that("a counted row's noise is the average of its people's t noise, at whole and fractional counts", {
  set.seed(48)
  counts <- c(0.25, 0.5, 1, 1.5, 2.5, 10.5, 20)
  ev <- matrix(0, n.draws, length(counts))
  for (nu in c(1, 1.5, 3, 4, 5, 10)) {
    drawn <- bartCause:::countedStudentNoise(
      ev,
      rep(1, n.draws),
      rep(nu, n.draws),
      counts
    )
    for (i in seq_along(counts)) {
      expectCoverage(
        drawn[, i],
        exactQuantiles(nu, counts[i]),
        paste("nu", nu, "count", counts[i])
      )
    }
  }
  ## past 50 degrees of freedom the table reads phi by its asymptotic form
  drawn <- bartCause:::countedStudentNoise(
    matrix(0, n.draws, 2L),
    rep(1, n.draws),
    rep(60, n.draws),
    c(0.25, 2.5)
  )
  expectCoverage(drawn[, 1L], exactQuantiles(60, 0.25), "nu 60 count 0.25")
  expectCoverage(drawn[, 2L], exactQuantiles(60, 2.5), "nu 60 count 2.5")
  ## the noise is in units of sigma
  scaled <- bartCause:::countedStudentNoise(
    matrix(0, n.draws, 1L),
    rep(3, n.draws),
    rep(4, n.draws),
    2.5
  )
  expectCoverage(scaled / 3, exactQuantiles(4, 2.5), "sigma 3")
})

test_that("each draw's fraction is drawn at that draw's degrees of freedom", {
  set.seed(5)
  nu <- rep(c(3, 10), length.out = n.draws)
  drawn <- bartCause:::countedStudentNoise(
    matrix(0, n.draws, 2L),
    rep(1, n.draws),
    nu,
    c(0.25, 2.5)
  )
  for (value in c(3, 10)) {
    at <- nu == value
    expectCoverage(
      drawn[at, 1L],
      exactQuantiles(value, 0.25),
      paste("nu", value, "count 0.25")
    )
    expectCoverage(
      drawn[at, 2L],
      exactQuantiles(value, 2.5),
      paste("nu", value, "count 2.5")
    )
  }
})

test_that("rows whose counts add to w have the noise of one row of count w", {
  set.seed(7)
  ## the total of each split, sum of w_i times its rows' noise, over the
  ## total count, is the average of that many people's noise
  total <- function(nu, counts) {
    drawn <- bartCause:::countedStudentNoise(
      matrix(0, n.draws, length(counts)),
      rep(1, n.draws),
      rep(nu, n.draws),
      counts
    )
    as.vector(drawn %*% counts) / sum(counts)
  }
  for (nu in c(1.5, 3, 10)) {
    for (counts in list(c(1.5, 0.5, 0.5), rep(0.25, 10L), c(1, 1, 0.5))) {
      expectCoverage(
        total(nu, counts),
        exactQuantiles(nu, 2.5),
        paste("nu", nu, "counts", paste(counts, collapse = " + "))
      )
    }
  }
})

test_that("a whole count's noise is a normal over the root of its people's gamma draws", {
  n <- 50L
  nu <- rep(c(3, 7.5, 12), length.out = n)
  sigma <- seq_len(n) / 10
  counts <- c(3, 1, 3, 2)
  set.seed(9)
  tables <- new.env(parent = emptyenv())
  drawn <- bartCause:::countedStudentNoise(
    matrix(1, n, 4L),
    sigma,
    nu,
    counts,
    tables
  )
  expect_identical(ls(tables), character())
  ## by hand: the normals of the rows in order, then the gammas a person at a
  ## time over the rows from the largest count down (rows 1 and 3, then 4,
  ## then 2)
  set.seed(9)
  z <- matrix(rnorm(4L * n), n)
  lambda <- matrix(0, n, 4L)
  for (people in 1:3) {
    rows <- c(1L, 3L, 4L, 2L)[c(3, 3, 2, 1) >= people]
    g <- matrix(rgamma(length(rows) * n, nu / 2, nu / 2), n)
    lambda[, rows] <- lambda[, rows] + 1 / g
  }
  wanted <- 1 + sigma * (z * sqrt(lambda)) / rep(counts, each = n)
  expect_identical(drawn, wanted)
})

test_that("a fraction's table is built once for each degrees of freedom and fraction, and read by both", {
  set.seed(1)
  n <- 40L
  nu <- rep(c(3, 30), length.out = n)
  tables <- new.env(parent = emptyenv())
  ## counts with one fraction of a person share its table
  counts <- c(0.25, 1.25, 2.5, 3.5, 4)
  bartCause:::countedStudentNoise(
    matrix(0, n, 5L),
    rep(1, n),
    nu,
    counts,
    tables
  )
  keys <- sprintf(
    "%.17g %.17g",
    rep(c(3, 30), 2L),
    rep(c(0.25, 0.5), each = 2L)
  )
  expect_setequal(ls(tables), keys)
  built <- mget(keys, envir = tables)
  bartCause:::countedStudentNoise(
    matrix(0, n, 5L),
    rep(1, n),
    nu,
    counts,
    tables
  )
  expect_identical(mget(keys, envir = tables), built)
  ## a table in the cache is the one read: one that draws 0 for nu = 30 and
  ## a fraction of 0.25 leaves those draws' count 0.25 rows with no noise, and
  ## their count 1.25 rows with one person's
  zero <- list(nu = 30, f = 0.25, cdfMax = 1, xMax = 0, inverse = function(u) {
    0 * u
  })
  assign(keys[2L], zero, envir = tables)
  drawn <- bartCause:::countedStudentNoise(
    matrix(0, n, 5L),
    rep(1, n),
    nu,
    counts,
    tables
  )
  expect_true(all(drawn[nu == 30, 1L] == 0))
  expect_true(all(drawn[nu == 3, 1L] != 0))
  expect_true(all(drawn[, 2L] != 0))
})

test_that("every count above 0 is drawn, at every degrees of freedom", {
  set.seed(11)
  ## counts far below a person, and fewer than 1 degree of freedom
  for (nu in c(0.5, 0.9)) {
    counts <- c(1e-9, 1e-4, 0.25, 2.5)
    drawn <- bartCause:::countedStudentNoise(
      matrix(0, n.draws, length(counts)),
      rep(1, n.draws),
      rep(nu, n.draws),
      counts
    )
    for (i in seq_along(counts)) {
      expectCoverage(
        drawn[, i],
        exactQuantiles(nu, counts[i]),
        paste("nu", nu, "count", counts[i])
      )
    }
  }
  for (nu in c(3, 60)) {
    drawn <- bartCause:::countedStudentNoise(
      matrix(0, n.draws, 1L),
      rep(1, n.draws),
      rep(nu, n.draws),
      1e-6
    )
    expectCoverage(
      drawn,
      exactQuantiles(nu, 1e-6),
      paste("nu", nu, "count 1e-6")
    )
  }
  ## a fit with a count of 5e-4 draws its effects
  d <- formData
  d$y <- d$x1 + d$z + 0.5 * rt(nrow(d), 4)
  d$count <- rep(c(1, 2, 5e-4), length.out = nrow(d))
  fit <- suppressWarnings(bartCause::bartc(
    y,
    z,
    x1 + x2,
    data = d,
    family = "student",
    weights.rsp = count,
    weights.type = "frequency",
    n.samples = 5L,
    n.burn = 5L,
    n.chains = 1L,
    n.threads = 1L,
    n.trees = 5L,
    verbose = FALSE,
    seed = 3L
  ))
  expect_true(all(is.finite(extract(fit, "sate"))))
  expect_true(all(is.finite(unlist(
    summary(fit, target = "pate", ci.style = "quant")$estimates
  ))))
})

test_that("the t's characteristic function is exact where it has a closed form, and its two forms meet", {
  s <- c(0, 1e-4, 0.01, 0.3, 1, 2.5, 10, 40)
  expect_equal(bartCause:::studentLogCharFn(s, 1), -s, tolerance = 1e-12)
  expect_equal(
    bartCause:::studentLogCharFn(s, 3),
    log1p(sqrt(3) * s) - sqrt(3) * s,
    tolerance = 1e-12
  )
  ## past 50 degrees of freedom, the asymptotic form against the Bessel one,
  ## where that one does not overflow
  for (nu in c(50.5, 80, 300)) {
    v <- nu / 2
    u <- sqrt(nu) * s[-1L]
    bessel <- v *
      log(u) +
      log(besselK(u, v, expon.scaled = TRUE)) -
      u -
      (v - 1) * log(2) -
      lgamma(v)
    finite <- is.finite(bessel)
    expect_gte(sum(finite), 5L)
    expect_equal(
      bartCause:::studentLogCharFn(s[-1L][finite], nu),
      bessel[finite],
      tolerance = 1e-8,
      info = paste("nu", nu)
    )
  }
  ## and the normal's at many degrees of freedom
  near <- s[s <= 10]
  expect_equal(
    bartCause:::studentLogCharFn(near, 1e8),
    -near^2 / 2 * (1 + 2 / 1e8),
    tolerance = 1e-6
  )
})

test_that("a fraction's table inverts its distribution to within 1e-8", {
  u <- c(
    0.5,
    0.55,
    0.6,
    0.62,
    0.65,
    0.7,
    0.8,
    0.9,
    0.99,
    0.999,
    0.9999,
    1 - 1e-6
  )
  ## at 1 degree of freedom a fraction f is a Cauchy of scale f
  for (f in c(1e-12, 1e-9, 1e-4, 0.001, 0.25, 0.9, 0.999)) {
    table <- bartCause:::studentFractionTable(1, f)
    x <- bartCause:::drawStudentFraction(c(u, 1 - u), table)
    expect_lt(
      max(abs(pcauchy(x, scale = f) - c(u, 1 - u))),
      1e-8,
      label = paste("cdf error at fraction", f)
    )
  }
  ## at many degrees of freedom it is a normal of variance f nu / (nu - 2),
  ## up to the excess kurtosis 6 / ((nu - 4) f)
  table <- bartCause:::studentFractionTable(1e6, 0.5)
  x <- bartCause:::drawStudentFraction(u, table)
  expect_lt(max(abs(pnorm(x, sd = sqrt(0.5 * 1e6 / (1e6 - 2))) - u)), 1e-6)
})

test_that("the Gauss-Legendre rule integrates polynomials to its degree", {
  rule <- bartCause:::gaussLegendre(16L)
  for (k in 0:31) {
    expect_equal(
      sum(rule$weight * rule$node^k),
      (1 - (-1)^(k + 1)) / (k + 1),
      tolerance = 1e-14,
      info = paste("degree", k)
    )
  }
})

test_that("a row of no count has no noise, and no warning", {
  ev <- array(1, c(5L, 4L))
  w <- c(2, 0, NA, -1)
  expect_silent(
    drawn <- bartCause:::countedStudentNoise(ev, rep(1, 5L), rep(8, 5L), w)
  )
  expect_true(all(is.na(drawn[, 2:4])))
  expect_true(all(is.finite(drawn[, 1L])))
  expect_silent(
    none <- bartCause:::countedStudentNoise(
      ev,
      rep(1, 5L),
      rep(8, 5L),
      rep(0, 4L)
    )
  )
  expect_true(all(is.na(none)))
})

test_that("sigma, the degrees of freedom and the expected value of a draw are paired by chain", {
  ## two chains of three draws, stored one after the other as dbarts does, and
  ## as a matrix with a row for each chain
  sigma <- c(1, 2, 3, 100, 200, 300)
  df <- c(5, 6, 7, 40, 50, 60)
  made <- function(sigmaStored, dfStored) {
    list(
      n.chains = 2L,
      fit.rsp = list(
        family = "student",
        sigma = sigmaStored,
        resid.df = dfStored,
        weights.type = "frequency"
      ),
      weights.rsp = c(2, 3)
    )
  }
  byChain <- function(x) t(matrix(x, ncol = 2L))
  split <- made(byChain(sigma), byChain(df))
  for (object in list(made(sigma, df), split)) {
    ## the chains a margin of the draws: chain fastest
    ev <- array(0, c(2L, 3L, 2L))
    expect_equal(
      bartCause:::alongDraws(bartCause:::sigmaDraws(object, 3L), ev),
      c(1, 100, 2, 200, 3, 300)
    )
    expect_equal(
      bartCause:::alongDraws(bartCause:::studentDfByChain(object), ev),
      c(5, 40, 6, 50, 7, 60)
    )
    ## the chains combined, one after the other
    combined <- array(0, c(6L, 2L))
    expect_equal(
      bartCause:::alongDraws(bartCause:::sigmaDraws(object, 3L), combined),
      sigma
    )
    expect_equal(
      bartCause:::alongDraws(
        bartCause:::studentDfByChain(object),
        combined
      ),
      df
    )
  }
  ## the noise follows its draw's sigma: chain 2's is 100 times chain 1's
  set.seed(3)
  ev <- array(0, c(2L, 400L, 2L))
  object <- made(rep(c(1, 100), each = 400L), rep(c(30, 30), each = 400L))
  drawn <- bartCause:::countedStudentDraws(object, ev)
  expect_identical(dim(drawn), dim(ev))
  expect_gt(median(abs(drawn[2L, , ])), 30 * median(abs(drawn[1L, , ])))
  ## as the chains combined, one after the other
  combined <- array(0, c(800L, 2L))
  drawn <- bartCause:::countedStudentDraws(object, combined)
  expect_gt(median(abs(drawn[401:800, ])), 30 * median(abs(drawn[1:400, ])))
  ## the second row, of count 3, has less noise than the first, of count 2
  expect_lt(sd(drawn[, 2L]), sd(drawn[, 1L]))
})

test_that("pate and sate of a counted Student t fit draw each row at its draw's degrees of freedom", {
  d <- formData
  d$yt <- d$x1 + d$z + 0.5 * rt(nrow(d), 4)
  d$count <- rep(1:3, length.out = nrow(d))
  d$one <- 1
  student <- function(column, ...) {
    bartCause::bartc(
      yt,
      z,
      x1 + x2,
      data = d,
      family = "student",
      weights.rsp = d[[column]],
      weights.type = "frequency",
      n.samples = 10L,
      n.burn = 10L,
      n.threads = 1L,
      n.trees = 10L,
      verbose = FALSE,
      seed = 3L,
      ...
    )
  }
  counted <- student("count", n.chains = 2L)
  ## the pate is the average of the drawn differences, each row drawn at its
  ## sample's sigma and degrees of freedom, from the fit's seed
  draws <- bartCause:::bartcDraws(counted, "mu")
  sign <- 2 * d$z - 1
  assign(".Random.seed", counted$seed, envir = globalenv())
  y.obs <- bartCause:::countedStudentDraws(counted, draws$mu.hat.obs)
  y.cf <- bartCause:::countedStudentDraws(counted, draws$mu.hat.cf)
  perDraw <- apply(sweep(y.obs - y.cf, 3L, sign, "*"), 1:2, mean)
  expect_equal(unname(extract(counted, "pate")), as.vector(t(perDraw)))
  sate <- extract(counted, "sate")
  expect_length(sate, 20L)
  expect_true(all(is.finite(sate)))
  expect_true(all(is.finite(unlist(
    summary(counted, ci.style = "quant")$estimates
  ))))
  ## the draws are by seed
  again <- student("count", n.chains = 2L)
  expect_identical(extract(again, "pate"), extract(counted, "pate"))
  ## the other types are dbarts' draws, a row of count 1 included
  ones <- student("one")
  expect_true(all(is.finite(extract(ones, "pate"))))
  expect_true(all(is.finite(extract(counted, "y.cf"))))
})

test_that("a counted Student t sate is the observed responses less the drawn counterfactuals, by hand", {
  d <- formData
  d$yt <- d$x1 + d$z + 0.5 * rt(nrow(d), 4)
  d$count <- rep(1:3, length.out = nrow(d))
  counted <- suppressWarnings(bartCause::bartc(
    yt,
    z,
    x1 + x2,
    data = d,
    family = "student",
    weights.rsp = count,
    weights.type = "frequency",
    n.samples = 10L,
    n.burn = 10L,
    n.chains = 2L,
    n.threads = 1L,
    n.trees = 10L,
    verbose = FALSE,
    seed = 3L
  ))
  draws <- bartCause:::bartcDraws(counted, "mu")
  sign <- 2 * d$z - 1
  ## y.obs is drawn first, as in the fit, then y.cf
  assign(".Random.seed", counted$seed, envir = globalenv())
  bartCause:::countedStudentDraws(counted, draws$mu.hat.obs)
  y.cf <- bartCause:::countedStudentDraws(counted, draws$mu.hat.cf)
  perDraw <- apply(
    sweep(sweep(-y.cf, 3L, d$yt, "+"), 3L, sign, "*"),
    1:2,
    mean
  )
  expect_equal(unname(extract(counted, "sate")), as.vector(t(perDraw)))
})

test_that("each draw of a counted Student t fit has its own sigma and nu, in either layout of the fit", {
  d <- formData
  d$y <- d$x1 + d$z + 0.5 * rt(nrow(d), 4)
  d$count <- rep(c(1, 2.5, 7), length.out = nrow(d))
  ns <- 12L
  nc <- 3L
  for (combine in c(FALSE, TRUE)) {
    f <- suppressWarnings(bartCause::bartc(
      y,
      z,
      x1 + x2,
      data = d,
      family = "student",
      weights.rsp = count,
      weights.type = "frequency",
      n.samples = ns,
      n.burn = 10L,
      n.chains = nc,
      n.threads = 1L,
      n.trees = 10L,
      verbose = FALSE,
      seed = 3L,
      combineChains = combine
    ))
    mu <- bartCause:::bartcDraws(f, "mu")$mu.hat.obs
    ## every draw its own sigma and nu, stored as the fit stores them
    sigmaBy <- matrix(seq_len(ns * nc) / 10, ns)
    nuBy <- matrix(rep(c(3, 5, 9, 15, 40), length.out = ns * nc), ns)
    store <- function(m, like) if (is.null(dim(like))) as.vector(m) else t(m)
    g <- f
    g$fit.rsp$sigma <- store(sigmaBy, f$fit.rsp$sigma)
    g$fit.rsp$resid.df <- store(nuBy, f$fit.rsp$resid.df)
    split <- length(dim(mu)) == 3L
    inOrder <- function(m) if (split) as.vector(t(m)) else as.vector(m)
    set.seed(11)
    got <- bartCause:::countedStudentDraws(g, mu)
    set.seed(11)
    want <- bartCause:::countedStudentNoise(
      mu,
      inOrder(sigmaBy),
      inOrder(nuBy),
      d$count
    )
    expect_identical(got, want, info = paste("combineChains =", combine))
  }
})

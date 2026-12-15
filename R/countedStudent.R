## Noise of a Student t fit weighted by counts (weights.type = "frequency"),
## inside a population or sample average. A row of count w is w people, and
## its noise is sigma times the average of their t(nu) draws. For a whole
## count k that is Z sqrt(lambda_1 + ... + lambda_k) / k, each lambda_j an
## inverse gamma(nu / 2, nu / 2) draw, as a t is a normal over the root of a
## gamma. The t is infinitely divisible at every nu > 0 (Grosswald 1976), so a
## count w = k + f with 0 < f < 1 has the sum of its k people plus a draw X_f
## whose characteristic function is phi^f, phi the t's: the one reading under
## which rows whose counts add to w have the noise of a row of count w. X_f is
## drawn by inverting its distribution function, tabled once for each nu and
## count drawn by table.

## The smallest count that is not a whole number, and the fewest degrees of
## freedom, whose tables studentFractionTable builds to its accuracy within
## studentFractionMaxPoints; past either, the draws are refused.
studentFractionMinCount <- 0.001
studentFractionMinDf <- 1

## Draws of the outcomes of a Student t fit weighted by counts, inside an
## average, at the expected values 'ev' (draws, with the observation margin
## last): each is ev plus its row's noise (countedStudentNoise), at the sigma
## and degrees of freedom of the same posterior draw. 'tables' caches the
## counts' tables, so that one environment passed to several calls builds
## each table once.
countedStudentDraws <- function(
  object,
  ev,
  tables = new.env(parent = emptyenv())
) {
  dims <- dim(ev)
  n.obs <- dims[length(dims)]
  n.draws <- length(ev) %/% n.obs
  n.samples <- n.draws %/% object$n.chains
  sigma <- alongDraws(sigmaDraws(object, n.samples), ev)
  nu <- alongDraws(studentDfByChain(object), ev)
  countedStudentNoise(ev, sigma, nu, responseFitWeights(object), tables)
}

## ev plus, for each draw and row of count w > 0, sigma (L_k + X_f) / w at the
## draw's sigma and nu, given in the order of the draws of ev: L_k the sum of k
## people's t draws, Z sqrt(lambda_1 + ... + lambda_k), and X_f a draw from the
## t's f-th convolution power, w = k + f. Past a count of 1, the last person
## and the fraction are drawn together, as L_(k - 1) + X_(1 + f), which is the
## same distribution, so that no table is of a fraction narrower than a
## person's t; below 1, the table is X_w's (studentFractionTable). A row of no
## count, 0, negative or NA, has no noise, so its draws are NA. The draws are made in a
## fixed order: the normals of the rows with people drawn by gammas, then the
## gammas, a person at a time over those rows from the most people down, then
## one uniform for each tabled part, all with draws fastest.
countedStudentNoise <- function(
  ev,
  sigma,
  nu,
  w,
  tables = new.env(parent = emptyenv())
) {
  dims <- dim(ev)
  n.draws <- length(ev) %/% dims[length(dims)]
  noise <- array(NA_real_, dims)
  rows <- which(w > 0)
  if (length(rows) == 0L) {
    return(ev + noise)
  }
  count <- w[rows]
  whole <- count == floor(count)
  people <- ifelse(whole, count, pmax(ceiling(count) - 2, 0))
  tabled <- count - people
  checkStudentFractionLimits(count[!whole], nu)

  ## one cell per draw and row, draws fastest
  cell <- function(rowIndex) {
    as.vector(outer(seq_len(n.draws), (rowIndex - 1L) * n.draws, "+"))
  }
  total <- numeric(n.draws * length(rows))

  withPeople <- which(people > 0)
  if (length(withPeople) > 0L) {
    peopleCells <- cell(withPeople)
    z <- rnorm(length(peopleCells))
    ## rows from the most people down, so that the rows with at least j people
    ## are the first ones
    byPeople <- withPeople[order(people[withPeople], decreasing = TRUE)]
    sortedPeople <- people[byPeople]
    halfNu <- rep(nu, times = length(byPeople)) / 2
    lambda <- numeric(length(halfNu))
    for (j in seq_len(sortedPeople[1L])) {
      active <- seq_len(sum(sortedPeople >= j) * n.draws)
      lambda[active] <- lambda[active] +
        1 / rgamma(length(active), halfNu[active], halfNu[active])
    }
    total[cell(byPeople)] <- lambda
    total[peopleCells] <- z * sqrt(total[peopleCells])
  }

  withTable <- which(tabled > 0)
  if (length(withTable) > 0L) {
    tableCells <- cell(withTable)
    u <- runif(length(tableCells))
    cellNu <- rep(nu, times = length(withTable))
    cellCount <- rep(tabled[withTable], each = n.draws)
    key <- sprintf("%.17g %.17g", cellNu, cellCount)
    for (group in split(seq_along(key), key)) {
      table <- cachedStudentFractionTable(
        tables,
        key[group[1L]],
        cellNu[group[1L]],
        cellCount[group[1L]]
      )
      total[tableCells[group]] <- total[tableCells[group]] +
        drawStudentFraction(u[group], table)
    }
  }

  noise[cell(rows)] <- rep(sigma, times = length(rows)) *
    total /
    rep(count, each = n.draws)
  ev + noise
}

## Refuses counts that are not whole numbers, 'counts', which
## studentFractionTable cannot table to its accuracy at the degrees of freedom
## 'nu' of the draws: below studentFractionMinCount, or at fewer than
## studentFractionMinDf.
checkStudentFractionLimits <- function(counts, nu) {
  if (length(counts) == 0L) {
    return(invisible(NULL))
  }
  if (any(counts < studentFractionMinCount)) {
    stop(
      "a Student t fit can't draw the noise of a row whose count in ",
      "weights.rsp is below ",
      studentFractionMinCount,
      "; drop those rows or combine them with others",
      call. = FALSE
    )
  }
  if (any(nu < studentFractionMinDf)) {
    stop(
      "a Student t fit with fewer than ",
      studentFractionMinDf,
      " degree of freedom can't draw the noise of a row whose count in ",
      "weights.rsp is not a whole number",
      call. = FALSE
    )
  }
  invisible(NULL)
}

## The table of studentFractionTable(nu, f) held in the environment 'tables'
## under 'key', built there the first time it is asked for.
cachedStudentFractionTable <- function(tables, key, nu, f) {
  table <- tables[[key]]
  if (is.null(table)) {
    table <- studentFractionTable(nu, f)
    assign(key, table, envir = tables)
  }
  table
}

## log phi(s), phi the characteristic function of a t of nu degrees of
## freedom: phi(s) = u^v K_v(u) / (2^(v - 1) Gamma(v)), v = nu / 2,
## u = sqrt(nu) |s|. Past 50 degrees of freedom, where K_v overflows at small
## u, the Bessel function and Gamma(v) are replaced by their uniform
## asymptotic expansions (Abramowitz and Stegun 9.7.8 and 6.1.41), whose
## leading terms cancel in closed form; the first omitted term is below 1e-9.
studentLogCharFn <- function(s, nu) {
  v <- nu / 2
  u <- sqrt(nu) * abs(s)
  if (nu <= 50) {
    result <- v *
      log(u) +
      log(besselK(u, v, expon.scaled = TRUE)) -
      u -
      (v - 1) * log(2) -
      lgamma(v)
    result[u == 0] <- 0
    return(result)
  }
  z <- u / v
  root <- sqrt(1 + z^2)
  a <- z^2 / (1 + root)
  t <- 1 / root
  t2 <- t^2
  u1 <- t * (3 - 5 * t2) / 24
  u2 <- t2 * (81 + t2 * (-462 + t2 * 385)) / 1152
  u3 <- t *
    t2 *
    (30375 + t2 * (-369603 + t2 * (765765 - t2 * 425425))) /
    414720
  u4 <- t2^2 *
    (4465125 +
      t2 *
        (-94121676 +
          t2 * (349922430 + t2 * (-446185740 + t2 * 185910725)))) /
    39813120
  v *
    (log1p(a / 2) - a) -
    0.25 * log1p(z^2) +
    log1p(-u1 / v + u2 / v^2 - u3 / v^3 + u4 / v^4) -
    (1 / (12 * v) - 1 / (360 * v^3) + 1 / (1260 * v^5))
}

## The largest table studentFractionTable builds, in grid points: within
## studentFractionMinCount and studentFractionMinDf every table is smaller.
studentFractionMaxPoints <- 2^20

## The distribution function of X_f, the t's f-th convolution power at nu
## degrees of freedom, 0 < f < 2, on a grid of x >= 0 (it is symmetric). X_f
## is f times the t plus a signed part q of mass 1 - f, whose characteristic
## function phi^f - f phi is inverted by one FFT into q's density and its
## integral from 0 on the grid, exactly for q wrapped onto the grid's period;
## q's tails are much lighter than the t's, so a short period leaves a wrapped
## mass that is negligible. The grid's frequencies reach where phi^f is below
## e^-36, and its step is a thirtieth of X_f's width (1 / s at
## phi(s)^f = e^-1/2). The period doubles until q's largest value in the outer
## tenth of the grid, times the half period, is below 1e-7. Past the grid,
## X_f's tail is f times the t's (Berg and Vignat 2008, Theorem 2), which q's
## lighter tail leaves to within the same bound. The inverse is the cubic
## Hermite interpolant of x in the distribution function, with slopes one over
## the density.
studentFractionTable <- function(nu, f) {
  logPower <- function(s) f * studentLogCharFn(s, nu)
  at <- function(level) {
    uniroot(
      function(s) logPower(s) - level,
      c(0, 1),
      extendInt = "downX",
      tol = 1e-10
    )$root
  }
  width <- 1 / at(-0.5)
  step <- min(pi / at(-36), width / 30)
  halfPeriod <- 40 * width
  repeat {
    n <- nextn(ceiling(2 * halfPeriod / step), 2L)
    if (n > studentFractionMaxPoints) {
      stop(
        "the table of a count of ",
        f,
        " at ",
        nu,
        " degrees of freedom needs more than ",
        studentFractionMaxPoints,
        " points"
      )
    }
    period <- n * step
    ## phi is even, so the coefficients at the n / 2 + 1 frequencies from 0
    ## give the rest
    half <- seq_len(n / 2 + 1L)
    s <- (half - 1L) * (2 * pi / period)
    coef <- (exp(logPower(s)) - f * exp(studentLogCharFn(s, nu))) / period
    sine <- c(0, coef[-1L] / s[-1L])
    rest <- seq.int(n / 2, 2L)
    ## the density's cosine sum is even in the grid index and the integral's
    ## sine sum odd, so one transform gives both
    both <- Re(fft(c(coef, coef[rest]) + 1i * c(sine, -sine[rest])))
    mirror <- c(1L, n + 2L - half[-1L])
    density <- (both[half] + both[mirror]) / 2
    integral <- (both[half] - both[mirror]) / 2
    outer <- seq.int(ceiling(0.9 * length(half)), length(half))
    if (max(abs(density[outer])) * period / 2 <= 1e-7) {
      break
    }
    halfPeriod <- 2 * halfPeriod
  }
  x <- (half - 1L) * step
  cdf <- 0.5 + f * (pt(x, nu) - 0.5) + coef[1L] * x + integral
  slope <- f * dt(x, nu) + density
  ## past where rounding stops the function rising, the tail takes over
  flat <- which(diff(cdf) <= 0 | slope[-1L] <= 0)
  keep <- seq_len(if (length(flat) > 0L) flat[1L] else length(cdf))
  list(
    nu = nu,
    f = f,
    cdfMax = cdf[keep[length(keep)]],
    inverse = splinefunH(cdf[keep], x[keep], 1 / slope[keep])
  )
}

## Draws of X_f, one for each uniform 'u', from a table of
## studentFractionTable: by its inverse where the table reaches, and past it by
## the tail of f t.
drawStudentFraction <- function(u, table) {
  tail <- pmin(u, 1 - u)
  inside <- 1 - tail <= table$cdfMax
  x <- numeric(length(u))
  x[inside] <- table$inverse(1 - tail[inside])
  x[!inside] <- qt(tail[!inside] / table$f, table$nu, lower.tail = FALSE)
  ifelse(u < 0.5, -x, x)
}

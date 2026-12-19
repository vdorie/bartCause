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
## fraction f.

## Draws of the outcomes of a Student t fit weighted by counts, inside an
## average, at the expected values 'ev' (draws, with the observation margin
## last): each is ev plus its row's noise (countedStudentNoise), at the sigma
## and degrees of freedom of the same posterior draw. 'tables' caches the
## fractions' tables, so that one environment passed to several calls builds
## each table once; by default it is the fit's (studentTablesOf).
countedStudentDraws <- function(object, ev, tables = studentTablesOf(object)) {
  dims <- dim(ev)
  n.obs <- dims[length(dims)]
  n.draws <- length(ev) %/% n.obs
  n.samples <- n.draws %/% object$n.chains
  sigma <- alongDraws(sigmaDraws(object, n.samples), ev)
  nu <- alongDraws(studentDfByChain(object), ev)
  countedStudentNoise(ev, sigma, nu, responseFitWeights(object), tables)
}

## ev plus, for each draw and row of count w > 0, sigma (L_k + X_f) / w at the
## draw's sigma and nu, given in the order of the draws of ev: w = k + f, k
## whole and 0 <= f < 1, L_k the sum of k people's t draws,
## Z sqrt(lambda_1 + ... + lambda_k), and X_f a draw from the t's f-th
## convolution power (studentFractionTable); below studentLimitCount, X_w / w
## is drawn as its limit. A row of no count, 0, negative or NA, has no noise,
## so its draws are NA. The draws are made in a fixed order:
## the normals of the rows with people, then the gammas, a person at a time
## over those rows from the most people down, then one uniform for each
## fraction, all with draws fastest.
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
  people <- floor(count)
  fraction <- count - people
  ## a count below studentLimitCount, which has no people, is drawn as X_w / w,
  ## which as X_w would underflow
  limit <- count < studentLimitCount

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

  withFraction <- which(fraction > 0)
  if (length(withFraction) > 0L) {
    fractionCells <- cell(withFraction)
    u <- runif(length(fractionCells))
    cellNu <- rep(nu, times = length(withFraction))
    inLimit <- rep(limit[withFraction], each = n.draws)
    total[fractionCells[inLimit]] <- sqrt(cellNu[inLimit]) *
      qcauchy(u[inLimit])
    ## the other cells grouped by an integer code of their degrees of freedom
    ## and fraction, one group for each table
    nus <- unique(nu)
    fractions <- unique(fraction[withFraction])
    nuCode <- match(nu, nus)
    fractionCode <- match(fraction[withFraction], fractions)
    code <- rep(nuCode, times = length(withFraction)) +
      length(nus) * rep(fractionCode - 1L, each = n.draws)
    tabled <- which(!inLimit)
    for (group in split(tabled, code[tabled])) {
      pair <- code[group[1L]] - 1L
      table <- cachedStudentFractionTable(
        tables,
        nus[pair %% length(nus) + 1L],
        fractions[pair %/% length(nus) + 1L]
      )
      total[fractionCells[group]] <- total[fractionCells[group]] +
        drawStudentFraction(u[group], table)
    }
  }

  noise[cell(rows)] <- rep(sigma, times = length(rows)) *
    total /
    rep(ifelse(limit, 1, count), each = n.draws)
  ev + noise
}

## The count below which a row's noise over sigma, X_w / w, is drawn as its
## limit as w -> 0, sqrt(nu) times a standard Cauchy: X_w / w has
## characteristic function psi(t) = phi(t / w)^w = exp(-sqrt(nu) |t| +
## w g(t / w)), with g(s) = log phi(s) + sqrt(nu) |s|, which grows as
## ((nu - 1) / 2) log(sqrt(nu) |s|) at large s. By Gil-Pelaez, the limit's
## distribution function is off by at most
##   (1 / pi) int_0^inf |psi(t) - exp(-sqrt(nu) t)| / t dt
##     <= e^E (w / pi) int_0^inf exp(-sqrt(nu) w s) |g(s)| / s ds,
## E the largest w |g| reached. Computed numerically at this count from 1e-4
## to 1e140 degrees of freedom, the bound is at most 3e-146 max(nu, 1), and
## 4e-9 at 1e140, within 1e-7 in probability throughout. At and above this
## count the table's frequencies stay finite at every nu above 1e-300.
studentLimitCount <- 1e-150

## The tables of the fits in the session, one environment for each fit that
## carries a marker (see studentTablesOf), never saved with a fit. A table is a
## function of its degrees of freedom and fraction alone and building one draws
## no random numbers, so reading it from here changes no draw. It has no size
## cap; a fit's tables leave when the fit is collected.
studentTableRegistry <- new.env(parent = emptyenv())

## The key of a marker in the registry: its address, which a saved and
## reloaded copy does not share with the original.
studentMarkerKey <- function(marker) {
  sub(
    "^<environment: (0x[0-9a-f]+)>$",
    "\\1",
    capture.output(print.default(marker))[1L]
  )
}

## The environment that holds the tables of the fit 'object', made at the first
## call and registered with a finalizer on the fit's marker, so that the tables
## go when the fit does. The finalizer is a function of the namespace, so
## that nothing the registry or it holds refers to the marker. A fit with no
## marker (one made before markers) has its tables built for the one call.
studentTablesOf <- function(object) {
  marker <- object[["studentMarker"]]
  if (!is.environment(marker)) {
    return(new.env(parent = emptyenv()))
  }
  key <- studentMarkerKey(marker)
  tables <- studentTableRegistry[[key]]
  if (is.null(tables)) {
    tables <- new.env(parent = emptyenv())
    assign(key, tables, envir = studentTableRegistry)
    reg.finalizer(marker, dropStudentTables)
  }
  tables
}

dropStudentTables <- function(marker) {
  key <- studentMarkerKey(marker)
  if (exists(key, envir = studentTableRegistry, inherits = FALSE)) {
    rm(list = key, envir = studentTableRegistry)
  }
}

## The table of studentFractionTable(nu, f) held in the environment 'tables',
## built there the first time it is asked for.
cachedStudentFractionTable <- function(tables, nu, f) {
  key <- sprintf("%.17g %.17g", nu, f)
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
## u, K_v(u) = K_v(v z) is replaced by its large-order asymptotic expansion
## (DLMF 10.41.4, with U_1 to U_3 of 10.41.10 and U_4 from the recurrence
## 10.41.9, derived in exact rationals) and log Gamma(v) by Stirling's series
## (DLMF 5.11.1), to four and three terms; their leading terms cancel in
## closed form. Checked against the Bessel form between 50 and 300 degrees of
## freedom, where both are finite, to 1e-8.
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
  ## root = sqrt(1 + z^2), a = root - 1 and p = 1 / root, without overflow at large z
  z <- u / v
  big <- pmax(z, 1)
  root <- big * sqrt((1 / big)^2 + (z / big)^2)
  a <- z * (z / (1 + root))
  p <- 1 / root
  p2 <- p^2
  u1 <- p * (3 - 5 * p2) / 24
  u2 <- p2 * (81 + p2 * (-462 + p2 * 385)) / 1152
  u3 <- p *
    p2 *
    (30375 + p2 * (-369603 + p2 * (765765 - p2 * 425425))) /
    414720
  u4 <- p2^2 *
    (4465125 +
      p2 *
        (-94121676 +
          p2 * (349922430 + p2 * (-446185740 + p2 * 185910725)))) /
    39813120
  v *
    (log1p(a / 2) - a) -
    0.5 * log1p(a) +
    log1p(-u1 / v + u2 / v^2 - u3 / v^3 + u4 / v^4) -
    (1 / (12 * v) - 1 / (360 * v^3) + 1 / (1260 * v^5))
}

## Gauss-Legendre nodes and weights for [-1, 1] at n points: the nodes are the
## eigenvalues of the symmetric tridiagonal matrix of the Legendre
## polynomials' three-term recurrence, and each weight twice the squared first
## component of its eigenvector.
gaussLegendre <- function(n) {
  k <- seq_len(n - 1L)
  jacobi <- matrix(0, n, n)
  jacobi[cbind(c(k, k + 1L), c(k + 1L, k))] <- k / sqrt(4 * k^2 - 1)
  decomposition <- eigen(jacobi, symmetric = TRUE)
  list(node = decomposition$values, weight = 2 * decomposition$vectors[1L, ]^2)
}

## Settings of studentFractionTable. Its inversion integral takes the
## frequencies on geometric panels of 'panelRatio' carrying 'panelNodes'
## Gauss-Legendre points each, from where Q is within about 'tolerance' of its
## value at 0, cut off smoothly at s x = 'cutoff' over a normal edge of sd
## 'edge', and summed by the Taylor series of its first 'taylorTerms' moments
## where s x is below 'taylor'. Its grid in x starts a 'startSteps'-th of
## X_f's width from 0, runs a factor 'gridRatio' apart until q's tail is within
## 'tolerance', and is halved where its inverse is off by more than 'target'
## in probability. Against independent inversions, the inverse is within 3e-8
## in probability.
studentFractionSettings <- list(
  tolerance = 1e-10,
  panelRatio = 1.25,
  panelNodes = gaussLegendre(12L),
  cutoff = 56,
  edge = 7,
  taylor = 2,
  taylorTerms = 13L,
  startSteps = 16,
  gridRatio = 1.1,
  target = 1e-8
)

## The distribution function and density of X_f, the t's f-th convolution
## power at nu degrees of freedom, 0 < f < 1, on a grid of x >= 0 (it is
## symmetric), and its inverse. X_f is f times the t plus a signed part q of
## mass 1 - f, whose characteristic function Q = phi^f - f phi is inverted by
##   P(0 < q < x) = (1 / pi) int_0^inf Q(s) sin(s x) / s ds,
## with the density of q the same integral of Q(s) cos(s x). The integral is
## taken on geometric panels of Gauss-Legendre points from 'low' up to where
## phi^f and phi are below e^-40, so that each x meets a few oscillations a
## panel, under a smooth cutoff Lambda(s x) = Phi((cutoff - s x) / edge), Phi
## the normal distribution function, that drops the oscillations past
## s x = cutoff + 8 edge at any x: as Q / s varies slowly next to sin(s x),
## what it drops is of the order of the Fourier transform of its edge,
## e^(-edge^2 / 2). The panels where s x is below 'taylor' are summed by the
## Taylor series of sin(s x) / s and cos(s x) from Q's moments. Near 0, Q
## differs from 1 - f by a multiple of s^(2 min(nu, 1)), so below 'low' it is
## taken as 1 - f.
## Checked against the Cauchy's convolution powers (nu = 1, every f), in
## closed form. The grid runs past X_f's width until q's tail, P(q > x), or
## the tail of X_f, is within 'tolerance' over a decade of x; past it, X_f's
## tail is f times the t's (Berg and Vignat 2008, Theorem 2) to within that.
## The inverse is the cubic Hermite interpolant of x in the distribution
## function, with slopes one over the density; an interval whose middle it
## misses by more than 'target' in probability is split there, until none
## does. X_f's width is 1 / s at phi(s)^f = e^-3, the scale of its peak.
studentFractionTable <- function(nu, f) {
  settings <- studentFractionSettings
  tolerance <- settings$tolerance
  ## where the log characteristic function reaches 'level', searched on a log
  ## scale from where its large-s slope, -sqrt(nu) s, reaches it, which is
  ## near the root at any fraction's scale
  reach <- function(level) {
    near <- log(-level) - log(nu) / 2
    exp(
      uniroot(
        function(r) studentLogCharFn(exp(r), nu) - level,
        near + c(-1, 1),
        extendInt = "downX"
      )$root
    )
  }
  width <- 1 / reach(-3 / f)
  high <- reach(-40 / f)
  low <- max(1e-3 * tolerance^(1 / (2 * min(nu, 1))), 1e-300)

  gl <- settings$panelNodes
  nodes <- length(gl$node)
  step <- log(settings$panelRatio)
  edges <- exp(log(low) + step * 0:ceiling((log(high) - log(low)) / step))
  start <- edges[-length(edges)]
  span <- diff(edges)
  s <- as.vector(outer((gl$node + 1) / 2, span) + rep(start, each = nodes))
  weight <- as.vector(outer(gl$weight / 2, span))
  logChar <- studentLogCharFn(s, nu)
  Q <- exp(f * logChar) - f * exp(logChar)

  ## Q's moments of s^(2k) from 0 to each panel's end e, over e^(2k + 1): the
  ## panels' ends are a factor panelRatio apart, so each is the last one over
  ## that factor to the 2k + 1, plus its panel's part
  k <- seq_len(settings$taylorTerms) - 1L
  panel <- rep(seq_along(start), each = nodes)
  scaled <- s / rep(edges[-1L], each = nodes)
  moments <- vapply(
    k,
    function(j) {
      added <- rowsum(Q * scaled^(2 * j) * weight, panel)[, 1L] / edges[-1L]
      filter(
        c((1 - f) / (2 * j + 1), added),
        settings$panelRatio^-(2 * j + 1),
        method = "recursive"
      )
    },
    numeric(length(edges))
  )
  alternate <- (-1)^k

  cutoff <- settings$cutoff
  edge <- settings$edge
  last <- cutoff + 8 * edge
  ## q's distribution function less 1 / 2, and its density, at x
  invert <- function(x) {
    below <- pmax(findInterval(settings$taylor / x, edges) - 1L, 0L)
    above <- pmin(findInterval(last / x, edges), length(start))
    moment <- moments[below + 1L, , drop = FALSE]
    xe <- x * edges[below + 1L]
    cdf <- as.vector(
      (outer(xe, 2 * k + 1, "^") * moment) %*%
        (alternate / factorial(2 * k + 1))
    )
    density <- edges[below + 1L] *
      as.vector(
        (outer(xe, 2 * k, "^") * moment) %*% (alternate / factorial(2 * k))
      )
    first <- below * nodes + 1L
    n <- pmax(above * nodes - first + 1L, 0L)
    at <- rep(seq_along(x), n)
    j <- sequence(n, first)
    sx <- s[j] * x[at]
    kept <- Q[j] * weight[j] * pnorm((cutoff - sx) / edge)
    cdf <- cdf + tabulateSum(kept * sin(sx) / s[j], at, length(x))
    density <- density + tabulateSum(kept * cos(sx), at, length(x))
    list(cdf = cdf / pi, density = density / pi)
  }

  ## X_f's distribution function and density at x, and q's tail
  evaluate <- function(x) {
    part <- invert(x)
    list(
      x = x,
      tail = (1 - f) / 2 - part$cdf,
      cdf = 0.5 + f * (pt(x, nu) - 0.5) + part$cdf,
      density = f * dt(x, nu) + part$density
    )
  }
  join <- function(grid, more) {
    joined <- Map(c, grid, more)
    ordered <- order(joined$x)
    lapply(joined, function(value) value[ordered])
  }

  ratio <- settings$gridRatio
  decade <- ceiling(log(10) / log(ratio))
  grid <- evaluate(c(0, width / settings$startSteps * ratio^(0:decade)))
  ## past taylor / low, Q below low is not within reach of the Taylor series
  limit <- settings$taylor / low
  repeat {
    end <- length(grid$x)
    more <- grid$x[end] * ratio^seq_len(decade)
    more <- more[more <= limit]
    if (
      max(abs(grid$tail[end - 0:(decade - 1L)])) <= tolerance ||
        1 - grid$cdf[end] <= tolerance ||
        length(more) == 0L
    ) {
      break
    }
    grid <- join(grid, evaluate(more))
  }

  ## past where rounding stops the function rising, or its density is too
  ## small to invert, the tail takes over
  rising <- function(grid) {
    slope <- 1 / grid$density[-1L]
    flat <- which(diff(grid$cdf) <= 0 | !(slope > 0 & slope < Inf))
    seq_len(if (length(flat) > 0L) flat[1L] else length(grid$cdf))
  }
  checked <- numeric()
  repeat {
    keep <- rising(grid)
    inverse <- splinefunH(grid$cdf[keep], grid$x[keep], 1 / grid$density[keep])
    left <- grid$x[keep[-length(keep)]]
    open <- which(!(left %in% checked))
    if (length(open) == 0L) {
      break
    }
    middle <- evaluate((left[open] + grid$x[keep[open + 1L]]) / 2)
    ## a middle that rounding leaves outside its interval's probabilities is
    ## where the function is flat to rounding
    between <- middle$cdf > grid$cdf[keep[open]] &
      middle$cdf < grid$cdf[keep[open + 1L]]
    missed <- between &
      abs(inverse(middle$cdf) - middle$x) * middle$density > settings$target
    checked <- c(checked, left[open[!missed]])
    grid <- join(grid, lapply(middle, function(value) value[missed]))
  }
  list(
    nu = nu,
    f = f,
    cdfMax = grid$cdf[keep[length(keep)]],
    xMax = grid$x[keep[length(keep)]],
    inverse = inverse
  )
}

## The sums of 'value' within each of 'size' groups given by 'group'.
tabulateSum <- function(value, group, size) {
  total <- numeric(size)
  sums <- rowsum(value, group)
  total[as.integer(rownames(sums))] <- sums[, 1L]
  total
}

## Draws of X_f, one for each uniform 'u', from a table of
## studentFractionTable: by its inverse where the table reaches, and past it
## by the tail of f t, no nearer than the table's end.
drawStudentFraction <- function(u, table) {
  tail <- pmin(u, 1 - u)
  inside <- 1 - tail <= table$cdfMax
  x <- numeric(length(u))
  x[inside] <- table$inverse(1 - tail[inside])
  x[!inside] <- pmax(
    qt(pmin(tail[!inside] / table$f, 0.5), table$nu, lower.tail = FALSE),
    table$xMax
  )
  ifelse(u < 0.5, -x, x)
}

## Weights along the observation margin, the last one: a vector, a
## samples x obs matrix or a chains x samples x obs array of scores.
getPWeights <- function(estimand, z, weights, p.score, p.scoreBounds) {
  p.score <- boundValues(p.score, p.scoreBounds)
  ## the weights whose sum with the individual effects over the observations
  ## is the p.weight estimate: each draw of the result sums over the last margin
  onObs <- function(x) {
    if (is.null(weights)) {
      x
    } else if (is.null(dim(x))) {
      x * weights
    } else {
      multiplyArrayByVec(x, weights)
    }
  }
  perDraw <- function(x) {
    if (is.null(dim(x))) {
      return(x / sum(x))
    }
    totals <- if (length(dim(x)) > 2L) apply(x, c(1L, 2L), sum) else rowSums(x)
    x / as.vector(totals)
  }
  ones <- if (is.null(dim(p.score))) {
    rep_len(1, length(z))
  } else {
    array(1, dim(p.score))
  }
  switch(
    estimand,
    att = perDraw(onObs(p.score)),
    atc = perDraw(onObs(1 - p.score)),
    ate = if (is.null(weights)) ones / length(z) else onObs(ones)
  )
}

getPWeightFunction <- function(estimand, weights, icate, p.score) {
  fnBody <- if (!is.null(weights)) {
    if (!is.null(dim(p.score))) {
      switch(
        estimand,
        att = quote(
          apply(icate * p.score * weights, 2L, sum) /
            apply(p.score * weights, 2L, sum)
        ),
        atc = quote(
          apply(icate * (1 - p.score) * weights, 2L, sum) /
            apply((1 - p.score) * weights, 2L, sum)
        ),
        ate = quote(apply(icate * weights, 2L, sum))
      )
    } else {
      if (!is.null(dim(icate))) {
        switch(
          estimand,
          att = quote(
            apply(icate * p.score * weights, 2L, sum) / sum(p.score * weights)
          ),
          atc = quote(
            apply(icate * (1 - p.score) * weights, 2L, sum) /
              sum((1 - p.score) * weights)
          ),
          ate = quote(apply(icate * weights, 2L, sum))
        )
      } else {
        switch(
          estimand,
          att = quote(sum(icate * p.score * weights) / sum(p.score * weights)),
          atc = quote(
            sum(icate * (1 - p.score) * weights) / sum((1 - p.score) * weights)
          ),
          ate = quote(sum(icate * weights))
        )
      }
    }
  } else {
    ## weights of one: every divisor is the sum of the scores
    if (!is.null(dim(p.score))) {
      switch(
        estimand,
        att = quote(apply(icate * p.score, 2L, sum) / apply(p.score, 2L, sum)),
        atc = quote(
          apply(icate * (1 - p.score), 2L, sum) / apply(1 - p.score, 2L, sum)
        ),
        ate = quote(apply(icate, 2L, mean))
      )
    } else {
      if (!is.null(dim(icate))) {
        switch(
          estimand,
          att = quote(apply(icate * p.score, 2L, sum) / sum(p.score)),
          atc = quote(apply(icate * (1 - p.score), 2L, sum) / sum(1 - p.score)),
          ate = quote(apply(icate, 2L, mean))
        )
      } else {
        switch(
          estimand,
          att = quote(sum(icate * p.score) / sum(p.score)),
          atc = quote(sum(icate * (1 - p.score)) / sum(1 - p.score)),
          ate = quote(mean(icate))
        )
      }
    }
  }

  result <- function(z, weights, icate, p.score) NULL
  body(result) <- fnBody
  environment(result) <- parent.frame(1L)

  result
}


## The estimate the built-in TMLE targets, with the influence curve of
## getTMLEFunctions derived for it: att and atc divide by the treated (control)
## share rather than by the sum of the scores as getPWeightFunction does.
getTMLEPWeightFunction <- function(estimand, icate, p.score) {
  fnBody <- if (!is.null(dim(icate))) {
    switch(
      estimand,
      att = quote(apply(icate * p.score, 2L, mean) / mean(z)),
      atc = quote(apply(icate * (1 - p.score), 2L, mean) / mean(1 - z)),
      ate = quote(apply(icate, 2L, mean))
    )
  } else {
    switch(
      estimand,
      att = quote(mean(icate * p.score) / mean(z)),
      atc = quote(mean(icate * (1 - p.score)) / mean(1 - z)),
      ate = quote(mean(icate))
    )
  }

  result <- function(z, weights, icate, p.score) NULL
  body(result) <- fnBody
  environment(result) <- parent.frame(1L)

  result
}

## The function that calls the tmle package, or NULL, with a warning, when it
## is absent and the fit is unweighted: the built-in estimator then stands in.
## Weights need the package's obsWeights, which came with version 2.0.0, and
## responses that are missing its Delta.
getTMLEFunction <- function(
  weighted,
  hasMissing = FALSE,
  version = tryCatch(utils::packageVersion("tmle"), error = function(e) NULL)
) {
  if (weighted) {
    if (is.null(version) || version < "2.0.0") {
      stop(
        "weights with method.rsp = 'tmle' need the tmle package, version 2.0.0 or later"
      )
    }
    return(tmle::tmle)
  }
  if (hasMissing && is.null(version)) {
    stop(
      "method.rsp = \"tmle\" needs the package tmle where a response is missing or has a weights.rsp ",
      "of 0, and it is not installed; install it, use method.rsp = \"bart\" or \"p.weight\", or ",
      "leave those rows out with subset",
      call. = FALSE
    )
  }

  tmle <- NULL
  if (inherits(tryCatch(tmle <- tmle::tmle, error = function(e) e), "error")) {
    warning(
      "tmle package not found; install for up-to-date results with method.rsp = 'tmle'"
    )
  }
  tmle
}

## The influence curve of each effect, 'getIC', and the directions its parts give
## the built-in TMLE to move the expected outcomes and the scores in. A row's
## residual is taken times 1 / p.score for a treated one and -1 / (1 - p.score)
## for a control, and, for att and atc, times the score of the group averaged over.
getTMLEFunctions <- function(estimand) {
  createFunctionWithBody <- function(body, ...) {
    matchedCall <- match.call()
    result <- function() NULL
    base::body(result) <- body

    args <- sapply(seq.int(3L, length(matchedCall)), function(i) {
      matchedCall[[i]]
    })
    argNames <- names(matchedCall)[seq.int(3L, length(matchedCall))]

    swapRows <- argNames == ""
    if (any(swapRows)) {
      argNames[swapRows] <- sapply(args[swapRows], deparse)
      for (i in which(swapRows)) {
        args[[i]] <- formals(createFunctionWithBody)$body
      }
    }
    names(args) <- argNames

    formals(result) <- args
    environment(result) <- parent.frame(2L)

    result
  }
  ## for R CMD check
  a.weight <- icate <- p.score <- psi <- y <- mu.hat <- z <- weights <- NULL
  if (estimand == "att") {
    mu.hat.0Body <- quote(-p.score / (1 - p.score))
    mu.hat.1Body <- quote(1)
    p.scoreBody <- quote(icate - psi)
    icBody <- quote((a.weight * (y - mu.hat) + z * (icate - psi)) / mean(z))
  } else if (estimand == "atc") {
    mu.hat.0Body <- quote(-1)
    mu.hat.1Body <- quote((1 - p.score) / p.score)
    p.scoreBody <- quote(psi - icate)
    icBody <- quote(
      (a.weight * (y - mu.hat) + (1 - z) * (icate - psi)) / mean(1 - z)
    )
  } else if (estimand == "ate") {
    mu.hat.0Body <- quote(-1 / (1 - p.score))
    mu.hat.1Body <- quote(1 / p.score)
    ## the average over every row does not go by the scores
    p.scoreBody <- quote(0)
    icBody <- quote(a.weight * (y - mu.hat) + (icate - psi))
  }
  calcLossBody <- quote(
    -mean(
      y *
        log(mu.hat) +
        (1 - y) * log(1 - mu.hat) +
        z * log(p.score) +
        (1 - z) * log(1 - p.score)
    )
  )

  mu.hat.0.deriv <- createFunctionWithBody(mu.hat.0Body, z, weights, p.score)
  mu.hat.1.deriv <- createFunctionWithBody(mu.hat.1Body, z, weights, p.score)
  p.score.deriv <- createFunctionWithBody(
    p.scoreBody,
    z,
    weights,
    p.score,
    icate,
    psi
  )
  getIC <- createFunctionWithBody(icBody, y, mu.hat, icate, psi, a.weight)
  calcLoss <- createFunctionWithBody(
    calcLossBody,
    y,
    z,
    mu.hat,
    p.score,
    weights
  )

  namedList(mu.hat.0.deriv, mu.hat.1.deriv, p.score.deriv, getIC, calcLoss)
}

## A bartc fit keeps its posterior draws once, in fit.rsp and fit.trt. The
## response fit's expected outcomes under the treatment a row got and under the
## other one (mu.hat.obs, mu.hat.cf) and the propensity draws (samples.p.score)
## are read out of those fits whenever they are asked for. The functions here
## are the one place they are read out, for bartc() when it fits and for the
## reader of a fit that does not hold them.

## The surface under one treatment, from the observed and the other one: 'obs'
## where 'trt' is 1, the treatment a row got, and 'cf' where it is 0. Either is
## draws by rows, with or without a margin of chains; 'obs' may be one value a
## row.
obsCfToTrtCtl <- function(obs, cf, trt) {
  if (is.null(dim(obs))) {
    if (length(dim(cf)) > 2L) {
      aperm(obs * trt + aperm(cf, c(3L, 1L, 2L)) * (1 - trt), c(2L, 3L, 1L))
    } else {
      t(obs * trt + t(cf) * (1 - trt))
    }
  } else if (length(dim(obs)) > 2L) {
    aperm(
      aperm(obs, c(3L, 1L, 2L)) * trt + aperm(cf, c(3L, 1L, 2L)) * (1 - trt),
      c(2L, 3L, 1L)
    )
  } else {
    t(t(obs) * trt + t(cf) * (1 - trt))
  }
}

## The draws of a dbarts response fit, as bartc lays them out: chains by
## samples by observations, or samples by observations when combined. Rows with
## a missing response were left out of the training data and ride the test
## set after the counterfactual rows, which is where their expected outcome
## comes from; missingRows says which rows they were. 'type' is the channel
## extract() reads, "ev" the expected outcomes; "ppd" draws the outcomes, at
## the training rows and then at the test rows, missing at a row of weight 0.
bartResponseDraws <- function(
  bartFit,
  combineChains,
  missingRows,
  type = "ev"
) {
  mu.hat.train <- extract(
    bartFit,
    type = type,
    sample = "train",
    combineChains = combineChains
  )
  mu.hat.test <- extract(
    bartFit,
    type = type,
    sample = "test",
    combineChains = combineChains
  )

  if (!combineChains) {
    ## dbarts >= 1.0-0 keeps the one-chain margin extract() used to drop
    mu.hat.train <- dropSingleChainDim(mu.hat.train, bartFit$n.chains, 2L)
    mu.hat.test <- dropSingleChainDim(mu.hat.test, bartFit$n.chains, 2L)
  }

  if (!any(missingRows)) {
    mu.hat.obs <- mu.hat.train
    mu.hat.cf <- mu.hat.test
    ## the counterfactual rows are the observed ones, so they share their names
    dimnames(mu.hat.cf) <- dimnames(mu.hat.obs)
  } else {
    ## the rows with a missing response follow the counterfactual ones
    n <- length(missingRows)
    size <- dim(mu.hat.train)
    size[length(size)] <- n
    own <- onRows(mu.hat.test, n + seq_len(sum(missingRows)))
    mu.hat.obs <- onRows(
      array(c(mu.hat.train, own), size),
      order(c(which(!missingRows), which(missingRows)))
    )
    mu.hat.cf <- onRows(mu.hat.test, seq_len(n))
  }

  list(mu.hat.obs = mu.hat.obs, mu.hat.cf = mu.hat.cf)
}

## stan4bart has n.obs x n.samples x n.chains or n.obs x (n.samples * n.chains);
## bart has n.chains x n.samples x n.obs or (n.chains * n.samples) x n.obs. A
## row with a missing response is missing among the training draws, and rides
## the test rows after the counterfactual rows, as on the dbarts route.
stan4bartResponseDraws <- function(
  bartFit,
  combineChains,
  missingRows = NULL,
  newGroup = NULL
) {
  mu.hat.train <- extract(
    bartFit,
    sample = "train",
    combine_chains = combineChains
  )
  mu.hat.test <- stan4bartTestDraws(bartFit, combineChains, newGroup)

  if (any(missingRows)) {
    n <- length(missingRows)
    trailing <- seq.int(n + 1L, n + sum(missingRows))
    if (combineChains) {
      mu.hat.train[missingRows, ] <- mu.hat.test[trailing, , drop = FALSE]
      mu.hat.test <- mu.hat.test[seq_len(n), , drop = FALSE]
    } else {
      mu.hat.train[missingRows, , ] <- mu.hat.test[trailing, , , drop = FALSE]
      mu.hat.test <- mu.hat.test[seq_len(n), , , drop = FALSE]
    }
  }

  if (combineChains) {
    mu.hat.train <- t(mu.hat.train)
    mu.hat.test <- t(mu.hat.test)
  } else {
    mu.hat.train <- aperm(mu.hat.train, c(3L, 2L, 1L))
    mu.hat.test <- aperm(mu.hat.test, c(3L, 2L, 1L))
  }

  list(mu.hat.obs = mu.hat.train, mu.hat.cf = mu.hat.test)
}

## The test rows of a stan4bart fit at a level of a grouping factor the fit
## does not hold, and their draws: a row missing both its group and its
## response is given a level of its own (withOwnGroups), and a group whose rows
## all miss the response holds none. stan4bart draws a new group's effects from
## the fitted distribution of the groups in each posterior draw, afresh each
## time the draws are read; they are drawn once, here, when the fit is made, and
## kept, so that every read of the fit agrees and a seeded fit is reproducible.
## NULL where no test row is at a new group.
newGroupDraws <- function(bartFit, combineChains) {
  test <- bartFit$test$reTrms$flist
  isNew <- Reduce(
    `|`,
    lapply(names(test), function(name) {
      test[[name]] %not_in% levels(bartFit$reTrms$flist[[name]])
    }),
    FALSE
  )
  if (!any(isNew)) {
    return(NULL)
  }
  rows <- which(isNew)
  draws <- extract(bartFit, sample = "test", combine_chains = combineChains)
  list(
    rows = rows,
    draws = if (length(dim(draws)) > 2L) {
      draws[rows, , , drop = FALSE]
    } else {
      draws[rows, , drop = FALSE]
    }
  )
}

## A stan4bart fit's test draws, with those of its rows at a new group as kept
## in 'newGroup' (newGroupDraws), so that a read draws nothing.
stan4bartTestDraws <- function(bartFit, combineChains, newGroup = NULL) {
  draws <- extract(
    bartFit,
    sample = "test",
    combine_chains = combineChains,
    sample_new_levels = FALSE
  )
  if (is.null(newGroup)) {
    return(draws)
  }
  if (length(dim(draws)) > 2L) {
    draws[newGroup$rows, , ] <- newGroup$draws
  } else {
    draws[newGroup$rows, ] <- newGroup$draws
  }
  draws
}

## A propensity fit's draws, observations last
treatmentDraws <- function(bartFit, combineChains) {
  if (inherits(bartFit, "stan4bartFit")) {
    samples <- extract(bartFit, combine_chains = combineChains)
    if (length(dim(samples)) == 3L) {
      samples <- aperm(samples, c(3L, 2L, 1L))
    } else {
      samples <- t(samples)
    }
  } else {
    samples <- extract(bartFit, combineChains = combineChains)
    ## dbarts >= 1.0-0 keeps the one-chain margin extract() used to drop
    if (!combineChains) {
      samples <- dropSingleChainDim(samples, bartFit$n.chains, 2L)
    }
  }
  samples
}

## What bartc() records so that a reader can lay the draws out as the fit did:
## combined chains have no chain margin, and a one-chain fit left apart has none
## either except under stan4bart, so the shape of the draws is the record.
combineChainsRecord <- function(mu.hat.obs, samples.p.score) {
  c(
    rsp = length(dim(mu.hat.obs)) == 2L,
    trt = if (is.null(samples.p.score)) {
      NA
    } else {
      length(dim(samples.p.score)) == 2L
    }
  )
}

## The elements a bartc fit does not hold: read out of the fits when asked for
computedElements <- c("mu.hat.obs", "mu.hat.cf", "samples.p.score")

## The draws of the outcome of a response fit whose outcomes dbarts draws (a
## hurdle or a Student t fit), its posterior predictive ones, at the treatment
## each row got ('y.obs') and at the other one ('y.cf'), laid out as
## bartcDraws lays out the expected values.
dbartsOutcomeDraws <- function(object) {
  draws <- bartResponseDraws(
    .subset2(object, "fit.rsp"),
    .subset2(object, "combineChains")[["rsp"]],
    .subset2(object, "missingRows"),
    "ppd"
  )
  list(y.obs = draws$mu.hat.obs, y.cf = draws$mu.hat.cf)
}

## The draws, read out of the fits once. 'which' is "mu" for mu.hat.obs and
## mu.hat.cf together (they share the extract calls) and "p.score" for
## samples.p.score. An element the fit holds (one saved by an earlier version,
## or a propensity matrix that was given) is returned as held.
bartcDraws <- function(object, which = c("mu", "p.score")) {
  which <- match.arg(which, several.ok = TRUE)
  result <- list()
  if ("mu" %in% which) {
    if (all(c("mu.hat.obs", "mu.hat.cf") %in% names(unclass(object)))) {
      result$mu.hat.obs <- .subset2(object, "mu.hat.obs")
      result$mu.hat.cf <- .subset2(object, "mu.hat.cf")
    } else {
      fit <- fitOf(object, "fit.rsp")
      combine <- .subset2(object, "combineChains")[["rsp"]]
      draws <-
        if (inherits(fit, "bartBCF")) {
          list(mu.hat.obs = fit[["mu.hat.obs"]], mu.hat.cf = fit[["mu.hat.cf"]])
        } else if (inherits(fit, "stan4bartFit")) {
          stan4bartResponseDraws(
            fit,
            combine,
            .subset2(object, "missingRows"),
            .subset2(object, "newGroup.rsp")
          )
        } else {
          bartResponseDraws(fit, combine, .subset2(object, "missingRows"))
        }
      result$mu.hat.obs <- draws$mu.hat.obs
      result$mu.hat.cf <- draws$mu.hat.cf
    }
  }
  if ("p.score" %in% which) {
    result["samples.p.score"] <-
      if ("samples.p.score" %in% names(unclass(object))) {
        list(.subset2(object, "samples.p.score"))
      } else if (
        is.null(.subset2(object, "fit.trt")) ||
          !inherits(.subset2(object, "fit.trt"), c("bart", "stan4bartFit"))
      ) {
        list(NULL)
      } else {
        list(treatmentDraws(
          fitOf(object, "fit.trt"),
          .subset2(object, "combineChains")[["trt"]]
        ))
      }
  }
  result
}

## A copy of the fit that holds what was asked for, as a fit saved by an
## earlier version does, for a call that would otherwise read the draws out of
## the fits at each use. The copy is the call's own and is not returned.
withDraws <- function(object, which = c("mu", "p.score")) {
  draws <- bartcDraws(object, which)
  held <- unclass(object)
  for (name in names(draws)) {
    held[name] <- list(draws[[name]])
  }
  structure(held, class = oldClass(object))
}

## The fit 'name' of 'object', with its methods loaded, which a session that read
## it from a file has not done
fitOf <- function(object, name) {
  fit <- .subset2(object, name)
  if (inherits(fit, "stan4bartFit")) {
    requireStan4bart()
  }
  fit
}

## One of the three elements or of the fits, as a plain list would answer for a name
## it holds
bartcElement <- function(x, name) {
  if (name %in% computedElements && !(name %in% names(unclass(x)))) {
    if (name == "samples.p.score") {
      bartcDraws(x, "p.score")[[name]]
    } else {
      bartcDraws(x, "mu")[[name]]
    }
  } else if (name %in% c("fit.rsp", "fit.trt")) {
    fitOf(x, name)
  } else {
    .subset2(x, name)
  }
}

## The element a name stands for as a list's $ matches it: an exact name, else
## a unique prefix, over the names held and the three that are computed; NA for
## none or an ambiguous prefix.
bartcMatch <- function(x, name) {
  candidates <- unique(c(names(unclass(x)), computedElements))
  candidates[pmatch(name, candidates)]
}

`$.bartcFit` <- function(x, name) {
  name <- bartcMatch(x, name)
  if (is.na(name)) NULL else bartcElement(x, name)
}

`[[.bartcFit` <- function(x, i, exact = TRUE, ...) {
  if (is.character(i) && length(i) == 1L) {
    if (!isTRUE(exact)) {
      i <- bartcMatch(x, i)
      return(if (is.na(i)) NULL else bartcElement(x, i))
    }
    if (i %in% c(computedElements, "fit.rsp", "fit.trt")) {
      return(bartcElement(x, i))
    }
  }
  NextMethod()
}

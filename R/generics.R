combineChains <- function(samples, n.chains) {
  if (is.null(dim(samples)) || length(dim(samples)) <= 1L) {
    return(samples)
  }
  if (length(dim(samples)) == 2L) {
    if (n.chains == 1L) {
      return(samples)
    } else {
      return(as.vector(t(samples)))
    }
  }

  size <- dim(samples)
  res <- matrix(aperm(samples, c(2L, 1L, 3L)), prod(size[1L:2L]), size[3L])
  if (!is.null(dimnames(samples))) {
    dimnames(res) <- list(NULL, dimnames(samples)[[3L]])
  }
  res
}

multiplyArrayByVec <- function(x, v) {
  if (length(dim(x)) > 2L) {
    aperm(aperm(x, c(3L, 1L, 2L)) * v, c(2L, 3L, 1L))
  } else {
    t(t(x) * v)
  }
}

# v - x
subtractArrayFromVec <- function(v, x) {
  if (length(dim(x)) > 2L) {
    aperm(v - aperm(x, c(3L, 1L, 2L)), c(2L, 3L, 1L))
  } else {
    t(v - t(x))
  }
}

## The average of the unit differences over the estimand's rows within common
## support, per draw. Population weights are shares of those rows alone, so a
## weighted ATT is the weighted mean over the treated; rows of no weight are
## left out, their draws being NA where the response fit has no noise scale.
## Rows of no weight in all are an error, or NA draws where 'emptyIsNA' (a
## group of a grouped fit, which leaves the other groups to be estimated).
## With 'people' (see peopleOfRows), each draw's average is over a sample of the
## population drawn anew.
averageDifferences <- function(
  samples.indiv.diff,
  treatmentRows,
  weights,
  estimand,
  commonSup.sub,
  emptyIsNA = FALSE,
  people = NULL
) {
  origDims <- dim(samples.indiv.diff)
  rows <- switch(
    estimand,
    att = treatmentRows & commonSup.sub,
    atc = !treatmentRows & commonSup.sub,
    ate = commonSup.sub
  )

  if (!is.null(people)) {
    if (is.null(weights)) {
      weights <- rep_len(1, length(rows))
    }
    rows <- rows & weights > 0
    result <- averageOfNewSample(
      drawsByRow(samples.indiv.diff, rows),
      weights[rows],
      people[rows]
    )
    return(
      if (length(origDims) > 2L) {
        matrix(result, origDims[1L], origDims[2L], byrow = TRUE)
      } else {
        result
      }
    )
  }

  if (is.null(weights)) {
    return(
      if (length(origDims) > 2L) {
        ## drop = FALSE: a one-chain fit's leading chain margin has extent 1,
        ## which R's default drop = TRUE would silently remove along with the
        ## subsetted margin, leaving apply()'s MARGIN = c(1L, 2L) result
        ## transposed relative to what matrix() below expects
        matrix(
          apply(samples.indiv.diff[,, rows, drop = FALSE], c(1L, 2L), mean),
          origDims[1L],
          origDims[2L]
        )
      } else {
        apply(samples.indiv.diff[, rows, drop = FALSE], 1L, mean)
      }
    )
  }

  if (emptyIsNA && !(sum(weights[rows]) > 0)) {
    return(
      if (length(origDims) > 2L) {
        matrix(NA_real_, origDims[1L], origDims[2L])
      } else {
        rep(NA_real_, origDims[1L])
      }
    )
  }
  shares <- weightShares(weights, rows)
  rows <- which(rows)[shares > 0]
  shares <- shares[shares > 0]
  if (length(origDims) > 2L) {
    result <- matrix(0, origDims[1L], origDims[2L])
    for (i in seq_len(origDims[1L])) {
      result[i, ] <- matrix(
        samples.indiv.diff[i, , rows],
        origDims[2L],
        length(rows)
      ) %*%
        shares
    }
    result
  } else {
    as.vector(samples.indiv.diff[, rows, drop = FALSE] %*% shares)
  }
}

getEstimateSamples <- function(
  samples.indiv.diff,
  treatmentRows,
  weights,
  estimand,
  group.by,
  group.effects,
  commonSup.sub,
  people = NULL
) {
  if (is.null(group.by) || !group.effects) {
    samples.est <- averageDifferences(
      samples.indiv.diff,
      treatmentRows,
      weights,
      estimand,
      commonSup.sub,
      people = people
    )
  } else {
    ## a row missing its group is in no group's estimate
    samples.est <- lapply(levels(group.by), function(level) {
      levelRows <- group.by %in% level
      if (!is.null(weights)) {
        weights <- weights[levelRows]
      }

      averageDifferences(
        onRows(samples.indiv.diff, levelRows),
        treatmentRows[levelRows],
        weights,
        estimand,
        commonSup.sub[levelRows],
        emptyIsNA = TRUE,
        people = people[levelRows]
      )
    })
    names(samples.est) <- levels(group.by)
  }
  samples.est
}

## A fit saved by bartCause 1.0-10 or earlier holds samplers from an earlier
## dbarts that this one cannot replay, and it predates the recorded name of the
## propensity score column; every fit made since records that name, even when
## it is NULL, so its absence marks the old ones, and the failure that follows
## without this check (a missing 'ps' column, a missing slot in a dbarts
## object) does not say what to do.
stopIfFitIsFromEarlierVersion <- function(object) {
  if ("name.p.score" %not_in% names(object)) {
    stop(
      "this fit was made by an earlier version of bartCause, with an earlier version of dbarts, ",
      "and predict cannot use it; refit it with the current versions. ",
      "print, summary, extract, fitted and refit still read it"
    )
  }
}

## Saved trees are what predict replays, whichever sampler fit the model, and
## bartc's 'keepTrees' reaches both the dbarts and the stan4bart fits, so it is
## the one argument to name.
noTreesMessage <- function(model, method) {
  paste0(
    "predict with ",
    method,
    " requires the ",
    model,
    " model to be fit with keepTrees = TRUE; ",
    "pass keepTrees = TRUE to bartc"
  )
}

predict.bartcFit <-
  function(
    object,
    newdata,
    group.by,
    type = c(
      "mu",
      "y",
      "mu.0",
      "mu.1",
      "y.0",
      "y.1",
      "icate",
      "ite",
      "p.score"
    ),
    combineChains = TRUE,
    offset = NULL,
    na.action = dbarts::na.keepPredictors,
    ...
  ) {
    stopIfFitIsFromEarlierVersion(object)

    if (
      !is.character(type) ||
        type[1L] %not_in% eval(formals(predict.bartcFit)$type)
    ) {
      stop(
        "type must be in '",
        paste0(eval(formals(predict.bartcFit)$type), collapse = "', '"),
        "'"
      )
    }
    type <- type[1L]
    na.action <- asNaAction(na.action, parent.frame())

    ## a causal forest's scores cancel out of its effect on a continuous response
    ## where no term reads the treatment
    isScoreRead <- !(type == "icate" &&
      inherits(object$fit.rsp, "bartBCF") &&
      object$fit.rsp$family == "gaussian" &&
      !object$newRows$reads)

    if (type != "p.score") {
      if (object$method.rsp %not_in% c("bart", "bcf")) {
        stop(
          "predict(type = '",
          type,
          "', ...) requires method.rsp == 'bart' or 'bcf'; other methods not designed to make individual predictions"
        )
      }

      ## a hurdle fit keeps its trees in its two parts
      trees <- if (inherits(object$fit.rsp, "stan4bartFit")) {
        object$fit.rsp$sampler.bart
      } else if (inherits(object$fit.rsp, "bartHurdle")) {
        object$fit.rsp$zero$fit
      } else if (inherits(object$fit.rsp, "bartBCF")) {
        if (bcfKeepsTrees(object$fit.rsp)) object$fit.rsp$fit
      } else {
        object$fit.rsp$fit
      }
      if (is.null(trees)) {
        stop(noTreesMessage(
          "response",
          paste0("method.rsp = '", object$method.rsp, "'")
        ))
      }

      ## the column the response fitter put the score in, taken from the fit
      ## rather than re-derived: a name ladder over the design columns cannot
      ## tell the score from a confounder sharing its stem (a confounder "psps"
      ## against a score "ps" resolved to "psps", and the score was then written
      ## over the confounder). It is NULL exactly when the response model has no
      ## score column, which is what the membership test used to stand in for.
      p.scoreName <- object$name.p.score
      p.scoreAsCovariate <- !is.null(object$p.score) &&
        !is.null(p.scoreName) &&
        isScoreRead
      if (p.scoreAsCovariate && object$method.trt == "given") {
        stop(
          "predict requires fitting propensity scores to use in response model, however no treatment model exists"
        )
      }
    }

    ## a list of columns is read as a list given as 'data' is
    x.new <- rowsAsFrame(newdata)
    n.new <- nrow(x.new)
    record <- object[["newRows"]]
    isAtOwn <- type %in% c("mu", "y")
    naAction <- naActionInPlace(na.action, n.new)
    arm <- armOfNewRows(record, x.new, isStrict = isAtOwn)
    ## a row's own treatment is what its groups read
    x.new <- withArmSet(record, x.new, arm, isOwn = TRUE)

    if (!is.null(offset)) {
      offset <- checkedOffset(
        offset,
        "'offset'",
        n.new,
        hurdle = inherits(object$fit.rsp, "bartHurdle"),
        ofNew = " of 'newdata'"
      )
      if (type == "p.score") {
        warnArgumentsNotUsed(c(
          offset = "it is the response model's, which type = \"p.score\" does not read"
        ))
      }
    }
    models <- c(
      if (type != "p.score") "rsp",
      if (type == "p.score" || p.scoreAsCovariate) "trt"
    )
    groupsGiven <- if (!missing(group.by)) group.by
    groups <- groupsOfNewRows(record, x.new, models, groupsGiven)
    if (naAction$isOwn) {
      asked <- naAction$ask(record, x.new, models, groups, offset, isAtOwn)
      record <- asked$record
      x.new <- asked$x
      groups <- asked$groups
      arm <- armOfNewRows(record, x.new, isStrict = isAtOwn)
      if (!is.null(arm)) arm[naAction$left()] <- 0
    }
    ## a row that lacks its treatment or its group leaves by na.omit and
    ## na.exclude
    leaves <- naAction$leaves
    if (isAtOwn && (is.null(arm) || anyNA(arm) && !leaves)) {
      lacking <- setdiff(record$treatment$columns, names(x.new))
      stop(
        "for predict type '",
        type,
        "', newdata must have '",
        object$name.trt,
        "' column filled",
        if (length(lacking) > 0L) {
          paste0(
            ", or '",
            paste(lacking, collapse = "', '"),
            "', which the treatment is computed from"
          )
        },
        call. = FALSE
      )
    }

    ## the new rows 'x' in the columns of a 'model', each at the treatment 'arm'
    rowsOf <- function(x, model, arm = NULL) {
      fit <- object[[paste0("fit.", model)]]
      x <- atNewRows(record, x, model, arm, isAtOwn, groups[[model]])
      isDbarts <- inherits(fit, c("bart", "bartHurdle", "bartBCF"))
      if (!isDbarts) {
        lacking <- setdiff(record$models[[model]]$columns, names(x))
        refuseLacking(lacking, model, record$hasData)
      }
      of <- record$models[[model]]$group
      if (isTRUE(of$isFixed)) {
        fromArgument <- of$argument == "group.by" && !is.null(groupsGiven)
        checkFixedGroups(
          fit,
          of$name,
          groups[[model]],
          if (fromArgument) "group.by" else "newdata"
        )
      }
      ## a row missing its group is at a new group of its own, where 'na.action'
      ## does not see it, whose effects stan4bart draws from the fitted distribution
      ## of the groups, as bartc draws those of a row it models that is missing its
      ## group and its response
      if (inherits(fit, "stan4bartFit") && !naAction$seesGroups) {
        x <- withNewGroups(x, formula(fit), fittedGroupLevels(fit))
      }
      x
    }

    n.chains <- object$n.chains
    laidOut <- function(draws) {
      naAction$cut(
        if (combineChains) {
          combineChains(draws, n.chains)
        } else if (n.chains == 1L) {
          addSingleChainDim(draws, 2L)
        } else {
          draws
        }
      )
    }
    if ("trt" %in% models) {
      if (object$method.trt %in% c("given", "none")) {
        stop(
          "predict(type = 'p.score', ...) requires method.trt to specify a model"
        )
      }
      ## predictGLMScores does so for what the caller's own function left
      if (
        object$method.trt == "glm" &&
          !leaves &&
          !naAction$isOwn &&
          !is.null(groups$trt) &&
          !record$models$trt$group$isFixed
      ) {
        refuseGroupsForGLM(data.frame(groups$trt))
      }
      if (
        object$method.trt != "glm" &&
          is.null(
            if (inherits(object$fit.trt, "stan4bartFit")) {
              object$fit.trt$sampler.bart
            } else {
              object$fit.trt$fit
            }
          )
      ) {
        stop(noTreesMessage(
          "treatment",
          paste0("method.trt = '", object$method.trt, "'")
        ))
      }
      x.trt <- rowsOf(x.new, "trt")
      offset.trt <- offsetOnNewRows(record$offsets$trt, x.new)
      p.score <- if (object$method.trt == "glm") {
        predictGLMScores(
          object$fit.trt,
          x.trt,
          offset.trt,
          na.action = naAction$forModel,
          ...
        )
      } else if (inherits(object$fit.trt, "stan4bartFit")) {
        # stan4bart returns n.obs x n.samples x n.chains
        args <- list(
          object$fit.trt,
          x.trt,
          combine_chains = FALSE,
          na.action = naAction$forModel,
          ...
        )
        args$offset <- offset.trt
        aperm(do.call("predict", args), c(3L, 2L, 1L))
      } else {
        ## dbarts >= 1.0-0 keeps the one-chain margin predict() used to drop
        dropSingleChainDim(
          predict(
            object$fit.trt,
            x.trt,
            offset = offset.trt,
            combineChains = FALSE,
            na.action = naAction$forModel,
            ...
          ),
          n.chains,
          2L
        )
      }
      if (type == "p.score") {
        return(
          if (object$method.trt == "glm") {
            naAction$cut(p.score)
          } else {
            laidOut(p.score)
          }
        )
      }
      if (!is.null(dim(p.score))) {
        p.score <- apply(p.score, length(dim(p.score)), mean)
      }
      x.new[[p.scoreName]] <- p.score
    } else if (!isScoreRead && !is.null(p.scoreName)) {
      x.new[[p.scoreName]] <- rep_len(0, n.new)
    }

    isGrouped <- inherits(object$fit.rsp, "stan4bartFit")
    predictRows <- if (inherits(object$fit.rsp, "bartBCF")) {
      "replayBCF"
    } else {
      "predict"
    }
    predictArgs <- list(na.action = naAction$forModel, ...)
    predictArgs[[if (isGrouped) "combine_chains" else "combineChains"]] <- FALSE
    ## dbarts draws a hurdle or Student t fit's outcomes itself, in place of the
    ## expected values the draws are otherwise made at; a new row is drawn at
    ## weight 1, as bartc draws one
    drawn <- type %in%
      c("y", "y.0", "y.1", "ite") &&
      outcomesDrawnByDbarts(object)
    if (drawn) {
      predictArgs[["type"]] <- "ppd"
      if (!is.null(object$fit.rsp[["weights"]])) predictArgs[["weights"]] <- 1
    }
    ## the response model's predictions with every row at each of 'arms', one for
    ## all the rows or one for each, in one call so that a new group's effects are
    ## drawn once for a row under both; each keeps the names of the rows of newdata
    drawsAt <- function(arms) {
      at <- lapply(arms, function(arm) {
        arm <- rep_len(arm, n.new)
        list(
          x = rowsOf(x.new, "rsp", arm),
          ## a row with no treatment leaves; dbarts stops for an offset that is
          ## one missing value
          offset = offsetOnNewRows(
            record$offsets$rsp,
            withArmSet(record, x.new, replace(arm, is.na(arm), 0), isAtOwn),
            offset
          )
        )
      })
      offsets <- lapply(at, `[[`, "offset")
      predictArgs$offset <- if (is.list(offsets[[1L]])) {
        do.call(Map, c(list(c), offsets))
      } else {
        unlist(offsets)
      }
      rows <- lapply(at, `[[`, "x")
      x <- if (length(rows) > 1L) do.call(rbind, rows) else rows[[1L]]
      ## told that these are two settings of the same rows, dbarts takes a row
      ## down a tree once where the setting does not matter to it; stan4bart
      ## takes no such thing, nor do rows that go to a caller's own 'na.action'
      if (length(rows) > 1L && !isGrouped && !naAction$isOwn) {
        x <- dbartsInternal("pdbart.asSettings")(x, length(rows))
      }
      mu <- do.call(predictRows, c(list(object$fit.rsp, x), predictArgs))
      mu <- if (isGrouped) {
        aperm(mu, c(3L, 2L, 1L))
      } else {
        ## dbarts >= 1.0-0 keeps the one-chain margin predict() used to drop
        dropSingleChainDim(mu, n.chains, 2L)
      }
      blocks <- lapply(seq_along(arms) - 1L, function(i) {
        rows <- i * n.new + seq_len(n.new)
        if (length(dim(mu)) > 2L) {
          mu[,, rows, drop = FALSE]
        } else {
          mu[, rows, drop = FALSE]
        }
      })
      lapply(blocks, function(block) {
        dimnames(block) <- dimnames(blocks[[1L]])
        block
      })
    }
    outcomes <- function(mu) if (drawn) mu else sampleFromPPD(object, mu)
    if (isAtOwn) {
      mu <- drawsAt(list(arm))[[1L]]
      return(laidOut(if (type == "y") outcomes(mu) else mu))
    }
    ## stan4bart's draws for a new group are those of a call with both
    isOne <- type %not_in% c("icate", "ite") && !isGrouped
    arms <- if (isOne) as.integer(sub(".*[.]", "", type)) else 0:1
    draws <- drawsAt(as.list(arms))
    names(draws) <- arms
    laidOut(switch(
      type,
      mu.0 = draws[["0"]],
      mu.1 = draws[["1"]],
      icate = draws[["1"]] - draws[["0"]],
      y.0 = outcomes(draws[["0"]]),
      y.1 = outcomes(draws[["1"]]),
      ite = {
        y.0 <- outcomes(draws[["0"]])
        outcomes(draws[["1"]]) - y.0
      }
    ))
  }

fitted.bartcFit <-
  function(
    object,
    type = c(
      "pate",
      "sate",
      "cate",
      "mu.obs",
      "mu.cf",
      "mu.0",
      "mu.1",
      "y.cf",
      "y.0",
      "y.1",
      "icate",
      "ite",
      "p.score",
      "p.weights"
    ),
    sample = c("inferential", "all"),
    ...
  ) {
    issueWarningForUnknownArguments()

    if (
      !is.character(type) ||
        type[1L] %not_in% eval(formals(fitted.bartcFit)$type)
    ) {
      stop(
        "type must be in '",
        paste0(eval(formals(fitted.bartcFit)$type), collapse = "', '"),
        "'"
      )
    }
    type <- type[1L]

    if (
      !is.character(sample) ||
        sample[1L] %not_in% eval(formals(fitted.bartcFit)$sample)
    ) {
      stop(
        "sample must be in '",
        paste0(eval(formals(fitted.bartcFit)$sample), collapse = "', '"),
        "'"
      )
    }
    sample <- sample[1L]

    result <- fittedOnRowsFit(object, type, sample)
    if (type %in% c("pate", "sate", "cate")) {
      result
    } else {
      padFitRows(result, object, sample)
    }
  }

## fitted.bartcFit on the rows fit alone, without a place for any row that
## na.exclude left out
fittedOnRowsFit <-
  function(object, type, sample = "inferential") {
    if (type == "p.weights" && is.null(object$p.score)) {
      stop("p.score cannot be NULL to obtain fitted p.weights")
    }

    if (type == "p.score") {
      return(object$p.score[
        rowsInSample(object$trt, object$estimand, sample)
      ])
    }

    ## the estimate is without the sampling of the population that the draws of the
    ## pate have
    result <- if (type != "pate") {
      extractBartcFit(object, type, sample, combineChains = TRUE)
    } else if (object$method.rsp %in% c("tmle", "p.weight")) {
      drawsOfEstimate(object$est)
    } else {
      extractBartcFit(object, "cate", sample, combineChains = TRUE)
    }

    group.effects <- if (!is.null(object[["group.effects"]])) {
      object[["group.effects"]]
    } else {
      FALSE
    }
    if (
      !is.null(object$group.by) &&
        group.effects &&
        type %in% c("pate", "sate", "cate")
    ) {
      return(sapply(result, function(result.i) {
        if (object$method.rsp %in% c("tmle", "p.weight") && type == "pate") {
          return(mean(result.i))
        }

        if (!is.null(dim(result.i))) {
          apply(result.i, length(dim(result.i)), mean)
        } else if (type != "p.score") {
          mean(result.i)
        } else {
          result.i
        }
      }))
    }

    if (object$method.rsp %in% c("tmle", "p.weight") && type == "pate") {
      return(mean(result))
    }

    if (!is.null(dim(result))) {
      apply(result, length(dim(result)), mean)
    } else if (type == "p.weights") {
      ## no draws: one weight per observation already
      result
    } else {
      mean(result)
    }
  }

extract.bartcFit <-
  function(
    object,
    type = c(
      "pate",
      "sate",
      "cate",
      "mu.obs",
      "mu.cf",
      "mu.0",
      "mu.1",
      "y.cf",
      "y.0",
      "y.1",
      "icate",
      "ite",
      "p.score",
      "p.weights",
      "sigma"
    ),
    sample = c("inferential", "all"),
    combineChains = TRUE,
    pate.style = c("var.exp", "ppd"),
    ...
  ) {
    issueWarningForUnknownArguments()

    if (
      !is.character(type) ||
        type[1L] %not_in% eval(formals(extract.bartcFit)$type)
    ) {
      stop(
        "type must be in '",
        paste0(eval(formals(extract.bartcFit)$type), collapse = "', '"),
        "'"
      )
    }
    type <- type[1L]

    if (
      !is.character(sample) ||
        sample[1L] %not_in% eval(formals(extract.bartcFit)$sample)
    ) {
      stop(
        "sample must be in '",
        paste0(eval(formals(extract.bartcFit)$sample), collapse = "', '"),
        "'"
      )
    }
    sample <- sample[1L]

    pate.style <- checkedPateStyle(pate.style)

    result <- extractBartcFit(object, type, sample, combineChains, pate.style)
    if (combineChains || object$n.chains != 1L || is.null(result)) {
      return(result)
    }

    ## a one-chain result keeps its chain margin, as dbarts and stan4bart do:
    ## 1 x n.samples for a scalar draw, 1 x n.samples x n.obs for a per-observation one
    oldRank <- if (type %in% c("pate", "sate", "cate", "sigma")) 1L else 2L
    if (is.list(result)) {
      lapply(result, addSingleChainDim, oldRank)
    } else {
      addSingleChainDim(result, oldRank)
    }
  }

## The response fit's residual standard deviation draws, in the layout
## [n.chains, n.samples] with the chain margin dropped at one chain; a held
## sigma is one number, repeated 'n.samples' times.
sigmaDraws <- function(object, n.samples) {
  if (!responseHasSigma(object)) {
    stop(switch(
      responseKind(object),
      binary = "binary response model does not have a residual standard deviation parameter (sigma)",
      count = "count response model does not have a residual standard deviation parameter (sigma)",
      hurdle = paste0(
        "bartc does not extract a residual standard deviation (sigma) from a ",
        "hurdle.lognormal fit, whose outcome has none. Its positive part's, on the log ",
        "scale, is extract(fit$fit.rsp, \"sigma\")"
      ),
      paste0(
        "bartc does not extract a residual standard deviation (sigma) from a ",
        object$fit.rsp[["family"]],
        " fit"
      )
    ))
  }
  n.chains <- object$n.chains
  held <- heldSigma(object)
  if (!is.null(held)) {
    if (n.chains > 1L) {
      matrix(held, n.chains, n.samples)
    } else {
      rep(held, n.samples)
    }
  } else if (inherits(object$fit.rsp, "stan4bartFit")) {
    t(extract(object$fit.rsp, "sigma", combine_chains = FALSE))
  } else {
    ## dbarts returns sigma pre-combined as a length n.chains*n.samples,
    ## chain-major vector (chain 1's whole run, then chain 2's, ...);
    ## reshape to [n.chains, n.samples] by filling column-major with
    ## n.samples rows (each column is one chain's contiguous block) and
    ## transposing, so combineChains = FALSE yields per-chain draws and
    ## = TRUE recombines to the original chain-major order
    chainsBySamples(object$fit.rsp$sigma, n.chains)
  }
}

## A per-draw quantity that dbarts stores combined, a vector with chain 1's
## whole run, then chain 2's, ..., in the layout [n.chains, n.samples], each
## column one chain's contiguous block transposed; one that is stored split, or
## has one chain, is as stored.
chainsBySamples <- function(x, n.chains) {
  if (is.null(dim(x)) && n.chains > 1L) t(matrix(x, ncol = n.chains)) else x
}

## A per-draw quantity in the layout of chainsBySamples, as a vector in the
## order of the draws of 'ev', whose observation margin is last: chain-fastest
## where its chains are a margin of its own, else chain after chain.
alongDraws <- function(x, ev) {
  if (is.null(dim(x)) || length(dim(ev)) > 2L) as.vector(x) else as.vector(t(x))
}

## A Student t response fit's degrees of freedom for each draw, in the layout
## [n.chains, n.samples] that sigmaDraws has, so that a draw's df, sigma and
## expected value come from the same posterior draw. dbarts stores one for
## every draw, a fixed df repeated.
studentDfByChain <- function(object) {
  chainsBySamples(object$fit.rsp[["resid.df"]], object$n.chains)
}

## The draws of the estimate in 'est', those of a "p.weight" or "tmle" fit, or of
## each of its groups where that is a list of these; with 'column' "se", those of
## its standard error
drawsOfEstimate <- function(est, combineChains = TRUE, column = "est") {
  if (is.list(est)) {
    return(lapply(est, drawsOfEstimate, combineChains, column))
  }
  result <- if (is.null(dim(est))) {
    est[column]
  } else if (length(dim(est)) == 2L) {
    est[, column]
  } else {
    est[,, column]
  }
  if (combineChains && length(dim(result)) == 2L) {
    as.vector(t(result))
  } else {
    result
  }
}

## The estimates of a "p.weight" or "tmle" fit, for bartc() and for refit(), from
## its draws and its common support as they are now
estimatesOfFit <- function(
  object,
  resampled = FALSE,
  n.threads = object$n.threads
) {
  if (is.null(n.threads) && object$method.rsp == "tmle") {
    n.threads <- defaultThreads()
  }
  draws <- bartcDraws(object, "mu")
  p.score <- scoresToAdjustBy(
    object[["p.score"]],
    object[["samples.p.score"]],
    object$method.trt
  )
  estimatesByScore(
    object$method.rsp,
    object$fitPars,
    ## as in the response fits, over every row, the response of a row out of
    ## the fit missing
    observedResponse(object),
    object$trt,
    obsCfToTrtCtl(draws$mu.hat.cf, draws$mu.hat.obs, object$trt),
    obsCfToTrtCtl(draws$mu.hat.obs, draws$mu.hat.cf, object$trt),
    p.score,
    object$commonSup.sub,
    populationWeights(object),
    responseFitWeights(object),
    object$estimand,
    if (isTRUE(object[["group.effects"]])) object[["group.by"]],
    scoresAreEstimated(p.score, object$method.trt),
    resampled,
    object[["p.recorded"]],
    n.threads,
    peopleOfRows(object)
  )
}

## Works in the stored layout, where a one-chain result has no chain margin;
## extract.bartcFit() adds the margin on the way out. Internal callers use this.
extractBartcFit <-
  function(
    object,
    type,
    sample = "inferential",
    combineChains = TRUE,
    pate.style = "var.exp"
  ) {
    if (type == "p.weights" && is.null(object$p.score)) {
      stop("p.score cannot be NULL to extract p.weights")
    }

    n.chains <- object$n.chains
    if (type == "sigma") {
      ## a held sigma is repeated for each sample, whose count the draws give
      n.samples <- if (!is.null(heldSigma(object))) {
        dims <- dim(bartcDraws(object, "mu")$mu.hat.obs)
        dims[length(dims) - 1L]
      }
      sigma <- sigmaDraws(object, n.samples)
      ## combined is a plain vector at every chain count
      return(if (combineChains) as.vector(t(sigma)) else sigma)
    }

    group.effects <- if (!is.null(object[["group.effects"]])) {
      object[["group.effects"]]
    } else {
      FALSE
    }

    if (object$method.rsp %in% c("p.weight", "tmle")) {
      if (type %in% c("sate", "cate")) {
        stop(
          "method '",
          object$method.rsp,
          "' does not produce estimates of ",
          type
        )
      }
      if (type %in% c("mu", "mu.0", "mu.1", "y.0", "y.1")) {
        warning(
          "for method '",
          object$method.rsp,
          "' type '",
          type,
          "' does not have a clear interpretation"
        )
      }

      if (type == "pate") {
        ## the spread of the draws is all that is not known of the pate: a
        ## "p.weight" estimate is that of a sample of the population drawn anew
        est <- if (object$method.rsp == "p.weight") {
          restoreSession <- seedRestorer()
          on.exit(restoreSession())
          .GlobalEnv$.Random.seed <- object$seed
          estimatesOfFit(object, resampled = TRUE)
        } else {
          object$est
        }
        return(drawsOfEstimate(est, combineChains))
      }
    }

    ## not 'weights', which with(object, ...) below would shadow
    # nolint next: object_usage_linter. used in with(object, ...) below
    pop <- populationWeights(object)

    restoreSession <- seedRestorer()
    on.exit(restoreSession())
    .GlobalEnv$.Random.seed <- object$seed

    n.chains <- object$n.chains
    trtSign <- ifelse(object$trt == 1, 1, -1)

    ## the pate of a new sample of people is an average of expected values
    # nolint next: object_usage_linter. used in with(object, ...) below
    people <- if (type == "pate" && pate.style == "var.exp") {
      type <- "cate"
      peopleOfRows(object)
    }

    ## a unit's noise is drawn as the response fit has it; inside an average a
    ## row of counts is the average of its units
    noise <- noiseScale(object, average = type %in% c("pate", "sate"))
    units <- if (type %in% c("pate", "sate")) peopleOfRows(object)
    needs <- c(
      if (type %in% c("p.score", "p.weights")) "p.score",
      if (
        type %in%
          c(
            "pate",
            "sate",
            "cate",
            "y.cf",
            "y.0",
            "y.1",
            "ite",
            "mu.obs",
            "mu.cf",
            "mu.0",
            "mu.1",
            "icate"
          )
      ) {
        "mu"
      }
    )
    draws <- bartcDraws(object, needs)
    mu.hat.obs <- draws$mu.hat.obs
    mu.hat.cf <- draws$mu.hat.cf
    # nolint next: object_usage_linter. read by name inside with(object, ...) below
    samples.p.score <- draws$samples.p.score
    ## dbarts draws a hurdle or a Student t fit's outcomes itself
    byDbarts <- outcomesDrawnByDbarts(object)
    if (type %in% c("pate", "sate", "y.cf", "y.0", "y.1", "ite")) {
      y.obs <- observedResponse(object)
      if (byDbarts) {
        counted <- responseIsStudent(object) &&
          responseFitWeightsAreCounts(object) &&
          !is.null(noise)
        if (counted && type %in% c("pate", "sate")) {
          ## dbarts draws a row of counts as one of its units; inside an
          ## average the row is the average of its units, drawn here at each
          ## draw's sigma and degrees of freedom (countedStudentDraws), the
          ## tables of the counts' fractions kept while the fit is
          tables <- studentTablesOf(object)
          drawn <- list(
            y.obs = countedStudentDraws(object, mu.hat.obs, tables),
            y.cf = countedStudentDraws(object, mu.hat.cf, tables)
          )
        } else {
          drawn <- dbartsOutcomeDraws(object)
          ## a row of no weight has no noise, so no draw
          if (counted) {
            drawn$y.obs <- mu.hat.obs +
              multiplyArrayByVec(drawn$y.obs - mu.hat.obs, noise)
            drawn$y.cf <- mu.hat.cf +
              multiplyArrayByVec(drawn$y.cf - mu.hat.cf, noise)
          }
        }
        # nolint next: object_usage_linter. read by name inside with(object, ...) below
        y.cf <- drawn$y.cf
      } else {
        y.cf <- sampleFromPPD(object, mu.hat.cf, noise, units)
      }
    }

    if (
      type == "pate" ||
        (type %in% c("sate", "y.0", "y.1", "ite") && anyNA(y.obs))
    ) {
      y.obs.ppd <- if (byDbarts) {
        drawn$y.obs
      } else {
        sampleFromPPD(object, mu.hat.obs, noise, units)
      }
    }
    ## a missing response is drawn from its posterior predictive, as a
    ## counterfactual is
    if (type %in% c("sate", "y.0", "y.1", "ite") && anyNA(y.obs)) {
      observed <- !is.na(y.obs)
      ppd <- y.obs.ppd
      if (length(dim(ppd)) > 2L) {
        ppd[,, observed] <- rep(y.obs[observed], each = prod(dim(ppd)[1L:2L]))
      } else {
        ppd[, observed] <- rep(y.obs[observed], each = nrow(ppd))
      }
      y.obs <- ppd
    }

    if (type %in% c("pate", "sate", "cate")) {
      # nolint next: object_usage_linter. read by name inside with(object, ...) below
      samples.indiv.diff <- multiplyArrayByVec(
        with(
          object,
          switch(
            type,
            pate = y.obs.ppd - y.cf,
            sate = if (is.null(dim(y.obs))) {
              subtractArrayFromVec(y.obs, y.cf)
            } else {
              y.obs - y.cf
            },
            cate = mu.hat.obs - mu.hat.cf
          )
        ),
        trtSign
      )

      if (is.null(object$group.by)) {
        # nolint next: object_usage_linter. read by name inside with(object, ...) below
        group.by <- NULL
      }
      result <- with(
        object,
        getEstimateSamples(
          samples.indiv.diff,
          trt > 0,
          pop,
          estimand,
          group.by,
          group.effects,
          commonSup.sub,
          people
        )
      )

      ## combined draws run chain by chain, as combineChains() lays out the
      ## per-observation types and sigma
      chainMajor <- function(est) {
        if (length(dim(est)) == 2L) as.vector(t(est)) else as.vector(est)
      }
      if (!is.null(object$group.by) && group.effects) {
        return(if (combineChains) lapply(result, chainMajor) else result)
      } else {
        return(if (combineChains) chainMajor(result) else result)
      }
    }

    result <-
      with(
        object,
        switch(
          type,
          mu.obs = mu.hat.obs,
          mu.cf = mu.hat.cf,
          mu.1 = obsCfToTrtCtl(mu.hat.obs, mu.hat.cf, trt),
          mu.0 = obsCfToTrtCtl(mu.hat.obs, mu.hat.cf, 1 - trt),
          y.cf = y.cf,
          y.1 = obsCfToTrtCtl(y.obs, y.cf, trt),
          y.0 = obsCfToTrtCtl(y.obs, y.cf, 1 - trt),
          ite = multiplyArrayByVec(
            if (is.null(dim(y.obs))) {
              subtractArrayFromVec(y.obs, y.cf)
            } else {
              y.obs - y.cf
            },
            trtSign
          ),
          icate = multiplyArrayByVec(mu.hat.obs - mu.hat.cf, trtSign),
          p.score = samples.p.score,
          p.weights = getPWeights(
            estimand,
            trt,
            if (!is.null(pop)) pop / sum(pop),
            if (!is.null(samples.p.score)) samples.p.score else p.score,
            fitPars$p.scoreBounds
          )
        )
      )

    if (is.null(result)) {
      return(NULL)
    }

    ## a fit made with combineChains = TRUE holds its draws combined already
    if (combineChains && length(dim(result)) > 2L) {
      result <- combineChains(result, n.chains)
    }

    ## a score without samples (method.trt = "glm") gives weights with no draws
    subset <- rep_len(
      TRUE,
      if (is.null(dim(result))) {
        length(result)
      } else {
        dim(result)[length(dim(result))]
      }
    )
    if (sample == "inferential") {
      if (object$estimand == "att") {
        subset <- object$trt > 0
      } else if (object$estimand == "atc") {
        subset <- object$trt <= 0
      }
    }

    if (is.null(dim(result))) {
      result[subset]
    } else if (length(dim(result)) > 2L) {
      result[,, subset]
    } else {
      result[, subset]
    }
  }

## A count response fit's shape draw for each draw of 'ev', which is
## chains x samples x observations, or draws x observations with the chains
## one after another.
shapeAlong <- function(object, ev) {
  dims <- dim(ev)
  n.draws <- prod(dims[-length(dims)])
  shape <- shapeDraws(object, n.draws %/% object$n.chains)
  if (length(dims) > 2L) as.vector(shape) else as.vector(t(shape))
}

## Posterior predictive draws at the expected values 'ev', the observation
## margin last. A continuous draw's noise is sigma times 'scale', one factor
## per observation (see noiseScale), NA giving NA draws; NULL is sigma for
## every observation, as at new rows. A binary draw is a 0/1 at its
## probability and a count a negative binomial at its mean and the draw's
## shape, neither read on a scale; with 'people', an observation is the average
## of that many such draws, less than one being one. A hurdle or Student t
## outcome is drawn by dbarts (dbartsOutcomeDraws).
sampleFromPPD <- function(object, ev, scale = NULL, people = NULL) {
  stopIfNoOutcomeDraws(object)
  kind <- responseKind(object)
  if (outcomesDrawnByDbarts(object)) {
    stop("this fit's outcomes are drawn by dbarts, not from expected values")
  }
  if (kind != "continuous") {
    ## a new row that an 'na.action' left out has no value to draw at
    values <- rep_len(NA_integer_, length(ev))
    at <- which(!is.na(ev))
    size <- if (is.null(people)) {
      1L
    } else {
      rep(drawnPeople(people), each = length(ev) %/% length(people))[at]
    }
    ## the sum of as many draws, which have one shape
    values[at] <- if (kind == "binary") {
      rbinom(length(at), size, ev[at])
    } else {
      rnbinom(
        length(at),
        size = rep_len(shapeAlong(object, ev), length(ev))[at] * size,
        mu = ev[at] * size
      )
    }
    if (!is.null(people)) {
      values[at] <- values[at] / size
    }
    if (length(dim(ev)) > 2L) {
      result <- array(values, dim(ev), dimnames = dimnames(ev))
    } else {
      result <- matrix(
        values,
        nrow(ev),
        ncol(ev),
        dimnames = list(rownames(ev), colnames(ev))
      )
    }
  } else {
    n.obs <- dim(ev)[length(dim(ev))]
    sigma <- sigmaDraws(object, dim(ev)[length(dim(ev)) - 1L])
    n.draws <- length(sigma)
    sigma <- rep_len(sigma, n.obs * n.draws)
    ## rnorm(n, 0, s) is s times standard normal draws, so an unscaled draw is
    ## the one drawn before the scale was read
    epsilon <- rnorm(length(sigma)) * sigma
    if (!is.null(scale)) {
      epsilon <- epsilon * rep(scale, each = n.draws)
    }
    dim(epsilon) <- dim(ev)
    result <- ev + epsilon
  }

  result
}

# extract <- function(object, ...) UseMethod("extract")

refit.bartcFit <- function(
  object,
  newresp = NULL,
  commonSup.rule = c("none", "sd", "chisq"),
  commonSup.cut = c(NA_real_, 1, 0.05),
  n.threads = object$n.threads,
  ...
) {
  issueWarningForUnknownArguments()
  ## of the estimates that are made again, those of tmle alone run on threads
  if (object$method.rsp == "tmle") {
    n.threads <- checkedThreads(n.threads)
  }

  matchedCall <- match.call()
  if (!is.null(newresp)) {
    warning(
      "'newresp' argument ignored, provided only for generic signature compatibility"
    )
  }

  if (!is.null(matchedCall$commonSup.rule)) {
    if (is.null(matchedCall$commonSup.cut)) {
      commonSup.cut <- eval(formals(refit.bartcFit)$commonSup.cut)[match(
        commonSup.rule,
        eval(formals(refit.bartcFit)$commonSup.rule)
      )]
    }
    commonSup.rule <- commonSup.rule[1L]
    commonSup.cut <- commonSup.cut[1L]
  } else {
    commonSup.rule <- "none"
    commonSup.cut <- NA_real_
  }

  object$commonSup.rule <- commonSup.rule
  object$commonSup.cut <- commonSup.cut

  object$commonSup.sub <- with(
    object,
    getCommonSupportSubset(
      sd.obs,
      sd.cf,
      commonSup.rule,
      commonSup.cut,
      trt,
      missingRows
    )
  )
  commonSup.sub <- object$commonSup.sub

  pop <- populationWeights(object)

  ## a fit made before the population weights were stored kept them for the
  ## rows with a response only
  if (
    object$method.rsp %in%
      c("p.weight", "tmle") &&
      any(object$missingRows) &&
      !is.null(pop) &&
      !populationWeightsAreStored(object)
  ) {
    stop(
      "refit of a weighted '",
      object$method.rsp,
      "' fit with missing responses is not supported, ",
      "as the fit does not keep the weights of the rows with a missing response; ",
      "call bartc again with the new common support rule instead"
    )
  }

  if (object$method.rsp %in% c("bart", "bcf")) {
    object$est <- getEstimateSamples(
      extractBartcFit(object, "icate", sample = "all", combineChains = FALSE),
      object$trt > 0,
      pop,
      object$estimand,
      object[["group.by"]],
      isTRUE(object[["group.effects"]]),
      commonSup.sub
    )
  } else {
    ## from where the fit's own estimates started; a fit saved without that has the
    ## one seed
    seed <- object[["seed.est"]]
    if (is.null(seed)) {
      seed <- object$seed
    }
    restoreSession <- seedRestorer()
    on.exit(restoreSession())
    .GlobalEnv$.Random.seed <- seed
    object$est <- estimatesOfFit(object, n.threads = n.threads)
  }

  invisible(object)
}

refit <- function(object, newresp, ...) UseMethod("refit")

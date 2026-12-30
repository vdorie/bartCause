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

  x <- NULL
  res <- evalx(
    dim(samples),
    matrix(aperm(samples, c(2L, 1L, 3L)), prod(x[1L:2L]), x[3L])
  )
  if (!is.null(dimnames(samples))) {
    dimnames(res) <- evalx(dimnames(samples), list(NULL, x[[length(x)]]))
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
averageDifferences <- function(
  samples.indiv.diff,
  treatmentRows,
  weights,
  estimand,
  commonSup.sub,
  emptyIsNA = FALSE
) {
  if (!is.character(estimand) || estimand[1L] %not_in% c("ate", "att", "atc")) {
    stop("estimand must be one of 'ate', 'att', or 'atc'")
  }
  estimand <- estimand[1L]

  origDims <- dim(samples.indiv.diff)
  rows <- switch(
    estimand,
    att = treatmentRows & commonSup.sub,
    atc = !treatmentRows & commonSup.sub,
    ate = commonSup.sub
  )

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
  commonSup.sub
) {
  if (is.null(group.by) || !group.effects) {
    samples.est <- averageDifferences(
      samples.indiv.diff,
      treatmentRows,
      weights,
      estimand,
      commonSup.sub
    )
  } else {
    ## a row missing its group is in no group's estimate
    samples.est <- lapply(levels(group.by), function(level) {
      levelRows <- group.by %in% level
      if (!is.null(weights)) {
        weights <- weights[levelRows]
      }

      averageDifferences(
        if (length(dim(samples.indiv.diff)) > 2L) {
          samples.indiv.diff[,, levelRows, drop = FALSE]
        } else {
          samples.indiv.diff[, levelRows]
        },
        treatmentRows[levelRows],
        weights,
        estimand,
        commonSup.sub[levelRows],
        emptyIsNA = TRUE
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
    naAction <- naActionInPlace(asNaAction(na.action, parent.frame()))

    ## a causal forest's scores cancel out of its effect on a continuous response
    ## where no term reads the treatment
    isScoreRead <- !(type == "icate" &&
      inherits(object$fit.rsp, "bartBCF") &&
      object$fit.rsp$family == "gaussian" &&
      is.null(object[["treated"]]))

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
    ## what is given for a factor treatment is its labels where it all is, and
    ## numbers are 0 and 1 where they are not
    given <- x.new[[object$name.trt]]
    labels <- object$levels.trt
    if (!is.null(labels) && !is.null(given) && !is.factor(given)) {
      if (all(given %in% c(labels, NA))) {
        x.new[[object$name.trt]] <- factor(given, labels)
      } else if (!is.character(given) && all(given %in% c(0, 1, NA))) {
        x.new[[object$name.trt]] <- factor(+given, 0:1, labels)
      }
    }
    ## what each model that is asked read beside the data
    beside <- object[["besideData"]]
    if (type != "p.score") {
      x.new <- withColumnsBeside(x.new, beside$args.rsp)
    }
    if (type == "p.score" || p.scoreAsCovariate) {
      x.new <- withColumnsBeside(x.new, beside$args.trt)
    }
    x.new <- withReadColumns(x.new, object[["readColumns"]])
    x.new <- withGroupColumns(x.new, object[["groupColumns"]])

    if (!is.null(offset)) {
      offset <- checkedOffset(
        offset,
        "'offset'",
        nrow(x.new),
        hurdle = inherits(object$fit.rsp, "bartHurdle"),
        ofNew = " of 'newdata'"
      )
      if (type == "p.score") {
        warnArgumentsNotUsed(c(
          offset = "it is the response model's, which type = \"p.score\" does not read"
        ))
      }
    }

    ## a treatment written as an expression of the columns (z > 0) is read from
    ## newdata where it does not hold the column the fit made of it (z...0); one
    ## made of a factor is what the terms of a treatment model read as well
    treatmentExpr <- if (!is.null(object$call)) object$call$treatment
    if (
      (type %in%
        c("mu", "y") ||
        !is.null(object$levels.trt)) &&
        is.call(treatmentExpr) &&
        is.null(x.new[[object$name.trt]])
    ) {
      z <- valueOnNewRows(object[["newRows"]]$treatment, x.new)
      if (inherits(z, "AsIs")) {
        class(z) <- setdiff(class(z), "AsIs")
      }
      z <- oneColumn(z)
      if (length(z) == nrow(x.new)) x.new[[object$name.trt]] <- z
    }
    x.given <- x.new
    ## a two-level factor treatment was fit as 0/1 by its levels, second treated;
    ## newdata's, a factor or its labels, is coded by the fit's levels. Only the
    ## types at the treatment a row got read it; the others set it or ignore it.
    if (
      !is.null(object$levels.trt) &&
        (is.factor(x.new[[object$name.trt]]) ||
          is.character(x.new[[object$name.trt]]))
    ) {
      given <- as.character(x.new[[object$name.trt]])
      if (type %in% c("mu", "y") && !all(given %in% c(object$levels.trt, NA))) {
        stop(
          "newdata's treatment holds values other than the levels it was fit with, ",
          paste0("'", object$levels.trt, "'", collapse = " and "),
          call. = FALSE
        )
      }
      x.new[[object$name.trt]] <- as.numeric(given == object$levels.trt[2L])
    }
    ## stan4bart reads the treatment column as its class in the fit: a logical
    ## column of data stays logical, and the numeric matrix a fit made without
    ## data binds makes it numeric; the one newdata gives takes that class
    stored <- if (inherits(object$fit.rsp, "stan4bartFit")) {
      object$fit.rsp$frame[[object$name.trt]]
    }
    given <- x.new[[object$name.trt]]
    if (is.numeric(stored) && is.logical(given)) {
      x.new[[object$name.trt]] <- as.numeric(given)
    } else if (
      is.logical(stored) && is.numeric(given) && all(given %in% c(0, 1))
    ) {
      x.new[[object$name.trt]] <- as.logical(given)
    }

    ## a stan4bart fit made without data names its columns itself, and its model
    ## frame would look a column newdata lacks up outside newdata: refuse it,
    ## naming the columns, as dbarts does for its own fits. The treatment model
    ## is read for p.score, and for the response model's score column.
    if (!is.null(object$call) && is.null(object$call$data)) {
      columnsOf <- function(terms, drop) {
        if (!is.null(terms)) {
          setdiff(
            c(attr(terms, "varnames.fixed"), attr(terms, "varnames.bart")),
            drop
          )
        }
      }
      terms.trt <- if (inherits(object$fit.trt, "stan4bartFit")) {
        attr(object$fit.trt$frame, "terms")
      }
      lacking <- c(
        if (type != "p.score") {
          columnsOf(
            attr(object$data.rsp, "terms"),
            c(object$name.trt, p.scoreName)
          )
        },
        if (type == "p.score" || p.scoreAsCovariate) {
          columnsOf(terms.trt, deparse1(attr(terms.trt, "variables")[[2L]]))
        }
      )
      lacking <- setdiff(unique(lacking), names(x.new))
      if (length(lacking) > 0L) {
        stop(
          "newdata lacks the column",
          if (length(lacking) > 1L) "s " else " ",
          paste0("'", lacking, "'", collapse = ", "),
          " of the ",
          if (type == "p.score") "treatment" else "response",
          " model",
          "; a fit made without data names its columns as names(fit$data.rsp) shows",
          call. = FALSE
        )
      }
    }

    ## the new rows' groups are read as bartc reads them, from newdata
    groupExpr <- if (!is.null(object$call)) object$call$group.by
    groupNames <- as.list(object[["groupNames"]])
    models <- c(
      if (type != "p.score") "rsp",
      if (type == "p.score" || p.scoreAsCovariate) "trt"
    )
    models <- intersect(models, names(groupNames))
    isOwn <- paste0("group.by.", models) %in% names(object[["newRows"]])
    if (length(models) == 0L || all(isOwn)) {
      if (!missing(group.by) && !is.null(group.by)) {
        warnArgumentsNotUsed(c(
          group.by = if (length(models) > 0L) {
            "the model has groups of its own, from args.rsp or args.trt, which are read from 'newdata'"
          } else if (is.null(object[["group.by"]])) {
            "the model was fit without groups"
          } else {
            "the fit's group.by reads the treatment, so the groups are worked out from 'newdata'"
          }
        ))
      }
    } else if (missing(group.by)) {
      group.by <- valueOnNewRows(object[["newRows"]]$group.by, x.given)
      if (length(group.by) != nrow(x.new)) {
        stop(
          if (is.null(groupExpr)) {
            "the fit keeps no call (keepCall = FALSE) to read the new rows' groups from newdata by; pass them as group.by"
          } else {
            paste0(
              "the fit is grouped by group.by = ",
              deparse1(groupExpr),
              ", which newdata does not hold; add it ",
              "to newdata, or pass the new rows' groups as group.by"
            )
          },
          call. = FALSE
        )
      }
    }
    ## the new rows with their groups in the column that a model's fit has them in,
    ## where it has them and withTreatedColumns does not
    withGroups <- function(rows, fit, model) {
      column <- groupNames[[model]]
      if (is.null(column)) {
        return(rows)
      }
      groups <- groupsOf(model)
      if (model %in% object[["fixedGroups"]]) {
        checkFixedGroups(fit, column, groups)
        groups <- asGroups(groups)
      }
      rows[[column]] <- groups
      rows
    }
    ## the new rows as given, for an offset: a model's 'rows' have a factor where
    ## its groups were numbers
    forOffset <- function(rows) {
      rows[names(x.new)] <- x.new
      rows
    }
    ## the new rows' groups for a model: its own, where args.rsp or args.trt gave
    ## it some, or the fit's
    groupsOf <- function(model) {
      read <- object[["newRows"]][[paste0("group.by.", model)]]
      if (is.null(read)) {
        return(group.by)
      }
      groups <- valueOnNewRows(read, x.given)
      if (length(groups) != nrow(x.new)) {
        from <- if (model == "trt") "args.trt" else "args.rsp"
        lacks <- setdiff(read$columns, names(x.given))
        if (length(lacks) == 0L && is.symbol(read$own)) {
          lacks <- as.character(read$own)
        }
        stop(
          from,
          " gave the model ",
          if (is.null(read$own)) {
            "its groups as values"
          } else {
            paste0("group.by = ", deparse1(read$own))
          },
          ", which newdata does not hold; ",
          if (length(lacks) > 0L) {
            paste0("add '", paste(lacks, collapse = "' and '"), "' to newdata")
          } else {
            paste0(
              "refit with the groups as a column of 'data' that is named in the call, as in ",
              from,
              " = list(group.by = clinic)"
            )
          },
          call. = FALSE
        )
      }
      groups
    }
    ## the response model's predictions, of the arguments of predict, laid out as
    ## bartc's draws
    responseDraws <- function(predictArgs) {
      isBCF <- inherits(object$fit.rsp, "bartBCF")
      isGrouped <- inherits(object$fit.rsp, "stan4bartFit")
      predictRows <- if (isBCF) {
        "replayBCF"
      } else if (isGrouped) {
        "predictStan4bart"
      } else {
        "predict"
      }
      mu <- do.call(predictRows, predictArgs)
      if (isGrouped) {
        return(aperm(mu, c(3L, 2L, 1L)))
      }
      ## dbarts >= 1.0-0 keeps the one-chain margin predict() used to drop
      dropSingleChainDim(mu, object$n.chains, 2L)
    }
    ## the arguments of predict with the response model's offset on the new rows,
    ## each at its treatment in 'z', or all at the one that 'z' is
    withNewOffset <- function(predictArgs, z) {
      predictArgs[["offset"]] <- offsetOnNewRows(
        object$offsets$rsp,
        forOffset(predictArgs[[2L]]),
        z,
        offset
      )
      predictArgs
    }
    ## the new rows 'x' in the columns of the stan4bart 'fit'. A row missing its
    ## group is at a new group of its own, where 'na.action' does not see it, whose
    ## effects stan4bart draws from the fitted distribution of the groups, as bartc
    ## draws those of a row it models that is missing its group and its response.
    atGroups <- function(x, fit) {
      x <- withGroupColumns(x, object[["groupColumns"]])
      if (naAction$seesGroups) {
        x
      } else {
        withNewGroups(x, formula(fit), fittedGroupLevels(fit))
      }
    }
    ## the new rows 'x', each at its treatment in 'z', in the response model's
    ## columns
    atTreatment <- function(x, z) {
      ## FALSE or TRUE where the treatment was fit as a logical
      x[[object$name.trt]] <- if (is.logical(object$trt)) as.logical(z) else z
      x <- withTreatedColumns(x, object[["treated"]], z)
      if (inherits(object$fit.rsp, "stan4bartFit")) {
        atGroups(x, object$fit.rsp)
      } else {
        x
      }
    }
    ## the response model's predictions with every row at each of the 'treatments',
    ## in one call so that a new group's effects are drawn once for a row under
    ## both; each keeps the names of the rows of newdata
    predictAtTreatments <- function(predictArgs, treatments) {
      x <- predictArgs[[2L]]
      at <- lapply(treatments, function(z) atTreatment(x, rep_len(z, nrow(x))))
      offsets <- lapply(treatments, function(z) {
        withNewOffset(predictArgs, z)[["offset"]]
      })
      predictArgs[["offset"]] <- if (is.list(offsets[[1L]])) {
        do.call(Map, c(list(c), offsets))
      } else {
        unlist(offsets)
      }
      predictArgs[[2L]] <- do.call(rbind, at)
      mu <- responseDraws(predictArgs)
      blocks <- lapply(seq_along(treatments) - 1L, function(i) {
        rows <- i * nrow(x) + seq_len(nrow(x))
        if (length(dim(mu)) > 2L) {
          mu[,, rows, drop = FALSE]
        } else {
          mu[, rows, drop = FALSE]
        }
      })
      names(blocks) <- treatments
      lapply(blocks, function(block) {
        dimnames(block) <- dimnames(blocks[[1L]])
        block
      })
    }

    if (type == "p.score" || p.scoreAsCovariate) {
      if (object$method.trt %in% c("given", "none")) {
        stop(
          "predict(type = 'p.score', ...) requires method.trt to specify a model"
        )
      }

      if (object$method.trt == "glm") {
        if (!is.null(groupNames$trt)) {
          # uses lmer where the groups have an intercept each, else lm
          groups <- groupsOf("trt")
          if ("trt" %not_in% object[["fixedGroups"]] && anyNA(groups)) {
            stop(
              "method.trt = \"glm\" cannot use a row with a missing group, and group.by is missing in ",
              sum(is.na(groups)),
              if (sum(is.na(groups)) == 1L) " row" else " rows",
              " of newdata; leave such rows out, or fit with method.trt = \"bart\"",
              call. = FALSE
            )
          }
          x.new.g <- withGroups(x.new, object$fit.trt, "trt")
          p.score <- predictGLMScores(
            object$fit.trt,
            x.new.g,
            offsetOnNewRows(object$offsets$trt, forOffset(x.new.g)),
            na.action = naAction$apply,
            ...
          )
        } else {
          p.score <- predictGLMScores(
            object$fit.trt,
            x.new,
            offsetOnNewRows(object$offsets$trt, x.new),
            na.action = naAction$apply,
            ...
          )
        }
      } else {
        if (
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

        x.new.trt <- withGroups(x.new, object$fit.trt, "trt")
        if (inherits(object$fit.trt, "stan4bartFit")) {
          # stan4bart returns n.obs x n.samples x n.chains
          x.new.trt <- atGroups(x.new.trt, object$fit.trt)
          p.score <- predictStan4bart(
            object$fit.trt,
            x.new.trt,
            offset = offsetOnNewRows(object$offsets$trt, forOffset(x.new.trt)),
            na.action = naAction$apply,
            combine_chains = FALSE,
            ...
          )
          p.score <- aperm(p.score, c(3L, 2L, 1L))
        } else {
          p.score <- predict(
            object$fit.trt,
            x.new.trt,
            offset = offsetOnNewRows(object$offsets$trt, forOffset(x.new.trt)),
            combineChains = FALSE,
            na.action = naAction$apply,
            ...
          )
          ## dbarts >= 1.0-0 keeps the one-chain margin predict() used to drop
          p.score <- dropSingleChainDim(p.score, object$n.chains, 2L)
        }
      }
    }

    n.chains <- object$n.chains
    if (type == "p.score") {
      return(naAction$cut(
        if (object$method.trt %in% "glm") {
          p.score
        } else if (combineChains) {
          combineChains(p.score, n.chains)
        } else if (n.chains == 1L) {
          addSingleChainDim(p.score, 2L)
        } else {
          p.score
        }
      ))
    }

    if (p.scoreAsCovariate) {
      if (!is.null(dim(p.score))) {
        p.score <- apply(p.score, length(dim(p.score)), mean)
      }
      x.new[[p.scoreName]] <- p.score
    } else if (!isScoreRead && !is.null(p.scoreName)) {
      x.new[[p.scoreName]] <- rep_len(0, nrow(x.new))
    }

    x.new.g <- withGroups(x.new, object$fit.rsp, "rsp")
    predictArgs <- list(
      object$fit.rsp,
      x.new.g,
      combineChains = FALSE,
      na.action = naAction$apply,
      ...
    )

    if (
      inherits(predictArgs[[1L]], "stan4bartFit") &&
        any(names(predictArgs) == "combineChains")
    ) {
      evalx(names(predictArgs), x[x == "combineChains"] <- "combine_chains")
    }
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

    if (type %in% c("mu", "y")) {
      if (
        is.null(x.new[[object$name.trt]]) || anyNA(x.new[[object$name.trt]])
      ) {
        lacking <- setdiff(
          object[["newRows"]]$treatment$columns,
          names(x.new)
        )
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
          }
        )
      }

      z <- as.numeric(x.new[[object$name.trt]])
      object$offsets$rsp <- asRowsHaveIt(object$offsets$rsp, x.new)
      object$treated <- asRowsHaveIt(object[["treated"]], x.new)
      predictArgs <- withNewOffset(predictArgs, z)
      predictArgs[[2L]] <- atTreatment(predictArgs[[2L]], z)
      mu <- responseDraws(predictArgs)

      if (type == "y") {
        y <- if (drawn) mu else sampleFromPPD(object, mu)
      }
    }

    if (type %not_in% c("mu", "y")) {
      ## stan4bart's draws for a new group are those of a call with both
      isOne <- type %not_in%
        c("icate", "ite") &&
        !inherits(object$fit.rsp, "stan4bartFit")
      treatments <- if (isOne) as.integer(sub(".*[.]", "", type)) else 0:1
      draws <- predictAtTreatments(predictArgs, treatments)
      mu.0 <- draws[["0"]]
      mu.1 <- draws[["1"]]
    }

    if (type %in% c("y.0", "ite")) {
      y.0 <- if (drawn) mu.0 else sampleFromPPD(object, mu.0)
    }
    if (type %in% c("y.1", "ite")) {
      y.1 <- if (drawn) mu.1 else sampleFromPPD(object, mu.1)
    }

    result <-
      switch(
        type,
        mu = mu,
        y = y,
        mu.0 = mu.0,
        mu.1 = mu.1,
        icate = mu.1 - mu.0,
        y.0 = y.0,
        y.1 = y.1,
        ite = y.1 - y.0
      )

    naAction$cut(
      if (combineChains) {
        combineChains(result, n.chains)
      } else if (n.chains == 1L) {
        addSingleChainDim(result, 2L)
      } else {
        result
      }
    )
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

    result <- extractBartcFit(object, type, sample, combineChains = TRUE)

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

        ifelse_3(
          !is.null(dim(result.i)),
          type != "p.score",
          apply(result.i, length(dim(result.i)), mean),
          mean(result.i),
          result.i
        )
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

    result <- extractBartcFit(object, type, sample, combineChains)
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

## Works in the stored layout, where a one-chain result has no chain margin;
## extract.bartcFit() adds the margin on the way out. Internal callers use this.
extractBartcFit <-
  function(object, type, sample = "inferential", combineChains = TRUE) {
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
        pateOf <- function(result) {
          result <- ifelse_3(
            is.null(dim(result)),
            length(dim(result)) == 2L,
            result["est"],
            result[, "est"],
            result[,, "est"]
          )
          if (combineChains && length(dim(result)) == 2L) {
            as.vector(t(result))
          } else {
            result
          }
        }
        result <- object$est
        return(
          if (is.null(object$group.by) || !group.effects) {
            pateOf(result)
          } else {
            lapply(result, pateOf)
          }
        )
      }
    }

    ## not 'weights', which with(object, ...) below would shadow
    # nolint next: object_usage_linter. used in with(object, ...) below
    pop <- populationWeights(object)

    oldSeed <- .GlobalEnv[[".Random.seed"]]
    .GlobalEnv$.Random.seed <- object$seed

    n.chains <- object$n.chains
    trtSign <- ifelse(object$trt == 1, 1, -1)

    ## a unit's noise is drawn as the response fit has it; inside an average a
    ## row of counts is the average of its units
    noise <- noiseScale(object, average = type %in% c("pate", "sate"))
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
        y.cf <- sampleFromPPD(object, mu.hat.cf, noise)
      }
    }

    if (
      type == "pate" ||
        (type %in% c("sate", "y.0", "y.1", "ite") && anyNA(y.obs))
    ) {
      y.obs.ppd <- if (byDbarts) {
        drawn$y.obs
      } else {
        sampleFromPPD(object, mu.hat.obs, noise)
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

    restoreSeed(oldSeed)

    # nolint next: object_usage_linter. called inside with(object, ...) below
    obsCfToTrtCtl <- function(obs, cf, trt) {
      if (is.null(dim(obs))) {
        if (length(dim(cf)) > 2L) {
          aperm(obs * trt + aperm(cf, c(3L, 1L, 2L)) * (1 - trt), c(2L, 3L, 1L))
        } else {
          t(obs * trt + t(cf) * (1 - trt))
        }
      } else if (length(dim(obs)) > 2L) {
        aperm(
          aperm(obs, c(3L, 1L, 2L)) *
            trt +
            aperm(cf, c(3L, 1L, 2L)) * (1 - trt),
          c(2L, 3L, 1L)
        )
      } else {
        t(t(obs) * trt + t(cf) * (1 - trt))
      }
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
          commonSup.sub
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
## shape, neither read on a scale. A hurdle or Student t outcome is drawn by
## dbarts (dbartsOutcomeDraws).
sampleFromPPD <- function(object, ev, scale = NULL) {
  stopIfNoOutcomeDraws(object)
  kind <- responseKind(object)
  if (outcomesDrawnByDbarts(object)) {
    stop("this fit's outcomes are drawn by dbarts, not from expected values")
  }
  if (kind != "continuous") {
    ## a new row that an 'na.action' left out has no value to draw at
    values <- rep_len(NA_integer_, length(ev))
    at <- which(!is.na(ev))
    values[at] <- if (kind == "binary") {
      rbinom(length(at), 1L, ev[at])
    } else {
      rnbinom(
        length(at),
        size = rep_len(shapeAlong(object, ev), length(ev))[at],
        mu = ev[at]
      )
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
  ...
) {
  issueWarningForUnknownArguments()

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

  # nolint next: object_usage_linter. read by name inside with(object, ...) below
  treatmentRows <- object$trt > 0
  ## the estimators below run over every row, as in the response fits, the
  ## response of a row out of the fit missing
  # nolint next: object_usage_linter. read by name inside with(object, ...) below
  y.rsp <- observedResponse(object)
  ## not 'weights', which with(object, ...) below would shadow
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

  group.effects <- if (!is.null(object[["group.effects"]])) {
    object[["group.effects"]]
  } else {
    FALSE
  }
  # nolint next: object_usage_linter. read by name inside with(object, ...) below
  group.by <- if (!is.null(object[["group.by"]])) object[["group.by"]] else NULL

  if (object$method.rsp %in% c("bart", "bcf")) {
    # nolint next: object_usage_linter. read by name inside with(object, ...) below
    samples.indiv.diff <- extractBartcFit(
      object,
      "icate",
      sample = "all",
      combineChains = FALSE
    )

    object$est <- with(
      object,
      getEstimateSamples(
        samples.indiv.diff,
        treatmentRows,
        pop,
        estimand,
        group.by,
        group.effects,
        commonSup.sub
      )
    )
  } else if (object$method.rsp == "p.weight") {
    mu.hat.0 <- extractBartcFit(
      object,
      "mu.0",
      sample = "all",
      combineChains = FALSE
    )
    mu.hat.1 <- extractBartcFit(
      object,
      "mu.1",
      sample = "all",
      combineChains = FALSE
    )
    if (length(dim(mu.hat.0)) > 2L) {
      mu.hat.0 <- aperm(mu.hat.0, c(3L, 1L, 2L))
      mu.hat.1 <- aperm(mu.hat.1, c(3L, 1L, 2L))
    } else {
      mu.hat.0 <- t(mu.hat.0)
      mu.hat.1 <- t(mu.hat.1)
    }

    ## NB: the local variable cannot be named 'p.score' -- object$p.score also
    ## exists (the flat, posterior-averaged score), and with(object, ...) below
    ## would have this local shadowed by that field, silently reusing the
    ## averaged score for every posterior draw instead of the per-draw samples
    samples.p.score <- object[["samples.p.score"]]
    p.score.samples <- if (!is.null(samples.p.score)) {
      samples.p.score
    } else {
      object$p.score
    }
    if (
      !is.null(dim(p.score.samples)) &&
        length(dim(p.score.samples)) < length(dim(mu.hat.0))
    ) {
      # chains were collapsed. The chain count is the fit's own record, as in
      # bartc(); mu.hat.0's second extent agrees with it only while the
      # response fit kept its chains apart, which a combineChains = TRUE fit
      # does not
      n.chains <- if (!is.null(object$n.chains)) {
        object$n.chains
      } else {
        dim(mu.hat.0)[2L]
      }
      n.samples <- dim(mu.hat.0)[3L]
      n.obs <- dim(mu.hat.0)[1L]
      p.score.samples <- aperm(
        array(p.score.samples, c(n.chains, n.obs, n.samples)),
        c(3L, 1L, 2L)
      )
    } else {
      if (!is.null(dim(p.score.samples))) {
        p.score.samples <- if (length(dim(p.score.samples)) > 2L) {
          aperm(p.score.samples, c(3L, 1L, 2L))
        } else {
          t(p.score.samples)
        }
      }
    }

    if (is.null(object$group.by) || !group.effects) {
      if (any(object$commonSup.sub != TRUE)) {
        addDimsToSubset(mu.hat.0 <- mu.hat.0[commonSup.sub, drop = FALSE])
        addDimsToSubset(mu.hat.1 <- mu.hat.1[commonSup.sub, drop = FALSE])

        p.score.samples <- addDimsToSubset(p.score.samples[
          commonSup.sub,
          drop = FALSE
        ])

        if (!is.null(pop)) pop <- pop[commonSup.sub]
      }
      stopIfNoWeight(pop, object$trt[object$commonSup.sub], object$estimand)

      object$est <- with(
        object,
        getPWeightEstimates(
          y.rsp[commonSup.sub],
          trt[commonSup.sub],
          pop,
          estimand,
          mu.hat.0,
          mu.hat.1,
          p.score.samples,
          fitPars$yBounds,
          fitPars$p.scoreBounds
        )
      )
    } else {
      object$est <- lapply(levels(object$group.by), function(level) {
        levelRows <- object$group.by %in% level & object$commonSup.sub

        addDimsToSubset(mu.hat.0 <- mu.hat.0[levelRows, drop = FALSE])
        addDimsToSubset(mu.hat.1 <- mu.hat.1[levelRows, drop = FALSE])
        addDimsToSubset(
          p.score.samples <- p.score.samples[levelRows, drop = FALSE]
        )

        if (!is.null(pop)) {
          pop <- pop[levelRows]
        }
        if (groupHasNoWeight(pop, object$trt[levelRows], object$estimand)) {
          return(NULL)
        }

        with(
          object,
          getPWeightEstimates(
            y.rsp[levelRows],
            trt[levelRows],
            pop,
            estimand,
            mu.hat.0,
            mu.hat.1,
            p.score.samples,
            fitPars$yBounds,
            fitPars$p.scoreBounds
          )
        )
      })
      object$est <- fillEmptyGroups(object$est)
      names(object$est) <- levels(object$group.by)
    }
  } else if (object$method.rsp == "tmle") {
    mu.hat.0 <- extractBartcFit(
      object,
      "mu.0",
      sample = "all",
      combineChains = FALSE
    )
    mu.hat.1 <- extractBartcFit(
      object,
      "mu.1",
      sample = "all",
      combineChains = FALSE
    )
    if (length(dim(mu.hat.0)) > 2L) {
      mu.hat.0 <- aperm(mu.hat.0, c(3L, 1L, 2L))
      mu.hat.1 <- aperm(mu.hat.1, c(3L, 1L, 2L))
    } else {
      mu.hat.0 <- t(mu.hat.0)
      mu.hat.1 <- t(mu.hat.1)
    }

    ## see the p.weight branch above: keep this off the name 'p.score' so it
    ## isn't shadowed by object$p.score inside with(object, ...) below
    samples.p.score <- object[["samples.p.score"]]
    p.score.samples <- if (!is.null(samples.p.score)) {
      samples.p.score
    } else {
      object$p.score
    }
    if (
      !is.null(dim(p.score.samples)) &&
        length(dim(p.score.samples)) < length(dim(mu.hat.0))
    ) {
      # chains were collapsed. The chain count is the fit's own record, as in
      # bartc(); mu.hat.0's second extent agrees with it only while the
      # response fit kept its chains apart, which a combineChains = TRUE fit
      # does not
      n.chains <- if (!is.null(object$n.chains)) {
        object$n.chains
      } else {
        dim(mu.hat.0)[2L]
      }
      n.samples <- dim(mu.hat.0)[3L]
      n.obs <- dim(mu.hat.0)[1L]
      p.score.samples <- aperm(
        array(p.score.samples, c(n.chains, n.obs, n.samples)),
        c(3L, 1L, 2L)
      )
    } else {
      if (!is.null(dim(p.score.samples))) {
        p.score.samples <- if (length(dim(p.score.samples)) > 2L) {
          aperm(p.score.samples, c(3L, 1L, 2L))
        } else {
          t(p.score.samples)
        }
      }
    }

    if (is.null(object$group.by) || !group.effects) {
      if (any(object$commonSup.sub != TRUE)) {
        addDimsToSubset(mu.hat.0 <- mu.hat.0[commonSup.sub, drop = FALSE])
        addDimsToSubset(mu.hat.1 <- mu.hat.1[commonSup.sub, drop = FALSE])

        addDimsToSubset(
          p.score.samples <- p.score.samples[commonSup.sub, drop = FALSE]
        )

        if (!is.null(pop)) pop <- pop[commonSup.sub]
      }
      stopIfNoWeight(pop, object$trt[object$commonSup.sub], object$estimand)

      ## fitPars doesn't carry the n.threads originally used to fit; re-derive
      ## single-threaded rather than spawn a fresh parallel cluster as a side
      ## effect of what should be a lightweight commonSup.rule recompute
      object$est <- with(
        object,
        getTMLEEstimates(
          y.rsp[commonSup.sub],
          trt[commonSup.sub],
          pop,
          estimand,
          mu.hat.0,
          mu.hat.1,
          p.score.samples,
          fitPars$yBounds,
          fitPars$p.scoreBounds,
          fitPars$depsilon,
          fitPars$maxIter,
          n.threads = 1L
        )
      )
    } else {
      object$est <- lapply(levels(object$group.by), function(level) {
        levelRows <- object$group.by %in% level & object$commonSup.sub

        addDimsToSubset(mu.hat.0 <- mu.hat.0[levelRows, drop = FALSE])
        addDimsToSubset(mu.hat.1 <- mu.hat.1[levelRows, drop = FALSE])
        addDimsToSubset(
          p.score.samples <- p.score.samples[levelRows, drop = FALSE]
        )

        if (!is.null(pop)) {
          pop <- pop[levelRows]
        }
        if (groupHasNoWeight(pop, object$trt[levelRows], object$estimand)) {
          return(NULL)
        }

        with(
          object,
          getTMLEEstimates(
            y.rsp[levelRows],
            trt[levelRows],
            pop,
            estimand,
            mu.hat.0,
            mu.hat.1,
            p.score.samples,
            fitPars$yBounds,
            fitPars$p.scoreBounds,
            fitPars$depsilon,
            fitPars$maxIter,
            n.threads = 1L
          )
        )
      })
      object$est <- fillEmptyGroups(object$est)
      names(object$est) <- levels(object$group.by)
    }
  }

  invisible(object)
}

refit <- function(object, newresp, ...) UseMethod("refit")

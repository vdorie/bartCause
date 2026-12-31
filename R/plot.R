plot_sigma <- function(
  x,
  main = "Traceplot sigma",
  xlab = "iteration",
  ylab = "sigma",
  lty = 1:x$n.chains,
  ...
) {
  if (!inherits(x, "bartcFit")) {
    stop("plot.sigma requires an object of class 'bartcFit'")
  }

  if (!responseHasSigma(x)) {
    stop("residual standard deviation plot requires a continuous response")
  }

  if (!is.null(heldSigma(x))) {
    stop(
      "residual standard deviation plot requires a drawn sigma; the response model holds it fixed"
    )
  }

  if (inherits(x$fit.rsp, "stan4bartFit")) {
    sample.sigma <- t(extract(
      x$fit.rsp,
      "sigma",
      combine_chains = FALSE,
      include_warmup = FALSE
    ))
    ## stan4bart keeps warmup draws only when asked to (save_warmup = TRUE);
    ## without them the trace starts at the first kept draw
    warmup.sigma <- tryCatch(
      t(extract(
        x$fit.rsp,
        "sigma",
        combine_chains = FALSE,
        include_warmup = "only"
      )),
      error = function(e) matrix(numeric(0L), nrow(sample.sigma), 0L)
    )
  } else {
    warmup.sigma <- x$fit.rsp$first.sigma
    sample.sigma <- x$fit.rsp$sigma
    ## dbarts stores sigma/first.sigma as flat, chain-major vectors when
    ## n.chains > 1 (chain 1's whole run, then chain 2's, ...); reshape into
    ## a [n.chains, n.samples] matrix by filling column-major with n.samples
    ## rows (each column is one chain's contiguous block) and transposing,
    ## so the multi-chain branch below overlays one trace per chain instead
    ## of concatenating all chains into a single, burn-in-line-misplaced
    ## trace
    if (is.null(dim(sample.sigma)) && x$n.chains > 1L) {
      warmup.sigma <- t(matrix(warmup.sigma, ncol = x$n.chains))
      sample.sigma <- t(matrix(sample.sigma, ncol = x$n.chains))
    }
  }

  if (is.null(dim(sample.sigma))) {
    sigma <- c(warmup.sigma, sample.sigma)
    numBurnIn <- length(warmup.sigma)
    numSamples <- length(sample.sigma)
  } else {
    sigma <- cbind(warmup.sigma, sample.sigma)
    numBurnIn <- ncol(warmup.sigma)
    numSamples <- ncol(sample.sigma)
  }

  plot(
    NULL,
    xlim = c(1L, numSamples),
    ylim = range(sigma),
    main = main,
    xlab = xlab,
    ylab = ylab,
    ...
  )
  if (numBurnIn > 0L) {
    abline(v = numBurnIn, col = "red", lwd = 0.5)
  }

  numTotalSamples <- numBurnIn + numSamples

  if (NCOL(sigma) > 1L) {
    for (i in seq_len(x$n.chains)) {
      lines(seq_len(numTotalSamples), sigma[i, ], lty = lty[i], ...)
    }
  } else {
    lines(seq_len(numTotalSamples), sigma, lty = lty[1L], ...)
  }

  invisible(NULL)
}

plot_est <- function(
  x,
  main = paste("Traceplot", x$estimand),
  xlab = "iteration",
  ylab = x$estimand,
  lty = 1:x$n.chains,
  col = NULL,
  ...
) {
  if (!inherits(x, "bartcFit")) {
    stop("plot.set requires an object of class 'bartcFit'")
  }

  samples <- if (x$method.rsp %in% c("tmle", "p.weight")) {
    drawsOfEstimate(x$est, combineChains = FALSE)
  } else {
    extract(x, type = "cate", combineChains = FALSE)
  }
  if (!is.list(samples)) {
    samples <- list(samples)
  }

  if (is.null(col)) {
    col <- if (is.null(x$group.by)) 1 else seq_len(nlevels(x$group.by))
  }
  col <- rep_len(col, length(samples))

  numSamples <- if (!is.null(dim(samples[[1L]]))) {
    dim(samples[[1L]])[2L]
  } else {
    length(samples[[1L]])
  }

  plot(
    NULL,
    xlim = c(1L, numSamples),
    ylim = range(sapply(samples, range)),
    main = main,
    xlab = xlab,
    ylab = ylab,
    ...
  )

  for (j in seq_along(samples)) {
    for (i in seq_len(x$n.chains)) {
      if (!is.null(dim(samples[[j]]))) {
        lines(
          seq_len(numSamples),
          samples[[j]][i, ],
          lty = lty[i],
          col = col[j],
          ...
        )
      } else {
        lines(
          seq_len(numSamples),
          samples[[j]],
          lty = lty[1L],
          col = col[j],
          ...
        )
      }
    }
  }

  invisible(NULL)
}

plot_indiv <- function(
  x,
  main = "Histogram Individual Quantities",
  type = c(
    "icate",
    "mu.obs",
    "mu.cf",
    "mu.0",
    "mu.1",
    "y.cf",
    "y.0",
    "y.1",
    "ite"
  ),
  xlab = "treatment effect",
  breaks = 20,
  ...
) {
  if (!inherits(x, "bartcFit")) {
    stop("plot.indiv requires an object of class 'bartcFit'")
  }

  if (!is.character(type) || type[1L] %not_in% eval(formals(plot_indiv)$type)) {
    stop(
      "type must be in '",
      paste0(eval(formals(plot_indiv)$type), collapse = "', '"),
      "'"
    )
  }
  type <- type[1L]

  icates <- fittedOnRowsFit(x, type)

  hist(icates, main = main, xlab = xlab, breaks = breaks, ...)
}

plot_support <- function(
  x,
  main = "Common Support Scatterplot",
  xvar = "tree.1",
  yvar = "tree.2",
  sample = c("inferential", "all"),
  xlab = NULL,
  ylab = NULL,
  pch.trt = 21,
  bg.trt = "black",
  pch.ctl = pch.trt,
  bg.ctl = NA,
  pch.sup = pch.trt,
  bg.sup = NA,
  col.sup = "red",
  cex.sup = 1.5,
  legend.x = "topleft",
  legend.y = NULL,
  ...
) {
  if (!inherits(x, "bartcFit")) {
    stop("plot.support requires an object of class 'bartcFit'")
  }
  if (x$commonSup.rule == "none") {
    stop("common support plot requires support rule other than 'none'")
  }

  if (
    !is.character(sample) ||
      sample[1L] %not_in% eval(formals(plot_support)$sample)
  ) {
    stop(
      "sample must be in '",
      paste0(eval(formals(plot_support)$sample), collapse = "', '"),
      "'"
    )
  }
  sample <- sample[1L]

  labelMap <- list(
    p.score = "propensity score",
    mu.obs = expression(hat(mu)(z)),
    mu.cf = expression(hat(mu)(1 - z)),
    mu.1 = expression(hat(mu)(1)),
    mu.0 = expression(hat(mu)(0)),
    y.cf = expression(hat(y)(1 - z)),
    y.1 = expression(yz + hat(y)(1) * (1 - z)),
    y.0 = expression(y(1 - z) + hat(y)(0) * z),
    ite = expression(hat(y)(1) - hat(y)(0)),
    icate = expression(hat(mu)(1) - hat(mu)(0)),
    p.weights = "p.weights"
  )

  matchedCall <- match.call()

  ## dbarts 1.0-0 stores @x as a dbartsMixedMatrix; coerce to a base matrix so the
  ## downstream crossprod / %*% / data.frame / apply operations work. A
  ## semiparametric fit keeps no dbartsData, so its design is assembled from the
  ## bart() part and whatever parametric columns sit beside it
  if (inherits(x$fit.rsp, "stan4bartFit")) {
    ## rows with a missing response or group are not in the training data; the
    ## first n test rows are every row with the treatment flipped, flipped back
    ## here
    n.all <- length(x$missingRows)
    rows <- seq_len(n.all)
    flipBack <- function(m) {
      if (x$name.trt %in% colnames(m)) {
        m[, x$name.trt] <- 1 - m[, x$name.trt]
      }
      m
    }
    leftOut <- nrow(x$fit.rsp$bartData@x) < n.all
    x.matrix <- if (leftOut) {
      flipBack(as.matrix(x$fit.rsp$bartData@x.test)[rows, , drop = FALSE])
    } else {
      as.matrix(x$fit.rsp$bartData@x)
    }
    parametricCols <- if (leftOut) {
      flipBack(as.matrix(x$fit.rsp$test$X)[rows, , drop = FALSE])
    } else {
      x$fit.rsp$X
    }
    if (!is.null(parametricCols) && ncol(parametricCols) > 0L) {
      x.matrix <- cbind(
        x.matrix,
        parametricCols[,
          colnames(parametricCols) %not_in% colnames(x.matrix),
          drop = FALSE
        ]
      )
    }
    y.rsp <- observedResponse(x)
  } else {
    x.matrix <- as.matrix(x$data.rsp@x)
    y.rsp <- x$data.rsp@y
    ## rows with a missing response are not in the training data; the first n
    ## rows of x.test are the whole design with the treatment flipped back
    if (length(x$missingRows) > nrow(x.matrix)) {
      n.all <- length(x$missingRows)
      x.matrix <- as.matrix(x$data.rsp@x.test)[seq_len(n.all), , drop = FALSE]
      x.matrix[, x$name.trt] <- 1 - x.matrix[, x$name.trt]
      y.all <- rep_len(NA_real_, n.all)
      y.all[!x$missingRows] <- y.rsp
      y.rsp <- y.all
    }
  }

  subset <- rep_len(TRUE, nrow(x.matrix))
  if (sample == "inferential") {
    if (x$estimand == "att") {
      subset <- x$trt > 0
    } else if (x$estimand == "atc") {
      subset <- x$trt <= 0
    }
  }

  x.matrix <- x.matrix[subset, , drop = FALSE]

  getColumn <- function(var, lab) {
    callingEnv <- parent.frame(1L)

    val <- NULL
    if (is.numeric(var) && length(var) > 1L) {
      ## one value for each row, or for each of 'sample', with or without
      ## places for the rows that na.exclude left out
      ofAll <- padFitRows(seq_along(x$trt), x, "all")
      ofSample <- padFitRows(seq_len(sum(subset)), x, sample)
      val <- if (length(var) == length(ofAll)) {
        var[!is.na(ofAll)][subset]
      } else if (length(var) == length(x$trt)) {
        var[subset]
      } else if (length(var) == length(ofSample)) {
        var[!is.na(ofSample)]
      } else {
        var
      }
      if (is.null(lab)) lab <- "given vector"
    } else if (is.character(var) && startsWith(var, "pca.")) {
      if (is.null(callingEnv$x.rot)) {
        ## a row missing a predictor has no score on the components, which
        ## are those of the complete rows, and is left out of the plot
        complete <- stats::complete.cases(x.matrix)
        decomp <- eigen(crossprod(x.matrix[complete, , drop = FALSE]))
        callingEnv$x.rot <- matrix(
          NA_real_,
          nrow(x.matrix),
          ncol(decomp$vectors)
        )
        callingEnv$x.rot[complete, ] <- x.matrix[complete, , drop = FALSE] %*%
          decomp$vectors
      }

      col <- suppressWarnings(as.integer(substr(var, 5L, nchar(var))))
      if (is.na(col)) {
        stop("unable to parse pca column '", var, "'")
      }
      if (col > ncol(callingEnv$x.rot)) {
        stop("column '", var, "' greater than number of columns")
      }

      val <- callingEnv$x.rot[, col]
      if (is.null(lab)) lab <- paste0("principal component ", col)
    } else if (is.character(var) && startsWith(var, "tree.")) {
      if (is.null(callingEnv$treeVars)) {
        if (!requireNamespace("rpart", quietly = TRUE)) {
          stop(
            "tree plots require the package 'rpart'; please install it to use this feature",
            call. = FALSE
          )
        }
        df <- data.frame(
          .y.hat = fittedOnRowsFit(x, "icate", sample),
          x.matrix
        )
        tree <- rpart::rpart(.y.hat ~ ., df, ...)
        contCols <- apply(x.matrix, 2L, function(col) length(unique(col)) > 2L)
        callingEnv$treeVars <- tree$variable.importance[
          names(tree$variable.importance) %in% names(which(contCols))
        ]
      }

      col <- suppressWarnings(as.integer(substr(var, 6L, nchar(var))))
      if (is.na(col)) {
        stop("unable to parse tree column '", var, "'")
      }
      if (col > length(callingEnv$treeVars)) {
        stop("column '", var, "' greater than the number of continuous columns")
      }

      val <- x.matrix[, names(callingEnv$treeVars)[col]]
      if (is.null(lab)) {
        lab <- paste0(names(callingEnv$treeVars)[col], " (by tree)")
      }
    } else if (var == "css") {
      val <- with(
        x,
        getCommonSupportStatistic(sd.obs, sd.cf, commonSup.rule, commonSup.cut)
      )[subset]
      if (is.null(lab)) lab <- paste0(x$commonSup.rule, " common support stat")
    } else if (
      var %not_in%
        c("pate", "sate", "cate") &&
        var %in% eval(formals(fitted.bartcFit)$type)
    ) {
      val <- fittedOnRowsFit(x, var, sample)
      if (is.null(lab)) lab <- labelMap[[var]]
    } else if (var %in% c("y", "y.obs")) {
      val <- y.rsp[subset]
      if (is.null(lab)) lab <- expression(y(z))
    } else if (is.numeric(var)) {
      var <- as.integer(round(var, 0))
      val <- x.matrix[, var]
      if (is.null(lab)) lab <- colnames(x.matrix)[var]
    } else if (is.character(var)) {
      if (var %not_in% colnames(x.matrix)) {
        stop("unrecognized variable '", var, "'")
      }
      val <- x.matrix[, var]
      if (is.null(lab)) lab <- var
    } else {
      stop("unrecognized variable '", var, "'")
    }

    list(val, lab)
  }

  trt <- x$trt[subset]

  column <- getColumn(xvar, xlab)
  x.val <- column[[1L]]
  xlab <- column[[2L]]
  column <- getColumn(yvar, ylab)
  y.val <- column[[1L]]
  ylab <- column[[2L]]
  plot(
    x.val,
    y.val,
    main = main,
    pch = ifelse(trt > 0, pch.trt, pch.ctl),
    bg = ifelse(trt > 0, bg.trt, bg.ctl),
    xlab = xlab,
    ylab = ylab,
    ...
  )
  if (any(x$commonSup.sub == FALSE)) {
    commonSup.sub <- x$commonSup.sub[subset]
    points(
      x.val[!commonSup.sub],
      y.val[!commonSup.sub],
      pch = pch.sup,
      col = col.sup,
      bg = bg.sup,
      cex = cex.sup,
      ...
    )
  }

  if (identical(xvar, "css")) {
    cut <- with(
      x,
      getCommonSupportCutoff(
        sd.obs,
        sd.cf,
        commonSup.rule,
        commonSup.cut,
        trt,
        missingRows
      )
    )
    if (is.null(matchedCall$lwd)) {
      lwd <- 0.75
    }
    abline(v = cut, col = col.sup, lwd = lwd, ...)
    if (length(cut) > 1L) {
      mtext(
        names(cut)[1L],
        1,
        1.2 * par("mgp")[2L],
        at = cut[1L],
        cex = par("cex"),
        col = col.sup,
        las = 2,
        ...
      )
      mtext(
        names(cut)[2L],
        1,
        1.2 * par("mgp")[2L],
        at = cut[2L],
        cex = par("cex"),
        col = col.sup,
        las = 2,
        ...
      )
    } else {
      mtext(
        "cut",
        1,
        1.2 * par("mgp")[2L],
        at = cut[1L],
        cex = par("cex"),
        col = col.sup,
        las = 2,
        ...
      )
    }
  }
  if (identical(yvar, "css")) {
    cut <- with(
      x,
      getCommonSupportCutoff(
        sd.obs,
        sd.cf,
        commonSup.rule,
        commonSup.cut,
        trt,
        missingRows
      )
    )
    if (is.null(matchedCall$lwd)) {
      lwd <- 0.75
    }
    abline(h = cut, col = col.sup, lwd = lwd, ...)
    if (length(cut) > 1L) {
      mtext(
        names(cut)[1L],
        2,
        1.2 * par("mgp")[2L],
        at = cut[1L],
        cex = par("cex"),
        col = col.sup,
        las = 2,
        ...
      )
      mtext(
        names(cut)[2L],
        2,
        1.2 * par("mgp")[2L],
        at = cut[2L],
        cex = par("cex"),
        col = col.sup,
        las = 2,
        ...
      )
    } else {
      mtext(
        "cut",
        2,
        1.2 * par("mgp")[2L],
        at = cut[1L],
        cex = par("cex"),
        col = col.sup,
        las = 2,
        ...
      )
    }
  }

  if (!is.null(legend.x) && !is.na(legend.x)) {
    if (is.null(matchedCall$col)) {
      col <- "black"
    }
    legend(
      legend.x,
      legend.y,
      legend = c("trt", "ctl", "drop"),
      pch = c(pch.trt, pch.ctl, pch.sup),
      col = c(col, col, col.sup),
      pt.bg = c(bg.trt, bg.ctl, bg.sup),
      ...
    )
  }

  invisible(NULL)
}

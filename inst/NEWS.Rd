\name{NEWS}
\title{bartCause News}
\encoding{UTF-8}
\section{CHANGES IN VERSION 1.1-0}{
  \subsection{NEW FEATURES}{
    \itemize{
      \item New \code{bcf} function fits a Bayesian causal forest, with
            separate prognostic and treatment ensembles. It reports both
            counterfactual surfaces and each forest's fitted values without a
            test matrix, counts a term such as \code{I(z * x)} in the effect,
            and returns an object of class \code{bartBCF} with
            \code{print}, \code{fitted}, \code{extract}, \code{residuals} and
            \code{predict} methods. \code{predict} gives the draws for new rows,
            from a fit made with \code{keepTrees = TRUE}.
      \item \code{bartc} accepts \code{method.rsp = "bcf"}, fitting the response
            surface with a Bayesian causal forest and estimating treatment
            effects as for \code{"bart"}. \code{predict} gives its draws for
            new rows too. \code{crossvalidate} is not available with it.
      \item \code{group.by} can be supplied together with \code{parametric};
            the varying intercept is added to the parametric equation.
      \item \code{bartc} gains \code{offset.rsp} and \code{offset.trt}, the
            offsets of the response and the treatment model, with every method
            that fits them. Each is evaluated in \code{data}, like
            \code{weights}. An \code{offset.rsp} written with the treatment, as
            in \code{2 * z}, is evaluated again at the other treatment; numbers
            computed beforehand are used as given under both. The same goes
            for the \code{offset} of \code{bcf}. \code{predict} gains
            \code{offset}, the new rows' offset for the response model, which
            it asks for when the fit's was computed beforehand or depends on
            the other rows, as \code{x - mean(x)} does.
            For \code{family = "hurdle.lognormal"},
            \code{args.rsp = list(offset = list(zero = , positive = ))} gives
            each part its own, as \code{predict}'s \code{offset} can.
      \item \code{bartc} gains \code{weights.rsp}, the response model's own
            weights, read by \pkg{dbarts} as \code{weights.type} says
            (precisions or counts of identical rows).
      \item With \code{weights}, \code{summary} prints the effective sample
            size of the weights (Kish) over the rows averaged and, under a
            common support rule, the share of the weight the rule cut. A
            grouped summary gives each group its own effective sample size, as
            an \code{n.eff} column beside \code{n}, and its own share of the
            weight cut, in the table of rows cut.
      \item \code{bartc} fits a count response with \code{family = "nbinom"},
            drawing counts for its posterior predictive estimates. A response
            of two categories under \code{family = "ordinal"} is fit as binary,
            by the probit model, which is the same model at two categories. A
            response of three or more categories, and \code{family =
            "multinomial"}, stop before any model is fit: such a response has
            no single treatment effect, and the message shows a binary
            comparison to give instead. A matrix response stops before any
            model is fit as well. A response of zeros and positive values
            is fit with \code{family = "hurdle.lognormal"}, and its outcomes
            are drawn by \pkg{dbarts}. Under \code{family = "student"}, the
            outcomes are drawn by \pkg{dbarts} with Student t noise, and the
            \code{sd} of \code{"sate"}, and of \code{"pate"} by
            \code{pate.style = "ppd"}, reads its variance, which is infinite at
            2 degrees of freedom or fewer. Inside either average, a row
            of count \eqn{w} in \code{weights.rsp}, under \code{weights.type =
            "frequency"}, is drawn as the average of \eqn{w} people's Student
            t noise, at each posterior draw's \eqn{\sigma} and degrees of
            freedom. A count that is not a whole number, such as 2.5 or 0.25,
            is drawn the same way with a fraction of a person, so that rows
            whose counts add to \eqn{w} are drawn as one row of count
            \eqn{w}. The distribution of each fraction is computed once and
            kept for as long as the fit is, about 10 KB each. A count, hurdle or Student t response is fit
            with \code{method.rsp = "bart"}, \code{"tmle"} or
            \code{"p.weight"}, without a \code{parametric} part, a varying
            intercept or \code{crossvalidate} of the response model.
            \code{method.rsp = "bcf"} and \code{crossvalidate} fit a
            continuous or binary response only. A \code{parametric} part or a
            varying intercept passes the family to stan4bart (see the item
            below).
      \item \code{bartc} gains \code{treatment.split.prob}, how often the trees
            of the response model split on the treatment.
    }
  }
  \subsection{USER-VISIBLE CHANGES}{
    \itemize{
      \item With missing responses, \code{method.rsp = "tmle"} estimates the
            effect for everyone, as \code{"bart"} and \code{"p.weight"} do. It
            was for the rows with a response only, so estimates from such calls
            change, and most where the effect is not the same for those who
            did not respond. \code{bartc} fits one more model, of who has a
            response, and gives its probabilities to the \pkg{tmle} package,
            which such calls now need.
      \item \code{bartc} stops where it is given \code{offset}, or another
            name that begins with it, and names the two arguments that take
            its place: \code{offset.rsp}, the outcome's, and
            \code{offset.trt}, the treatment model's. An \code{offset} that
            is \code{NULL} is no offset for either. In 1.0-10 \code{offset}
            went to the propensity model, whose scores it changed, and a BART
            response model left it out with a warning.
      \item An \code{offset()} term in \code{confounders} or
            \code{parametric} stops, naming the same two arguments. In 1.0-10
            BART models left the term out without a message, and a
            \code{"glm"} propensity model read it.
      \item \code{bartc} refuses a response of two character values on every
            route, with a message that names the response and writes both
            \code{factor()} calls and 0/1 from its values. The success had
            been taken from the sort order, which depends on the locale, with
            no message; 1.0-10 stopped on such a response. A factor (its
            second level the success, as \code{glm}), a logical and 0/1 fit
            as before.
      \item A call with a \code{parametric} part, or a \code{group.by} with
            \code{use.ranef = TRUE}, passes its \code{family} to
            \pkg{stan4bart}, which fits \code{"gaussian"} and a binomial with the
            probit or logit link, and stops on a family it cannot fit, such as
            \code{"nbinom"}. Version 1.0-10 dropped the family without a
            word and fit probit to a 0/1 response, so \code{family =
            "logistic"} fit probit. \code{args.trt}'s family reaches the
            propensity model the same way, and a response of two categories
            under \code{family = "ordinal"} is fit there as
            \code{binomial("probit")}. This needs \pkg{stan4bart} 0.0-14 or later.
      \item \code{family} in a \code{bartc} call sets the response model only.
            It went to the propensity model as well, which fit a gaussian
            forest to the 0/1 treatment under \code{family = "gaussian"}, a
            logistic one under \code{"logistic"}, and, with
            \code{method.trt = "glm"}, a linear probability model or the stop
            \dQuote{object 'logistic' of mode 'function' was not found}. The
            propensity model is a probit BART, or a binomial \code{glm}, unless
            \code{args.trt = list(family = ...)} says otherwise. An
            \code{args.trt} entry where \code{method.trt} is \code{"none"} or
            propensity scores are given reaches no fit and is now named in the
            \dQuote{arguments not used} warning, as is an argument
            \code{method.rsp = "bcf"} does not take, in bcf's own wording.
      \item With \code{method.trt = "glm"}, \code{args.trt = list(family = ...)}
            reads \code{"logistic"} as \code{binomial()} and \code{"probit"} as
            \code{binomial("probit")}, the models a BART propensity model fits
            for them, where it stopped with \dQuote{object 'logistic' of mode
            'function' was not found}. A \pkg{dbarts} family object is read
            by its name in the same way. Other families are refused while the
            treatment is binary.
      \item \code{bartc} refuses a propensity model whose family is not
            binary while the treatment is binary: with \code{method.trt =
            "glm"}, a family other than \code{binomial} or
            \code{quasibinomial}, and with \code{"bart"}, one other than
            \code{"probit"}, \code{"logistic"} or \code{binomial}, as an error that names the
            binary families, before the response model is fit.
            \code{args.trt = list(family = gaussian)} had fit a linear
            probability model, whose scores can lie outside 0 to 1.
            \code{args.trt = list(family = "ordinal")} fits the probit model
            for a binary treatment on every route.
      \item Given propensity scores (\code{method.trt} a vector or matrix)
            outside 0 to 1 are refused, with an error that names the range
            found. Scores of exactly 0 and 1 are taken.
      \item Given propensity scores with a missing value are refused with
            \code{method.rsp = "p.weight"} and \code{"tmle"}, before any fit,
            naming how many rows lack a score and pointing to \code{subset} or
            \code{method.rsp = "bart"}, which models a missing score as it does
            a missing confounder. Version 1.0-10 gave \code{"p.weight"} an estimate
            with a missing sd and a warning about recycling, and
            \code{"tmle"} an internal error.
      \item A response that is a factor or a character vector with one
            category among the rows fit is refused before any fit, with a
            message that says it needs two; a numeric or logical response
            with one value is fit, with the warning from \pkg{dbarts}. A
            factor of one level had been fit. A response given as a vector
            rather than a column of \code{data} is read as the column would
            be, a factor or character vector included.
      \item A fit that \pkg{dbarts} stops because a sweep left a value that is
            not finite, such as an offset too large for \code{k} to be drawn,
            shows the call to \code{bartc} or \code{bcf} in its error, not the call to
            \pkg{dbarts}' \code{bart} inside it. The error keeps its class,
            \code{dbartsNonFiniteSweepError}.
      \item The search for \code{k} under \code{crossvalidate} searches 0.5 to 8
            when its first fit leaves \code{k} without a finite value, where
            the range it searched was not a number.
      \item \code{method.rsp = "tmle"} stops before any fit when the
            population weights are 0 on every treated row or every control
            row, or in one of the groups, and says that
            \code{method.rsp = "bart"} can be used.
      \item A confounder missing in every row whose response is missing, and
            in some other row, now fits with \code{method.rsp = "bart"}, where
            it stopped with "predictor columns cannot be entirely missing". A
            confounder missing only in rows whose responses are missing is
            refused by name: the trees learn no route for its missing values,
            so those rows' counterfactuals cannot be predicted.
      \item \code{bartc} and \code{bcf} default to \code{seed = NULL}, which
            sets no seed. \code{bartc(seed = NULL)} stopped with
            \dQuote{argument is of length zero} in 1.0-10, and now fits on every
            route. \code{seed = NA}, which earlier versions took for no seed, still fits
            unseeded, as \code{NULL}, with a warning once per session; it is
            refused from 1.2-0 on, since NA is a missing value.
            \code{seed = NaN}, which ran as no seed, is now an error.
      \item A treatment that is a factor of two levels, the second being
            treated, or logical, is read as binary by every route
            (\code{method.trt} \code{"bart"}, \code{"glm"}, \code{"none"} and
            given propensity scores, with or without \code{group.by} or a
            \code{parametric} equation, with or without \code{data}). A factor
            is fit as 0 for its first level and 1 for its second, with the
            draws of that 0/1 column, and its levels are kept in
            \code{levels.trt}; \code{predict} codes the treatment of
            \code{newdata}, a factor or its labels, by them. A level no row
            modeled holds, after \code{subset}, is dropped without a message,
            as \code{glm} drops it, and the second level in use is the treated
            one, so a subset of a three-arm trial, \code{subset = arm !=
            "low"}, fits. 1.0-10 stopped on a
            factor treatment on every route, with \dQuote{y must be of type
            real} or \dQuote{subscript out of bounds}. A character treatment
            is refused, with an error that writes the \code{factor} call both
            ways from its values, \code{factor(arm, levels = c("placebo",
            "drug"))} if
            \code{"drug"} is the treated one and \code{factor(arm, levels =
            c("drug", "placebo"))} if \code{"placebo"} is, or 0/1, as 1.0-10
            refused it on every route.
      \item A treatment that is not binary, or has a missing value in a row
            \code{subset} keeps, is now refused with an error on every route
            and call, including given propensity scores; a missing value is
            refused with the advice to leave such rows out with
            \code{subset}, which now works. \code{bartc} had fit a treatment
            coded 1 and 2, or of three values, without a message when called
            through a function with \code{method.trt = "bart"}, and always
            with \code{method.trt = "none"} or given scores, the effect then
            taking the wrong sign or meaning; recode a 1/2 treatment to 0/1.
      \item Given propensity scores (\code{method.trt} a vector or matrix)
            with a \code{subset}: scores for every row of the data are cut to
            the rows kept, scores for the rows kept are taken as they are, and
            any other length is refused, with or without a \code{subset}, where
            a vector of the wrong length was recycled or, with a subset, written
            into the rows kept from its first element with a warning.
      \item \code{bartc} called through a function that forwards its
            \code{...} (\code{function(...) bartc(...)}) with the columns in
            \code{data} no longer fails with \code{object 'z' not found}.
            \code{data} itself, a local \code{subset} or \code{weights}, and
            the other arguments read with \code{data} are read in the function
            that wrote them, and a variable outside \code{data} in a
            condition (\code{cut} in \code{subset = x > cut}) in the function
            that called the wrapper, as for a direct call. A call through such a
            function without \code{data} reads its variables where they were
            written, as before, and stores them as written in the fit's call
            (\code{treatment = z}, not \code{treatment = ..2}), so
            \code{update} finds them.
      \item A list written out for \code{args.rsp} or \code{args.trt} in a call
            to a function that forwards its \code{...} to \code{bartc} is read
            as in a direct call. It stopped with \dQuote{object of type
            'symbol' is not subsettable}.
      \item With \code{data} a list, \code{bartc} fits what it fits with
            \code{as.data.frame(data)}. It read \code{confounders = x1 + x2} as
            one confounder, the sum of the two, so estimates from such calls
            change. With one confounder the model is the same, but its random
            draws change. \code{bcf} was not affected.
      \item \code{confounders} and \code{parametric} can be a formula with no
            left side, as in \code{confounders = ~ x1 + x2}. Without
            \code{data}, its variables are found where the formula was made.
            It stopped with \dQuote{invalid model formula} or, without
            \code{data}, \dQuote{invalid type (list) for variable 'z'}.
      \item Without \code{data}, \code{confounders = x1 + x2} is two
            confounders, as it is with \code{data}, and so are the terms of
            \code{parametric}. It was one, the sum of the two, so estimates
            from such calls change; write \code{I(x1 + x2)} for the sum. A
            part such as \code{0.5 * x1} stops; write \code{I(0.5 * x1)}.
      \item A confounder that is the treatment or the response is left out,
            with a warning that names it, whatever its name and also in a
            matrix, and so is one that has one value in each treatment group.
            Such a call, as \code{bartc(d$y, d$z, d)}, gave an effect far
            from the true one with no message.
      \item A \code{group.by} that is the treatment stops, and so do groups
            among the confounders, as \code{x + (1 | g)}, which were read as a
            column that is the same in every row.
      \item Without \code{data}, a treatment held in a variable, such as
            \code{trt}, has that name in the fit where the confounders are a
            matrix or a data frame. It was \code{z}, which \code{newdata} had to
            have for \code{predict} with \code{type = "mu"} or \code{"y"}.
      \item \code{predict} stops for a confounder, a term of
            \code{parametric} or a \code{group.by} whose value in a row
            depends on the other rows, as \code{I(x - mean(x))},
            \code{rank(x)} and \code{cut(x, 4)} do, or that draws random
            numbers, as \code{jitter(x)}: add it to \code{data} as a column
            instead, or give \code{predict} the groups. It worked such a term
            out from the new rows alone, so its values were wrong. The call is
            fit as before, and warns where the trees are kept.
            \code{scale(x)} and \code{poly(x, 2)} are taken as before.
      \item A term that is computed, as \code{log(x)}, has backticks in the
            name of its coefficient in a model with a \code{parametric} part
            or varying intercepts.
      \item An argument that assigns to a variable, as in
            \code{weights = {w <- 2 * w; w}}, no longer changes the caller's
            \code{w}.
      \item \code{weights} can be a matrix of one row, as a vector is after
            \code{t()}.
      \item \code{predict} stops where \code{newdata} lacks a variable of the
            fit's models, and names it. Where there was a variable of that name
            outside \code{newdata}, it could use that, with the values of the
            rows that were fit. A variable outside \code{data} with one value
            for all rows, as \code{k} in \code{I(x2 * k)}, keeps its value from
            the fit; 1.0-10 read it again.
      \item \code{group.by} is looked up in \code{data} first and then where
            the call was written, as a model frame reads \code{weights}. Where a
            column and a variable of the calling frame share a name, the
            column's groups are used; 1.0-10 used the variable's, without a
            message.
      \item A fit made with \code{keepCall = FALSE} stores no call, as
            \pkg{dbarts} does: \code{summary} and \code{print} omit the call
            line, where they printed \code{`NULL`()}, and \code{update} says
            the fit has no call.
      \item A \code{bartc} fit stores its posterior draws once, in
            \code{fit.rsp} and \code{fit.trt}, rather than again as
            \code{mu.hat.obs}, \code{mu.hat.cf} and \code{samples.p.score}, so
            it saves at about half the size. Those three are computed when
            read, by \code{fit$mu.hat.obs} and \code{fit[["mu.hat.obs"]]}, and
            give the same arrays; they no longer appear in \code{names(fit)},
            \code{str(fit)} or \code{with(fit, ...)}. A fit saved by an earlier
            version reads them as stored. A matrix of propensity draws given as
            \code{method.trt} is still stored.
      \item Requires \pkg{dbarts} >= 1.0-0. Its sampler differs from earlier
            versions, so fits, and results that depend on them, will not
            match those from 1.0-10 for the same seed.
      \item \code{group.by} with \code{use.ranef = TRUE} is now fit by
            \pkg{stan4bart}, which adds a \code{(1 | group.by)} term to the
            model, for the response surface and for the BART propensity model
            alike; \pkg{dbarts} no longer fits grouped random intercepts.
            \pkg{stan4bart} must be installed for this. The \pkg{dbarts}
            sampling arguments (\code{n.samples}, \code{n.burn},
            \code{n.chains}, \code{n.thin}, \code{n.threads}, \code{n.trees},
            \code{k}, \code{power}, \code{base}, \code{split.probs},
            \code{n.cuts}) are translated to their
            \pkg{stan4bart} equivalents rather than left at
            \pkg{stan4bart}'s defaults, as are the other settings of the trees
            that \code{dbarts::bart} takes, such as \code{monotone}.
      \item With \code{use.ranef = FALSE} a \code{group.by} of numbers, such as
            the ids of clinics, is read as groups, as \code{factor(clinic)} is.
            1.0-10 used the numbers as one number. The estimates of such calls
            change, and \code{predict} stops at a clinic that the fit did not
            have, where 1.0-10 took any number given as its \code{group.by}.
      \item With \code{group.effects = TRUE} a level of \code{group.by} that
            no row of the fit has is left out, and the other groups are
            reported. 1.0-10 gave that level a row of \code{NaN}, and stopped
            with \code{method.rsp = "tmle"}.
      \item With \code{weights}, \code{method.rsp = "tmle"} now uses the
            \pkg{tmle} package, version 2.0.0 or later, which is required for
            this; a built-in estimator was used in 1.0-10. Weighted TMLE
            estimates and standard errors change. Weights that are all equal
            give the unweighted fit to rounding.
            \pkg{tmle} 2.1.1 leaves the weights out of one step of
            \code{"att"} and \code{"atc"}, which can then be far off, above all
            where the weights differ between the treated and the controls;
            \code{bartc} warns of this.
      \item For the effect on the treated or on the controls, \pkg{tmle}
            sometimes fits the propensity scores a second time. With
            \code{method.rsp = "tmle"} that fit now uses only a glm and a gam,
            not the BART learner of \pkg{tmle}'s default. Some estimates differ
            from 1.0-10's, with or without weights.
      \item \code{bartc} with \code{parametric} now refuses an \code{n.threads}
            that is not a positive whole number, \code{NA} among them. Leave it
            out to get the default.
      \item \code{weights} are population weights: they weight every average
            of the individual effects (ATE, ATT and ATC; \code{"pate"},
            \code{"sate"} and \code{"cate"} in \code{fitted}, \code{extract}
            and \code{summary}, within groups and in their total), and the
            response model is now fit without them; \code{weights.rsp} gives it
            weights. Estimates and intervals do not depend on the weights'
            scale. Put the variables the weights were built from among the
            confounders; see \sQuote{Weights} in \code{?bartc}.
      \item For \code{method.rsp = "bart"}, the \code{sd} and the intervals of
            \code{summary} for the population's effect, \code{"pate"}, now
            allow for the people in the data being a sample of the population:
            they hold the spread of the posterior draws and how the effect
            varies between people, over their number, as \code{"p.weight"} and
            \code{"tmle"} do. They held the noise of new outcomes for the same
            people. Intervals are narrower where the effect is much the same
            for all, by about 15 percent for the ATE and 25 percent for the
            ATT, and wider where it varies much, where they were too narrow.
            A group of one person has none. The estimates of \code{summary},
            \code{"sate"} and \code{"cate"} do not change by this. The draws
            of \code{extract(fit, "pate")}, and so the \code{"quant"} and
            \code{"hpd"} intervals, follow, and \code{fitted(fit, "pate")} is
            now the estimate of \code{summary}, without the noise of drawn
            outcomes. \code{pate.style = "ppd"} gives what 1.0-10 did, in
            \code{summary} and, a new argument there, in \code{extract}. It no
            longer changes the results of \code{"p.weight"} and \code{"tmle"}.
      \item The intervals of the SATE, and of the PATE by
            \code{pate.style = "ppd"}, include the response noise of
            the weighted average, \eqn{\sigma^2 \sum_i a_i^2 / w_i}, with
            \eqn{a_i} a row's share of the population weights and \eqn{w_i} its
            response-model weight, where they used \eqn{\sigma^2 / n}; the
            SATE adds a row's term once more where its response is missing. Each
            drawn counterfactual has the noise the response model gives its
            row, \eqn{\sigma / \sqrt{w_i}} for precision weights.
      \item A \code{"glm"} treatment model is fit with \code{weights} rescaled
            to mean 1. BART propensity models are probit and cannot be
            weighted; they are fit without \code{weights}, with a message only
            for the \code{"p.weight"} and \code{"tmle"} response methods,
            whose estimators read the scores.
      \item An \code{args.trt} list that gives \code{weights} to a BART
            propensity model gets the message that the model is fit unweighted
            because a probit has no weighted form; an \code{args.rsp} list that
            gives \code{weights = NULL} gives nothing, where other
            \code{weights} in it are refused.
      \item \code{weights} must be numeric, finite and non-negative, with a
            positive sum and one value for each row of \code{data}; they are
            taken for the rows of \code{subset}, missing-response rows
            included. Each refusal names the rows at fault.
      \item \code{bartc} refuses, before it fits anything, a weighted
            estimand that has no weight: an effect on the treated whose
            treated rows all have weight 0, and likewise for the controls;
            a common support rule that leaves no weight refuses at the end of
            the fit. A group of a grouped fit with no weight is \code{NA}.
      \item Rows can have a weight of 0, the averages then being over the
            other rows. In 1.0-10 one such row left a continuous response with
            no estimate, a \code{NaN} or an error.
      \item \code{bartc} warns, once for the call, naming any
            argument that did not reach the sampler and why, where it used to
            drop the argument unseen: one that \pkg{dbarts} or
            \pkg{stan4bart} has no argument for, as \code{tree.prior},
            \code{sigdf} and \code{sigquant} for a binary response or a model fit by
            \pkg{stan4bart}, which draws the residual standard deviation
            itself, and \code{rngKind} and \code{rngNormalKind}, which
            \pkg{dbarts} 1.0-0 no longer has, and \code{rngSeed} given with
            \code{seed}, which governs as it did in 1.0-10.
            \code{family} and \code{seed} are the \pkg{dbarts} 1.0-0
            arguments that replace \code{sigdf}, \code{sigquant} and
            \code{rngSeed}, which are still taken; see \code{?bartc} for
            giving both. \code{power}, \code{base} and \code{split.probs}
            are \pkg{dbarts}' own arguments and are passed through.
      \item The \dQuote{arguments not used} warning also names an argument
            written in the call that \code{args.rsp} takes the place of where
            no other fit reads it (\code{method.trt = "glm"}, \code{"none"} or
            given scores, or \code{args.trt} also naming it), and the entries
            of \code{args.trt} that a \code{"glm"} propensity model does not
            take, which 1.0-10 dropped without a word. A call that nothing
            reaches gives one warning, where the response and propensity fits
            each gave one. No draw changes.
      \item It names as well an argument that only another \code{method.rsp}
            reads, such as \code{sd.moderate} without \code{method.rsp = "bcf"},
            and one of these in \code{args.trt}, as \code{posteriorOfTMLE},
            which the help said belonged there and nothing read.
      \item \code{bartc} and \code{bcf} take \code{na.action = na.omit}: a
            row with a missing value in any variable the analysis uses is
            left out once, before anything is fit, so both models and the
            average use the complete rows. \code{na.exclude} fits the same
            rows, and \code{fitted} gives \code{NA} for the rows left out.
            \code{summary} prints how many there are. In 1.0-10,
            \code{na.omit} worked only where no propensity score model was
            fit; with the default \code{method.trt = "bart"} it stopped with
            an error about the number of rows. \code{na.fail} now stops where
            a variable of a model is missing. The default still keeps the
            rows.
      \item A function that fills in missing values can be given as
            \code{na.action} to \code{bartc} and \code{bcf}, as to
            \code{lm} and \code{\link[dbarts]{bart}}. Both models and the
            average use the values it returns, and the rows can come back in
            another order. If it fills in the treatment, a warning says for
            how many rows.
      \item \code{predict} of a \code{bartc} fit takes \code{na.action} for
            new rows with a missing value: \code{na.omit} leaves them out,
            \code{na.exclude} gives \code{NA} for them, and a function of your
            own can fill the values in.
      \item \code{n.cuts} can have one value for each of your own
            predictors. It was refused. The treatment and the propensity
            score, which \code{bartc} and \code{bcf} add, get the default
            of 100. A value for either of them by name, as in
            \code{n.cuts = c(ps = 20, .default = 100)}, is used by the
            response model alone.
      \item A treatment given beside \code{data} as a matrix or a data frame
            of one column, as in \code{cbind(z)} or \code{d["z"]}, is fit as
            the vector it holds, where it stopped.
      \item A variable named \code{ps} that is not a column of \code{data}
            keeps its own values. The propensity score, whose column has that
            name, was read in its place, without a warning: as a confounder,
            the treatment, the response, the group or the weights. The score's
            column is then named \code{psps}, as where \code{data} has a
            \code{ps}. A list named \code{data} is kept apart from the
            \code{data} argument in the same way, as in the confounder
            \code{data$x}. The numbers of such calls change.
      \item \code{plot_support} takes a vector for \code{xvar} or
            \code{yvar}, as its help says, where it stopped with
            \dQuote{the condition has length > 1}.
      \item \code{bcf} and \code{bartc(method.rsp = "bcf")} refuse
            \code{k}, which a Bayesian causal forest does not have: its
            forests' prior size is set with \code{sd.control} and
            \code{sd.moderate}. \code{k = 3} used to be matched by R's partial
            matching to \code{keepSampler} and ignored, and a written prior,
            \code{k = chi(1.25, Inf)}, stopped with \dQuote{could not find
            function chi}.
      \item \code{keepCall} of \code{bartc} and \code{keepSampler} of
            \code{bcf} follow \code{\dots} and are matched by their full
            names only. A \code{k} passed through a wrapper's \code{\dots},
            \code{function(...) bartc(..., seed = 1)}, was taken for
            \code{keepCall} and lost without a word in 1.0-10 as well; it now
            reaches the fits as written directly.
      \item \code{bartc(crossvalidate = TRUE)} given \code{power},
            \code{base} or \code{split.probs} now cross-validates under
            them, where the development builds dropped them from the
            cross-validation; its chosen \code{k} and draws change.
      \item A \code{weights.rsp} of 0 on a row in the averages is refused
            before any fit when the response is plainly continuous: no
            \code{family} and a response that is not 0/1, or a \code{family}
            that says gaussian. The refusal names the route for a row that is
            for the treatment model only, an \code{NA} response and a
            population weight of 0. A logical response, or a factor of two
            levels, is a 0/1 response in these checks, as it is to
            \pkg{dbarts}. A \code{family = "hurdle.lognormal"} fit, which
            has no predicted outcomes for such a row, refuses it after the
            fits.
      \item A fit saved by 1.0-10 or earlier cannot be used by \code{predict}
            in this version, whose \pkg{dbarts} cannot replay its saved trees;
            \code{predict} says so and asks for a refit, where it used to stop
            on a missing column. \code{print}, \code{summary}, \code{extract},
            \code{fitted} and \code{refit} still read such a fit.
      \item \code{weights.rsp} stands after \code{weights} among the
            arguments of \code{bartc}, so \code{method.rsp} and the arguments
            after it are one place further along than in 1.0-10; a call that
            gives them by position must name them.
      \item \code{extract} and \code{predict} with \code{combineChains = FALSE}
            now keep a leading chain dimension of length one for a
            single-chain fit, as \pkg{dbarts} does: scalar quantities are a 1
            by n.samples matrix and per-observation quantities a 1 by
            n.samples by n.obs array. Previously the dimension was dropped.
      \item Without \code{weights}, the \code{"att"} and \code{"atc"}
            \code{"p.weight"} estimate now divides by the sum of the propensity
            scores rather than by the treated (control) count, as the weighted
            estimate always did, so no weights and equal weights agree.
            Estimates move when the propensity score is a BART fit, by a
            small part of a posterior standard deviation for the pooled
            estimate and more for small groups with \code{group.effects}. For
            a \code{"glm"} one they move only through the bounding of extreme
            scores, when a common support rule drops rows, as the kept rows'
            scores then no longer sum to the kept treated count, and, for group
            estimates, when the treatment model has a varying intercept. The
            \code{p.weights} returned now sum to one in each draw, where
            1.0-10 returned values that averaged about one.
      \item A row missing a confounder is kept: the BART models route its
            missing value, in the \pkg{dbarts} fits and, with \code{group.by}
            and \code{use.ranef = TRUE} or a \code{parametric} equation, in
            \pkg{stan4bart} 0.0-14 or later, and its effects are estimated as
            any other row's. 1.0-10 stopped with an error, such as
            \dQuote{replacement has 114 rows, data has 120} for 6 incomplete
            rows of 120, except with \code{method.trt = "none"} and neither
            \code{group.by} nor \code{parametric}, where it left the rows out
            of the estimate. \code{method.trt = "glm"} still needs complete
            values: a missing one is now refused before the fit, with the name
            of its variable.
      \item A row missing only its group, where \pkg{stan4bart} fits the
            group as varying (\code{group.by} with \code{use.ranef = TRUE},
            or a grouping factor of a \code{parametric} equation), is kept,
            as its own new group: not one of the fitted groups, and sharing
            none with another such row. Its response counts: the row is fit at
            that group, so its response informs its group's effect, the trees
            and the spread of the groups, in the response model and in a
            propensity score model fit by \code{method.trt = "bart"}. A row
            missing its response too has its group's effects drawn from the
            fitted distribution of the groups in each posterior draw, the same
            draw at both treatments, kept with the fit so that every read
            agrees; \code{predict} draws a missing group in \code{newdata}
            the same way, anew at each call. With a varying intercept alone,
            the group's effect cancels from a continuous treatment effect and
            not from a binary one. The fitted models read the groups from a
            copy of the grouping variable, \code{<variable>.group}, naming such
            a row's group \code{new.<variable>.<row>}, so a grouping variable
            that is also a confounder is fit, the BART part reading its missing
            value as any confounder's. A row missing its \code{group.by}, on
            any route, is in no group's estimate of \code{group.effects}, and
            in the total. 1.0-10 stopped with an error such as \dQuote{missing
            value where TRUE/FALSE needed} or \dQuote{x dim mismatch} on every
            route. The group is still needed by \code{method.trt = "glm"}, as
            are a variable of a \code{parametric} equation and a
            \code{group.by} with \code{use.ranef = FALSE} beside one: a
            missing one is refused before any fit, with the name of the
            variable; leave those rows out with \code{subset}.
    }
  }
  \subsection{BUG-FIXES}{
    \itemize{
      \item An \code{extract} or \code{fitted} that is interrupted, or stops
            with an error, no longer leaves R's random numbers at the fit's
            seed.
      \item \code{predict} on a fit with \code{group.by} and
            \code{use.ranef = FALSE} uses the groups given as \code{group.by};
            1.0-10 stopped with \dQuote{missing value where TRUE/FALSE
            needed} or, for a \code{group.by} written as a call, such as
            \code{factor(s)}, ignored them.
      \item A call without \code{data} whose \code{parametric} equation has
            a group's term, such as \code{(1 | g)}, fits; 1.0-10 stopped on
            it, or ended the R session.
      \item A \code{|} inside a function, as in \code{as.numeric(u | v)}, in
            \code{parametric} or among the confounders, is a logical
            \dQuote{or} and not a group's term, except inside \pkg{lme4}'s
            \code{us}, \code{diag}, \code{cs} and \code{ar1}. With
            \code{method.trt = "bart"}, such a term in \code{args.trt}'s
            \code{parametric} had been read as a group's term, so those results
            change.
      \item \code{predict} reads the offset of a \code{"glm"} propensity
            model on the new rows, and stops where it was a plain vector, which has no values for them. The vector had
            been reused, giving the wrong number of scores, and a model with
            varying intercepts had left any offset out of its scores.
      \item A \code{parametric} equation that reads the treatment, such as
            \code{z + (1 | g)}, \code{(1 + z | g)} or \code{x2 + z:x2},
            stopped with \dQuote{model frame and formula mismatch in
            model.matrix()} in 1.0-10 with \code{method.trt = "bart"}, and an
            equation of the treatment alone with \dQuote{no parametric
            component detected in formula}. It
            fits, and the propensity score model, whose response is the
            treatment, leaves out the terms of the equation that read it, so
            that an equation of the treatment alone gives that model none.
      \item A term of the confounders that reads the treatment, such as
            \code{I(z * x1)}, is worked out at both treatments. 1.0-10 left it
            at the treatment each row got, which gave wrong individual effects.
            With \code{treatment = z == 1}, so is a term that reads \code{z}.
            A term with the treatment's name in it that is the same at both
            treatments, as \code{I(d$z * x1)} is, stops.
      \item The propensity score model leaves out a confounder that reads the
            treatment, such as \code{I(z * x1)}. 1.0-10 gave the treatment's
            model that term, which has the treatment in it, so a BART model's
            scores came out near 0 and 1. All of \code{cbind(x, z * x)} is left
            out, and the call stops where that leaves no confounder: write
            \code{x + I(z * x)}.
      \item Confounders given as a matrix with two columns of one name, as
            \code{cbind(x, x^2)} has, are all in the propensity score model.
            1.0-10 used only the first of each name there. The second is
            now \code{a.1} where the first is \code{a}.
      \item A \code{subset} in \code{args.trt} or \code{args.rsp} that gives
            the two models different rows is an error, and so is \code{data} in
            either list. 1.0-10 could give an estimate with the scores of other
            rows.
      \item An \code{estimand} or a \code{p.score} in \code{args.rsp}, which
            1.0-10 used, is named in a warning as not used: \code{estimand} is
            an argument of \code{bartc} itself, and propensity scores are given
            by \code{method.trt}.
      \item A \code{group.by} that reads the treatment, such as
            \code{paste(z, g)}, is left out of the propensity score model.
            1.0-10 gave that model the groups, which have the treatment in
            them, and its effects could come out much too small.
      \item A \code{parametric} equation with missing responses fit, and
            \code{summary} then stopped with \dQuote{non-conformable
            arrays}; the rows are predicted at both treatments, as without a
            \code{parametric} equation and as \code{group.by} with
            \code{use.ranef = TRUE} predicts them.
      \item A \code{parametric} equation with \code{method.trt = "glm"} put a
            \code{bart()} term in the formula of the \code{glm} propensity
            model and stopped with an error; the equation's terms enter the
            \code{glm} as terms.
      \item A treatment written as an expression of the columns of
            \code{data}, such as \code{z > 0}, fits with \code{group.by}
            and \code{use.ranef = TRUE} or a \code{parametric} equation, as
            the column it evaluates to; it failed with \dQuote{object 'z' not
            found}. Called at top level, 1.0-10 stopped on every route with
            \dQuote{invalid subscript type 'language'}. On every route,
            with or without \code{data}, the fit makes such a treatment a
            column of its own, named by \code{make.names} (\code{z...0} for
            \code{z > 0}), which is the fit's \code{name.trt}. \code{predict}
            with \code{type = "mu"} or \code{"y"} reads such a treatment from
            the columns of \code{newdata} on every route, where it asked for a
            column named for the treatment; without \code{data}, 1.0-10 named
            it \code{z} and read a column \code{z} of \code{newdata} as the
            treatment itself, not the expression of it.
      \item A treatment wrapped in \code{I()}, such as \code{I(z > 0)}, or a
            value of class \code{AsIs}, fits as the treatment it wraps, a
            factor of two levels too, with the same draws and
            \code{name.trt}; it was refused as not binary. With \code{data},
            1.0-10 stopped with
            \dQuote{wrong arguments for subsetting an environment} at top
            level and \dQuote{invalid subscript type 'language'} inside a
            function.
      \item \code{predict} on a \code{group.by} or \code{parametric} fit made
            without \code{data} names the columns of the response or, for
            \code{type = "p.score"}, treatment model \code{newdata} lacks, and
            where the fit's column names are shown;
            1.0-10 stopped with \dQuote{object 'V1_bart' not found}.
      \item \code{predict} with \code{type = "mu.0"}, \code{"mu.1"},
            \code{"icate"} or \code{"ite"} on a fit whose treatment is an
            expression, such as \code{z > 0}, sets the column the fit made of
            it, so the columns the expression names are not needed, beside a
            factor confounder too.
      \item \code{predict} at a treatment, the same four types, on a fit with a
            \code{parametric} equation and a logical treatment gives it
            \code{FALSE} and \code{TRUE}; it stopped with \dQuote{contrasts
            apply only to factors}, and 1.0-10 with \dQuote{newdata missing old
            fixef names}.
      \item \code{predict} on a fit with \code{group.by} reads the new rows'
            groups from \code{newdata} when \code{group.by} is not given, and otherwise says that \code{newdata} does
            not hold it; 1.0-10 stopped with \dQuote{argument "group.by" is
            missing, with no default}. With \code{use.ranef = FALSE} and the
            grouping factor a column of \code{newdata}, \code{predict} stopped
            with \dQuote{missing value where TRUE/FALSE needed}, as in 1.0-10.
      \item \code{summary} of a \pkg{dbarts} fit with a \code{subset} and a
            \code{commonSup.rule} other than \code{"none"} stopped with
            \dQuote{invalid 'length.out' value}: the rule read the rows of the
            data rather than those the subset keeps. 1.0-10 gave an estimate
            of \code{NA} with \code{method.trt = "none"} and otherwise stopped
            at the fit with \dQuote{replacement has 102 rows, data has 120}
            for a subset of 102 rows of 120.
      \item \code{plot_support} with \code{xvar = "pca.1"} or another
            principal component draws a fit whose confounders hold missing
            values: the components are those of the complete rows, and a row
            missing a predictor, which has no score, is left out of the plot.
            It stopped with \dQuote{infinite or missing values in 'x'}, and
            1.0-10, which fit such data only with \code{method.trt = "none"},
            with \dQuote{missing value where TRUE/FALSE needed}.
      \item \code{bartc} called through another name reads its arguments as
            when called by its own. Called under another name, such as
            \code{fn}, \code{args} or \code{t}, \code{bartc} dropped the
            arguments meant for the fits and ran at their defaults; under
            others it stopped with an error.
      \item \code{bartc(weights = NULL)} failed; it now fits without weights.
      \item An argument of the fitter written \code{NULL} in \code{bartc}'s
            \code{...} or in \code{args.rsp} or \code{args.trt}, as
            \code{sigest = NULL}, failed with \dQuote{subscript out of
            bounds}; it now reaches the fitter as \code{NULL}, so a fit with
            \code{method.rsp = "bart"} with such an argument runs, and a flat
            prior can be asked of \pkg{stan4bart} with \code{prior = NULL}.
            This held in 1.0-10.
      \item \code{bartc} with a response written as an expression of the
            columns, as \code{log(y)}, failed with \dQuote{invalid subscript
            type 'language'}. This held in 1.0-10.
      \item \code{print} of a fit with \code{group.by} and
            \code{group.effects = TRUE} ran the groups' effects together in one
            number; it now prints each group's effect, named. This held in
            1.0-10.
      \item The summary of a grouped fit under a common support rule printed
            a negative \code{n} for some groups, with a warning about
            recycling, as it took the rows cut from the count a second time.
            It now counts the rows its estimate averages. This held in 1.0-10.
      \item \code{summary(target = "cate")} with \code{weights} reported the
            unweighted average.
      \item Weighted \code{"att"} and \code{"atc"} estimates from \code{extract}
            and \code{fitted}, and any estimate under a common support rule,
            normalized the weights over every row and so were scaled by the
            ratio of the weights' mean over the rows averaged to their mean over
            all rows.
      \item \code{summary} under a common support rule cut the weights to the
            estimand's rows rather than to the rows kept, recycling them.
      \item With \code{weights} and missing responses, the weights were
            recycled over the rows; they are now aligned with them.
      \item \code{summary} paired the responses of a fit with missing responses
            with the wrong rows in the SATE.
      \item With missing responses, \code{extract} of \code{"sate"},
            \code{"ite"}, \code{"y.0"} and \code{"y.1"} recycled the response
            over the rows, with a warning, and gave wrong values; a missing
            response is now drawn from its posterior predictive.
      \item A row with a missing response was predicted twice at the
            treatment it did not get and never at the treatment it got, so its
            individual effect was exactly 0 in every draw. This held in 1.0-10
            and earlier. Such a row is now predicted at both treatments. With
            \code{method.rsp = "bart"} or \code{"p.weight"}, the population,
            sample and conditional effects change, roughly by the share of
            missing responses times those rows' effect. Fits made with missing
            responses in 1.0-10 or earlier should be refit; a saved fit cannot
            be corrected, as the prediction at the treatment the row got was
            never made.
      \item A weighted \code{extract} of a one-chain fit failed.
      \item The total row of a grouped \code{summary} combined the groups by
            their row counts rather than by their share of the weights, and
            failed for \code{target = "cate"} with \code{ci.style = "quant"}.
      \item A \code{"glm"} treatment model with weights of survey scale could
            fail to converge.
      \item The standard errors of weighted \code{method.rsp = "tmle"} fits,
            which came from the built-in estimator, were not converted back to
            the scale of the response, and \code{weights} together with
            \code{posteriorOfTMLE = FALSE} failed with an error.
      \item \code{summary} of a \code{"p.weight"} fit added a standard error
            that did not follow the units of the response: far too small where
            the response has a wide range, and too large where it has a narrow
            one. The \code{sd} and the intervals now hold the spread of the
            posterior draws and how the effect varies between people, in the
            units of the response, so that they can be wider or narrower than
            before. The draws of the \code{"pate"} from \code{extract} hold
            both too.
      \item \code{summary} of a \code{"bart"} fit with \code{ci.style}
            \code{"quant"} or \code{"hpd"} failed where a group had no treated
            rows for the ATT, or no control rows for the ATC. That group's
            interval is now \code{NA}.
      \item \code{summary} with \code{pate.style = "var.exp"} gave an
            \code{sd} near that of the effects of single people, far too
            large: it did not divide their variance by their number.
      \item The built-in \code{method.rsp = "tmle"} estimator, used when
            \pkg{tmle} is not installed and there are no \code{weights},
            gave standard errors on a 0 to 1 scale, and far too small for
            \code{"ate"}. It failed with \code{posteriorOfTMLE = FALSE}, and
            could fail for a binary response. Its \code{"ate"} and
            \code{"atc"} estimates change, as the steps after the first went
            the wrong way.
      \item \code{weights} are now taken for the rows of \code{subset} in
            \code{"p.weight"} and \code{"tmle"} response fits, where those of
            the first rows of the data were used, and with missing responses
            the response is paired with its own rows, weights and scores in
            both.
      \item \code{refit} of an \code{"att"} or \code{"atc"} fit failed with a
            subscript error.
      \item With \code{method.rsp = "tmle"} and \code{posteriorOfTMLE = FALSE},
            the propensity scores were not kept within \code{p.scoreBounds}, as
            they are for the posterior draws. Estimates change where a score is
            outside of the bounds, which by default are 0.025 and 0.975.
      \item With \code{seed}, a \code{method.rsp = "tmle"} fit gives the same
            numbers for any \code{n.threads}. With more than one thread,
            \code{"att"} and \code{"atc"} could differ from one run to the
            next. The cluster is closed if a worker fails.
      \item \code{extract} and \code{fitted} of \code{type = "p.weights"}
            no longer fail when the propensity score is a \code{"glm"} fit;
            for \code{"att"} and \code{"atc"} they no longer return \code{Inf}
            when the fit stores no propensity-score bounds; and with
            \code{weights} they weight each observation and sum to one within
            each draw, where the weights were recycled across draws.
            \code{"ate"} with \code{weights} returns the weights for every
            draw, where it errored.
      \item \code{extract(type = "sigma", combineChains = TRUE)} returns a
            plain vector, not a matrix, for a single-chain \pkg{stan4bart}
            fit.
      \item \code{refit} no longer errors on a semiparametric fit.
      \item \code{predict} takes the propensity score's column name from the
            fit. Previously a confounder whose name began with the score's
            (e.g. \code{psps} against a score \code{ps}) could be mistaken for
            it, and predicted scores were written over that confounder.
      \item \code{method.rsp = "tmle"} gave a different estimate with
            \code{combineChains = TRUE} than with chains kept apart, because
            the posterior draws were visited in a different order and
            \code{tmle::tmle} uses R's random number stream. Both now use the
            same order.
      \item \code{predict} with \code{type = "y"} failed, as it sampled the
            posterior predictive draws from an undefined object rather than
            from the predicted means.
      \item \code{refit} on a fit with \code{method.rsp = "p.weight"} or
            \code{"tmle"} errored, as it requested an invalid quantity from
            \code{extract}; with \code{group.effects = TRUE} the
            \code{"tmle"} branch also referenced undefined variables and
            mis-passed its \code{maxIter} and \code{n.threads} settings.
      \item \code{bartc} with a \code{subset} and a propensity score fit on
            that subset (with \code{data} supplied) assigned the score to the
            wrong rows of the response model's data, silently when the lengths
            divided evenly and with an error otherwise; it is now placed at the
            subset's rows.
      \item \code{bartc(..., p.score = <vector>)} matched the
            \code{p.scoreAsCovariate} argument by partial matching and failed
            with an unhelpful length error; the message now says so and points
            to \code{method.trt = <vector>}.
      \item \code{extract} on a fit dropped into R's debugger when the
            result's dimensions could not be read, rather than signalling an
            error.
      \item \code{method.rsp = "tmle"} with \code{estimand = "ate"} no longer
            has \pkg{tmle} also estimate the effects on the treated and on the
            controls for each posterior draw. That refit the treatment
            mechanism with \pkg{SuperLearner} whenever the propensity scores
            were skewed, about 3 seconds a draw, hours at the default number of
            draws; the estimates and standard errors are unchanged.
      \item \code{args.rsp} and \code{args.trt} can be a variable, or any
            expression that evaluates to a list, where only a list written out
            in the call was accepted and a variable failed with an error that
            it was not subsettable.
      \item A prior written in the call as \code{k}, such as
            \code{bartc(..., k = chi(1.25, Inf))}, failed with an error that
            \code{chi} could not be found, as R matched \code{k} to
            \code{keepCall} and \code{bartc} evaluated it, and with
            \code{method.rsp = "tmle"} or \code{combineChains} the fitters
            evaluated it again; it now reaches the \pkg{dbarts} or
            \pkg{stan4bart} fit as written. \code{k} given with another
            argument of an equal value, such as \code{n.trees}, also failed.
            The same prior written in a list written out for
            \code{args.rsp} or \code{args.trt}, such as
            \code{args.rsp = list(k = chi(1.25, Inf))}, failed in the same
            way, and each entry of the list was evaluated twice; each now
            reaches the fit as written, and once. A list written out with an
            entry that is not named is refused, as one held in a variable is.
      \item \code{confounders} or \code{parametric}, given to \code{bartc}
            or in \code{args.rsp} or \code{args.trt}, that is a column of
            \code{data} is that column, as in \code{lm}. Where the workspace
            had a variable of the same name holding an equation, such as
            \code{f <- "x1 + x2"}, that equation was fit instead, without a
            message. So is any expression with the name of a column in it read
            with the data: \code{paste("x1", v, sep = " + ")} or
            \code{equations[[k]]} no longer gives an equation where
            \code{data} has a column \code{v} or \code{k}. An equation held in
            a variable, or made by an expression, is still read where
            \code{data} has no column of a name in it.
      \item Without \code{data}, a matrix of confounders can have some columns
            without a name, as the second of \code{cbind(x1, x1^2)}, which is
            then \code{V2}. It stopped.
      \item \code{predict} takes a list of columns as \code{newdata}.
      \item \code{subset = NULL} keeps every row, as in \code{lm}. It
            stopped with \dQuote{subscript out of bounds}.
      \item \code{subset} written as an expression of the columns of
            \code{data}, such as \code{subset = x1 > 0}, is read within
            \code{data}, as a model frame reads it. It failed with an error
            that the column was not found with \code{group.by}.
      \item \code{data} written as an expression, such as \code{d[1:50, ]} or
            \code{subset(d, x > 0)}, failed with \dQuote{wrong arguments for
            subsetting an environment} with \code{method.trt = "glm"} or
            \code{"bart"} and with \dQuote{object 'd[1:50, ]' not found} with
            \code{method.trt = "none"}; it is read as the data it evaluates to,
            as a model frame reads it.
      \item A \code{subset} holding a missing value, logical or numeric
            (\code{c(1:5, NA, 7:20)}), drops that row on every route, as
            \code{lm} does; it failed with \dQuote{missing value where
            TRUE/FALSE needed} or another error with \code{method.trt =
            "glm"} or \code{"bart"}, with given propensity scores, and, in
            \code{summary}, with \code{group.by} or a \code{parametric}
            equation. Given
            scores, a \code{subset} and \code{parametric} written as vectors,
            not columns of \code{data}, failed with \dQuote{arguments imply
            differing number of rows}.
      \item \code{subset} with a response that has missing values, fit by
            \pkg{dbarts}, failed with an error; the rows modeled are now those
            of the subset, the missing ones among them being given
            counterfactual estimates as without a subset.
      \item A response with missing values, fit by \pkg{dbarts} without
            the propensity score as a covariate (\code{method.trt = "none"}
            or \code{p.scoreAsCovariate = FALSE}), replaced the response
            column of \code{data} in the calling frame with zeros and
            missing values.
      \item \code{bartc} with a \code{confounders} formula whose deparse spans
            more than one line failed with \dQuote{the condition has length > 1}.
      \item \code{plot_support} on a fit with missing responses stopped with an
            error; it now plots every row.
      \item \code{fitted(fit, "p.score")} on an \code{atc} fit returned the
            propensity scores of the treated rows, where every other type
            returns the controls'; it now returns the controls', and
            \code{plot_support} of the propensity score on such a fit no longer
            stops with \dQuote{'x' and 'y' lengths differ}.
      \item \code{extract} of \code{"pate"}, \code{"sate"} and \code{"cate"} with
            combined chains (more than one chain) returned the draws
            interleaved across chains, the first draw of each chain in turn;
            they now run chain by chain, as \code{"icate"}, \code{"ite"} and
            \code{"sigma"} do, so a draw of \code{"cate"} is the mean of the
            same draw of \code{"icate"}. The values are the same; only their
            order changes.
    }
  }
}
\section{CHANGES IN VERSION 1.0-10}{
  \subsection{USER-VISIBLE CHANGES}{
    \itemize{
      \item Generics that accept \code{...} arguments but do not use them will
            now issue warnings when called with unknown arguments. Suggestion
            thanks to Joshua Bon.
    }
  }
}
\section{CHANGES IN VERSION 1.0-8}{
  \subsection{USER-VISIBLE CHANGES}{
    \itemize{
      \item Compatible with TMLE >= 2.0.1.
    }
  }
}
\section{CHANGES IN VERSION 1.0-7}{
  \subsection{USER-VISIBLE CHANGES}{
    \itemize{
      \item Treatment and propensity score (when applicable) are now added
            to parametric model. Thanks to Joshua Bon for noticing their
            absence.
    }
  }
  \subsection{BUG-FIXES}{
    \itemize{
      \item \code{summary} now correctly computes SATE.
      \item \code{summary} now correctly computes sub-group averages.
      \item Propensity score samples correctly stored for stan4bart models.
    }
  }
}
\section{CHANGES IN VERSION 1.0-5}{
  \subsection{NEW FEATURES}{
    \itemize{
      \item \code{bartc} now accepts a \code{seed} argument that yields
             reproducible results, even when running with multiple threads
             and multiple chains.
      \item New \code{parametric} argument to \code{bartc} allows for arbitrary
            linear and multilevel models. Requires the \code{stan4bart} package
            to be installed.
    }
  }
  \subsection{BUG-FIXES}{
    \itemize{
      \item Now works with response models in \code{"tmle"} and
            \code{"p.weight"} when \code{p.scoreAsCovariate} is \code{FALSE}.
      \item Correctly summarizes the number of samples when \code{n.chains = 1}.
      \item \code{sumamry} now correctly computes variance expansion for PATE with
            weighted observations.
      \item \code{summary} correctly drops observations from averages when
            common support rules are being used. Bug report thanks to Marcela
            Veselkova.
    }
  }
}
\section{CHANGES IN VERSION 1.0-4}{
  \subsection{NEW FEATURES}{
    \itemize{
      \item \code{predict} now accepts as options \code{"mu"} and 
            \code{"y"} for when the user-supplied \code{newdata}
            object already has a valid treatment assignment.
    }
  }
  \subsection{USER-VISIBLE CHANGES}{
    \itemize{
      \item Default \code{type} argument for \code{predict} is
            now \code{"mu"}.
      \item \code{bartc} argument \code{crossvalidateBinary}
            renamed to \code{crossvalidate}. Accepts one of \code{TRUE},
            \code{FALSE}, \code{"trt"}, or \code{"rsp"}. This feature
            is experimental and discouraged from use.
      \item Confounder expressions that can evaluate successfully in the calling
            environment but yield a warning are now treated as if they threw
            an error.
      \item \code{summary} for models fit with \code{group.effects} as
            \code{TRUE} will use the level names of the grouping factor
            when reporting the sub-group estimates.
    }
  }
  \subsection{BUG-FIXES}{
    \itemize{
    	\item \code{"ite"}, \code{"sate"}, \code{"y.0"}, and
            \code{"y.1"} for generics now returns correctly.
            Report thanks to Bryan Keller.
    }
  }
}
\section{CHANGES IN VERSION 1.0-3}{
  \subsection{NEW FEATURES}{
    \itemize{
      \item Confounders can be passed in as literals when using
            \code{data} argument. This can be of assistance in
            using complicated formulae with many variables.
    }
  }
  \subsection{BUG-FIXES}{
    \itemize{
    	\item Passing check with \code{tmle} version >= 1.5.0.
      \item Fixed effects should now execute correctly.
    }
  }
}
\section{CHANGES IN VERSION 1.0}{
  \itemize{
  	\item Initial public release.
  }
}

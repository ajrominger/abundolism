#' Predict probability from a Cox proportional hazards model object
#'
#' @param object A fitted `coxph` model object with a counting-process
#'   (`start`, `stop`, `event`) response.
#' @param newdata Optional data frame of covariate values to predict on,
#'   e.g. to hold one covariate fixed while varying another. Defaults to
#'   `NULL`, which builds an evenly spaced grid over every predictor in
#'   `object`.
#' @param length_out The length of the evenly spaced sequences generated
#'   for each predictor when `newdata` is not supplied
#'
#' @return A data.frame combining `newdata` (either passed or generated)
#'         the predicted conditional probability (`fit`) and its 95%
#'         confidence interval (`ci_lo`, `ci_hi`)
#'
#' @export

pred_cox_prob <- function(object, newdata = NULL, length_out = 50) {
    mf <- model.frame(object)

    pred_vars <- formula(object) |>
        terms() |>
        delete.response() |>
        all.vars()

    # build an evenly spaced grid over every predictor only if the
    # caller didn't supply their own `newdata`
    if(is.null(newdata)) {
        var_seqs <- lapply(pred_vars, function(v) {
            seq(min(mf[[v]]), max(mf[[v]]), length.out = length_out)
        })
        names(var_seqs) <- pred_vars

        newdata <- do.call(expand.grid, var_seqs)
    }

    # assume window width is median window width in the data
    y <- model.response(mf)
    w <- median(y[, "stop"] - y[, "start"])

    # log relative hazard; `reference = "zero"` to match `zero_cov` below
    lp <- predict(object, newdata = newdata, type = "lp", se.fit = TRUE,
                 reference = "zero")

    # baseline survival curve with SE. Use zero covariates to get baseline
    # hazard
    zero_cov <- rep(0, length(pred_vars))
    names(zero_cov) <- pred_vars
    sf <- survival::survfit(object, newdata = as.data.frame(as.list(zero_cov)))

    # cumulative baseline hazard (and its SE) at the last observed time,
    # averaged into a flat rate over the observed timeline
    h0_rate <- tail(-log(sf$surv), 1) / tail(sf$time, 1)
    se_h0_rate <- tail(sf$std.err, 1) / tail(sf$time, 1)

    # baseline hazard rate scaled to one window of width `w`
    delta_h0 <- w * h0_rate
    se_delta_h0 <- w * se_h0_rate

    # P(event in one window | not yet occurred at window start)
    # `-delta_h0 * exp(lp$fit)` = $\int_{t_0}^{t_1} h_i(u) du$ because
    # h_i(u) is constant by model construction over the expanse of w
    fit <- 1 - exp(-delta_h0 * exp(lp$fit))

    # CI endpoints for delta_h0 (can't go below 0) and lp
    delta_h0_lo <- pmax(0, delta_h0 - 2 * se_delta_h0)
    delta_h0_hi <- delta_h0 + 2 * se_delta_h0

    # transform the joint extremes through the same formula as `fit`,
    # do this rather than symmetric SE so the CI stays [0, 1]
    ci_lo <- 1 - exp(-delta_h0_lo * exp(lp$fit - 1.96 * lp$se.fit))
    ci_hi <- 1 - exp(-delta_h0_hi * exp(lp$fit + 1.96 * lp$se.fit))

    cbind(newdata, fit = fit, ci_lo = ci_lo, ci_hi = ci_hi)
}

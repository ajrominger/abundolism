#' @title Simulate a birth-death-speciation model
#' @description
#' A fast simulation of speciation in a meta-population
#' birth-death-immigration model
#' @param la vector of bird rates
#' @param mu vector of death rates
#' @param g vector of immigration rates from global population
#' @param m_prop vector of proportions (local immigration):(global immigration)
#' @param nu vector of rates of incipient speciation
#' @param tau waiting time to full speciation
#' @param xi vector of weights given to new immigrants in slowing progress to
#'           full speciation
#' @param np number of local populations in the meta population
#' @param nstep scalar, number of simulation steps to use in attempt to reach
#'              either speciation or `tmax` (acts as precaution against
#'              excessively long loops)
#' @param tmax scalar, stop simulation runs at this clock time
#' @param w scalar, width of clock time window for sliding average
#'
#' @returns a data.frame with columns for input parameter values and output
#' results
#' - `sim_id`
#' - `la`
#' - `mu`
#' - `g`
#' - `m_prop`
#' - `nu`
#' - `tau`
#' - `xi`
#' - `np`
#' - `nstep`
#' - `w`
# - `time`: simulation time step, if speciation occurred this number will
#           be `< nstep`, if not this number will be `== nstep`
#' - `mean_pop_size`: the mean population size across all time steps and
#'                    populations
#' - `speciation`: 0 (no speciation) or 1 (yes speciation)
#' - `complete`: 1 if the run reached full speciation or `tmax` within
#'               `nstep`, 0 if it ran out of `nstep` first (in which case
#'               `mean_pop_size` is just the final observed pop size, not
#'               a window average, and there is only one row for that sim)
#'
#' @md
#'
#' @export

sim_BDI_spec <- function(la, mu, g, m_prop, nu, tau, xi, np, nstep, tmax, w) {
    raw_sim <- sim_spec_abund(la, mu, g, m_prop, nu, tau, xi, np, tmax, nstep)

    sim <- lapply(seq_along(raw_sim), function(i) {
        # this sim
        x <- raw_sim[[i]]

        if(nrow(x) == 1) {
            # run never reached full speciation or `tmax` before exhausting
            # `nstep`; cpp only returns a one-row summary of the final state,
            # so just report that directly
            return(data.frame(
                sim_id = i,
                la = la[i], mu = mu[i], g = g[i],
                m_prop = m_prop[i], nu = nu[i],
                tau = tau[i], xi = xi[i],
                np = np, nstep = nstep, w = w,
                mean_pop_size = x[1, 2],
                speciation = 0,
                complete = 0
            ))
        }

        # breakpoints across windows of clock time, starting at the
        # last observed clock time and going backward
        tt <- x[, 5]
        b <- seq(from = max(tt), to = 0, by = -w)
        l <- split(x[, 2], cut(tt, b))

        # pop averages and yes/no speciation in windows
        pop_m <- vapply(l, mean, FUN.VALUE = 0)
        spec <- rep(0, length(pop_m))
        if(any(x[, 4] > 0)) spec[length(pop_m)] <- 1

        return(data.frame(
            sim_id = i,
            la = la[i], mu = mu[i], g = g[i],
            m_prop = m_prop[i], nu = nu[i],
            tau = tau[i], xi = xi[i],
            np = np, nstep = nstep, w = w,
            mean_pop_size = pop_m,
            speciation = spec,
            complete = 1
        ))
    }) |>
        do.call(rbind, args = _)

    rownames(sim) <- NULL

    return(sim)
}

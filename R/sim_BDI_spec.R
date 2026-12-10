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

    # browser()
    #
    # as.data.frame(raw_sim[[6]]) |> ggplot(aes(V5, V2)) + geom_point()
    #

    sim <- lapply(seq_along(raw_sim), function(i) {
        x <- raw_sim[[i]]
        n <- nrow(x)

        win <- mk_windows(
            t0 = c(0, x[-n, 5]),
            t1 = x[, 5],
            pop_size = x[, 2],
            speciation = x[, 4],
            w = w
        )

        data.frame(
            sim_id = i,
            start = win$start,
            stop = win$stop,
            mean_pop_size = win$pop_size,
            speciation = win$speciation,
            la = la[i], mu = mu[i], g = g[i],
            m_prop = m_prop[i], nu = nu[i],
            tau = tau[i], xi = xi[i]
        )
    }) |>
        do.call(rbind, args = _)

    rownames(sim) <- NULL

    return(sim)
}










# sim_BDI_spec <- function(la, mu, g, m_prop, nu, tau, xi, np, nstep, tmax, w) {
#     raw_sim <- sim_spec_abund(la, mu, g, m_prop, nu, tau, xi, np, tmax, nstep)
#
#     sim <- lapply(seq_along(raw_sim), function(i) {
#         # this sim
#         x <- raw_sim[[i]]
#
#         if(nrow(x) == 1) {
#             # run never reached full speciation or `tmax` before exhausting
#             # `nstep`; cpp only returns a one-row summary of the final state,
#             # so just report that directly
#             return(data.frame(
#                 sim_id = i,
#                 la = la[i], mu = mu[i], g = g[i],
#                 m_prop = m_prop[i], nu = nu[i],
#                 tau = tau[i], xi = xi[i],
#                 np = np, nstep = nstep, w = w,
#                 mean_pop_size = x[1, 2],
#                 speciation = 0,
#                 complete = 0
#             ))
#         }
#
#         # breakpoints across windows of clock time, starting at the
#         # last observed clock time and going backward
#         tt <- x[, 5]
#         b <- seq(from = max(tt), to = 0, by = -w)
#         l <- split(x[, 2], cut(tt, b))
#
#         # pop averages and yes/no speciation in windows
#         pop_m <- vapply(l, mean, FUN.VALUE = 0)
#         spec <- rep(0, length(pop_m))
#         if(any(x[, 4] > 0)) spec[length(pop_m)] <- 1
#
#         return(data.frame(
#             sim_id = i,
#             la = la[i], mu = mu[i], g = g[i],
#             m_prop = m_prop[i], nu = nu[i],
#             tau = tau[i], xi = xi[i],
#             np = np, nstep = nstep, w = w,
#             mean_pop_size = pop_m,
#             speciation = spec,
#             complete = 1
#         ))
#     }) |>
#         do.call(rbind, args = _)
#
#     rownames(sim) <- NULL
#
#     return(sim)
# }






# helper function to collapse one replicate's per-step trajectory into
# fixed-width clock-time windows anchored at the end of the run.
# Uses time-weighted mean population size in each window.

#' @param t0 vector of initial times for each simulation step
#' @param t1 vector of end times for each simulation step
#' @param pop_size vector of simulation output population sizes
#' @param speciation vector of simulation output 0 (no speciation), 1 (full
#'                   speciation)
#' @param w scalar, desired width of each clock-time window
#'
#' @returns a data.frame with columns `start`, `stop`, `pop_size`
#'          (the time-weighted mean population size in that window), and
#'          `speciation`


mk_windows <- function(t0, t1, pop_size, speciation, w) {
    final_t <- t1[length(t1)]

    # window edges anchored at the END of the run, stepping backward in
    # fixed widths of w; whatever doesn't divide evenly falls into the
    # FIRST (earliest) window instead of the last
    edges <- seq(final_t, 0, by = -w)
    if(edges[length(edges)] > 0) {
        edges <- c(edges, 0)
    }
    edges <- sort(edges)

    win_start <- edges[-length(edges)]
    win_stop <- edges[-1]

    # cumulative integral of the pop-size step function: pop_size is
    # constant over each raw interval, so this integral is exactly
    # piecewise linear with breakpoints at the raw `t1` times -- linear
    # interpolation at arbitrary window edges recovers it exactly
    cum_integral <- cumsum(pop_size * (t1 - t0))
    integral_at_edges <- approx(x = c(0, t1), y = c(0, cum_integral),
                                xout = edges, method = "linear")$y

    # time-weighted mean pop size within each window
    win_pop <- diff(integral_at_edges) / diff(edges)

    # only the final window can carry the event
    win_spec <- c(rep(0, length(win_start) - 1), speciation[length(speciation)])

    data.frame(
        start = win_start,
        stop = win_stop,
        pop_size = win_pop,
        speciation = win_spec
    )
}




#' @title Plot predicted speciation probability against histograms of outcomes
#' @param data simulation output `data.frame`; must have a `speciation` column
#' @param ribbon_data `data.frame` of predicted probability values to plot as a
#'                     ribbon + line in the middle panel; must have columns
#'                     `ci_lo`, `ci_hi`, and `fit`, plus the same `x` column
#'                     as `data`
#' @param x name (unquoted) of predictor variable
#' @param xlab label for x axis
#' @param xlog logical, should x-axis be log-transformed
#' @param ... arguments passed to `geom_histogram`
#' @export

spec_prob_plot <- function(data, ribbon_data, x, xlab, xlog, ...) {
    dat <- dplyr::select(data, speciation, {{ x }}) |>
        rbind(c(0.5, NA))

    ggplot2::ggplot(dat, ggplot2::aes({{ x }})) +
        ggplot2::geom_histogram(...) +
        ggplot2::facet_grid(
            ggplot2::vars(speciation),
            scales = "free_y",
            switch = "y",
            as.table = FALSE,
            labeller = ggplot2::as_labeller(
                c(`0` = "Freq. of\nno speciation",
                  `0.5` = "Prob. of first\nspeciation",
                  `1` = "Freq. of\nspeciation")
            )
        ) +
        ggplot2::scale_x_continuous(
            transform = ifelse(xlog, "log10", "identity")
        ) +
        ggplot2::geom_ribbon(
            data = dplyr::mutate(ribbon_data, speciation = 0.5),
            mapping = ggplot2::aes({{ x }}, ymin = ci_lo, ymax = ci_hi),
            fill = "#006B99", alpha = 0.5
        ) +
        ggplot2::geom_line(
            data = dplyr::mutate(ribbon_data, speciation = 0.5),
            mapping = ggplot2::aes({{ x }}, fit),
            color = "#006B99",
            linewidth = 1
        ) +
        cowplot::theme_cowplot() +
        ggplot2::theme(
            panel.border = ggplot2::element_rect(colour = "black", fill = NA),
            strip.placement = "outside",
            strip.background.y = ggplot2::element_blank()
        ) +
        ggplot2::ylab(NULL) +
        ggplot2::xlab(xlab)
}

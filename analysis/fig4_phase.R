#!/usr/bin/env Rscript
# Fig 4 -- tract-level opportunity: at least one W/S difference (A), and
# the intersection term requiring a W/S difference on each side (B).
# Input is the exploratory both-flanks calculation from the same joint
# distance histograms as the legacy opportunity statistic.
source("analysis/theme_lewontin.R")

args <- commandArgs(trailingOnly = TRUE)
dir <- if (length(args)) args[1] else "results/vgp500/v1/swdef_audit/phase"
z <- read.delim(file.path(dir, "both_flanks_by_entry.tsv"),
                stringsAsFactors = FALSE)
stopifnot(nrow(z) == 514)
z$clade <- tract_plot_clades(z)
ink <- "#162C3C"

m <- c(16.9, 724.7)
wt <- m * c(.99475, .00525)
wt <- wt / sum(wt)
rho <- 10^seq(log10(min(z$pi_ch_core)), log10(max(z$pi_ch_core)),
              length.out = 500)
x <- outer(rho, log1p(-1 / m), function(x, y) x / (x - y))
curves <- data.frame(
  pi_ch_core = rho,
  any_ws = drop((2 * x - x * x) %*% wt),
  both_sides = drop((x * x) %*% wt)
)

panel <- function(y, title) {
  ggplot(z, aes(pi_ch_core, .data[[y]])) +
    geom_line(data = curves, aes(pi_ch_core, .data[[y]], linetype="Random spacing"),
              linewidth = 0.55, colour = ink) +
    geom_point(aes(colour = clade), alpha = 0.72, size = 1.18, stroke = 0) +
    clade_scale +
    scale_linetype_manual(values=c("Random spacing"="solid"), name=NULL) +
    guides(colour=guide_legend(nrow=1,order=1),
           linetype=guide_legend(order=2,keywidth=unit(9,"mm"))) +
    scale_y_continuous(limits = c(0, .85), breaks = (0:4) / 5,
                       labels = label_percent(accuracy = 1),
                       expand = c(.01, 0)) +
    scale_x_log10(breaks = 10^(-6:-2), labels = label_log()) +
    labs(title = title,
         x = expression(paste("core GC-changing heterozygosity ", pi[ch])),
         y = "Probability given focal-site coverage") +
    theme_lewontin(9) +
    theme(plot.title = element_text(face = "bold", colour = ink, size = 9.1),
          legend.position = "bottom",
          legend.box="horizontal", axis.title.y = element_text(margin = margin(r = 4)),
          axis.title.x = element_text(margin = margin(t = 4)))
}

pa <- panel("any_ws", "A  At least one W/S difference")
pb <- panel("both_sides", "B  A W/S difference on each side")
fig <- (pa | pb) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom")
save_fig(fig, "results/vgp500/v1/figs/fig4_phase.pdf",
         width_mm = 180, height_mm = 90)
cat("wrote fig4_phase: union and two-sided intersection panels\n")

#!/usr/bin/env Rscript
# Supplementary Fig. S21 -- how often a tract covering a GC-conserving heterozygote also
# reaches a GC-changing mismatch. A: observed opportunity against the
# like-for-like random-spacing reference; B: the core distribution.
source("analysis/theme_lewontin.R")

QFILE <- "results/vgp500/v1/swdef_audit/tract_opportunity.tsv"
q <- read.delim(QFILE, sep = "\t", stringsAsFactors = FALSE)
tract_models <- list(
  human_2comp = list(f = c(0.99475, 0.00525), m = c(16.9, 724.7))
)
random_opportunity <- function(rho, model) {
  f <- model$f; m <- model$m; EL <- sum(f * m)
  w <- f * m / EL; lq <- log1p(-1 / m)
  vapply(rho, function(r) {
    z <- r / (r - lq)
    sum(w * (2*z - z^2))
  }, 0)
}
q <- q[is.finite(q$core_human_2comp), ]
q$clade <- tract_plot_clades(q)
# Union of left and right within a component, then mix by length.
pred <- random_opportunity(q$pi_ch_core,tract_models$human_2comp)
stopifnot(length(pred)==514, max(abs(pred-q$core_random_human_2comp)) < 1e-9)
med <- median(q$core_human_2comp)
ref_med <- median(q$core_random_human_2comp)

curve <- data.frame(pi_ch_core = 10^seq(log10(min(q$pi_ch_core)),
                                        log10(max(q$pi_ch_core)), length.out = 200))
curve$q <- random_opportunity(curve$pi_ch_core, tract_models$human_2comp)
pa <- ggplot(q, aes(pi_ch_core, core_human_2comp)) +
  geom_line(data = curve, aes(pi_ch_core, q), inherit.aes = FALSE,
            colour = "grey20", linewidth = 0.6) +
  geom_point(aes(colour = clade), size = 1.05, alpha = 0.68, stroke = 0) +
  annotate("text", x = max(curve$pi_ch_core), y = 0.055,
           label = "homogeneous random-spacing reference", hjust = 1,
           size = 2.55, colour = "grey20") +
  annotate("text", x = min(curve$pi_ch_core) * 1.15, y = 0.93,
           label = sprintf("observed median %.3f", med), hjust = 0,
           size = 2.55) +
  scale_x_log10(labels = label_log()) +
  scale_y_continuous(limits = c(0, 1)) +
  clade_scale +
  labs(x = expression(paste("core GC-changing heterozygosity ", pi[ch])),
       y = "P(tract carries a W/S mismatch | focal site covered)",
       title = "A  Observed opportunity and the like-for-like reference") +
  theme_lewontin() +
  theme(legend.position = "bottom", legend.direction = "horizontal")

pb <- ggplot(q, aes(core_human_2comp)) +
  geom_histogram(bins = 28, fill = "grey65", colour = "white", linewidth = 0.2) +
  geom_vline(xintercept = med, linetype = "dashed", linewidth = 0.5,
             colour = "grey15") +
  geom_vline(xintercept = ref_med, linetype = "dotted", linewidth = 0.55,
             colour = "#3288BD") +
  annotate("text", x = med + 0.02, y = Inf,
           label = sprintf("observed median %.3f", med),
           hjust = 0, vjust = 1.5, size = 2.55) +
  annotate("text", x = ref_med - 0.02, y = Inf,
           label = sprintf("random median %.3f", ref_med),
           hjust = 1, vjust = 1.5, size = 2.55, colour = "#3288BD") +
  scale_y_continuous(expand=expansion(mult=c(0,.15))) +
  scale_x_continuous(expand = c(0, 0)) +
  coord_cartesian(xlim = c(0, 1)) +
  labs(x = "core tract-sharing opportunity",
       y = "survey entries",
       title = "B  Distribution across 514 evaluable survey entries") +
  theme_lewontin()

fig <- pa / pb + plot_layout(heights = c(1.15, 0.85))
save_fig(fig, "results/vgp500/v1/figs/fig18_tract_opportunity.pdf",
         width_mm = 180, height_mm = 140)
cat(sprintf("wrote fig18_tract_opportunity: n=%d, median=%.4f, random median=%.4f\n",
            nrow(q), med, ref_med))

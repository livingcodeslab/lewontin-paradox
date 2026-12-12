#!/usr/bin/env Rscript
# Fig S16 -- the cross-lineage anchor canvas, one panel + a diversity-only
# margin. Vertebrates have two measured coordinates: total core pi and the
# coalescent Ne derived from the GC-conserving component. The yeast and
# dipteran anchors have no comparable Ne, so they enter only on the shared
# diversity scale in the right margin. No W/S ceiling or empirical total-pi
# limit is drawn: neither transfers across these estimators and taxa.
source("analysis/theme_lewontin.R")

d <- read_fig_data()
keep <- d$clade %in% c("Fish", "Mammals", "Birds", "Reptiles", "Amphibians") &
        is.finite(d$Ne_gc) & d$Ne_gc > 0 & is.finite(d$pi_total) & d$pi_total > 0
v <- d[keep, ]
v$clade <- droplevels(v$clade)

YLIM <- c(1e-5, 8e-2)
p <- ggplot(v, aes(Ne_gc, pi_total, colour = clade)) +
  geom_point(size = 1.05, alpha = 0.68, stroke = 0) +
  scale_x_log10(labels = label_log(), expand = expansion(mult = c(0.04, 0.06))) +
  scale_y_log10(labels = label_log(), limits = YLIM) +
  clade_scale +
  labs(x = expression(paste("derived ", italic(N)[e*","*co],
                            " = ", pi[co] / (4 * mu[co]))),
       y = expression(paste("core within-individual heterozygosity ", pi))) +
  theme_lewontin() +
  theme(legend.position = "bottom", legend.direction = "horizontal")

## Anchor strip: same y scale, no Ne coordinate. Coordinates are deliberately
## not comparable to the vertebrate x axis; only the vertical scale is shared.
## Marks occupy separate x slots; every label sits to the right of every
## range, with a leader back to its own mark, so bars never cross text.
ya <- data.frame(
  x = c(0.75, 1.10, 1.45),
  y = c(0.0014, 0.0128, NA),
  ly = c(0.0014, 0.0080, 0.040),
  lab = c("yeast\n(within-individual)",
          "A. coluzzii\n(within-individual)",
          "dipterans\n(populations)")
)
leaders <- data.frame(
  x = c(0.75, 1.10, 1.45), xend = 1.80,
  y = c(0.0014, 0.0128, sqrt(0.001 * 0.033)),
  yend = c(0.0014, 0.0080, 0.040)
)
pa <- ggplot() +
  geom_errorbar(data = data.frame(x = 0.75, lo = 0.0002, hi = 0.0032),
                aes(x = x, ymin = lo, ymax = hi), width = 0.07,
                colour = "grey25", linewidth = 0.45) +
  geom_point(data = ya[1:2, ], aes(x, y), size = 1.7, colour = "grey15") +
  geom_errorbar(data = data.frame(x = 1.45, lo = 0.001, hi = 0.033),
                aes(x = x, ymin = lo, ymax = hi), width = 0.07,
                colour = "grey25", linewidth = 0.45) +
  geom_segment(data = leaders, aes(x = x, xend = xend, y = y, yend = yend),
               colour = "grey60", linewidth = 0.3) +
  geom_text(data = ya, aes(x = 1.88, y = ly, label = lab),
            hjust = 0, vjust = 0.5, size = 2.0, lineheight = 0.9,
            colour = "grey15") +
  scale_x_continuous(limits = c(0.55, 4.7), breaks = NULL, expand = c(0, 0)) +
  scale_y_log10(limits = YLIM, labels = NULL) +
  labs(title = expression(pi * " only; no comparable " * italic(N)[e])) +
  theme_lewontin() +
  theme(panel.grid = element_blank(), panel.border = element_blank(),
        axis.title = element_blank(), axis.ticks.y = element_blank(),
        axis.text.y = element_blank(), axis.line.y = element_blank(),
        axis.ticks.x = element_blank(), axis.text.x = element_blank(),
        plot.title = element_text(size = 7, hjust = 0),
        plot.margin = margin(3, 2, 3, 0))
# a left rule marks the boundary between the Ne panel and the pi-only margin
pa <- pa + annotate("segment", x = 0.55, xend = 0.55, y = YLIM[1], yend = YLIM[2],
                    colour = "grey50", linewidth = 0.35)

fig <- p + pa + plot_layout(widths = c(4.2, 1.65), guides = "collect") &
  theme(legend.position = "bottom", legend.direction = "horizontal")
save_fig(fig, "results/vgp500/v1/figs/fig17_anchor_panel.pdf",
         width_mm = 180, height_mm = 105)
cat(sprintf("wrote fig17_anchor_panel.pdf (%d vertebrate species)\n", nrow(v)))

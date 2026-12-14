#!/usr/bin/env Rscript
# Fig 3 -- the isolated-W/S-site calculation and the measured GC-changing
# component on their two distinct horizontal axes: effective size for the
# theory, census size for the survey. Quantile and rate sweeps are in the
# supplementary diagnostics figure.
source("analysis/theme_lewontin.R")

MU <- 1e-8
UD_CENTRAL <- 7.875e-6 * 0.178
BOUND <- MU / UD_CENTRAL
NE_STAR <- 1 / (4 * UD_CENTRAL)

## A: limiting regimes and a smooth interpolation on the theoretical axis.
ne <- 10^seq(3, 7, length.out = 500)
curve <- data.frame(ne = ne, pi = 4 * MU * ne / (1 + 4 * MU * ne / BOUND))
neutral <- data.frame(ne = ne, pi = 4 * MU * ne)
neutral <- neutral[neutral$pi <= 0.025, ]
pA <- ggplot() +
  annotate("rect", xmin = min(ne), xmax = max(ne),
           ymin = CEIL_WS_LO, ymax = CEIL_WS_HI,
           fill = "#76b7b2", alpha = 0.15) +
  geom_line(data = neutral, aes(ne, pi), colour = "grey50",
            linetype = "dashed", linewidth = 0.5) +
  geom_line(data = curve, aes(ne, pi), colour = "grey15", linewidth = 0.9) +
  geom_hline(yintercept = BOUND, linetype = "dashed",
             colour = "#0b6e62", linewidth = 0.55) +
  geom_vline(xintercept = NE_STAR, linetype = "dotted",
             colour = "grey35", linewidth = 0.45) +
  annotate("text", x = 1.7e4, y = 0.0035, label = "Neutral  4Nₑμ",
           hjust = .5, size = 2.65, colour = "grey35") +
  annotate("text", x = NE_STAR * 1.19, y = 0.00040,
           label = "Half-height ≈ 1.8 × 10⁵", hjust = 0, size = 2.55,
           colour = "grey25") +
  annotate("text", x = 7.5e6, y = BOUND * 1.5,
           label = "central W/S scale 0.71%", hjust = 1, size = 2.55,
           colour = "#0b6e62") +
  scale_x_log10(labels = label_log()) +
  scale_y_log10(breaks = c(1e-4, 1e-3, 1e-2),
                labels = c("0.01%", "0.1%", "1%")) +
  labs(x = expression(paste("effective population size ", italic(N)[e])),
       y = "expected W/S heterozygosity",
       title = "A  Isolated W/S site: limiting regimes") +
  theme_lewontin(9)

## B: the survey quantity, which remains on the census axis.
d  <- read_fig_data()
dc <- subset(d, has_census & !is.na(pi_ch) & pi_ch > 0)
spea <- dc[dc$species_short == "Spea bombifrons", ]
pB <- ggplot(dc, aes(nc, pi_ch)) +
  annotate("rect", xmin = min(dc$nc) * 0.85, xmax = max(dc$nc) * 1.18,
           ymin = CEIL_WS_LO, ymax = CEIL_WS_HI,
           fill = "#76b7b2", alpha = 0.15) +
  geom_point(aes(colour = clade), size = 1.15, alpha = 0.68, stroke = 0) +
  geom_hline(yintercept = BOUND, linetype = "dashed",
             colour = "#0b6e62", linewidth = 0.55) +
  geom_hline(yintercept = CEIL_FIT_WS, linetype = "dotted",
             linewidth = 0.5) +
  geom_point(data = spea, shape = 21, size = 2.7, stroke = 0.55,
             colour = "grey15", fill = NA) +
  annotate("text", x = spea$nc, y = spea$pi_ch * 1.78,
           label = "Spea: 1.27%", hjust = 0.5, size = 2.55) +
  annotate("text", x = max(dc$nc), y = CEIL_FIT_WS * 1.65,
           label = "upper fit 1.22%", hjust = 1, size = 2.55) +
  annotate("text", x = max(dc$nc), y = BOUND * 0.45,
           label = "central 0.71%", hjust = 1, size = 2.55,
           colour = "#0b6e62") +
  scale_x_log10(breaks=10^seq(2,12,2),labels=label_log()) +
  scale_y_log10(breaks=c(1e-5,1e-4,1e-3,.005,.01,.02),
                labels=c("0.001%","0.01%","0.1%","0.5%","1%","2%"),
                expand=expansion(mult=c(.055,.08))) +
  clade_scale +
  labs(x = expression(paste("estimated census size ", italic(N)[c])),
       y = "GC-changing mismatches / aligned core column",
       title = "B  Measured GC-changing component: census-size axis") +
  theme_lewontin(9) +
  theme(legend.position = "bottom", legend.direction = "horizontal")

fig <- pA / pB + plot_layout(heights = c(1, 1.08))
save_fig(fig, "results/vgp500/v1/figs/fig03_ceiling_quantile_fit.pdf",
         width_mm = 180, height_mm = 160)
cat(sprintf("wrote fig03: bound=%.5f at Ne*=%.0f; fitted=%.5f\n",
            BOUND, NE_STAR, CEIL_FIT_WS))

#!/usr/bin/env Rscript
# Supplementary single-site diagnostics: rate grid, stratum prediction,
# W/S quantile sweep and weighted empirical distribution.
source("analysis/theme_lewontin.R")
MU <- 1e-8
U_MEAS <- c(7.0e-6, 8.75e-6)

ne <- 10^seq(1, 15, length.out = 400)
uds <- c(1e-8, 3e-8, 1e-7, 3e-7, 1e-6, 1e-5)
dA <- do.call(rbind, lapply(uds, function(ud) data.frame(
  ne = ne, pi = 4 * ne * MU / (1 + 4 * ne * ud), ud = factor(ud, levels = uds))))
dA <- dA[dA$pi <= 1, ]
dA_neutral <- data.frame(ne = ne, pi = 4 * ne * MU)
dA_neutral <- dA_neutral[dA_neutral$pi <= 1, ]
pa <- ggplot(dA, aes(ne, pi, colour = ud)) +
  geom_line(data = dA_neutral, aes(ne, pi), inherit.aes = FALSE,
            colour = "grey45", linetype = "dashed", linewidth = 0.45) +
  geom_line(linewidth = 0.55) +
  scale_x_log10(labels = label_log()) +
  scale_y_log10(labels = label_log()) +
  scale_colour_viridis_d(option = "D", direction = -1, end = 0.85,
                         guide = guide_legend(nrow = 2)) +
  labs(x = expression(italic(N)[e]), y = "W/S heterozygosity",
       title = "A  Rate grid", colour = expression(u*delta)) +
  theme_lewontin()

X <- 0.6; ud_b <- 1e-7; ne_b <- 10^seq(1, 15, length.out = 300)
dB <- rbind(
  data.frame(ne = ne_b, pi = X * 4 * ne_b * MU / (1 + 4 * ne_b * ud_b),
             stratum = "GC-changing"),
  data.frame(ne = ne_b, pi = (1 - X) * 4 * ne_b * MU,
             stratum = "GC-conserving"))
dB <- dB[dB$pi <= 1, ]
pb <- ggplot(dB, aes(ne, pi, colour = stratum, linetype = stratum)) +
  geom_vline(xintercept = 1 / (4 * ud_b), linetype = "dotted",
             colour = "grey40", linewidth = 0.4) +
  geom_line(linewidth = 0.6) +
  scale_x_log10(labels = label_log()) +
  scale_y_log10(labels = label_log()) +
  scale_colour_manual(values = c("GC-changing" = CLADE_COL[["Mammals"]],
                                 "GC-conserving" = CLADE_COL[["Fish"]])) +
  scale_linetype_manual(values = c("GC-changing" = "solid",
                                   "GC-conserving" = "22")) +
  labs(x = expression(italic(N)[e]), y = expression(pi),
       title = "B  Bias confined to W/S sites") +
  theme_lewontin() +
  theme(legend.position = "bottom")

tau_tab <- read.delim("results/vgp500/v1/swdef_audit/ceiling_quantile_fit.tsv",
                      sep = "\t")
pc <- ggplot(tau_tab, aes(tau, ceiling_ws)) +
  annotate("rect", xmin = 0.47, xmax = 1.03,
           ymin = CEIL_WS_LO, ymax = CEIL_WS_HI,
           fill = "#76b7b2", alpha = 0.13) +
  geom_line(colour = "grey20", linewidth = 0.55) +
  geom_point(size = 1.5, shape = 21, fill = "grey20", colour = "grey20") +
  geom_hline(yintercept = CEIL_WS_CENTRAL, linetype = "dashed",
             colour = "#0b6e62", linewidth = 0.5) +
  scale_x_continuous(breaks = c(0.5, 0.6, 0.7, 0.8, 0.9, 0.95, 0.99),
                     labels = c("50%", "60%", "70%", "80%", "90%", "95%", "99%"),
                     limits = c(0.47, 1.03)) +
  scale_y_log10(labels = label_log()) +
  labs(x = "conditional quantile", y = "fitted W/S scale",
       title = "C  Upper-quantile sweep") +
  theme_lewontin() +
  theme(axis.text.x=element_text(angle=50,hjust=1))

d <- read_fig_data(); dc <- subset(d, has_census)
w <- log10(dc$nc); w <- w / sum(w); o <- order(dc$pi_ch)
ecdf_d <- data.frame(x = dc$pi_ch[o], y = 100 * cumsum(w[o]))
pct_central <- approx(ecdf_d$x, ecdf_d$y, CEIL_WS_CENTRAL)$y
pct_fit <- approx(ecdf_d$x, ecdf_d$y, CEIL_FIT_WS)$y
pd <- ggplot(ecdf_d, aes(x, y)) +
  geom_line(colour = CLADE_COL[["Fish"]], linewidth = 0.7) +
  geom_vline(xintercept = CEIL_WS_CENTRAL, linetype = "dashed",
             colour = "#0b6e62", linewidth = 0.5) +
  geom_vline(xintercept = CEIL_FIT_WS, linetype = "dotted", linewidth = 0.45) +
  scale_x_log10(labels = label_log()) +
  coord_cartesian(ylim = c(0, 101)) +
  labs(x = "core GC-changing heterozygosity", y = "cumulative percent of species",
       title = "D  Weighted empirical distribution") +
  theme_lewontin()

fig <- (pa | pb) / (pc | pd) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.direction = "horizontal")
save_fig(fig, "results/vgp500/v1/figs/fig_s_single_site_diagnostics.pdf",
         width_mm = 180, height_mm = 175)
cat(sprintf("wrote fig_s_single_site_diagnostics (central p%.1f, fit p%.1f)\n",
            pct_central, pct_fit))

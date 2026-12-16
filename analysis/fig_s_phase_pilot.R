#!/usr/bin/env Rscript
# Exploratory parent-labelled local-phase pilot, 13 December 2026.
# Observed local phase is compared with an exact fair-swap reference;
# the second seed checks Monte Carlo stability, not biological replication.
source("analysis/theme_lewontin.R")

p1 <- read.delim("results/vgp500/v1/phase_pilot/parents.entries.tsv",
                  stringsAsFactors = FALSE)
p2 <- read.delim("results/vgp500/v1/phase_pilot/parents-seed4513.entries.tsv",
                  stringsAsFactors = FALSE)
p1 <- p1[p1$model == "human_2comp" & p1$focal == "all", ]
p2 <- p2[p2$model == "human_2comp" & p2$focal == "all", ]
stopifnot(nrow(p1) == 15, nrow(p2) == 15)
ink <- "#162C3C"

pa <- ggplot(p1, aes(null_all_same_given_multi, all_same_given_multi)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", colour = "grey45") +
  geom_point(size = 2, colour = CLADE_COL[["Fish"]], alpha = .85) +
  annotate("text", x = min(p1$null_all_same_given_multi),
           y = max(p1$all_same_given_multi),
           label = "15 / 15 above the fair-swap reference", hjust = 0,
           size = 2.2, colour = ink) +
  scale_x_continuous(labels = label_percent(accuracy = 1)) +
  scale_y_continuous(labels = label_percent(accuracy = 1)) +
  labs(x = "fair-swap reference", y = "observed local phase",
       title = "A  All GC changes favour one path") +
  theme_lewontin()

pb <- ggplot(p1, aes(pair_sign_product, p2$pair_sign_product)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", colour = "grey45") +
  geom_hline(yintercept = 0, linewidth = .3, colour = "grey60") +
  geom_vline(xintercept = 0, linewidth = .3, colour = "grey60") +
  geom_point(size = 2, colour = CLADE_COL[["Mammals"]], alpha = .85) +
  annotate("text", x = 0.005, y = max(p2$pair_sign_product),
           label = "all 15 positive in both draws", hjust = 0,
           size = 2.2, colour = ink) +
  labs(x = "pair-sign product, seed 1729 / 2 draws",
       y = "pair-sign product, seed 4513 / 8 draws",
       title = "B  Local sign correlation is reproducible") +
  theme_lewontin()

fig <- pa | pb
save_fig(fig, "results/vgp500/v1/figs/fig_s_phase_pilot.pdf",
         width_mm = 180, height_mm = 85)
cat("wrote fig_s_phase_pilot\n")

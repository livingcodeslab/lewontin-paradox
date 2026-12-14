#!/usr/bin/env Rscript
# Fig 5 -- potential tract-mediated directional exposure of individual
# alleles. Sign-response histograms, mean squared exposure, opposition to
# the single-site direction, and tract-length sensitivity.
source("analysis/theme_lewontin.R")
suppressPackageStartupMessages({library(dplyr)})

args <- commandArgs(trailingOnly = TRUE)
dir <- if (length(args)) args[1] else "results/vgp500/v1/phase2_pilot/final"
entries <- read.delim(file.path(dir, "phase2_entries.tsv"),
                      stringsAsFactors = FALSE)
hist_sign <- read.delim(file.path(dir, "phase2_sign_hist.tsv"),
                        stringsAsFactors = FALSE)
dens <- read.delim("results/vgp500/v1/swdef_audit/tract_opportunity.tsv",
                   stringsAsFactors = FALSE)
dens <- dens[, c("species", "pi_ch_core")]
entries <- merge(entries, dens, by = "species", all.x = TRUE)
entries$pi_total <- entries$pi_ch_core
entries$cat <- as.integer(entries$cat)
entries$null <- as.integer(entries$null)

## Combine A/T and C/G into the GC-conserving category, using the
## appropriate complete-site denominator for each response.
combine_gc <- function(d) {
  d <- d[d$cat %in% c(0, 1), ]
  d %>% group_by(species, model, null, pi_total) %>%
    summarise(
      n_complete = sum(n_complete),
      sign_B2 = sum(sign_sumB2) / sum(n_complete),
      sign_abs = sum(sign_sumAbs) / sum(n_complete),
      null_sign_B2 = sum(null_sign_sumB2) / sum(n_complete),
      null_sign_abs = sum(null_sign_sumAbs) / sum(n_complete),
      lin_B2 = sum(lin_all_sumB2) / sum(lin_all_n),
      null_lin_B2 = sum(null_lin_all_sumB2) / sum(lin_all_n),
      .groups = "drop")
}
gc <- combine_gc(entries)
gc <- gc[gc$model == "human_2comp", ]
gc$class <- "GC-conserving"
gc$sign_meanB2 <- gc$sign_B2
gc$null_sign_meanB2 <- gc$null_sign_B2
ws <- entries[entries$cat == 2 & entries$model == "human_2comp", ]
ws$class <- "GC-changing"
b_dat <- rbind(
  gc[, c("species", "pi_total", "class", "sign_meanB2", "null_sign_meanB2")],
  ws[, c("species", "pi_total", "class", "sign_meanB2", "null_sign_meanB2")]
)
b_dat$class <- factor(b_dat$class, levels = c("GC-conserving", "GC-changing"))

## A: distribution of per-site |B_i| estimates. Combine A/T and C/G
## before normalizing each entry's histogram.
h <- hist_sign[hist_sign$model == "human_2comp", ]
h <- h %>% group_by(species, cat, null, bin) %>% summarise(n = sum(n), .groups = "drop")
gc_hist <- h[h$cat %in% c(0,1), ] %>%
  group_by(species, null, bin) %>% summarise(n = sum(n), .groups = "drop") %>%
  group_by(species, null) %>% mutate(frac = n / sum(n)) %>% ungroup()
ws_hist <- h[h$cat == 2, ] %>%
  group_by(species, null) %>% mutate(frac = n / sum(n)) %>% ungroup()
for (dat in list(gc_hist, ws_hist)) {
  sums <- dat %>% group_by(species, null) %>% summarise(total = sum(frac), .groups = "drop")
  stopifnot(all(is.finite(sums$total)), all(abs(sums$total - 1) < 1e-10))
}
hist_summary <- function(d) {
  d %>% filter(is.finite(frac)) %>% group_by(null, bin) %>%
    summarise(mid = median(frac), lo = quantile(frac, .25, na.rm = TRUE),
              hi = quantile(frac, .75, na.rm = TRUE), .groups = "drop")
}
pa_gc <- hist_summary(gc_hist)
pa_ws <- hist_summary(ws_hist)
pa_gc$class <- "GC-conserving"
pa_ws$class <- "GC-changing"
pa_dat <- rbind(pa_gc, pa_ws)
pa_dat$class <- factor(pa_dat$class, levels = c("GC-conserving", "GC-changing"))
pa <- ggplot(pa_dat, aes((bin + .5) / 20, mid, colour = factor(null),
                         fill = factor(null))) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = .12, colour = NA) +
  geom_line(linewidth = .65) +
  facet_wrap(~class, scales = "free_y") +
  scale_colour_manual(values = c("0" = "#162C3C", "1" = "grey55"),
                      labels = c("observed", "local permutation")) +
  scale_fill_manual(values = c("0" = "#162C3C", "1" = "grey55"),
                    labels = c("observed", "local permutation")) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, .25)) +
  labs(x = expression(paste("per-site directional exposure  ", abs(B[i]))),
       y = "fraction of sites", title = "A  Directional exposure") +
  theme_lewontin() +
  theme(legend.position = "bottom", strip.background = element_blank())

## B: W/S mean squared exposure against total core heterozygosity, with
## the local sign-permutation reference.
pb <- ggplot(b_dat, aes(pi_total, sign_meanB2)) +
  geom_segment(aes(xend = pi_total, yend = null_sign_meanB2),
               colour = "grey80", linewidth = .25) +
  geom_point(aes(y = null_sign_meanB2), colour = "grey65", size = .8,
             alpha = .65, stroke = 0) +
  geom_point(colour = CLADE_COL[["Fish"]], size = 1.1, alpha = .8, stroke = 0) +
  facet_wrap(~class, scales = "free_y", ncol = 1) +
  scale_x_log10(labels = label_log()) +
  labs(x = "core GC-changing heterozygosity", y = expression(mean(B[i]^2)),
       title = "B  Exposure against heterozygosity and local null") +
  theme_lewontin() +
  theme(strip.background = element_blank())

## C: the fraction of W/S variants whose local W allele sits on the
## GC-richer tract under the sign and linear responses.
ws_long <- rbind(
  data.frame(species = ws$species, pi_total = ws$pi_total,
             response = "sign", series = "observed",
             pct = 100 * ws$ws_sign_opposes_single),
  data.frame(species = ws$species, pi_total = ws$pi_total,
             response = "sign", series = "local permutation",
             pct = 100 * ws$null_ws_sign_opposes_single),
  data.frame(species = ws$species, pi_total = ws$pi_total,
             response = "linear", series = "observed",
             pct = 100 * ws$ws_linear_opposes_single),
  data.frame(species = ws$species, pi_total = ws$pi_total,
             response = "linear", series = "local permutation",
             pct = 100 * ws$null_ws_linear_opposes_single)
)
ws_long$response <- factor(ws_long$response, levels = c("sign", "linear"))
pc <- ggplot(ws_long, aes(pi_total, pct, colour = series)) +
  geom_point(size = .85, alpha = .55, stroke = 0) +
  facet_wrap(~response, scales = "free_y") +
  scale_x_log10(labels = label_log()) +
  scale_colour_manual(values = c(observed = "#162C3C",
                                 `local permutation` = "grey60"),
                      guide = "none") +
  labs(x = "core GC-changing heterozygosity",
       y = "W allele on the GC-richer tract (%)",
       title = "C  Opposition to the single-site direction") +
  theme_lewontin() +
  theme(strip.background = element_blank())

## D: exact run-local linear response under the four tract-length models.
lin <- entries[entries$cat %in% c(0,1,2), ]
lin <- lin %>% group_by(species, model) %>%
  summarise(pi_total = first(pi_total),
            lin_B2 = sum(lin_all_sumB2) / sum(lin_all_n), .groups = "drop")
human <- lin[lin$model == "human_2comp", c("species", "lin_B2")]
names(human)[2] <- "human_B2"
lin <- merge(lin, human, by = "species")
lin$ratio <- lin$lin_B2 / lin$human_B2
lin$model <- factor(lin$model,
                    levels = c("short_only","mean_only","long_shift","human_2comp"),
                    labels = c("short only", "mean-matched", "2% long", "human mixture"))
d_dat <- lin[lin$model != "human mixture", ]
leg <- data.frame(
  model = factor(c("short only", "mean-matched", "2% long"),
                 levels = levels(lin$model)),
  x = max(d_dat$pi_total, na.rm = TRUE),
  y = max(d_dat$ratio, na.rm = TRUE) * c(.98, .88, .78)
)
pd <- ggplot(d_dat, aes(pi_total, ratio, colour = model)) +
  geom_hline(yintercept = 1, linetype = "dotted", colour = "grey45") +
  geom_point(size = 1.0, alpha = .65, stroke = 0) +
  geom_text(data = leg, aes(x = x, y = y, label = model),
            hjust = 1, size = 2.1, show.legend = FALSE) +
  scale_x_log10(labels = label_log()) +
  scale_colour_manual(values = c("short only" = "#3288BD",
                                 "mean-matched" = "#66C2A5",
                                 "2% long" = "#D53E4F"),
                      guide = "none") +
  labs(x = "core GC-changing heterozygosity",
       y = expression(paste("mean squared linear exposure / human mixture")),
       title = "D  Tract-length sensitivity") +
  theme_lewontin()

fig <- (pa | pb) / (pc | pd)
save_fig(fig, "results/vgp500/v1/figs/fig05_exposure.pdf",
         width_mm = 180, height_mm = 150)
cat("wrote fig05_exposure\n")

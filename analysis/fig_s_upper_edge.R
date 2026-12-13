#!/usr/bin/env Rscript
# Supplementary upper-edge diagnostics: bin maxima/counts, free quantile
# slopes and leave-one-out sensitivity, alignment-set heights, and census
# threshold sensitivity. These were formerly crowded into main Figure 1.
source("analysis/theme_lewontin.R")
suppressPackageStartupMessages(library(dplyr))

d <- read_fig_data()
dc <- subset(d, has_census & !is.na(pi_total) & pi_total > 0)

bins <- read.delim("results/vgp500/v1/swdef_audit/edge_sensitivity/half_decade_bins.tsv",
                   sep = "\t", stringsAsFactors = FALSE)
bins <- bins[bins$sample == "screened_core_strict_above_1e4", ]
bins$nc <- 10^bins$x; bins$pi_max <- 10^bins$mx
bins$lab_y <- bins$pi_max * ifelse(seq_len(nrow(bins)) %% 2 == 0, 1.42, 1.15)
pa <- ggplot(dc, aes(nc, pi_total)) +
  geom_point(colour = "grey75", size = 0.7, alpha = 0.5, stroke = 0) +
  geom_point(data = bins, aes(nc, pi_max), shape = 23, size = 2,
             fill = "grey15", colour = "white", stroke = 0.25) +
  geom_text(data = bins, aes(nc, lab_y, label = n), vjust = 0,
            size = 1.9, colour = "grey25") +
  geom_hline(yintercept = 0.0165, linetype = "dashed", linewidth = 0.4,
             colour = "grey35") +
  annotate("text", x = min(dc$nc), y = 0.0175,
           label = "legacy maximum + margin", hjust = 0, size = 2.0,
           colour = "grey25") +
  scale_x_log10(labels = label_log()) +
  scale_y_log10(labels = label_log()) +
  labs(x = expression(paste("estimated census size ", italic(N)[c])),
       y = "core heterozygosity", title = "A  Eligible half-decade maxima") +
  theme_lewontin()

qs_all <- read.delim("results/vgp500/v1/swdef_audit/edge_sensitivity/quantile_slopes.tsv",
                     sep = "\t", stringsAsFactors = FALSE)
qs <- qs_all[qs_all$sample %in% c("all", "screened"), ]
qs$pct <- 100 * qs$quantile
loo <- read.delim("results/vgp500/v1/swdef_audit/edge_sensitivity/leave_one_out_q99.tsv",
                  sep = "\t", stringsAsFactors = FALSE)
loo_range <- range(loo$slope)
high_y <- qs_all$slope[qs_all$sample == "Nc>=1e7" &
                         abs(qs_all$quantile - 0.99) < 1e-8]
stopifnot(length(high_y) == 1)
lab_b <- data.frame(pct = 50, y = c(0.135, 0.125),
                    txt = c("all census", "screened"))
pb <- ggplot(qs, aes(pct, slope, linetype = sample)) +
  geom_hline(yintercept = 0, colour = "grey75", linewidth = 0.35) +
  geom_line(colour = "grey20", linewidth = 0.55) +
  geom_point(size = 1.5, colour = "grey20") +
  geom_errorbar(data = data.frame(pct = 99,
                                  ymin = loo_range[1], ymax = loo_range[2]),
                aes(x = pct, ymin = ymin, ymax = ymax), inherit.aes = FALSE,
                width = 0.35, colour = "grey20", linewidth = 0.45) +
  annotate("point", x = 99, y = high_y, size = 1.9, shape = 17) +
  geom_text(data = lab_b, aes(pct, y, label = txt), inherit.aes = FALSE,
            hjust = 0, size = 2.1, colour = "grey20") +
  annotate("text", x = 98.7, y = 0.052, label = "leave-one-out sensitivity",
           hjust = 1, size = 1.9, colour = "grey35") +
  annotate("text", x = 98.7, y = 0.104,
           label = ">= 1e7: q99", hjust = 1, size = 2.0) +
  scale_x_continuous(breaks = c(50, 90, 95, 97.5, 99),
                     labels = c("50%", "90%", "95%", "97.5%", "99%"),
                     limits = c(47, 101)) +
  scale_y_continuous(limits = c(-0.005, 0.15), breaks = seq(0, 0.15, 0.025)) +
  labs(x = "conditional quantile", y = "free log–log slope",
       title = "B  Slopes without an imposed asymptote") +
  theme_lewontin() +
  theme(axis.text.x = element_text(angle = 25, hjust = 1))

fit <- read.delim("results/vgp500/v1/swdef_audit/edge_sensitivity/alignment_height_fits.tsv",
                  sep = "\t", stringsAsFactors = FALSE)
long <- rbind(
  data.frame(dataset = fit$dataset, stratum = "total core",
             quantity = "fitted scale", value = fit$total_A),
  data.frame(dataset = fit$dataset, stratum = "total core",
             quantity = "observed maximum", value = fit$total_max),
  data.frame(dataset = fit$dataset, stratum = "GC-changing",
             quantity = "fitted scale", value = fit$ws_A),
  data.frame(dataset = fit$dataset, stratum = "GC-changing",
             quantity = "observed maximum", value = fit$ws_max)
)
long$dataset <- factor(long$dataset, levels = c("legacy", "current"))
long$quantity <- factor(long$quantity, levels = c("fitted scale", "observed maximum"))
pc <- ggplot(long, aes(dataset, value, group = quantity)) +
  geom_line(colour = "grey60", linewidth = 0.4) +
  geom_point(aes(shape = quantity), size = 2) +
  geom_text(aes(label = sprintf("%.3f%%", 100 * value)),
            vjust = -0.9, size = 1.85) +
  facet_wrap(~stratum, scales = "free_y") +
  scale_y_log10(breaks = scales::breaks_log(n = 4),
                labels = function(x) sprintf("%.2g%%", 100 * x)) +
  scale_shape_manual(values = c("fitted scale" = 16, "observed maximum" = 17)) +
  labs(x = NULL, y = "heterozygosity", title = "C  Same 274 species, two alignments") +
  theme_lewontin() +
  theme(strip.background = element_blank(), strip.text = element_text(size = 7),
        legend.position = "bottom")

thr <- read.delim("results/vgp500/v1/swdef_audit/edge_sensitivity/threshold_sensitivity.tsv",
                  sep = "\t", stringsAsFactors = FALSE)
thr <- thr[thr$cutoff > 0 & thr$n >= 20 & thr$quantile %in% c(.9, .99), ]
thr$quantile <- factor(thr$quantile, levels = c(.9, .99),
                       labels = c("q90", "q99"))
thr$sample <- factor(thr$sample, levels = c("all", "screened"))
pd <- ggplot(thr, aes(cutoff, slope, colour = sample, linetype = quantile,
                      group = interaction(sample, quantile))) +
  geom_hline(yintercept = 0, colour = "grey75", linewidth = 0.35) +
  geom_line(linewidth = 0.5) +
  geom_point(size = 1.1) +
  scale_x_log10(labels = label_log()) +
  scale_colour_manual(values = c(all = "grey20", screened = "#0b6e62")) +
  labs(x = expression(paste("census threshold ", italic(N)[c] >= x)),
       y = "free log–log slope", title = "D  Census-threshold sensitivity") +
  theme_lewontin() +
  theme(legend.position = "bottom")

fig <- (pa | pb) / (pc | pd)
save_fig(fig, "results/vgp500/v1/figs/fig_s_upper_edge.pdf",
         width_mm = 180, height_mm = 180)
cat("wrote fig_s_upper_edge\n")

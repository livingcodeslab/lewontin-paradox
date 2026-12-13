#!/usr/bin/env Rscript
# Fig 1 -- the empirical upper edge and the checks that do not impose an
# asymptote. A: census-diversity cloud with eligible observed bin maxima.
# B: free conditional-quantile slopes with leave-one-out sensitivity.
# C: upper-quantile heights in the two alignment sets, on shared species.
source("analysis/theme_lewontin.R")

d   <- read_fig_data()
dc  <- subset(d, has_census & !is.na(pi_total) & pi_total > 0)
L   <- 0.0165
CEIL_CENTRAL_WS <- 0.0071

## retain the original total-face quantile fit for the supplementary table
UD <- 10^seq(-13.5, -3, length.out = 30000)
fit_ceiling <- function(tau) {
  f <- 4 * dc$nc %o% rep(1, length(UD)) * 1e-8 /
       (1 + 4 * dc$nc %o% UD)
  y <- dc$pi_total; w <- log10(dc$nc); w <- w / sum(w)
  res <- y - f
  loss <- colSums(w * pmax(tau * res, (tau - 1) * res))
  ud <- UD[which.min(loss)]
  c(u_delta = ud, A = 1e-8 / ud)
}
tau_tab <- data.frame(tau = c(0.5, 0.6, 0.7, 0.8, 0.9, 0.95, 0.99))
tau_tab <- cbind(tau_tab, t(vapply(tau_tab$tau, fit_ceiling,
                                   c(u_delta = 0, A = 0))))
write.table(tau_tab, "results/vgp500/v1/swdef_audit/ceiling_total_quantile_fit.tsv",
            sep = "\t", row.names = FALSE, quote = FALSE)

## ---- A: observation + observed semi-decade maxima ----------------------
bins <- read.delim("results/vgp500/v1/swdef_audit/edge_sensitivity/half_decade_bins.tsv",
                    sep = "\t", stringsAsFactors = FALSE)
bins <- bins[bins$sample == "screened_core_strict_above_1e4", ]
bins$nc <- 10^bins$x; bins$pi_max <- 10^bins$mx
lbl <- dc[dc$species_short %in% c("Spea bombifrons", "Electrona antarctica"), ]

pa <- ggplot(dc, aes(nc, pi_total)) +
  geom_point(aes(colour = clade), size = 1.05, alpha = 0.55, stroke = 0) +
  geom_point(data = bins, aes(nc, pi_max), shape = 23, size = 2.0,
             fill = "grey15", colour = "white", stroke = 0.25) +
  geom_text(data = bins, aes(nc, pi_max, label = n), vjust = -0.85,
            size = 1.9, colour = "grey25") +
  geom_hline(yintercept = L, linetype = "dashed", linewidth = 0.45,
             colour = "grey35") +
  annotate("text", x = min(dc$nc), y = L * 1.10, label = "L = 0.0165",
           hjust = 0, size = 2.1, colour = "grey25") +
  geom_text(data = lbl, aes(label = species_short,
                            hjust = ifelse(grepl("Electrona", species_short), 1.10, -0.08)),
            vjust = -0.7, size = 2.1, colour = "grey15", show.legend = FALSE) +
  scale_x_log10(labels = label_log(), expand = expansion(mult = c(0.03, 0.14))) +
  scale_y_log10(labels = label_log()) +
  clade_scale +
  coord_cartesian(clip = "off") +
  labs(x = expression(paste("actual census size ", italic(N)[c])),
       y = expression(paste("core within-individual heterozygosity ", pi)),
       title = "A  The observed upper edge") +
  theme_lewontin()

## ---- B: free quantile slopes -------------------------------------------
qs_all <- read.delim("results/vgp500/v1/swdef_audit/edge_sensitivity/quantile_slopes.tsv",
                      sep = "\t", stringsAsFactors = FALSE)
qs <- qs_all[qs_all$sample %in% c("all", "screened"), ]
high_y <- qs_all$slope[qs_all$sample == "Nc>=1e7" &
                         abs(qs_all$quantile - 0.99) < 1e-8]
stopifnot(length(high_y) == 1)
loo <- read.delim("results/vgp500/v1/swdef_audit/edge_sensitivity/leave_one_out_q99.tsv",
                   sep = "\t", stringsAsFactors = FALSE)
loo_range <- range(loo$slope)
lab_b <- data.frame(tau = 0.5, y = c(0.135, 0.125),
                    txt = c("all census", "screened"))
pb <- ggplot(qs, aes(quantile, slope, linetype = sample)) +
  geom_hline(yintercept = 0, colour = "grey75", linewidth = 0.35) +
  geom_line(colour = "grey20", linewidth = 0.55) +
  geom_point(size = 1.4, colour = "grey20") +
  geom_errorbar(data = data.frame(quantile = 0.99,
                                  ymin = loo_range[1], ymax = loo_range[2]),
                aes(x = quantile, ymin = ymin, ymax = ymax), inherit.aes = FALSE,
                width = 0.008, colour = "grey20", linewidth = 0.45) +
  annotate("point", x = 0.99, y = high_y, size = 1.8, shape = 17) +
  geom_text(data = lab_b, aes(tau, y, label = txt), inherit.aes = FALSE,
            hjust = 0, size = 2.1, colour = "grey20") +
  annotate("text", x = 0.99, y = 0.047, label = "leave-one-out range",
           hjust = 1, size = 1.9, colour = "grey35") +
  annotate("text", x = 0.965, y = 0.092, label = "Nc >= 1e7",
           hjust = 0, size = 2.0, colour = "grey20") +
  scale_x_continuous(breaks = c(0.5, 0.9, 0.95, 0.975, 0.99),
                     limits = c(0.47, 1.04), expand = c(0, 0)) +
  scale_y_continuous(limits = c(-0.005, 0.15), breaks = seq(0, 0.15, 0.025),
                     expand = c(0, 0)) +
  labs(x = "conditional quantile", y = "free slope of log10 core π",
       title = "B  Slopes without an imposed asymptote") +
  theme_lewontin()

## ---- C: alignment-set sensitivity --------------------------------------
fit <- read.delim("results/vgp500/v1/swdef_audit/edge_sensitivity/alignment_height_fits.tsv",
                   sep = "\t", stringsAsFactors = FALSE)
long <- rbind(
  data.frame(dataset = fit$dataset, stratum = "total core",
             A = fit$total_A, observed = fit$total_max),
  data.frame(dataset = fit$dataset, stratum = "GC-changing",
             A = fit$ws_A, observed = fit$ws_max))
long$dataset <- factor(long$dataset, levels = c("legacy", "current"))
long$stratum <- factor(long$stratum, levels = c("total core", "GC-changing"))
pc <- ggplot(long, aes(dataset, A, group = stratum)) +
  geom_line(colour = "grey55", linewidth = 0.45) +
  geom_point(size = 1.8, shape = 16) +
  geom_point(aes(y = observed), shape = 17, size = 1.8) +
  geom_text(aes(label = sprintf("%.4f", A)), vjust = -0.9, size = 1.9) +
  geom_text(aes(y = observed, label = sprintf("%.4f", observed)),
            vjust = 1.5, size = 1.9, colour = "grey35") +
  facet_wrap(~stratum, scales = "free_y") +
  scale_y_log10(labels = label_log()) +
  labs(x = NULL, y = "heterozygosity", title = "C  Same species, two alignment sets") +
  theme_lewontin() + theme(strip.background = element_blank(),
                           strip.text = element_text(size = 7))

fig <- (pa / (pb | pc)) + plot_layout(heights = c(1, 1), guides = "collect") &
  theme(legend.position = "bottom", legend.direction = "horizontal",
        legend.spacing.x = unit(1.5, "mm"))
save_fig(fig, "results/vgp500/v1/figs/fig01_plateau.pdf", width_mm = 180,
         height_mm = 200)
cat("wrote fig01_plateau: observed bins, free slopes, alignment sensitivity\n")

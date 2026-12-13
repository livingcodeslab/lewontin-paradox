#!/usr/bin/env Rscript
# Fig 1 -- Lewontin's Plateau: the observed census/diversity plane and a
# descriptive rising/saturating scale fitted to its upper conditional
# quantile. One full-width panel; the molecular W/S model lives in Fig. 3.
source("analysis/theme_lewontin.R")

d  <- read_fig_data()
dc <- subset(d, has_census & !is.na(pi_total) & pi_total > 0)
MU <- 1e-8

## Keep the total-face tau sweep for supplementary diagnostics, but draw only
## the tau = 0.99 descriptive curve in the main figure.
UD <- 10^seq(-13.5, -3, length.out = 30000)
fit_ceiling <- function(tau) {
  f <- 4 * dc$nc %o% rep(1, length(UD)) * MU /
       (1 + 4 * dc$nc %o% UD)
  y <- dc$pi_total
  w <- log10(dc$nc); w <- w / sum(w)
  res <- y - f
  loss <- colSums(w * pmax(tau * res, (tau - 1) * res))
  ud <- UD[which.min(loss)]
  c(u_delta = ud, A = MU / ud)
}
tau_tab <- data.frame(tau = c(0.5, 0.6, 0.7, 0.8, 0.9, 0.95, 0.99))
tau_tab <- cbind(tau_tab, t(vapply(tau_tab$tau, fit_ceiling,
                                   c(u_delta = 0, A = 0))))
write.table(tau_tab, "results/vgp500/v1/swdef_audit/ceiling_total_quantile_fit.tsv",
            sep = "\t", row.names = FALSE, quote = FALSE)
fit <- fit_ceiling(0.99)
A <- unname(fit["A"])
ud <- unname(fit["u_delta"])
curve <- function(x) 4 * MU * x / (1 + 4 * MU * x / A)
half_x <- A / (4 * MU)
above <- mean(dc$pi_total > curve(dc$nc))
write.table(data.frame(n = nrow(dc), mu = MU, A = A, u_delta = ud,
                       half_height_nc = half_x, fraction_above = above,
                       n_below_1e4 = sum(dc$nc < 1e4),
                       n_below_1e4_above = sum(dc$nc < 1e4 & dc$pi_total > curve(dc$nc)),
                       n_above_1e7 = sum(dc$nc >= 1e7),
                       n_above_1e7_above = sum(dc$nc >= 1e7 & dc$pi_total > curve(dc$nc))),
            "results/vgp500/v1/swdef_audit/fig01_curve.tsv",
            sep = "\t", row.names = FALSE, quote = FALSE)

xl <- 10^seq(log10(min(dc$nc)), log10(max(dc$nc)), length.out = 500)
curve_d <- data.frame(nc = xl, y = curve(xl))
lbl <- data.frame(
  species_short = c("Spea bombifrons", "Electrona antarctica"),
  nc = c(5.5e5, 8.83e12),
  pi = c(0.016427, 0.014966),
  tx = c(1.8e5, 2.2e12),
  ty = c(0.0255, 0.0255),
  vy = c(0.0227, 0.0227),
  census = c("550,000", "8.83 × 10¹²")
)
lbl$value <- sprintf("%.2f%% · %s", 100 * lbl$pi, lbl$census)

p <- ggplot(dc, aes(nc, pi_total)) +
  geom_line(data = curve_d, aes(nc, y), colour = "grey15",
            linewidth = 0.9, inherit.aes = FALSE) +
  geom_point(aes(colour = clade), size = 1.15, alpha = 0.58, stroke = 0) +
  geom_segment(data = lbl, aes(x = nc, xend = tx, y = pi, yend = ty * 0.91),
               colour = "grey35", linewidth = 0.3, inherit.aes = FALSE) +
  geom_text(data = lbl, aes(tx, ty, label = species_short),
            fontface = "italic", size = 2.6, colour = "grey15",
            hjust = 0, inherit.aes = FALSE) +
  geom_text(data = lbl, aes(tx, vy, label = value),
            size = 2.35, colour = "grey15", hjust = 0, inherit.aes = FALSE) +
  annotate("text", x = 2.5e11, y = 0.0183,
           label = "Fitted upper scale ≈ 1.5%", hjust = 1,
           size = 2.5, colour = "grey15") +
  scale_x_log10(labels = label_log(),
                expand = expansion(mult = c(0.03, 0.12))) +
  scale_y_log10(breaks = c(0.001, 0.002, 0.005, 0.01, 0.02),
                labels = c("0.1%", "0.2%", "0.5%", "1%", "2%")) +
  clade_scale +
  coord_cartesian(clip = "off") +
  labs(x = expression(paste("estimated census size ", italic(N)[c])),
       y = "core heterozygosity (% of aligned columns)") +
  theme_lewontin() +
  theme(legend.position = "bottom", legend.direction = "horizontal")

save_fig(p, "results/vgp500/v1/figs/fig01_plateau.pdf",
         width_mm = 180, height_mm = 105)
cat(sprintf("wrote fig01_plateau: A=%.5f, half-height Nc=%.0f, above=%d/%d\n",
            A, half_x, sum(dc$pi_total > curve(dc$nc)), nrow(dc)))

#!/usr/bin/env Rscript
# Fig S18 -- quantitative phase-reversal opportunity from the observed spacing
# of heterozygotes. For every GC-conserving variant in a species, vc_count_tract
# records the nearest GC-changing neighbour on each side. With K(d) the
# probability that a tract covering the focal site also covers a site d bp away,
# K(a) + K(b) - K(a+b) is the probability that it carries at least one W/S
# mismatch. The histogram pass keeps any tract-length model applicable here.
source("analysis/theme_lewontin.R")

QFILE <- "results/vgp500/v1/swdef_audit/tract_opportunity.tsv"
q <- read.delim(QFILE, sep = "\t", stringsAsFactors = FALSE)

tract_models <- list(
  human_2comp = list(f = c(0.99475, 0.00525), m = c(16.9, 724.7)),
  short_only  = list(f = 1, m = 16.9),
  mean_only   = list(f = 1, m = 20.6),
  long_shift  = list(f = c(0.98, 0.02), m = c(16.9, 724.7))
)
model_lab <- c(human_2comp = "human two-component",
               short_only = "short component only",
               mean_only = "mean-matched geometric",
               long_shift = "2% long component")
random_opportunity <- function(rho, model) {
  f <- model$f; m <- model$m; EL <- sum(f * m)
  w <- f * m / EL; lq <- log1p(-1 / m)
  vapply(rho, function(r) {
    z <- lq / (r - lq)
    1 - sum(w * z^2)
  }, 0)
}

q <- q[is.finite(q$core_human_2comp), ]
med <- median(q$core_human_2comp)
pa <- ggplot(q, aes(core_human_2comp)) +
  geom_histogram(bins = 28, fill = "grey65", colour = "white", linewidth = 0.2) +
  geom_vline(xintercept = med, linetype = "dashed", linewidth = 0.45,
             colour = "grey20") +
  annotate("text", x = med + 0.02, y = Inf, label = "core median",
           hjust = 0, vjust = 1.5, size = 2.1, colour = "grey20") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.02))) +
  coord_cartesian(xlim = c(0, 1)) +
  labs(x = "P(tract also carries a W/S mismatch | focal covered)",
       y = "species", title = "A  Core tract-sharing opportunity") +
  theme_lewontin()

long <- do.call(rbind, lapply(names(tract_models), function(nm)
  rbind(data.frame(model = model_lab[[nm]], compartment = "all-site", q = q[[nm]]),
        data.frame(model = model_lab[[nm]], compartment = "core", q = q[[paste0("core_", nm)]]))))
long$label <- factor(paste(long$model, long$compartment, sep = "\n"),
                     levels = as.vector(t(outer(model_lab[c("short_only",
                       "mean_only", "human_2comp", "long_shift")],
                       c("all-site", "core"), paste, sep = "\n"))))
pb <- ggplot(long, aes(label, q, fill = compartment)) +
  geom_boxplot(width = 0.62, colour = "grey25", outlier.size = 0.4,
               linewidth = 0.3, show.legend = FALSE) +
  scale_fill_manual(values = c("all-site" = "grey82", "core" = CLADE_COL[["Fish"]])) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = NULL, y = "tract-sharing opportunity",
       title = "B  All-site and core sensitivity") +
  theme_lewontin() + theme(axis.text.x = element_text(angle = 30, hjust = 1))

## Species for which the shared figure table supplies a W/S density.
pc_dat <- q[is.finite(q$pi_ch_core) & q$pi_ch_core > 0, ]
pc_dat$clade <- factor(pc_dat$clade, levels = CLADE_ORDER)
curve <- data.frame(pi_ch_core = 10^seq(log10(min(pc_dat$pi_ch_core)),
                                        log10(max(pc_dat$pi_ch_core)), length.out = 200))
curve$q <- random_opportunity(curve$pi_ch_core, tract_models$human_2comp)
pc <- ggplot(pc_dat, aes(pi_ch_core, core_human_2comp)) +
  geom_line(data = curve, aes(pi_ch_core, q), inherit.aes = FALSE,
            colour = "grey20", linewidth = 0.55) +
  annotate("text", x = max(curve$pi_ch_core), y = 0.06,
            label = "core random-spacing reference", hjust = 1, size = 2.1,
            colour = "grey20") +
  geom_point(aes(colour = clade), size = 1.05, alpha = 0.7, stroke = 0) +
  scale_x_log10(labels = label_log()) +
  scale_y_continuous(limits = c(0, 1)) +
  clade_scale +
  labs(x = expression(paste("core GC-changing heterozygosity ", pi[ch])),
       y = "core tract-sharing opportunity",
       title = "C  Core opportunity vs the like-for-like random reference") +
  theme_lewontin()

fig <- (pa | pb) / pc + plot_layout(heights = c(1, 1.15), guides = "collect") &
  theme(legend.position = "bottom", legend.direction = "horizontal")
save_fig(fig, "results/vgp500/v1/figs/fig18_tract_opportunity.pdf",
         width_mm = 180, height_mm = 150)
cat(sprintf("wrote fig18_tract_opportunity.pdf (%d species; core reference n=%d)\n",
            nrow(q), nrow(pc_dat)))

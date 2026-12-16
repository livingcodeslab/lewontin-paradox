#!/usr/bin/env Rscript
# Supplementary tract controls: all-window/core comparison and alternative
# tract-length models. The main figure retains only the core human mixture.
source("analysis/theme_lewontin.R")
q <- read.delim("results/vgp500/v1/swdef_audit/tract_opportunity.tsv",
                sep = "\t", stringsAsFactors = FALSE)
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

q_plot <- q[is.finite(q$human_2comp) & is.finite(q$core_human_2comp), ]
pa <- ggplot(q_plot, aes(human_2comp, core_human_2comp)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", colour = "grey45") +
  geom_point(size = 0.8, alpha = 0.45, colour = CLADE_COL[["Fish"]], stroke = 0) +
  annotate("text", x = 0.06, y = 0.94,
           label = sprintf("medians: all %.3f · core %.3f",
                           median(q$human_2comp), median(q$core_human_2comp,
                                                         na.rm = TRUE)),
           hjust = 0, size = 2.2) +
  scale_x_continuous(limits = c(0, 1)) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = "all-window opportunity", y = "core opportunity",
       title = "A  Tract sharing in all windows and in the core") +
  theme_lewontin()

long <- do.call(rbind, lapply(names(tract_models), function(nm)
  rbind(data.frame(model = model_lab[[nm]], compartment = "all-site", q = q[[nm]]),
        data.frame(model = model_lab[[nm]], compartment = "core",
                   q = q[[paste0("core_", nm)]]))))
long <- long[is.finite(long$q), ]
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
       title = "B  Tract-length models and compartments") +
  theme_lewontin() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig <- pa | pb
save_fig(fig, "results/vgp500/v1/figs/fig_s_tract_sensitivity.pdf",
         width_mm = 180, height_mm = 95)
cat("wrote fig_s_tract_sensitivity\n")

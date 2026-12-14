#!/usr/bin/env Rscript
# Supplementary reinforcement of the focal S allele by neighboring GC
# alleles, after removing the focal W contribution from the linear
# response. Assembly-class distributions, heterozygosity trend,
# tract-model sensitivity and complete-site eligibility.
source("analysis/theme_lewontin.R")
suppressPackageStartupMessages({library(dplyr)})

dir <- "results/vgp500/v1/phase2_pilot/reinforcement"
e <- read.delim(file.path(dir, "reinforcement_entries.tsv"),
                stringsAsFactors = FALSE)
s <- read.delim(file.path(dir, "reinforcement_summary.tsv"),
                stringsAsFactors = FALSE)
cls_levels <- c("haplotype_labelled", "pseudohaplotype", "other")
cls_labels <- c("haplotype-labelled", "pseudohaplotype", "other")
cls_cols <- c("haplotype-labelled" = "#246A9C",
              "pseudohaplotype" = "#147860",
              "other" = "#BD4632")
e$assembly_class <- factor(e$assembly_class, levels = cls_levels,
                           labels = cls_labels)
s$assembly_class <- factor(s$assembly_class, levels = cls_levels,
                           labels = cls_labels)

h <- e %>% filter(model == "human_2comp", eligibility == "all")
counts <- h %>% group_by(assembly_class) %>%
  summarise(label = sprintf("%d / %d positive", sum(delta > 0), n()),
            .groups = "drop")
pa <- ggplot(h, aes(delta, colour = assembly_class,
                    fill = assembly_class)) +
  geom_vline(xintercept = 0, linetype = "dotted", colour = "grey45") +
  geom_density(alpha = .14, linewidth = .6) +
  geom_text(data = counts, aes(x = Inf, y = Inf, label = label),
            hjust = 1.08, vjust = 1.5, size = 2.6, show.legend = FALSE) +
  facet_wrap(~assembly_class, scales = "free_y") +
  scale_x_continuous(breaks=seq(0,.08,.02),labels=label_number(accuracy=.01)) +
  scale_y_continuous(expand=expansion(mult=c(0,.28))) +
  scale_colour_manual(values = cls_cols, guide = "none") +
  scale_fill_manual(values = cls_cols, guide = "none") +
  labs(x = "reinforcement contrast (weighted GC bases)",
       y = "density", title = "A  Paired reinforcement contrasts") +
  theme_lewontin(9) +
  theme(strip.background = element_blank())

hb <- h %>% filter(is.finite(pi_ch_core))
pb <- ggplot(hb, aes(pi_ch_core, delta, colour = assembly_class)) +
  geom_hline(yintercept = 0, linetype = "dotted", colour = "grey45") +
  geom_point(size = .7, alpha = .45, stroke = 0) +
  facet_wrap(~assembly_class) +
  scale_x_log10(breaks=10^seq(-6,-2,2),labels = label_log()) +
  scale_colour_manual(values = cls_cols, guide = "none") +
  labs(x = "core GC-changing heterozygosity", y = "reinforcement contrast",
       title = "B  Reinforcement against heterozygosity") +
  theme_lewontin(9) +
  theme(strip.background = element_blank())

model_lab <- c(human_2comp = "human mixture", short_only = "short only",
               mean_only = "mean-matched", long_shift = "2% long")
sc <- s %>% filter(subgroup == "all", eligibility == "all") %>%
  mutate(model = factor(model, levels = names(model_lab),
                        labels = model_lab))
pc <- ggplot(sc, aes(model, median_delta, colour = assembly_class,
                     group = assembly_class)) +
  geom_hline(yintercept = 0, linetype = "dotted", colour = "grey45") +
  geom_line(linewidth = .55, alpha = .8) +
  geom_point(size = 1.4) +
  scale_colour_manual(values = cls_cols,
                      labels = cls_labels, name = NULL) +
  labs(x = NULL, y = "median paired contrast",
       title = "C  Tract-length-model sensitivity") +
  theme_lewontin(9) +
  theme(axis.text.x = element_text(angle = 25, hjust = 1),
        legend.position = "bottom")

keys <- c("assembly_class","species","delta")
wide <- merge(h[keys],subset(e, model=="human_2comp" & eligibility=="complete")[keys],
              by=keys[1:2],suffixes=c(".all",".complete"))
stopifnot(nrow(h)==nrow(wide),!anyDuplicated(wide[keys[1:2]]))
wide$all <- wide$delta.all
wide$complete <- wide$delta.complete
lim <- range(c(wide$all,wide$complete),finite=TRUE)
pd <- ggplot(wide, aes(all, complete, colour = assembly_class)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted",
              colour = "grey45") +
  geom_hline(yintercept = 0, linetype = "dotted", colour = "grey70") +
  geom_vline(xintercept = 0, linetype = "dotted", colour = "grey70") +
  geom_point(size = .75, alpha = .45, stroke = 0) +
  coord_fixed(xlim=lim,ylim=lim) +
  scale_colour_manual(values = cls_cols, guide = "none") +
  labs(x = "all callable sites",
       y = "matched complete sites",
       title = "D  Complete-site sensitivity") +
  theme_lewontin(9) +
  theme(strip.background = element_blank())

fig <- (pa / pb / (pc | pd)) + plot_layout(heights=c(1,1,1.3),guides="collect") &
  theme(legend.position="bottom",plot.title=element_text(face="bold"))
save_fig(fig, "results/vgp500/v1/figs/figS_reinforcement.pdf",
         width_mm = 180, height_mm = 200)
cat("wrote figS_reinforcement\n")

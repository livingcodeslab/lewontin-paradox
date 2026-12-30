#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(ggplot2);library(dplyr);library(patchwork);library(tidyr)})
source("analysis/theme_lewontin.R")
set.seed(20261229)
out <- "analysis/biological_plateau_stage2"
cap <- 0.01643
status_cols <- c(supported="#1b9e77", excluded="#d95f02", unresolved="#7570b3")
scen_order <- c("permanent_g0.014","permanent_g0.05","permanent_g0.178",
                "sw_g0.05_half","sw_g0.05_full","sw_g0.178_half","sw_g0.178_full")
scen_cols <- c("permanent_g0.014"="#1b9e77","permanent_g0.05"="#d95f02",
               "permanent_g0.178"="#7570b3","sw_g0.05_half"="#66a61e",
               "sw_g0.05_full"="#e6ab02","sw_g0.178_half"="#e7298a",
               "sw_g0.178_full"="#a6761d")

sm <- read.delim(file.path(out,"stage2_grid_classifications.tsv"), stringsAsFactors=FALSE)
stopifnot(nrow(sm) == 608, all(scen_order %in% unique(sm$scenario)),
          !anyNA(sm$primary_status), !anyNA(sm$T_max_hi), !anyNA(sm$T_large_census))
sm$scenario <- factor(sm$scenario, levels=rev(scen_order))
sc <- sm %>% count(scenario, primary_status)
stopifnot(sum(sc$n) == nrow(sm))
pA <- ggplot(sc, aes(x=scenario, y=n, fill=primary_status)) +
  geom_col(width=.7) + coord_flip() +
  scale_fill_manual(values=status_cols, name="Primary") +
  labs(x=NULL, y="Grid cases", title="A  Finite-population classifications") + theme_lewontin()

pB <- ggplot(sm, aes(x=T_large_census, y=T_max_hi, colour=primary_status)) +
  geom_hline(yintercept=cap, colour="#cc3333", linetype="dotted", linewidth=.4) +
  geom_vline(xintercept=cap, colour="#cc3333", linetype="dotted", linewidth=.4) +
  geom_point(size=.75, alpha=.65) +
  scale_x_log10() + scale_y_log10() +
  scale_colour_manual(values=status_cols, guide="none") +
  labs(x="High-census T∞", y="Finite max T upper envelope",
       title="B  High-census vs finite interval") + theme_lewontin()

cs <- read.delim(file.path(out,"stage2_coupling_sensitivity.tsv"), stringsAsFactors=FALSE)
cs$status <- factor(cs$status, levels=names(status_cols))
csx <- cs %>% count(coupling_scale, status)
stopifnot(nrow(cs) == 608*7, !anyNA(cs$coupling_scale))
pC <- ggplot(csx, aes(x=coupling_scale, y=n, colour=status)) +
  geom_line(linewidth=.55) + geom_point(size=.9) +
  scale_x_continuous(trans="pseudo_log", breaks=c(0,1,10,100,1000),
                     labels=c("0","1","10","100","1000")) +
  scale_colour_manual(values=status_cols, name="Status") +
  labs(x="Coupling-envelope scale (coherent denominator-aware)", y="Grid cases",
       title="C  Coupling-envelope sensitivity") + theme_lewontin() +
  theme(legend.position="none")

supp <- sm %>% filter(primary_status=="supported")
stopifnot(nrow(supp) > 0, all(is.finite(supp$critical_support_loss_scale)))
pD <- ggplot(supp, aes(x=scenario, y=critical_support_loss_scale)) +
  geom_hline(yintercept=1, colour="#cc3333", linetype="dotted", linewidth=.4) +
  geom_boxplot(width=.55, outlier.size=.7, linewidth=.3, fill="#1b9e77", alpha=.6) +
  scale_y_log10() + coord_flip() +
  labs(x=NULL, y="Critical support-loss scale", title="D  Critical envelope scales") +
  theme_lewontin()
fig1 <- (pA | pB) / (pC | pD) + plot_layout(guides="collect") +
  plot_annotation(theme=theme(legend.position="bottom"))
save_fig(fig1, file.path(out,"figures/fig_stage2_grid.pdf"), width_mm=180, height_mm=150)

mx <- read.delim(file.path(out,"stage2_mixture_summary.tsv"), stringsAsFactors=FALSE)
prof <- read.delim(file.path(out,"stage2_mixture_baseline_profile.tsv"), stringsAsFactors=FALSE)
prof$joint_feasible <- as.logical(prof$joint_feasible)
stopifnot(nrow(mx) == 608, all(scen_order %in% unique(mx$scenario)),
          !anyNA(mx$f_comp_pbg0_max), !anyNA(mx$const_T_bg_allowed_max_pbg0),
          nrow(prof) == 201, all(prof$joint_feasible))
mx$scenario <- factor(mx$scenario, levels=scen_order)
prof$scenario <- factor(prof$scenario, levels=scen_order)
pMA <- ggplot(mx, aes(x=const_T_bg_allowed_at_fmax_pbg0,
                      y=const_T_bg_allowed_max_pbg0, colour=scenario)) +
  geom_abline(slope=1, intercept=0, colour="grey40", linetype="dashed", linewidth=.4) +
  geom_hline(yintercept=0, colour="#cc3333", linetype="dotted", linewidth=.35) +
  geom_vline(xintercept=0, colour="#cc3333", linetype="dotted", linewidth=.35) +
  geom_point(size=.7, alpha=.6) +
  scale_colour_manual(values=scen_cols, name=NULL) +
  labs(x="Ceiling at f_max", y="Max over full permitted f interval",
       title="A  Background ceiling: interval vs endpoint") + theme_lewontin()

pMB <- ggplot(prof, aes(x=f)) +
  geom_line(aes(y=c_T_max), colour="#7570b3", linewidth=.65) +
  geom_point(aes(y=c_T_max), colour="#7570b3", size=.35) +
  geom_hline(yintercept=cap, colour="#cc3333", linetype="dotted", linewidth=.4) +
  labs(x="Copying fraction f (p_bg=0)", y="Allowed background diversity",
       title="B  Baseline ceiling over permitted f") + theme_lewontin()

sx0 <- mx %>% filter(scaled_neutral_s_max_pbg0 > 0)
pMC <- ggplot(sx0, aes(x=scenario, y=scaled_neutral_s_max_pbg0, fill=scenario)) +
  geom_boxplot(width=.55, outlier.size=.5, linewidth=.3) +
  geom_hline(yintercept=0.01, colour="#cc3333", linetype="dotted", linewidth=.4) +
  geom_hline(yintercept=1, colour="#cc3333", linetype="dashed", linewidth=.35) +
  scale_y_log10() + coord_flip() +
  scale_fill_manual(values=scen_cols, guide="none") +
  labs(x=NULL, y="Max neutral scale s (elasticity retained)",
       title="C  Suppressed neutral background",
       subtitle=sprintf("%d/608 feasible (s>0); %d omitted; none reaches s=1", nrow(sx0), 608L - nrow(sx0))) + theme_lewontin()

mx$scenario <- factor(mx$scenario, levels=scen_order)
pMD <- ggplot(mx, aes(x=scenario, y=high_census_T_agg_hi_at_fhi_pbg0, fill=scenario)) +
  geom_hline(yintercept=cap, colour="#cc3333", linetype="dotted", linewidth=.4) +
  geom_jitter(width=.18, height=0, size=.55, alpha=.55) +
  scale_y_log10() + coord_flip() +
  scale_fill_manual(values=scen_cols, guide="none") +
  labs(x=NULL, y="High-census T_agg at f_hi",
       title="D  High-census asymptotic mixture") + theme_lewontin()

fig2 <- (pMA | pMB) / (pMC | pMD) + plot_layout(guides="collect") +
  plot_annotation(theme=theme(legend.position="bottom"))
save_fig(fig2, file.path(out,"figures/fig_stage2_mixture.pdf"), width_mm=180, height_mm=150)

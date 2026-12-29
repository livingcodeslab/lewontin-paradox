#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(ggplot2);library(dplyr);library(patchwork);library(tidyr)})
source("analysis/theme_lewontin.R")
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
  labs(x="High-census limit T∞", y="Finite-interval max T upper envelope",
       title="B  High-census vs finite-population ceiling") + theme_lewontin()

cs <- read.delim(file.path(out,"stage2_coupling_sensitivity.tsv"), stringsAsFactors=FALSE)
cs$status <- factor(cs$status, levels=names(status_cols))
csx <- cs %>% count(coupling_scale, status)
stopifnot(nrow(cs) == 608*7, !anyNA(cs$coupling_scale))
pC <- ggplot(csx, aes(x=coupling_scale, y=n, colour=status)) +
  geom_line(linewidth=.55) + geom_point(size=.9) +
  scale_x_continuous(trans="pseudo_log", breaks=c(0,1,10,100,1000),
                     labels=c("0","1","10","100","1000")) +
  scale_colour_manual(values=status_cols, name="Status") +
  labs(x="Coupling-envelope scale", y="Grid cases",
       title="C  Coupling-envelope sensitivity") + theme_lewontin() +
  theme(legend.position="none")

supp <- sm %>% filter(primary_status=="supported")
if (nrow(supp) > 0) {
  pD <- ggplot(supp, aes(x=scenario, y=critical_support_loss_scale)) +
    geom_hline(yintercept=1, colour="#cc3333", linetype="dotted", linewidth=.4) +
    geom_boxplot(width=.55, outlier.size=.7, linewidth=.3, fill="#1b9e77", alpha=.6) +
    scale_y_log10() + coord_flip() +
    labs(x=NULL, y="Critical support-loss scale", title="D  Critical envelope scales") +
    theme_lewontin()
} else {
  pD <- ggplot() + annotate("text", x=0, y=0, label="No supported grid cases") +
    theme_lewontin()
}
fig1 <- (pA | pB) / (pC | pD) + plot_layout(guides="collect") +
  plot_annotation(theme=theme(legend.position="bottom"))
save_fig(fig1, file.path(out,"figures/fig_stage2_grid.pdf"), width_mm=180, height_mm=150)

mx <- read.delim(file.path(out,"stage2_mixture_summary.tsv"), stringsAsFactors=FALSE)
prof <- read.delim(file.path(out,"stage2_mixture_baseline_profile.tsv"), stringsAsFactors=FALSE)
stopifnot(nrow(mx) == 608, all(scen_order %in% unique(mx$scenario)),
          !anyNA(mx$f_comp_pbg0_max), !anyNA(mx$f_div_req_pbg0_max))
mx$scenario <- factor(mx$scenario, levels=scen_order)
prof$scenario <- factor(prof$scenario, levels=scen_order)
pMA <- ggplot(mx, aes(x=f_comp_pbg0_max, y=f_div_req_pbg0_max, colour=scenario)) +
  geom_abline(slope=1, intercept=0, colour="grey40", linetype="dashed", linewidth=.4) +
  geom_point(size=.7, alpha=.6) +
  scale_colour_manual(values=scen_cols, name=NULL) +
  coord_cartesian(xlim=c(0, max(mx$f_comp_pbg0_max)*1.05),
                  ylim=c(0, min(1.15, max(mx$f_div_req_pbg0_max)+0.05))) +
  labs(x="Composition-permitted max f (p_bg=0)", y="Diversity-required f",
       title="A  Required vs permitted copying fraction") + theme_lewontin()

pr <- prof %>% filter(scenario=="permanent_g0.014")
stopifnot(nrow(pr) == 4001, !anyNA(pr$T_agg_hi), !anyNA(pr$T_bg0))
prl <- pr %>% select(log10Nc, T_c_hi, T_agg_hi, T_bg_allowed, T_bg0) %>%
  pivot_longer(-log10Nc, names_to="quantity", values_to="value") %>%
  mutate(quantity=factor(quantity, levels=c("T_c_hi","T_agg_hi","T_bg_allowed","T_bg0"),
                         labels=c("Copying site T upper","Mixture T upper at f max",
                                  "Allowed background T ceiling","Neutral background T")))
pMB <- ggplot(prl, aes(x=log10Nc, y=value, colour=quantity)) +
  geom_hline(yintercept=cap, colour="#cc3333", linetype="dotted", linewidth=.4) +
  geom_line(linewidth=.55) +
  scale_y_log10() +
  scale_colour_manual(values=c("#1b9e77","#d95f02","#7570b3","#66a61e"), name=NULL) +
  labs(x=expression(log[10]*N[c]), y="Total diversity",
       title="B  Baseline mixture diversity failure") + theme_lewontin() +
  theme(legend.position="bottom", legend.text=element_text(size=5.5))

pMC <- ggplot(pr, aes(x=log10Nc)) +
  geom_ribbon(aes(ymin=beta_bg_required_lo, ymax=beta_bg_required_hi), fill="#7570b3", alpha=.3) +
  geom_line(aes(y=beta_bg0), colour="#1b9e77", linewidth=.55) +
  geom_hline(yintercept=0, colour="grey40", linetype="dotted", linewidth=.35) +
  labs(x=expression(log[10]*N[c]), y="Background slope β_bg",
       title="C  Required background slope at diversity ceiling") + theme_lewontin()

mxD <- mx %>% filter(is.finite(bg_suppression_factor_at_1e13))
stopifnot(nrow(mxD) + sum(!is.finite(mx$bg_suppression_factor_at_1e13)) == nrow(mx),
          !anyNA(mxD$bg_suppression_factor_at_1e13))
pMD <- ggplot(mxD, aes(x=scenario, y=bg_suppression_factor_at_1e13, fill=scenario)) +
  geom_boxplot(width=.55, outlier.size=.6, linewidth=.3) +
  geom_hline(yintercept=1, colour="#cc3333", linetype="dotted", linewidth=.4) +
  scale_y_log10() + coord_flip() +
  scale_fill_manual(values=scen_cols, guide="none") +
  labs(x=NULL, y="Required suppression T_bg0 / T_bg_allowed",
       title="D  Background suppression requirement",
       subtitle=sprintf("%d cases omitted (T_bg_allowed <= 0)",
                        sum(!is.finite(mx$bg_suppression_factor_at_1e13)))) + theme_lewontin()

fig2 <- (pMA | pMB) / (pMC | pMD) + plot_layout(guides="collect") +
  plot_annotation(theme=theme(legend.position="bottom"))
save_fig(fig2, file.path(out,"figures/fig_stage2_mixture.pdf"), width_mm=180, height_mm=150)

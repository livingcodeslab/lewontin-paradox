#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(ggplot2);library(dplyr);library(patchwork);library(tidyr);library(jsonlite)})
source("analysis/theme_lewontin.R")
out <- "analysis/biological_plateau_stage1"
cap <- 0.01643
status_cols <- c(supported="#1b9e77", excluded="#d95f02", unresolved="#7570b3")

pc <- read.delim(file.path(out,"stage1_primary_classification.tsv"), stringsAsFactors=FALSE)
scen_order <- c("permanent_g0.014","permanent_g0.05","permanent_g0.178",
                "sw_g0.05_half","sw_g0.05_full","sw_g0.178_half","sw_g0.178_full","ws_only")
pd <- pc %>% mutate(scenario=factor(scenario, levels=rev(scen_order)))

pA <- ggplot(pd, aes(x=T_max_hi, y=scenario, colour=primary_status_abs_beta)) +
  geom_vline(xintercept=cap, colour="#cc3333", linetype="dotted", linewidth=.4) +
  geom_errorbarh(aes(xmin=T_min_lo, xmax=T_max_hi), height=.18, linewidth=.5) +
  geom_point(size=1.3) +
  scale_x_log10(breaks=c(0.01,0.1,0.5), labels=c("0.01","0.1","0.5")) +
  scale_colour_manual(values=status_cols, name="Revised status") +
  labs(x="Total diversity T (envelope)", y=NULL, title="A  T ≤ 0.01643 with uncertainty") + theme_lewontin()

pB <- ggplot(pd, aes(y=scenario, colour=primary_status_abs_beta)) +
  geom_vline(xintercept=c(-0.1,0,0.1), colour="#cc3333", linetype="dotted", linewidth=.35) +
  geom_errorbarh(aes(xmin=beta_min_lo, xmax=beta_max_hi), height=.18, linewidth=.5) +
  geom_point(aes(x=beta_max_hi), size=1.1) +
  scale_x_continuous(trans="pseudo_log", breaks=c(-0.1,0,0.1,0.5), labels=c("-0.1","0","0.1","0.5")) +
  scale_colour_manual(values=status_cols, guide="none") +
  labs(x=expression(beta == d*log*T/d*log*N[c]), y=NULL,
       title="B  |β| ≤ 0.1 with uncertainty") + theme_lewontin()

cs <- read.delim(file.path(out,"stage1_coupling_sensitivity.tsv"), stringsAsFactors=FALSE)
crit <- read.delim(file.path(out,"stage1_coupling_critical_scale.tsv"), stringsAsFactors=FALSE)
supp <- pc$scenario[pc$primary_status_abs_beta=="supported"]
csx <- cs %>% filter(scenario %in% supp) %>%
  mutate(scenario=factor(scenario, levels=supp),
         ratio=pmax(T_max_hi/cap, beta_max_hi/0.1, (-beta_min_lo)/0.1))
scen_lab <- c(permanent_g0.014="Perm g=.014", permanent_g0.05="Perm g=.05",
              permanent_g0.178="Perm g=.178", sw_g0.05_half="Half g=.05",
              sw_g0.178_half="Half g=.178")
pC <- ggplot(csx, aes(x=coupling_scale, y=ratio, linetype=scenario)) +
  geom_hline(yintercept=1, colour="#cc3333", linetype="dotted", linewidth=.4) +
  geom_line(linewidth=.55, colour="#1b9e77") +
  geom_point(size=.8, colour="#1b9e77") +
  scale_x_continuous(trans="pseudo_log", breaks=c(0,1,10,100,1000), labels=c("0","1","10","100","1000")) +
  scale_y_log10() +
  scale_linetype_manual(values=c("solid","dashed","dotted","dotdash","longdash"), labels=scen_lab, name=NULL) +
  labs(x="Coupling-envelope scale multiplier", y="Max normalised constraint (≤1 required)",
       title="C  Coupling-envelope transfer sensitivity (reference ≤1)") + theme_lewontin()

fig1 <- (pA | pB) / pC + plot_layout(guides="collect", heights=c(1.15,1)) +
  plot_annotation(theme=theme(legend.position="bottom"))
save_fig(fig1, file.path(out,"figures/fig_stage1_classification.pdf"), width_mm=180, height_mm=145)

# Figure 2 parameter robustness
grid <- read.delim(file.path(out,"stage1_parameter_grid.tsv"), stringsAsFactors=FALSE)
comp <- read.delim(file.path(out,"stage1_composition_check.tsv"), stringsAsFactors=FALSE)
gsum <- read.delim(file.path(out,"stage1_parameter_grid_summary.tsv"), stringsAsFactors=FALSE)
alt <- read.delim(file.path(out,"stage1_matched_alternatives.tsv"), stringsAsFactors=FALSE)

comp_plot <- data.frame(
  label=factor(c("Predicted p* (90 sets)","Observed GC 0.386–0.457"),
               levels=c("Observed GC 0.386–0.457","Predicted p* (90 sets)")),
  low=c(min(grid$pstar),0.386), high=c(max(grid$pstar),0.457))
p2A <- ggplot(comp_plot, aes(x=low, xend=high, y=label, yend=label, colour=label)) +
  geom_segment(linewidth=2.4, lineend="round") +
  geom_vline(xintercept=c(0.386,0.457), colour="#888888", linetype="dashed", linewidth=.3) +
  scale_colour_manual(values=c("#1b9e77","#d95f02"), guide="none") +
  coord_cartesian(xlim=c(0,1)) +
  labs(x="G+C class frequency / genomic GC content", y=NULL,
       title="A  Predicted p* vs observed GC") + theme_lewontin()

gm <- grid %>% select(T_static_g0.014,T_static_g0.05,T_static_g0.178) %>%
  pivot_longer(everything(), names_to="scenario", values_to="T") %>%
  mutate(g=factor(sub("T_static_g","",scenario), levels=c("0.014","0.05","0.178")))
p2B <- ggplot(gm, aes(x=g, y=T, fill=g)) +
  geom_boxplot(width=.55, outlier.size=.7, linewidth=.3) +
  geom_hline(yintercept=cap, colour="#cc3333", linetype="dotted", linewidth=.4) +
  scale_y_log10() +
  scale_fill_manual(values=c("0.014"="#1b9e77","0.05"="#d95f02","0.178"="#7570b3"), guide="none") +
  labs(x="Permanent within-S bias g", y="Large-census T∞",
       title="B  Static ceiling across 90 sets") + theme_lewontin()

altx <- alt %>% filter(is.finite(high_census_T)) %>%
  mutate(cap_class=factor(ifelse(T_le_cap,'below or equal cap','above cap'), levels=c('below or equal cap','above cap')),
         alt_short=recode(alternative,
           copying_only_baseline_pstar="Copying baseline",
           mutation_only_observed_gc_low="Mutation-only (obs GC low)",
           mutation_only_observed_gc_mid="Mutation-only (obs GC mid)",
           mutation_only_observed_gc_high="Mutation-only (obs GC high)",
           mutation_only_matching_baseline_p="Mutation-only (match p*)",
           eventwise_orientation_averaged="Event-wise orientation",
           neutral_no_bias="Neutral")) %>%
  mutate(alt_short=factor(alt_short, levels=rev(c("Copying baseline","Mutation-only (match p*)","Mutation-only (obs GC low)","Mutation-only (obs GC mid)","Mutation-only (obs GC high)","Event-wise orientation","Neutral"))))
stopifnot(nrow(altx) == 7,
          !anyNA(altx$alt_short),
          all(table(altx$alt_short) > 0),
          any(abs(altx$high_census_T - 0.737004) < 1e-5),
          any(abs(altx$high_census_T - 0.748151) < 1e-5))
p2C <- ggplot(altx, aes(x=high_census_T, y=alt_short, fill=cap_class)) +
  geom_col(width=.62) +
  geom_vline(xintercept=cap, colour="#cc3333", linetype="dotted", linewidth=.4) +
  scale_x_log10() +
  scale_fill_manual(values=c("below or equal cap"="#1b9e77","above cap"="#d95f02"), name=NULL) +
  labs(x="High-census total diversity", y=NULL,
       title="C  Matched alternatives") + theme_lewontin()

lam <- grid %>% select(rho_lambda_max_g0.05,rho_lambda_max_g0.178) %>%
  pivot_longer(everything(), names_to="scenario", values_to="rho") %>%
  filter(is.finite(rho)) %>%
  mutate(g=factor(ifelse(grepl("0.05",scenario),"0.05","0.178"), levels=c("0.05","0.178")))
p2D <- ggplot(lam, aes(x=g, y=rho, fill=g)) +
  geom_boxplot(width=.55, outlier.size=.7, linewidth=.3) +
  scale_y_log10() +
  scale_fill_manual(values=c("0.05"="#e7298a","0.178"="#66a61e"), guide="none") +
  labs(x="Switching scenario g", y="Dimensionless λmax / (U g p*)",
       title="D  Switching thresholds") + theme_lewontin()

fig2 <- (p2A | p2B) / (p2C | p2D) + plot_layout(guides="collect") +
  plot_annotation(theme=theme(legend.position="bottom"))
save_fig(fig2, file.path(out,"figures/fig_stage1_parameter_robustness.pdf"), width_mm=180, height_mm=160)

# Figure 3 context checks
ori <- read.delim(file.path(out,"stage1_orientation_check.tsv"), stringsAsFactors=FALSE) %>%
  mutate(mode=factor(mode, levels=c("within_site_persistent","eventwise_orientation_average","pooled_frequency")),
         Nc_f=factor(ifelse(Nc<1e10,"1e8","1e13"), levels=c("1e8","1e13")))
p3A <- ggplot(ori, aes(x=Nc_f, y=total_diversity, fill=mode)) +
  geom_col(position=position_dodge(width=.72), width=.62) +
  geom_hline(yintercept=cap, colour="#cc3333", linetype="dotted", linewidth=.4) +
  scale_y_log10() +
  scale_fill_manual(values=c("#1b9e77","#d95f02","#7570b3"),
                    labels=c("persistent within-site","event-wise orientation average","pooled frequency")) +
  labs(x="Census size Nc", y="Total diversity", title="A  Orientation persistence") + theme_lewontin()

obs <- read.delim("results/vgp500/v1/swdef_audit/figure_data_species.tsv", stringsAsFactors=FALSE)
obs <- obs[tolower(trimws(as.character(obs$has_census))) == "true" & as.integer(obs$flag) == 0, ]
stopifnot(nrow(obs) == 192)
obsv <- suppressWarnings(as.numeric(obs$pi_total)); obsv <- obsv[is.finite(obsv)]
stopifnot(length(obsv) == 192)
p3B <- ggplot(data.frame(pi_total=obsv), aes(x=pi_total)) +
  geom_histogram(bins=32, fill="#3288BD", colour="white", linewidth=.15) +
  geom_vline(xintercept=cap, colour="#cc3333", linetype="dotted", linewidth=.5) +
  labs(x=expression("Observed "*pi[total]), y="Screened species (n=192)",
       title="B  Benchmark-compatible VGP species") + theme_lewontin()

elast <- read.delim(file.path(out,"stage1_parameter_elasticities.tsv"), stringsAsFactors=FALSE)
elast$parameter <- factor(elast$parameter, levels=c("mu","U","delta","g","l"))
elast$scenario <- factor(elast$scenario, levels=unique(elast$scenario))
p3C <- ggplot(elast, aes(x=parameter, y=scenario, fill=elasticity_dlogT_dlogp)) +
  geom_tile(colour="white", linewidth=.4) +
  geom_text(aes(label=sprintf("%.2f", elasticity_dlogT_dlogp)), size=2.4) +
  scale_fill_gradient2(low="#3288BD", mid="white", high="#D53E4F", midpoint=0, name="Elasticity") +
  labs(x="Parameter", y=NULL, title="C  High-census elasticities") + theme_lewontin() +
  theme(axis.text.x=element_text(size=6), legend.position="right")

fig3 <- (p3A | p3B) / p3C + plot_layout(guides="collect", heights=c(1,1.1)) +
  plot_annotation(theme=theme(legend.position="bottom"))
save_fig(fig3, file.path(out,"figures/fig_stage1_context.pdf"), width_mm=180, height_mm=150)

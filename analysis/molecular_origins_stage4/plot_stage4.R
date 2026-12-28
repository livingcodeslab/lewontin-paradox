#!/usr/bin/env Rscript
suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(scales); library(dplyr) })
source("analysis/theme_lewontin.R")
d <- read.delim("analysis/molecular_origins_stage4/stage4_predictions.tsv", sep="\t", stringsAsFactors=FALSE)
b <- read.delim("analysis/molecular_origins_stage4/stage4_suppression_budget.tsv", sep="\t", stringsAsFactors=FALSE)
th <- read.delim("analysis/molecular_origins_stage4/stage4_thresholds.tsv", sep="\t", stringsAsFactors=FALSE)
sd <- read.delim("analysis/molecular_origins_stage4/stage4_site_density_bounds.tsv", sep="\t", stringsAsFactors=FALSE)
sg <- read.delim("analysis/molecular_origins_stage4/stage4_recombination_sensitivity.tsv", sep="\t", stringsAsFactors=FALSE)
mp <- read.delim("analysis/molecular_origins_stage4/stage4_mismatch_phase.tsv", sep="\t", stringsAsFactors=FALSE)
cw <- read.delim("analysis/molecular_origins_stage4/stage4_coverage_weights.tsv", sep="\t", stringsAsFactors=FALSE)

scen_levels <- c("neutral","neutral_linkage_off","unlinked_biased","single_neighbor","multi_site","phase_independent","linkage_off")
scen_labels <- c("Neutral","Neutral, linkage-off (r=0.5)","Focal-only unlinked biased","Single neighbor","Multi-site (2 neighbors)","Phase-independent projection","Linkage-off (2 neighbors, r=0.5)")
names(scen_labels) <- scen_levels
scen_cols <- setNames(c("#555555","#000000","#D95F02","#1B9E77","#3288BD","#984EA3","#D7191C"), unname(scen_labels))
scen_ltypes <- setNames(c("solid","dashed","solid","solid","solid","dotdash","longdash"), unname(scen_labels))
d$scenario_lab <- factor(unname(scen_labels[d$scenario]), levels=unname(scen_labels))
mp$scenario_lab <- factor(unname(scen_labels[mp$scenario]), levels=unname(scen_labels))
fmt_nc <- function(x) parse(text=paste0("10^{", format(log10(x), trim=TRUE), "}"))
fmt_y <- function(x) format(x, scientific=TRUE, trim=TRUE)

pA <- ggplot(d, aes(Nc, pi_ch, colour=scenario_lab)) +
  geom_line(aes(linetype=scenario_lab), linewidth=0.7) + scale_x_log10(labels=fmt_nc) + scale_y_log10(labels=fmt_y) +
  scale_colour_manual(values=scen_cols, breaks=unname(scen_labels)) +
  scale_linetype_manual(values=scen_ltypes, breaks=unname(scen_labels)) +
  labs(x=expression(N[c]), y=expression(pi[ch]), colour=NULL, linetype=NULL) +
  ggtitle("A  Focal W/S class diversity", subtitle="Neutral/unlinked exact; linked and linkage-off calibrated MC") +
  theme_lewontin() + theme(legend.position="bottom") + guides(colour=guide_legend(nrow=2, byrow=TRUE), linetype=guide_legend(nrow=2, byrow=TRUE))
pA_rib <- d %>% filter(scenario == "multi_site")
pB <- ggplot(d, aes(Nc, pi_co, colour=scenario_lab)) +
  geom_ribbon(data=pA_rib, aes(ymin=pi_co_lo, ymax=pi_co_hi, fill=scenario_lab), alpha=0.16, colour=NA, linewidth=0, show.legend=FALSE) +
  geom_line(aes(linetype=scenario_lab), linewidth=0.7) + scale_x_log10(labels=fmt_nc) + scale_y_log10(labels=fmt_y) +
  scale_colour_manual(values=scen_cols, breaks=unname(scen_labels)) +
  scale_linetype_manual(values=scen_ltypes, breaks=unname(scen_labels)) +
  scale_fill_manual(values=scen_cols, guide="none") +
  labs(x=expression(N[c]), y=expression(pi[co]), colour=NULL, linetype=NULL) +
  ggtitle("B  GC-conserving component", subtitle="Multi-site joint 95% spline-bootstrap band shown for reference") +
  theme_lewontin() + theme(legend.position="bottom") + guides(colour=guide_legend(nrow=2, byrow=TRUE), linetype=guide_legend(nrow=2, byrow=TRUE))
pC <- ggplot(d, aes(Nc, pi_total, colour=scenario_lab)) +
  geom_hline(yintercept=0.01643, linetype=2, colour="grey45", linewidth=0.3) +
  geom_line(aes(linetype=scenario_lab), linewidth=0.7) + scale_x_log10(labels=fmt_nc) + scale_y_log10(labels=fmt_y) +
  scale_colour_manual(values=scen_cols, breaks=unname(scen_labels)) +
  scale_linetype_manual(values=scen_ltypes, breaks=unname(scen_labels)) +
  labs(x=expression(N[c]), y=expression(pi[total]), colour=NULL, linetype=NULL) +
  ggtitle("C  Total diversity", subtitle="Dashed: diagnostic level benchmark 0.01643") +
  theme_lewontin() + theme(legend.position="bottom") + guides(colour=guide_legend(nrow=2, byrow=TRUE), linetype=guide_legend(nrow=2, byrow=TRUE))
pD <- ggplot(d, aes(Nc, beta_pi_total, colour=scenario_lab)) +
  geom_hline(yintercept=c(0,0.1), linetype=2, colour="grey45", linewidth=0.3) +
  geom_line(aes(linetype=scenario_lab), linewidth=0.7) + scale_x_log10(labels=fmt_nc) + scale_y_log10(labels=fmt_y) +
  scale_colour_manual(values=scen_cols, breaks=unname(scen_labels)) +
  scale_linetype_manual(values=scen_ltypes, breaks=unname(scen_labels)) +
  labs(x=expression(N[c]), y=expression(beta[total]), colour=NULL, linetype=NULL) +
  ggtitle("D  Total log-log elasticity", subtitle="Dashed: diagnostic elasticity band [0, 0.1]") +
  theme_lewontin() + theme(legend.position="bottom") + guides(colour=guide_legend(nrow=2, byrow=TRUE), linetype=guide_legend(nrow=2, byrow=TRUE))
fig1 <- (pA | pB) / (pC | pD) + plot_layout(guides="collect") &
  theme(legend.position="bottom", legend.box="vertical", legend.margin=margin(2,0,2,0),
        legend.text=element_text(size=7), legend.key.size=unit(3,"mm"))
save_fig(fig1, "analysis/molecular_origins_stage4/figures/fig_stage4_predictions.pdf", width_mm=180, height_mm=225)

pE <- ggplot(mp, aes(Nc, mismatch_density_covered, colour=scenario_lab, linetype=scenario_lab)) +
  geom_line(linewidth=0.7, show.legend=TRUE) + scale_x_log10(labels=fmt_nc) + scale_y_log10(labels=fmt_y) +
  scale_colour_manual(values=scen_cols, breaks=unname(scen_labels)) +
  scale_linetype_manual(values=scen_ltypes, breaks=unname(scen_labels)) +
  guides(colour=guide_legend(order=1, nrow=2), linetype="none") +
  labs(x=expression(N[c]), y="Covered W/S mismatches per pair", colour=NULL, linetype=NULL) +
  ggtitle("A  Covered mismatch availability", subtitle="Event-weighted covered mismatches; all-site mismatch reported separately") +
  theme_lewontin()
pF <- ggplot(mp, aes(Nc, mean_phase_corr, colour=scenario_lab, linetype=scenario_lab)) +
  geom_hline(yintercept=0, colour="grey45", linewidth=0.3) +
  geom_line(linewidth=0.7, show.legend=FALSE) + scale_x_log10(labels=fmt_nc) +
  scale_colour_manual(values=scen_cols, breaks=unname(scen_labels)) +
  scale_linetype_manual(values=scen_ltypes, breaks=unname(scen_labels)) +
  labs(x=expression(N[c]), y="Focal-neighbor phase correlation", colour=NULL, linetype=NULL) +
  ggtitle("B  Phase association", subtitle="Bounded corr(F,K); projection control = 0") +
  theme_lewontin()
b_lab <- c(single_neighbor="Single neighbor", multi_site="Multi-site", phase_independent="Phase-independent", linkage_off="Linkage-off (r=0.5)")
bcols <- c("Single neighbor"="#1B9E77","Multi-site"="#3288BD","Phase-independent"="#984EA3","Linkage-off (r=0.5)"="#D7191C")
b$scenario_lab <- factor(unname(b_lab[b$scenario]), levels=unname(b_lab))
b_sel <- b %>% filter(scenario == "multi_site")
pG <- ggplot(b, aes(Nc, suppression_total, colour=scenario_lab, fill=scenario_lab)) +
  geom_hline(yintercept=0, colour="grey45", linewidth=0.3) +
  geom_ribbon(data=b_sel, aes(ymin=suppression_total_lo, ymax=suppression_total_hi, fill=scenario_lab), alpha=0.15, colour=NA, linewidth=0, show.legend=FALSE) +
  geom_line(linewidth=0.7, show.legend=FALSE) + scale_x_log10(labels=fmt_nc) + scale_y_continuous(labels=percent_format(accuracy=1)) +
  scale_colour_manual(values=bcols, breaks=unname(b_lab)) + scale_fill_manual(values=bcols, guide="none") +
  labs(x=expression(N[c]), y="Suppression vs unlinked biased", colour=NULL) +
  ggtitle("C  Realised suppression", subtitle="Multi-site joint 95% bootstrap band; point suppression within ±1.1%") +
  theme_lewontin()
pD2 <- ggplot(th, aes(Nc)) +
  geom_line(aes(y=anchor_profile_suppression, linetype="Conditional anchor-profile requirement"), colour="#D95F02", linewidth=0.7) +
  geom_line(aes(y=required_level_suppression, linetype="Level-only requirement (0.01643)"), colour="#1B9E77", linewidth=0.7) +
  geom_line(aes(y=max_suppression_of_unlinked_bound_max_bias, linetype="Universal Q-bound ceiling (delta_max=1/2)"), colour="#3288BD", linewidth=0.7) +
  geom_line(data=b_sel, aes(x=Nc, y=suppression_total_hi, linetype="Multi-site upper 95%"), colour="#984EA3", linewidth=0.7) +
  scale_x_log10(labels=fmt_nc) + scale_y_continuous(labels=percent_format(accuracy=1), limits=c(0,1)) +
  scale_linetype_manual(values=c("Conditional anchor-profile requirement"="solid","Level-only requirement (0.01643)"="dashed","Universal Q-bound ceiling (delta_max=1/2)"="dotdash","Multi-site upper 95%"="dotted")) +
  guides(linetype=guide_legend(order=1, nrow=2)) +
  labs(x=expression(N[c]), y="Total suppression (%)", colour=NULL, linetype=NULL) +
  ggtitle("D  Required suppression vs realised and bound", subtitle="Auxiliary conditional anchor target (not benchmark-only)") +
  theme_lewontin() + theme(legend.position="bottom")
fig2 <- (pE | pF) / (pG | pD2) + plot_layout(guides="collect") &
  theme(legend.position="bottom", legend.box="vertical", legend.margin=margin(2,0,2,0),
        legend.text=element_text(size=7), legend.key.size=unit(3,"mm"))
save_fig(fig2, "analysis/molecular_origins_stage4/figures/fig_stage4_mismatch_budget.pdf", width_mm=180, height_mm=205)

sd_long <- bind_rows(
  data.frame(k=sd$k_neighbors, H="H = 0.1", G=sd$phase_factor_H01),
  data.frame(k=sd$k_neighbors, H="H = 0.5", G=sd$phase_factor_H05),
  data.frame(k=sd$k_neighbors, H="H = 1.0 (all mismatch)", G=sd$phase_factor_H1))
sd_long$H <- factor(sd_long$H, levels=c("H = 0.1","H = 0.5","H = 1.0 (all mismatch)"))
pI <- ggplot(sd_long, aes(k, G, colour=H)) + geom_line(linewidth=0.7) + geom_point(size=1.2) +
  scale_colour_manual(values=c("H = 0.1"="#1B9E77","H = 0.5"="#3288BD","H = 1.0 (all mismatch)"="#D95F02")) +
  labs(x="Number of neighbouring W/S sites k", y="Fair-phase marginal bias factor", colour=NULL) +
  ggtitle("A  Site-density extension", subtitle="Fair-phase attenuation declines with k; Q bound is independent of k") +
  theme_lewontin() + theme(legend.position="bottom")
sg$scenario_lab <- factor(ifelse(sg$scenario=="multi_site","Multi-site","Phase-independent"), levels=c("Multi-site","Phase-independent"))
pJ <- ggplot(sg, aes(d_bp, 100*suppression_vs_exact_unlinked, colour=scenario_lab)) +
  geom_hline(yintercept=0, colour="grey45", linewidth=0.3) +
  geom_errorbar(aes(ymin=100*(suppression_vs_exact_unlinked-se_suppression),
                    ymax=100*(suppression_vs_exact_unlinked+se_suppression)), width=0.08, linewidth=0.35) +
  geom_point(size=1.3) + geom_line(linewidth=0.5) +
  scale_x_continuous(trans="pseudo_log", breaks=c(1,20,2000)) +
  scale_colour_manual(values=c("Multi-site"="#3288BD","Phase-independent"="#984EA3")) +
  labs(x="Neighbour separation d (bp)", y="Suppression vs exact unlinked (%)", colour=NULL) +
  ggtitle("B  Recombination/distance sensitivity (Nc = 1e9)", subtitle="Coverage weights and physical r_phys both vary with d; MC ±1 SE") +
  theme_lewontin() + theme(legend.position="bottom")
cw_long <- bind_rows(
  data.frame(d=cw$d_bp, class="Neither flank covered", prob=cw$w0_k2),
  data.frame(d=cw$d_bp, class="One flank covered (each side)", prob=cw$wL_k2),
  data.frame(d=cw$d_bp, class="Both flanks covered", prob=cw$wBoth_k2))
cw_long$class <- factor(cw_long$class, levels=c("Neither flank covered","One flank covered (each side)","Both flanks covered"))
pK <- ggplot(cw_long, aes(d, prob, colour=class)) +
  geom_line(linewidth=0.7) + geom_point(size=1.2) +
  scale_x_log10(breaks=c(1,20,2000)) + scale_y_continuous(limits=c(0,1)) +
  scale_colour_manual(values=c("Neither flank covered"="#D95F02","One flank covered (each side)"="#1B9E77","Both flanks covered"="#3288BD")) +
  labs(x="Neighbour separation d (bp)", y="Conditional coverage probability", colour=NULL) +
  ggtitle("C  Coverage-dependent joint copying weights", subtitle="kmax=2: w0=1-2K(d)+K(2d), wL=wR=K(d)-K(2d), wB=K(2d)") +
  theme_lewontin() + theme(legend.position="bottom")
fig3 <- (pI | pJ) / pK + plot_layout(heights=c(1.25,1))
save_fig(fig3, "analysis/molecular_origins_stage4/figures/fig_stage4_density_recombination.pdf", width_mm=180, height_mm=155)

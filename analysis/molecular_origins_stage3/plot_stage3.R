#!/usr/bin/env Rscript
suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(scales); library(dplyr) })
source("analysis/theme_lewontin.R")
d <- read.delim("analysis/molecular_origins_stage3/stage3_predictions.tsv", sep="\t", stringsAsFactors=FALSE)
b <- read.delim("analysis/molecular_origins_stage3/stage3_suppression_budget.tsv", sep="\t", stringsAsFactors=FALSE)
s <- read.delim("analysis/molecular_origins_stage3/stage3_linkage_sensitivity.tsv", sep="\t", stringsAsFactors=FALSE)

scen_levels <- c("neutral","unlinked_direct","unlinked_saturating","linked_direct","linked_saturating")
scen_labels <- c("Neutral","Unlinked direct","Unlinked saturating",
                 "Linked direct (calibrated MC)","Linked saturating (calibrated MC)")
names(scen_labels) <- scen_levels
scen_cols <- c("Neutral"="#425764","Unlinked direct"="#F46D43","Unlinked saturating"="#D53E4F",
               "Linked direct (calibrated MC)"="#FDAE61","Linked saturating (calibrated MC)"="#3288BD")
d$scenario_lab <- factor(unname(scen_labels[d$scenario]), levels=unname(scen_labels[scen_levels]))
fmt_nc <- function(x) parse(text=paste0("10^{", format(log10(x), trim=TRUE), "}"))
fmt_y <- function(x) format(x, scientific=TRUE, trim=TRUE)

pA_rib <- d %>% filter(linkage == "on")
pA <- ggplot(d, aes(Nc, pi_ch, colour=scenario_lab)) +
  geom_ribbon(data=pA_rib, aes(ymin=pi_ch_lo, ymax=pi_ch_hi, fill=scenario_lab),
              alpha=0.16, linewidth=0, colour=NA, inherit.aes=TRUE, show.legend=FALSE) +
  geom_line(linewidth=0.7) + scale_x_log10(labels=fmt_nc) + scale_y_log10(labels=fmt_y) +
  scale_colour_manual(values=scen_cols, breaks=unname(scen_labels[scen_levels]), name=NULL) +
  scale_fill_manual(values=scen_cols, guide="none") +
  labs(x=expression(N[c]), y=expression(pi[ch])) +
  ggtitle("A  Focal W/S class diversity", subtitle="Exact controls; calibrated linked MC with 95% spline bootstrap bands") +
  theme_lewontin() + theme(legend.position="bottom", legend.box="vertical") +
  guides(colour=guide_legend(nrow=2, byrow=TRUE))

pB_rib <- d %>% filter(linkage == "on") %>% rename(pi_co_lo = pi_co_lo, pi_co_hi = pi_co_hi)
pB <- ggplot(d, aes(Nc, pi_co, colour=scenario_lab)) +
  geom_ribbon(data=pB_rib, aes(ymin=pi_co_lo, ymax=pi_co_hi, fill=scenario_lab),
              alpha=0.16, linewidth=0, colour=NA, inherit.aes=TRUE, show.legend=FALSE) +
  geom_line(linewidth=0.7) + scale_x_log10(labels=fmt_nc) + scale_y_log10(labels=fmt_y) +
  scale_colour_manual(values=scen_cols, breaks=unname(scen_labels[scen_levels]), name=NULL) +
  scale_fill_manual(values=scen_cols, breaks=unname(scen_labels[scen_levels])) +
  labs(x=expression(N[c]), y=expression(pi[co])) +
  ggtitle("B  GC-conserving component", subtitle="All controls plus linked MC bands") +
  theme_lewontin() + theme(legend.position="bottom", legend.box="vertical") +
  guides(colour=guide_legend(nrow=2, byrow=TRUE), fill="none")

pC <- ggplot(d, aes(Nc, pi_total, colour=scenario_lab)) +
  geom_line(linewidth=0.7) + scale_x_log10(labels=fmt_nc) + scale_y_log10(labels=fmt_y) +
  scale_colour_manual(values=scen_cols, breaks=unname(scen_labels[scen_levels]), name=NULL) +
  labs(x=expression(N[c]), y=expression(pi[total])) +
  ggtitle("C  Total diversity", subtitle="Exact control curves and calibrated linked predictions") +
  theme_lewontin() + theme(legend.position="bottom", legend.box="vertical") +
  guides(colour=guide_legend(nrow=2, byrow=TRUE))

pD <- ggplot(d, aes(Nc, beta_pi_total, colour=scenario_lab)) +
  geom_hline(yintercept=c(0,0.1), linetype=2, colour="grey45", linewidth=0.3) +
  geom_line(linewidth=0.7) + scale_x_log10(labels=fmt_nc) + scale_y_log10(labels=fmt_y) +
  scale_colour_manual(values=scen_cols, breaks=unname(scen_labels[scen_levels]), name=NULL) +
  labs(x=expression(N[c]), y=expression(beta[total])) +
  ggtitle("D  Total log-log elasticity", subtitle="Dashed: diagnostic band [0, 0.1]") +
  theme_lewontin() + theme(legend.position="bottom", legend.box="vertical") +
  guides(colour=guide_legend(nrow=2, byrow=TRUE))

fig1 <- (pA | pB) / (pC | pD) + plot_layout(guides="collect") &
  theme(legend.position="bottom", legend.box="vertical", legend.margin=margin(2,0,2,0),
        legend.text=element_text(size=7), legend.key.size=unit(3,"mm"))
save_fig(fig1, "analysis/molecular_origins_stage3/figures/fig_stage3_diversity_suppression.pdf", width_mm=180, height_mm=185)

b$bias_lab <- factor(ifelse(b$bias_kind=="direct","Direct","Saturating"), levels=c("Direct","Saturating"))
bcols <- c("Direct"="#F46D43","Saturating"="#3288BD")

pE <- ggplot(b, aes(Nc, suppression_total, colour=bias_lab, fill=bias_lab)) +
  geom_ribbon(aes(ymin=suppression_total_lo, ymax=suppression_total_hi), alpha=0.16, linewidth=0, show.legend=FALSE) +
  geom_line(linewidth=0.7, show.legend=FALSE) + geom_hline(yintercept=0, linewidth=0.3, colour="grey40") +
  scale_x_log10(labels=fmt_nc) + scale_y_continuous(labels=percent_format(accuracy=1)) +
  scale_colour_manual(values=bcols, breaks=c("Direct","Saturating"), name=NULL) +
  scale_fill_manual(values=bcols, guide="none") +
  labs(x=expression(N[c]), y="Suppression vs exact unlinked") +
  ggtitle("A  Realised linked suppression", subtitle="Calibrated MC mean and 95% bootstrap band") +
  theme_lewontin()

pF <- ggplot(b, aes(Nc, colour=bias_lab)) +
  geom_line(aes(y=required_profile_suppression, linetype="Required profile"), linewidth=0.7) +
  geom_line(aes(y=required_level_suppression, linetype="Level-only"), linewidth=0.7) +
  geom_line(aes(y=suppression_total_hi, linetype="Realised upper 95%"), linewidth=0.65) +
  scale_x_log10(labels=fmt_nc) + scale_y_continuous(labels=percent_format(accuracy=1)) +
  scale_colour_manual(values=bcols, breaks=c("Direct","Saturating"), name=NULL) +
  scale_linetype_manual(values=c("Required profile"="solid","Level-only"="dashed",
                                 "Realised upper 95%"="dotted"),
                        breaks=c("Required profile","Level-only","Realised upper 95%")) +
  guides(colour=guide_legend(order=1, nrow=1), linetype=guide_legend(order=2, nrow=1)) +
  labs(x=expression(N[c]), y="Total suppression") +
  ggtitle("B  Required population-dependent suppression", subtitle="Profile caps local elasticity at 0.1 across primary grid") +
  theme_lewontin()

s$bias_lab <- factor(ifelse(s$bias_kind=="direct","Direct","Saturating"), levels=c("Direct","Saturating"))
sep <- s %>% filter(sweep=="separation" & Nc==1e9)
pG <- ggplot(sep, aes(d_bp, 100*suppression_total_vs_matched, colour=bias_lab)) +
  geom_hline(yintercept=0, colour="grey40", linewidth=0.3) +
  geom_errorbar(aes(ymin=100*(suppression_total_vs_matched-se_suppression_total_vs_matched),
                    ymax=100*(suppression_total_vs_matched+se_suppression_total_vs_matched)), width=0.12, linewidth=0.35, show.legend=FALSE) +
  geom_line(linewidth=0.5, show.legend=FALSE) + geom_point(size=1.3, show.legend=FALSE) +
  scale_x_continuous(trans="pseudo_log", breaks=c(0,1,20,2000)) +
  scale_colour_manual(values=bcols, breaks=c("Direct","Saturating"), name=NULL) +
  labs(x="Neighbor separation d (bp)", y="Suppression vs matched unlinked (%)") +
  ggtitle("C  Separation sensitivity (Nc=1e9)", subtitle="Macro mutation model, MC ±1 SE") +
  theme_lewontin()

ss <- s %>% filter(sweep=="s_scale" & Nc==1e9)
pS <- ggplot(ss, aes(s_scale, beta_linked_estimate, colour=bias_lab)) +
  geom_hline(yintercept=c(0,0.1), linetype=2, colour="grey45", linewidth=0.3) +
  geom_errorbar(aes(ymin=beta_linked_estimate-se_beta_linked_estimate,
                    ymax=beta_linked_estimate+se_beta_linked_estimate), width=0.08, linewidth=0.35, show.legend=FALSE) +
  geom_line(linewidth=0.5, show.legend=FALSE) + geom_point(size=1.2, show.legend=FALSE) +
  geom_line(data=ss, aes(x=s_scale, y=beta_unlinked_exact, linetype="Unlinked exact", group=bias_lab),
            inherit.aes=FALSE, colour="black", linewidth=0.5, show.legend=TRUE) +
  scale_x_log10() +
  scale_colour_manual(values=bcols, breaks=c("Direct","Saturating"), name=NULL) +
  scale_linetype_manual(values=c("Unlinked exact"="dashed"), breaks="Unlinked exact") +
  guides(colour="none", linetype=guide_legend(order=2, nrow=1)) +
  labs(x="Selection scale factor", y=expression(beta[total])) +
  ggtitle("D  Selection sensitivity of elasticity", subtitle="Calibrated linked MC estimate ±1 SE") +
  theme_lewontin()

fig2 <- (pE | pF) / (pG | pS) + plot_layout(guides="collect") &
  theme(legend.position="bottom", legend.box="vertical", legend.margin=margin(2,0,2,0),
        legend.text=element_text(size=7), legend.key.size=unit(3,"mm"))
save_fig(fig2, "analysis/molecular_origins_stage3/figures/fig_stage3_budget_linkage.pdf", width_mm=180, height_mm=185)

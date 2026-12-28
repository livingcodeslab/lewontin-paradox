#!/usr/bin/env Rscript
suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(scales); library(dplyr) })
source("analysis/theme_lewontin.R")
d <- read.delim("analysis/molecular_origins_stage3/stage3_predictions.tsv", sep="\t", stringsAsFactors=FALSE)
b <- read.delim("analysis/molecular_origins_stage3/stage3_suppression_budget.tsv", sep="\t", stringsAsFactors=FALSE)
s <- read.delim("analysis/molecular_origins_stage3/stage3_linkage_sensitivity.tsv", sep="\t", stringsAsFactors=FALSE)
cols <- c("neutral"="#425764","unlinked_direct"="#F46D43","unlinked_saturating"="#D53E4F",
          "linked_direct"="#FDAE61","linked_saturating"="#3288BD")
labs <- c("neutral"="Neutral","unlinked_direct"="Unlinked direct","unlinked_saturating"="Unlinked saturating",
          "linked_direct"="Linked direct (calibrated MC)","linked_saturating"="Linked saturating (calibrated MC)")
d$scenario_lab <- factor(labs[d$scenario], levels=unname(labs))
fmt_nc <- function(x) parse(text=paste0("10^{", format(log10(x), trim=TRUE), "}"))
fmt_y <- function(x) format(x, scientific=TRUE, trim=TRUE)

pA <- ggplot(d, aes(Nc, pi_ch, colour=scenario_lab)) +
  geom_line(linewidth=0.7) + scale_x_log10(labels=fmt_nc) + scale_y_log10(labels=fmt_y) +
  scale_colour_manual(values=cols, breaks=unname(labs)) +
  labs(x=expression(N[c]), y=expression(pi[ch]), colour=NULL) +
  ggtitle("A  Focal W/S class diversity", subtitle="Calibrated linked MC with 95% spline bootstrap bands") +
  theme_lewontin() + theme(legend.position="bottom")
pB <- ggplot(d %>% filter(linkage=="on") %>% rename(pi_co_l=pi_co_lo, pi_co_h=pi_co_hi),
             aes(Nc, pi_co, colour=scenario_lab, fill=scenario_lab)) +
  geom_ribbon(aes(ymin=pi_co_l, ymax=pi_co_h), alpha=0.18, linewidth=0) +
  geom_line(linewidth=0.7) + scale_x_log10(labels=fmt_nc) + scale_y_log10(labels=fmt_y) +
  scale_colour_manual(values=cols, breaks=unname(labs[c("linked_direct","linked_saturating")])) +
  scale_fill_manual(values=cols, breaks=unname(labs[c("linked_direct","linked_saturating")])) +
  labs(x=expression(N[c]), y=expression(pi[co]), colour=NULL, fill=NULL) +
  ggtitle("B  GC-conserving component with MC bands", subtitle="Linked component calibrated to exact Stage 2 unlinked control") +
  theme_lewontin() + theme(legend.position="bottom")
pC <- ggplot(d, aes(Nc, pi_total, colour=scenario_lab)) +
  geom_line(linewidth=0.7) + scale_x_log10(labels=fmt_nc) + scale_y_log10(labels=fmt_y) +
  scale_colour_manual(values=cols, breaks=unname(labs)) +
  labs(x=expression(N[c]), y=expression(pi[total]), colour=NULL) +
  ggtitle("C  Total diversity", subtitle="Exact control curves and calibrated linked predictions") +
  theme_lewontin() + theme(legend.position="bottom")
pD <- ggplot(d, aes(Nc, beta_pi_total, colour=scenario_lab)) +
  geom_hline(yintercept=c(0,0.1), linetype=2, colour="grey45", linewidth=0.3) +
  geom_line(linewidth=0.7) + scale_x_log10(labels=fmt_nc) + scale_y_log10(labels=fmt_y) +
  scale_colour_manual(values=cols, breaks=unname(labs)) +
  labs(x=expression(N[c]), y=expression(beta[total]), colour=NULL) +
  ggtitle("D  Total log-log elasticity", subtitle="Dashed: diagnostic band [0, 0.1]") +
  theme_lewontin() + theme(legend.position="bottom")
fig1 <- (pA | pB) / (pC | pD)
save_fig(fig1, "analysis/molecular_origins_stage3/figures/fig_stage3_diversity_suppression.pdf", width_mm=180, height_mm=160)

b$bias_lab <- factor(ifelse(b$bias_kind=="direct","Direct","Saturating"), levels=c("Direct","Saturating"))
bcols <- c("Direct"="#F46D43","Saturating"="#3288BD")

pE <- ggplot(b, aes(Nc, suppression_total, colour=bias_lab, fill=bias_lab)) +
  geom_ribbon(aes(ymin=suppression_total_lo, ymax=suppression_total_hi), alpha=0.16, linewidth=0) +
  geom_line(linewidth=0.7) + geom_hline(yintercept=0, linewidth=0.3, colour="grey40") +
  scale_x_log10(labels=fmt_nc) + scale_y_continuous(labels=percent_format(accuracy=1)) +
  scale_colour_manual(values=bcols) + scale_fill_manual(values=bcols) +
  labs(x=expression(N[c]), y="Suppression vs exact unlinked", colour=NULL, fill=NULL) +
  ggtitle("A  Realised linked suppression", subtitle="Calibrated MC mean and 95% bootstrap band") +
  theme_lewontin() + theme(legend.position="bottom")
pF <- ggplot(b, aes(Nc, colour=bias_lab)) +
  geom_line(aes(y=required_profile_suppression, linetype="Required minimal profile"), linewidth=0.7) +
  geom_line(aes(y=required_level_suppression, linetype="Level-only requirement"), linewidth=0.7) +
  geom_line(aes(y=suppression_total_hi, linetype="Realised suppression upper 95%"), linewidth=0.65) +
  scale_x_log10(labels=fmt_nc) + scale_y_continuous(labels=percent_format(accuracy=1)) +
  scale_colour_manual(values=bcols, breaks=c("Direct","Saturating")) +
  scale_linetype_manual(values=c("Required minimal profile"="solid","Level-only requirement"="dashed","Realised suppression upper 95%"="dotted"),
                        breaks=c("Required minimal profile","Level-only requirement","Realised suppression upper 95%")) +
  guides(colour=guide_legend(order=1), linetype=guide_legend(order=2)) +
  labs(x=expression(N[c]), y="Total suppression", colour=NULL, linetype=NULL) +
  ggtitle("B  Required population-dependent suppression", subtitle="Profile caps local elasticity at 0.1 across primary grid") +
  theme_lewontin() + theme(legend.position="bottom")

sep <- s %>% filter(sweep=="separation" & Nc==1e9)
pG <- ggplot(sep, aes(d_bp, 100*suppression_total_vs_matched, colour=bias_kind)) +
  geom_hline(yintercept=0, colour="grey40", linewidth=0.3) +
  geom_errorbar(aes(ymin=100*(suppression_total_vs_matched-se_suppression_total_vs_matched),
                    ymax=100*(suppression_total_vs_matched+se_suppression_total_vs_matched)), width=0.12, linewidth=0.35) +
  geom_point(size=1.3) + geom_line(linewidth=0.5) +
  scale_x_continuous(trans="pseudo_log", breaks=c(0,1,20,2000)) +
  scale_colour_manual(values=c("direct"="#F46D43","saturating"="#3288BD")) +
  labs(x="Neighbor separation d (bp)", y="Suppression vs matched unlinked (%)", colour=NULL) +
  ggtitle("C  Separation sensitivity (Nc=1e9)", subtitle="Macro mutation model, MC ±1 SE") +
  theme_lewontin() + theme(legend.position="bottom")
ss <- s %>% filter(sweep=="s_scale" & Nc==1e9)
pS <- ggplot(ss, aes(s_scale, beta_linked_estimate, colour=bias_kind, fill=bias_kind)) +
  geom_hline(yintercept=c(0,0.1), linetype=2, colour="grey45", linewidth=0.3) +
  geom_errorbar(aes(ymin=beta_linked_estimate-se_beta_linked_estimate,
                    ymax=beta_linked_estimate+se_beta_linked_estimate), width=0.08, linewidth=0.35) +
  geom_point(size=1.2) + geom_line(aes(y=beta_unlinked_exact, linetype="Unlinked exact"), linewidth=0.5) +
  scale_x_log10() +
  scale_colour_manual(values=c("direct"="#F46D43","saturating"="#3288BD"), breaks=c("direct","saturating")) +
  scale_fill_manual(values=c("direct"="#F46D43","saturating"="#3288BD"), breaks=c("direct","saturating")) +
  scale_linetype_manual(values=c("Unlinked exact"="dashed"), breaks="Unlinked exact") +
  guides(colour=guide_legend(order=1), fill=guide_legend(order=1), linetype=guide_legend(order=2)) +
  labs(x="Selection scale factor", y=expression(beta[total]), colour=NULL, fill=NULL, linetype=NULL) +
  ggtitle("D  Selection sensitivity of elasticity", subtitle="Calibrated linked MC estimate ±1 SE") +
  theme_lewontin() + theme(legend.position="bottom")
fig2 <- (pE | pF) / (pG | pS)
save_fig(fig2, "analysis/molecular_origins_stage3/figures/fig_stage3_budget_linkage.pdf", width_mm=180, height_mm=160)

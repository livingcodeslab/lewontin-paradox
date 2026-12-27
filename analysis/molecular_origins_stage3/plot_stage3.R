#!/usr/bin/env Rscript
suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(scales); library(dplyr) })
source("analysis/theme_lewontin.R")
d <- read.delim("analysis/molecular_origins_stage3/stage3_predictions.tsv", sep="\t", stringsAsFactors=FALSE)
b <- read.delim("analysis/molecular_origins_stage3/stage3_suppression_budget.tsv", sep="\t", stringsAsFactors=FALSE)
s <- read.delim("analysis/molecular_origins_stage3/stage3_linkage_sensitivity.tsv", sep="\t", stringsAsFactors=FALSE)
cols <- c("neutral"="#425764","unlinked_direct"="#F46D43","unlinked_saturating"="#D53E4F",
          "linked_direct"="#FDAE61","linked_saturating"="#3288BD")
labs <- c("neutral"="Neutral","unlinked_direct"="Unlinked direct","unlinked_saturating"="Unlinked saturating",
          "linked_direct"="Linked direct","linked_saturating"="Linked saturating")
d$scenario <- factor(d$scenario, levels=names(cols), labels=labs)
b$linked_label <- factor(ifelse(b$bias_mode=="direct","Linked direct","Linked saturating"))
b$bias_mode <- factor(b$bias_mode, levels=c("direct","saturating"), labels=c("Direct","Saturating"))
fmt_nc <- function(x) parse(text=paste0("10^{", format(log10(x), trim=TRUE), "}"))
fmt_y <- function(x) format(x, scientific=TRUE, trim=TRUE)

pA <- ggplot(d %>% filter(scenario %in% c("Neutral","Unlinked saturating","Linked saturating")),
             aes(Nc, pi_total, colour=scenario)) +
  geom_line(linewidth=0.7) + scale_x_log10(labels=fmt_nc) + scale_y_log10(labels=fmt_y) +
  scale_colour_manual(values=cols[c("neutral","unlinked_saturating","linked_saturating")]) +
  labs(x=expression(N[c]), y=expression(pi[total])) +
  ggtitle("A  Total diversity", subtitle="Proportional mapping Ne = 0.1 Nc") + theme_lewontin() +
  theme(legend.position="bottom")

pB <- ggplot(d %>% filter(scenario %in% c("Linked direct","Linked saturating")),
             aes(Nc, 100*suppression_total, colour=scenario)) +
  geom_line(linewidth=0.7) + scale_x_log10(labels=fmt_nc) +
  scale_colour_manual(values=cols[c("linked_direct","linked_saturating")]) +
  labs(x=expression(N[c]), y="Suppression vs unlinked (%)") +
  ggtitle("B  Linkage-induced suppression", subtitle="Calibrated adjacent neighbor (d = 1 bp)") + theme_lewontin() +
  theme(legend.position="bottom")

pC <- ggplot(d %>% filter(scenario %in% c("Neutral","Unlinked saturating","Linked saturating")),
             aes(Nc, beta_pi_total, colour=scenario)) +
  geom_hline(yintercept=c(0,0.1), linetype=2, colour="grey45", linewidth=0.3) +
  geom_line(linewidth=0.7) + scale_x_log10(labels=fmt_nc) + scale_y_log10(labels=fmt_y) +
  scale_colour_manual(values=cols[c("neutral","unlinked_saturating","linked_saturating")]) +
  labs(x=expression(N[c]), y=expression(beta[total])) +
  ggtitle("C  Total elasticity", subtitle="Dashed lines: diagnostic [0, 0.1]") + theme_lewontin() +
  theme(legend.position="bottom")
fig1 <- (pA | pB) / pC + plot_layout(heights=c(1,1))
save_fig(fig1, "analysis/molecular_origins_stage3/figures/fig_stage3_diversity_suppression.pdf", width_mm=180, height_mm=145)

pD <- ggplot(b, aes(Nc, pi_total_linked, colour=bias_mode)) +
  geom_hline(yintercept=0.01643, linetype=2, colour="grey35", linewidth=0.4) +
  geom_line(linewidth=0.75) + scale_x_log10(labels=fmt_nc) +
  scale_colour_manual(values=c("Direct"="#F46D43","Saturating"="#3288BD")) +
  labs(x=expression(N[c]), y=expression(pi[total]~"linked")) +
  ggtitle("A  Linked diversity and target level", subtitle="Dashed: 0.01643 diagnostic benchmark") + theme_lewontin() +
  theme(legend.position="bottom")

pE <- ggplot(s %>% filter(sweep=="separation" & bias_mode=="saturating"),
             aes(d_bp, 100*suppression_total, colour=factor(Nc))) +
  geom_line(linewidth=0.6) + geom_point(size=0.8) +
  scale_x_continuous(trans="pseudo_log", breaks=c(0,1,10,20,100,725,2000)) +
  labs(x="Neighbor separation d (bp)", y="Suppression vs unlinked (%)") +
  ggtitle("B  Separation sensitivity", subtitle="Tract-saturating model") + theme_lewontin() +
  theme(legend.position="bottom")

pF <- ggplot(b %>% filter(bias_mode=="Saturating"), aes(Nc, B_link)) +
  geom_line(linewidth=0.7, colour="#3288BD") + scale_x_log10(labels=fmt_nc) +
  labs(x=expression(N[c]), y=expression(B[link])) +
  ggtitle("C  Background-selection factor", subtitle="B = exp[-a/(s+r_eff)]") + theme_lewontin()
fig2 <- (pD | pE) / pF + plot_layout(heights=c(1,1))
save_fig(fig2, "analysis/molecular_origins_stage3/figures/fig_stage3_budget_linkage.pdf", width_mm=180, height_mm=145)

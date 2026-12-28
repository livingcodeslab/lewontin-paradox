#!/usr/bin/env Rscript
suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(scales); library(dplyr) })
source("analysis/theme_lewontin.R")
d <- read.delim("analysis/molecular_origins_stage3/stage3_predictions.tsv", sep="\t", stringsAsFactors=FALSE)
b <- read.delim("analysis/molecular_origins_stage3/stage3_suppression_budget.tsv", sep="\t", stringsAsFactors=FALSE)
s <- read.delim("analysis/molecular_origins_stage3/stage3_linkage_sensitivity.tsv", sep="\t", stringsAsFactors=FALSE)
levs <- c("neutral","unlinked_direct","unlinked_saturating","linked_direct","linked_saturating")
labs <- c("neutral"="Neutral","unlinked_direct"="Unlinked direct","unlinked_saturating"="Unlinked saturating",
          "linked_direct"="Linked direct","linked_saturating"="Linked saturating")
cols <- setNames(c("#425764","#F46D43","#D53E4F","#FDAE61","#3288BD"), labs)
d$scenario_lab <- factor(labs[d$scenario], levels=unname(labs))
fmt_nc <- function(x) parse(text=paste0("10^{", format(log10(x), trim=TRUE), "}"))
fmt_y <- function(x) format(x, scientific=TRUE, trim=TRUE)

pA <- ggplot(d %>% filter(scenario %in% c("neutral","unlinked_saturating","linked_saturating")),
             aes(Nc, pi_total, colour=scenario_lab)) +
  geom_line(linewidth=0.7) + scale_x_log10(labels=fmt_nc) + scale_y_log10(labels=fmt_y) +
  scale_colour_manual(values=cols, breaks=unname(labs[c("neutral","unlinked_saturating","linked_saturating")])) +
  labs(x=expression(N[c]), y=expression(pi[total]), colour=NULL) +
  ggtitle("A  Total diversity", subtitle="Ne = 0.1 Nc; M = 0.2 Nc") + theme_lewontin() +
  theme(legend.position="bottom")

pB <- ggplot(d %>% filter(scenario %in% c("neutral","unlinked_saturating","linked_saturating")),
             aes(Nc, pi_co, colour=scenario_lab)) +
  geom_line(linewidth=0.7) + scale_x_log10(labels=fmt_nc) + scale_y_log10(labels=fmt_y) +
  scale_colour_manual(values=cols, breaks=unname(labs[c("neutral","unlinked_saturating","linked_saturating")])) +
  labs(x=expression(N[c]), y=expression(pi[co]), colour=NULL) +
  ggtitle("B  GC-conserving component", subtitle="Near-complete overlap of unlinked and linked") + theme_lewontin() +
  theme(legend.position="bottom")

pC <- ggplot(d %>% filter(scenario %in% c("neutral","unlinked_saturating","linked_saturating")),
             aes(Nc, beta_pi_total, colour=scenario_lab)) +
  geom_hline(yintercept=c(0,0.1), linetype=2, colour="grey45", linewidth=0.3) +
  geom_line(linewidth=0.7) + scale_x_log10(labels=fmt_nc) + scale_y_log10(labels=fmt_y) +
  scale_colour_manual(values=cols, breaks=unname(labs[c("neutral","unlinked_saturating","linked_saturating")])) +
  labs(x=expression(N[c]), y=expression(beta[total]), colour=NULL) +
  ggtitle("C  Total elasticity", subtitle="Dashed: diagnostic band [0, 0.1]") + theme_lewontin() +
  theme(legend.position="bottom")

pD <- ggplot(d %>% filter(scenario %in% c("linked_direct","linked_saturating")),
             aes(Nc, 100*suppression_total, colour=scenario_lab)) +
  geom_line(linewidth=0.7) + scale_x_log10(labels=fmt_nc) +
  scale_colour_manual(values=cols, breaks=unname(labs[c("linked_direct","linked_saturating")])) +
  labs(x=expression(N[c]), y="Suppression vs unlinked (%)", colour=NULL) +
  ggtitle("D  Linkage-induced suppression", subtitle="Adjacent neighbor, d = 1 bp, r_bp = 1e-8") + theme_lewontin() +
  theme(legend.position="bottom")

fig1 <- (pA | pB) / (pC | pD) + plot_layout(heights=c(1,1))
save_fig(fig1, "analysis/molecular_origins_stage3/figures/fig_stage3_diversity_suppression.pdf", width_mm=180, height_mm=155)

b$bias_lab <- factor(ifelse(b$bias_mode=="direct","Direct","Saturating"), levels=c("Direct","Saturating"))
bcols <- c("Direct"="#F46D43","Saturating"="#3288BD")

pE <- ggplot(b, aes(Nc, pi_total_linked, colour=bias_lab)) +
  geom_hline(yintercept=0.01643, linetype=2, colour="grey35", linewidth=0.4) +
  geom_line(linewidth=0.75) + scale_x_log10(labels=fmt_nc) + scale_y_log10(labels=fmt_y) +
  scale_colour_manual(values=bcols) +
  labs(x=expression(N[c]), y=expression(pi[total]~"linked"), colour=NULL) +
  ggtitle("A  Linked level and benchmark", subtitle="Dashed: 0.01643") + theme_lewontin() +
  theme(legend.position="bottom")

pF <- ggplot(b, aes(Nc, 1000*abs(B_link-1), colour=bias_lab)) +
  geom_line(linewidth=0.75) + scale_x_log10(labels=fmt_nc) +
  scale_colour_manual(values=bcols) +
  labs(x=expression(N[c]), y=expression(1000~(1-B[link])), colour=NULL) +
  ggtitle("B  Realised linkage factor", subtitle="Finite-N efficacy closure B_N") + theme_lewontin() +
  theme(legend.position="bottom")

pG <- ggplot(b, aes(Nc, min_beta_under_level, colour=bias_lab)) +
  geom_hline(yintercept=0.1, linetype=2, colour="grey35", linewidth=0.4) +
  geom_line(linewidth=0.75) + scale_x_log10(labels=fmt_nc) + scale_y_log10(labels=fmt_y) +
  scale_colour_manual(values=bcols) +
  labs(x=expression(N[c]), y=expression(min~beta[total]~"at level target"), colour=NULL) +
  ggtitle("C  No constant-B overlap", subtitle="Minimum elasticity under level constraint") + theme_lewontin() +
  theme(legend.position="bottom")

sep <- s %>% filter(sweep=="separation" & bias_mode=="saturating")
sep$Nc_lab <- factor(paste0("Nc=1e", format(log10(sep$Nc), trim=TRUE)),
                     levels=paste0("Nc=1e", format(log10(sort(unique(sep$Nc))), trim=TRUE)))
pS <- ggplot(sep, aes(d_bp, 100*suppression_total, colour=Nc_lab)) +
  geom_line(linewidth=0.6) + geom_point(size=0.8) +
  scale_x_continuous(trans="pseudo_log", breaks=c(0,1,10,20,100,725,2000)) +
  scale_colour_viridis_d(end=0.85) +
  labs(x="Neighbor separation d (bp)", y="Suppression (%)", colour=NULL) +
  ggtitle("D  Separation sensitivity", subtitle="Saturating model, r_bp = 1e-8") + theme_lewontin() +
  theme(legend.position="bottom")
fig2 <- (pE | pF) / (pG | pS) + plot_layout(heights=c(1,1))
save_fig(fig2, "analysis/molecular_origins_stage3/figures/fig_stage3_budget_linkage.pdf", width_mm=180, height_mm=155)

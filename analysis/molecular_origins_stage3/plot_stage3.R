#!/usr/bin/env Rscript
suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(scales); library(dplyr) })
source("analysis/theme_lewontin.R")
d <- read.delim("analysis/molecular_origins_stage3/stage3_predictions.tsv", sep="\t", stringsAsFactors=FALSE)
b <- read.delim("analysis/molecular_origins_stage3/stage3_suppression_budget.tsv", sep="\t", stringsAsFactors=FALSE)
s <- read.delim("analysis/molecular_origins_stage3/stage3_linkage_sensitivity.tsv", sep="\t", stringsAsFactors=FALSE)
cols <- c("neutral"="#425764","unlinked_direct"="#F46D43","linked_direct"="#FDAE61",
          "unlinked_saturating"="#D53E4F","linked_saturating"="#3288BD")
labs <- c("neutral"="Neutral","unlinked_direct"="Unlinked direct","linked_direct"="Linked direct",
          "unlinked_saturating"="Unlinked saturating","linked_saturating"="Linked saturating")
d$scenario_lab <- factor(labs[d$scenario], levels=unname(labs))
fmt_nc <- function(x) parse(text=paste0("10^{", format(log10(x), trim=TRUE), "}"))
fmt_y <- function(x) format(x, scientific=TRUE, trim=TRUE)

subA <- d %>% filter(scenario %in% c("neutral","unlinked_saturating","linked_saturating"))
pA <- ggplot(subA, aes(Nc, pi_total, colour=scenario_lab)) +
  geom_line(linewidth=0.7) + scale_x_log10(labels=fmt_nc) + scale_y_log10(labels=fmt_y) +
  scale_colour_manual(values=cols, breaks=unname(labs[c("neutral","unlinked_saturating","linked_saturating")])) +
  labs(x=expression(N[c]), y=expression(pi[total]), colour=NULL) +
  ggtitle("A  Total diversity", subtitle="Linked nominal and 100x safety envelope overlap near unlinked") + theme_lewontin() +
  theme(legend.position="bottom")

subB <- d %>% filter(scenario %in% c("unlinked_saturating","linked_saturating"))
pB <- ggplot(subB, aes(Nc, pi_total_lower, colour=scenario_lab)) +
  geom_line(linewidth=0.7) +
  scale_x_log10(labels=fmt_nc) + scale_y_log10(labels=fmt_y) +
  scale_colour_manual(values=cols, breaks=unname(labs[c("unlinked_saturating","linked_saturating")])) +
  labs(x=expression(N[c]), y=expression(pi[total]~"lower envelope"), colour=NULL) +
  ggtitle("B  Conservative linked lower bound", subtitle="Envelope: 100x two-site BGS, capped at 25%") + theme_lewontin() +
  theme(legend.position="bottom")

subC <- d %>% filter(scenario %in% c("neutral","unlinked_saturating","linked_saturating"))
pC <- ggplot(subC, aes(Nc, beta_pi_total, colour=scenario_lab)) +
  geom_hline(yintercept=c(0,0.1), linetype=2, colour="grey45", linewidth=0.3) +
  geom_line(linewidth=0.7) + scale_x_log10(labels=fmt_nc) + scale_y_log10(labels=fmt_y) +
  scale_colour_manual(values=cols, breaks=unname(labs[c("neutral","unlinked_saturating","linked_saturating")])) +
  labs(x=expression(N[c]), y=expression(beta[total]), colour=NULL) +
  ggtitle("C  Total elasticity", subtitle="Dashed: diagnostic band [0, 0.1]") + theme_lewontin() +
  theme(legend.position="bottom")

pD <- ggplot(b %>% filter(bias_kind=="saturating"), aes(Nc)) +
  geom_line(aes(y=100*S_envelope, colour="Envelope max"), linewidth=0.7) +
  geom_line(aes(y=100*required_total_suppression, colour="Required for level"), linewidth=0.7) +
  geom_hline(yintercept=0.1*100, linetype=2, colour="grey45", linewidth=0.3) +
  scale_x_log10(labels=fmt_nc) + scale_colour_manual(values=c("Envelope max"="#3288BD","Required for level"="#D53E4F")) +
  labs(x=expression(N[c]), y="Suppression (%)", colour=NULL) +
  ggtitle("D  Required vs available suppression", subtitle="Diagnostic target 0.01643") + theme_lewontin() +
  theme(legend.position="bottom")
fig1 <- (pA | pB) / (pC | pD)
save_fig(fig1, "analysis/molecular_origins_stage3/figures/fig_stage3_diversity_suppression.pdf", width_mm=180, height_mm=155)

pE <- ggplot(b %>% filter(bias_kind=="saturating"), aes(Nc, pi_total_lower, colour="Lower envelope")) +
  geom_hline(yintercept=0.01643, linetype=2, colour="grey35", linewidth=0.4) +
  geom_line(linewidth=0.75) +
  scale_x_log10(labels=fmt_nc) + scale_y_log10(labels=fmt_y) +
  scale_colour_manual(values=c("Lower envelope"="#3288BD")) +
  labs(x=expression(N[c]), y=expression(pi[total]~"linked lower"), colour=NULL) +
  ggtitle("A  Lower-envelope level", subtitle="Dashed: 0.01643 benchmark") + theme_lewontin() +
  theme(legend.position="bottom")

pF <- ggplot(b %>% filter(bias_kind=="saturating"), aes(Nc, shortfall_ratio)) +
  geom_line(linewidth=0.75, colour="#D53E4F") +
  scale_x_log10(labels=fmt_nc) +
  labs(x=expression(N[c]), y="Required / envelope suppression") +
  ggtitle("B  Suppression shortfall", subtitle="Ratio > 1 where level benchmark is active") + theme_lewontin()

sep <- s %>% filter(sweep=="separation" & bias_kind=="saturating")
sep$Nc_lab <- factor(paste0("Nc=1e", format(log10(sep$Nc), trim=TRUE)))
pG <- ggplot(sep, aes(d_bp, 100*S_nominal, colour=Nc_lab)) +
  geom_line(linewidth=0.6) + geom_point(size=0.8) +
  scale_x_continuous(trans="pseudo_log", breaks=c(0,1,10,20,100,725,2000)) +
  scale_colour_viridis_d(end=0.85) +
  labs(x="Neighbor separation d (bp)", y="Nominal suppression (%)", colour=NULL) +
  ggtitle("C  Separation sensitivity", subtitle="Nominal BGS baseline, r_bp=1e-8") + theme_lewontin() +
  theme(legend.position="bottom")

ss <- s %>% filter(sweep=="s_scale" & bias_kind=="saturating")
ss$s_lab <- factor(paste0("s x", format(ss$s_scale, trim=TRUE)))
pS <- ggplot(ss, aes(s_lab, 100*S_nominal, fill=s_lab)) +
  geom_col(width=0.65, fill="#3288BD") +
  labs(x="s_eff scale", y="Matched nominal suppression (%)") +
  ggtitle("D  Matched selection sensitivity", subtitle="Unlinked denominator uses the same scaled s_eff") + theme_lewontin() +
  theme(legend.position="none")
fig2 <- (pE | pF) / (pG | pS)
save_fig(fig2, "analysis/molecular_origins_stage3/figures/fig_stage3_budget_linkage.pdf", width_mm=180, height_mm=155)

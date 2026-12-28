#!/usr/bin/env Rscript
suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(scales); library(dplyr) })
source("analysis/theme_lewontin.R")
d <- read.delim("analysis/molecular_origins_stage3/stage3_predictions.tsv", sep="\t", stringsAsFactors=FALSE)
b <- read.delim("analysis/molecular_origins_stage3/stage3_suppression_budget.tsv", sep="\t", stringsAsFactors=FALSE)
e <- read.delim("analysis/molecular_origins_stage3/stage3_small_eight_haplotype_validation.tsv", sep="\t", stringsAsFactors=FALSE)
s <- read.delim("analysis/molecular_origins_stage3/stage3_exact_chain_sensitivity.tsv", sep="\t", stringsAsFactors=FALSE)
cols <- c("neutral"="#425764","unlinked_direct"="#F46D43","unlinked_saturating"="#3288BD")
labs <- c("neutral"="Neutral","unlinked_direct"="Unlinked direct","unlinked_saturating"="Unlinked saturating")
d$scenario_lab <- factor(labs[d$scenario], levels=unname(labs))
fmt_nc <- function(x) parse(text=paste0("10^{", format(log10(x), trim=TRUE), "}"))
fmt_y <- function(x) format(x, scientific=TRUE, trim=TRUE)
pA <- ggplot(d, aes(Nc, pi_total, colour=scenario_lab)) + geom_line(linewidth=0.7) +
  scale_x_log10(labels=fmt_nc) + scale_y_log10(labels=fmt_y) +
  scale_colour_manual(values=cols, breaks=unname(labs)) +
  labs(x=expression(N[c]), y=expression(pi[total]), colour=NULL) +
  ggtitle("A  Matched unlinked total diversity", subtitle="Stage 2 exact; linked grid unresolved") + theme_lewontin() + theme(legend.position="bottom")
pB <- ggplot(d, aes(Nc, pi_co, colour=scenario_lab)) + geom_line(linewidth=0.7) +
  scale_x_log10(labels=fmt_nc) + scale_y_log10(labels=fmt_y) +
  scale_colour_manual(values=cols, breaks=unname(labs)) +
  labs(x=expression(N[c]), y=expression(pi[co]), colour=NULL) +
  ggtitle("B  GC-conserving component", subtitle="Neutral, direct and saturating matched unlinked") + theme_lewontin() + theme(legend.position="bottom")
pC <- ggplot(d, aes(Nc, beta_pi_total, colour=scenario_lab)) +
  geom_hline(yintercept=c(0,0.1), linetype=2, colour="grey45", linewidth=0.3) +
  geom_line(linewidth=0.7) + scale_x_log10(labels=fmt_nc) + scale_y_log10(labels=fmt_y) +
  scale_colour_manual(values=cols, breaks=unname(labs)) +
  labs(x=expression(N[c]), y=expression(beta[total]), colour=NULL) +
  ggtitle("C  Matched unlinked elasticity", subtitle="Dashed: diagnostic band [0, 0.1]") + theme_lewontin() + theme(legend.position="bottom")
pD <- ggplot(b %>% filter(bias_kind=="saturating"), aes(Nc, 100*required_total_suppression)) +
  geom_line(linewidth=0.75, colour="#3288BD") +
  geom_hline(yintercept=0.1*100, linetype=2, colour="grey45", linewidth=0.3) +
  scale_x_log10(labels=fmt_nc) +
  labs(x=expression(N[c]), y="Required suppression (%)") +
  ggtitle("D  Diagnostic suppression requirement", subtitle="To reach total diversity 0.01643 (not a linked prediction)") + theme_lewontin()
fig1 <- (pA | pB) / (pC | pD)
save_fig(fig1, "analysis/molecular_origins_stage3/figures/fig_stage3_diversity_suppression.pdf", width_mm=180, height_mm=155)
e$recomb_f <- factor(paste0("r=", e$recomb))
pE <- ggplot(e %>% filter(s>0), aes(factor(paste0("M=",M," mu=",mu," s=",s)), 100*relative_suppression_Qco, fill=recomb_f)) +
  geom_col(position="dodge", width=0.7) +
  labs(x="Exact chain parameters", y="Q_co suppression vs r=1 (%)", fill="Recomb r") +
  ggtitle("A  Exact finite-M chain suppression", subtitle="M=4,5; suppression relative to matched r=1 chain") + theme_lewontin() +
  theme(axis.text.x=element_text(angle=35,hjust=1), legend.position="bottom")
pF <- ggplot(s %>% filter(sweep=="recombination"), aes(r, 100*relative_total_supp, colour="Total")) +
  geom_line(linewidth=0.7) + geom_point(size=1) +
  labs(x="Recombination parameter r", y="Total suppression (%)", colour=NULL) +
  ggtitle("B  Exact-chain recombination sensitivity", subtitle="M=4, mu=0.02, s=0.2") + theme_lewontin()
pG <- ggplot(s %>% filter(sweep=="selection"), aes(s, 100*relative_total_supp)) +
  geom_line(linewidth=0.7, colour="#F46D43") + geom_point(size=1) +
  scale_x_log10() +
  labs(x="Selection s", y="Total suppression (%)") +
  ggtitle("C  Exact-chain selection sensitivity", subtitle="M=4, mu=0.02, r=0") + theme_lewontin()
pH <- ggplot(e %>% filter(s==0), aes(recomb, 100*relative_suppression_total)) +
  geom_col(fill="#425764", width=0.6) +
  labs(x="Recombination r", y="Neutral suppression (%)") +
  ggtitle("D  Neutral r-invariance check", subtitle="Absolute difference < 1e-12") + theme_lewontin()
fig2 <- (pE | pF) / (pG | pH)
save_fig(fig2, "analysis/molecular_origins_stage3/figures/fig_stage3_budget_linkage.pdf", width_mm=180, height_mm=155)

#!/usr/bin/env Rscript
suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(scales); library(dplyr) })
source("analysis/theme_lewontin.R")
d <- read.delim("analysis/molecular_origins_stage2/stage2_predictions.tsv", sep="\t", stringsAsFactors=FALSE)
d$scenario <- factor(d$scenario, levels=c("neutral","direct","saturating"),
                     labels=c("Neutral","Direct bias","Tract-saturating"))
cols <- c("Neutral"="#425764", "Direct bias"="#D53E4F", "Tract-saturating"="#3288BD")
fmt_nc <- function(x) parse(text=paste0("10^{", format(log10(x), trim=TRUE), "}"))

p1 <- ggplot(d, aes(Nc, pi_total, colour=scenario)) +
  geom_line(linewidth=0.7) + scale_x_log10(labels=fmt_nc) + scale_y_log10(labels=function(x) format(x, scientific=TRUE, trim=TRUE)) +
  scale_colour_manual(values=cols) + labs(x=expression(N[c]), y=expression(pi[total])) +
  ggtitle("A  Total diversity", subtitle="Proportional mapping: Ne = 0.1 Nc") + theme_lewontin() +
  theme(legend.position="bottom")

p2 <- ggplot(d %>% filter(scenario != "Neutral"), aes(Nc, pi_ch, colour=scenario, linetype="GC-changing")) +
  geom_line(linewidth=0.7) +
  geom_line(aes(y=pi_co, linetype="GC-conserving"), linewidth=0.7) +
  scale_x_log10(labels=fmt_nc) + scale_y_log10(labels=function(x) format(x, scientific=TRUE, trim=TRUE)) +
  scale_colour_manual(values=cols) + scale_linetype_manual(values=c("GC-changing"="solid","GC-conserving"="dashed")) +
  labs(x=expression(N[c]), y=expression(pi[ch]~"or"~pi[co])) +
  ggtitle("B  Components", subtitle="Selected models") + theme_lewontin() +
  theme(legend.position="bottom", legend.box="vertical")

p3 <- ggplot(d, aes(Nc, beta_pi_total, colour=scenario)) +
  geom_hline(yintercept=c(0,0.1), linetype=2, colour="grey45", linewidth=0.3) +
  geom_line(linewidth=0.7) + scale_x_log10(labels=fmt_nc) +
  scale_colour_manual(values=cols) + labs(x=expression(N[c]), y=expression(beta[total])) +
  ggtitle("C  Total elasticity", subtitle="Dashed lines: diagnostic [0, 0.1]") + theme_lewontin() +
  theme(legend.position="bottom")

fig1 <- (p1 | p2) / p3 + plot_layout(heights=c(1,1))
save_fig(fig1, "analysis/molecular_origins_stage2/figures/fig_stage2_diversity_elasticity.pdf", width_mm=180, height_mm=150)

# Figure 2: admissible beta_co interval and departures
d2 <- d %>% filter(scenario == "Tract-saturating")
pA <- ggplot(d, aes(Nc, beta_pi_total, colour=scenario)) +
  annotate("rect", xmin=1e2, xmax=1e13, ymin=0, ymax=0.1, fill="grey85", alpha=0.5) +
  geom_line(linewidth=0.7) + scale_x_log10(labels=fmt_nc) +
  scale_colour_manual(values=cols) + labs(x=expression(N[c]), y=expression(beta[total])) +
  ggtitle("A  Diagnostic target region", subtitle="Shaded: 0 <= beta_total <= 0.1") + theme_lewontin() +
  theme(legend.position="bottom")

pB <- ggplot(d2, aes(Nc)) +
  geom_ribbon(aes(ymin=pmax(admissible_beta_co_lower,-1), ymax=pmin(admissible_beta_co_upper,1.5)),
              fill="#3288BD", alpha=0.18) +
  geom_line(aes(y=admissible_beta_co_lower), linetype=2, linewidth=0.45, colour="#3288BD") +
  geom_line(aes(y=admissible_beta_co_upper), linetype=2, linewidth=0.45, colour="#3288BD") +
  geom_line(aes(y=beta_pi_co), linewidth=0.8, colour="#D53E4F") +
  scale_x_log10(labels=fmt_nc) + coord_cartesian(ylim=c(-0.5,1.5)) +
  labs(x=expression(N[c]), y=expression(beta[co])) +
  ggtitle("B  Admissible beta_co interval", subtitle="Band: total elasticity in [0, 0.1]; red: model") + theme_lewontin()

fig2 <- pA | pB
save_fig(fig2, "analysis/molecular_origins_stage2/figures/fig_stage2_interval_diagnostic.pdf", width_mm=180, height_mm=95)

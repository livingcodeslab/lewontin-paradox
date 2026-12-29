#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(ggplot2);library(dplyr);library(patchwork);library(jsonlite);library(tidyr)})
out <- "analysis/molecular_origins_stage7"
th <- theme_bw(base_size=8)+theme(legend.position="bottom",
  panel.grid.minor=element_blank(),strip.background=element_rect(fill="#eeeeee"),
  plot.title=element_text(size=9,face="bold",margin=margin(b=5)),
  plot.margin=margin(6,8,6,6), legend.key.size=unit(.35,"cm"),
  legend.text=element_text(size=7), legend.title=element_blank())
d <- read.delim(file.path(out,"stage7_stationary.tsv"))
s <- read.delim(file.path(out,"stage7_scenarios.tsv"))
cols <- c("permanent_g0.014"="#1b9e77","permanent_g0.05"="#d95f02",
          "permanent_g0.178"="#7570b3","sw_g0.05_half"="#e7298a",
          "sw_g0.05_full"="#a6761d","sw_g0.178_half"="#66a61e",
          "sw_g0.178_full"="#e6ab02","ws_only"="#333333")
labs <- c(permanent_g0.014="Perm g=.014",permanent_g0.05="Perm g=.05",
          permanent_g0.178="Perm g=.178",sw_g0.05_half="Switch g=.05, 0.5 λmax",
          sw_g0.05_full="Switch g=.05, λmax",sw_g0.178_half="Switch g=.178, 0.5 λmax",
          sw_g0.178_full="Switch g=.178, λmax",ws_only="W/S-only")
d$scenario <- factor(d$scenario, levels=names(cols))
sel <- c("sw_g0.05_half","sw_g0.05_full","sw_g0.178_half","sw_g0.178_full")
dz <- d %>% filter(scenario %in% sel)
cap <- 0.01643
pA <- ggplot(dz,aes(log10Nc,T_minus_limit,colour=scenario,fill=scenario))+
  geom_hline(yintercept=0,colour="#888888",linewidth=.35)+
  geom_ribbon(aes(ymin=T_minus_limit-T_err,ymax=T_minus_limit+T_err),alpha=.16,colour=NA)+
  geom_line(linewidth=.65)+scale_colour_manual(values=cols,labels=labs)+
  scale_fill_manual(values=cols,labels=labs)+
  labs(x=expression(log[10]*N[c]),y=expression(T(N[c])-T[infinity]),
       title="A  Finite-population correction sign (bands: total error budget)")+th
pB <- ggplot(dz,aes(log10Nc,beta,colour=scenario,fill=scenario))+
  geom_hline(yintercept=c(0,0.1),colour="#cc3333",linetype="dotted",linewidth=.35)+
  geom_ribbon(aes(ymin=beta_lo,ymax=beta_hi),alpha=.16,colour=NA)+
  geom_line(linewidth=.65)+scale_colour_manual(values=cols,labels=labs)+
  scale_fill_manual(values=cols,labels=labs)+
  labs(x=expression(log[10]*N[c]),y=expression(beta==d*log*T/d*log*N[c]),
       title="B  Stationary sensitivity β with controlled error bands")+th
pC <- ggplot(d %>% filter(scenario %in% sel),aes(log10Nc,T,colour=scenario,fill=scenario))+
  geom_hline(yintercept=cap,colour="#cc3333",linetype="dotted",linewidth=.35)+
  geom_ribbon(aes(ymin=T_lo,ymax=T_hi),alpha=.16,colour=NA)+
  geom_line(linewidth=.65)+scale_colour_manual(values=cols,labels=labs)+
  scale_fill_manual(values=cols,labels=labs)+
  labs(x=expression(log[10]*N[c]),y=expression(T(N[c])),title="C  Total diversity versus cap 0.01643")+th
fig1 <- (pA / pB / pC) + plot_layout(guides="collect") +
  plot_annotation(theme=theme(legend.position="bottom"))
ggsave(file.path(out,"figures/fig_stage7_correction_sensitivity.pdf"),fig1,width=8.2,height=9.2)
ggsave(file.path(out,"figures/fig_stage7_correction_sensitivity.png"),fig1,width=8.2,height=9.2,dpi=190)

# all-scenario bounds figure
p1 <- ggplot(d,aes(log10Nc,T,colour=scenario,fill=scenario))+
  geom_hline(yintercept=cap,colour="#cc3333",linetype="dotted",linewidth=.35)+
  geom_ribbon(aes(ymin=T_lo,ymax=T_hi),alpha=.14,colour=NA)+
  geom_line(linewidth=.55)+scale_colour_manual(values=cols,labels=labs)+
  scale_fill_manual(values=cols,labels=labs)+
  facet_wrap(~scenario,scales="free_y",ncol=4)+
  labs(x=expression(log[10]*N[c]),y=expression(T(N[c])),title="A  Total-diversity bounds across all scenarios")+th+
  theme(legend.position="none")
p2 <- ggplot(d,aes(log10Nc,beta,colour=scenario,fill=scenario))+
  geom_hline(yintercept=c(0,0.1),colour="#cc3333",linetype="dotted",linewidth=.35)+
  geom_ribbon(aes(ymin=beta_lo,ymax=beta_hi),alpha=.14,colour=NA)+
  geom_line(linewidth=.55)+scale_colour_manual(values=cols,labels=labs)+
  scale_fill_manual(values=cols,labels=labs)+
  facet_wrap(~scenario,scales="free_y",ncol=4)+
  labs(x=expression(log[10]*N[c]),y=expression(beta),title="B  Sensitivity bounds across all scenarios")+th+
  theme(legend.position="none")
fig2 <- (p1 / p2)
ggsave(file.path(out,"figures/fig_stage7_bounds.pdf"),fig2,width=10.6,height=6.2)
ggsave(file.path(out,"figures/fig_stage7_bounds.png"),fig2,width=10.6,height=6.2,dpi=190)

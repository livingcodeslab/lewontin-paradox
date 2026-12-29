#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(ggplot2);library(dplyr);library(patchwork);library(jsonlite)})
out <- "analysis/molecular_origins_stage6"
th <- theme_bw(base_size=8)+theme(legend.position="bottom",panel.grid.minor=element_blank(),
  strip.background=element_rect(fill="#eeeeee"),plot.title=element_text(size=8.5,face="bold"))
cols <- c("permanent_g014"="#1b9e77","permanent_g050"="#d95f02","permanent_g178"="#7570b3",
          "sw_g005_lam1"="#e7298a","sw_g0178_lam1"="#66a61e","perturb_g014_lam1"="#e6ab02",
          "ws_only"="#444444","neutral"="#999999")
labs <- c(permanent_g014="Permanent g=0.014",permanent_g050="Permanent g=0.05",
          permanent_g178="Permanent g=0.178",sw_g005_lam1="Switch g=.05, λ=λmax",
          sw_g0178_lam1="Switch g=.178, λ=λmax",perturb_g014_lam1="Switch g=.014, λ=λmax (1st-order)",
          ws_only="W/S-only",neutral="Neutral")
p <- read.delim(file.path(out,"stage6_predictions.tsv"))
sel <- c("neutral","ws_only","permanent_g014","permanent_g050","permanent_g178",
         "sw_g005_lam1","sw_g0178_lam1","perturb_g014_lam1")
d <- p %>% filter(scenario %in% sel) %>% mutate(scenario=factor(scenario,levels=sel))
cap <- 0.01643
g1 <- ggplot(d,aes(Nc,pi_total,colour=scenario,linetype=scenario))+
  geom_hline(yintercept=cap,colour="red",linetype="dotted")+
  geom_line(linewidth=.45)+scale_x_log10()+scale_y_log10(breaks=c(1e-5,1e-4,1e-3,1e-2,.01643,.1,.5))+
  scale_colour_manual(values=cols,labels=labs)+scale_linetype_manual(values=rep(c("solid","dashed","dotted"),length.out=8),labels=labs)+
  labs(x="Census size Nc",y=expression(pi[total]),title="A  Diversity across census size",colour=NULL,linetype=NULL)+th
g2 <- ggplot(d %>% filter(Nc>=1e8),aes(Nc,pi_total,colour=scenario,linetype=scenario))+
  geom_hline(yintercept=cap,colour="red",linetype="dotted")+
  geom_line(linewidth=.55)+scale_x_log10()+scale_y_log10()+
  scale_colour_manual(values=cols,labels=labs)+scale_linetype_manual(values=rep(c("solid","dashed","dotted"),length.out=8),labels=labs)+
  labs(x="Census size Nc",y=expression(pi[total]),title="B  High-census five-decade zoom",colour=NULL,linetype=NULL)+th
g3 <- ggplot(d,aes(Nc,beta_pi_total,colour=scenario,linetype=scenario))+
  geom_hline(yintercept=c(0,0.1),colour="red",linetype="dotted")+
  geom_line(linewidth=.45)+scale_x_log10()+
  scale_colour_manual(values=cols,labels=labs)+scale_linetype_manual(values=rep(c("solid","dashed","dotted"),length.out=8),labels=labs)+
  coord_cartesian(ylim=c(-.25,.9))+
  labs(x="Census size Nc",y="Elasticity β = d log π / d log Nc",title="C  Local elasticity",colour=NULL,linetype=NULL)+th
ggsave(file.path(out,"figures/fig_stage6_predictions.pdf"),(g1|g2)/(g3)+plot_layout(guides="collect"),width=7.1,height=5.8)
ggsave(file.path(out,"figures/fig_stage6_predictions.png"),(g1|g2)/(g3)+plot_layout(guides="collect"),width=7.1,height=5.8,dpi=180)

lc <- read.delim(file.path(out,"stage6_large_census_curve.tsv")) %>% filter(!is.na(dT_dloglambda),is.finite(lambda_rate),lambda_rate>0)
pb <- read.delim(file.path(out,"stage6_persistence_boundaries.tsv"))
lc$g_f <- factor(paste0("g=",lc$g),levels=c("g=0.014","g=0.05","g=0.178"))
pb$g_f <- factor(paste0("g=",pb$g),levels=c("g=0.014","g=0.05","g=0.178"))
pc <- c("g=0.014"="#1b9e77","g=0.05"="#d95f02","g=0.178"="#7570b3")
a <- ggplot(lc,aes(lambda_rate,pi_total_lim,colour=g_f))+geom_line(linewidth=.7)+
  geom_hline(yintercept=cap,colour="red",linetype="dotted")+
  geom_point(data=pb,aes(lambda_max,pi_total_at_lambda_max),size=1.8,show.legend=FALSE)+
  scale_x_log10()+scale_colour_manual(values=pc)+
  labs(x=expression("Flipping rate λ (generations"^{-1}*")"),y=expression(pi[total]^"lim"),title="A  Limiting diversity vs switching rate",colour=NULL)+th
b <- ggplot(lc,aes(lambda_rate,dT_dloglambda,colour=g_f))+geom_line(linewidth=.7)+
  scale_x_log10()+scale_colour_manual(values=pc)+
  labs(x=expression("Flipping rate λ (generations"^{-1}*")"),y="d π_lim / d log λ",title="B  Monotonicity: derivative positive",colour=NULL)+th
ggsave(file.path(out,"figures/fig_stage6_persistence.pdf"),a|b,width=7.1,height=3.2)
ggsave(file.path(out,"figures/fig_stage6_persistence.png"),a|b,width=7.1,height=3.2,dpi=180)

qr <- read.delim(file.path(out,"stage6_qualifying_ranges.tsv")) %>%
  mutate(status=ifelse(endpoint_excluded,"excluded",ifelse(endpoint_supported,"supported",ifelse(endpoint_qual_prob>0.5,"likely qualifying","unresolved"))))
rp <- p %>% filter(scenario %in% c("permanent_g014","permanent_g050","permanent_g178","sw_g005_lam1","sw_g0178_lam1")) %>%
  mutate(scenario=factor(scenario,levels=c("permanent_g014","permanent_g050","permanent_g178","sw_g005_lam1","sw_g0178_lam1")))
r1 <- ggplot(rp,aes(Nc,beta_pi_total,colour=scenario,fill=scenario))+
  geom_ribbon(aes(ymin=beta_lo,ymax=beta_hi),alpha=.12,colour=NA)+
  geom_line(linewidth=.5)+geom_hline(yintercept=c(0,.1),colour="red",linetype="dotted")+
  scale_x_log10()+scale_colour_manual(values=cols,labels=labs)+scale_fill_manual(values=cols,labels=labs)+
  coord_cartesian(ylim=c(-.2,.8))+
  labs(x="Census size Nc",y="Elasticity β (95% band)",title="A  Elasticity and bootstrap uncertainty",colour=NULL,fill=NULL)+th
qsel <- qr %>% filter(scenario %in% c("permanent_g014","permanent_g050","permanent_g178","sw_g005_lam05","sw_g005_lam1","sw_g0178_lam05","sw_g0178_lam1","perturb_g014_lam05"))
r2 <- ggplot(qsel,aes(endpoint_qual_prob,reorder(scenario,endpoint_qual_prob),fill=status))+
  geom_col(width=.65)+scale_x_continuous(limits=c(0,1))+
  scale_fill_manual(values=c(excluded="#b2182b",unresolved="#999999",likely="#4d4d4d",supported="#2166ac"))+
  labs(x="Endpoint qualification probability",y=NULL,title="B  High-census endpoint (central criterion)",fill=NULL)+th+
  theme(legend.position="bottom")
ggsave(file.path(out,"figures/fig_stage6_ranges.pdf"),r1/r2,width=7.1,height=5.4)
ggsave(file.path(out,"figures/fig_stage6_ranges.png"),r1/r2,width=7.1,height=5.4,dpi=180)

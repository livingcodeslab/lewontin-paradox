#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(ggplot2);library(dplyr);library(patchwork);library(jsonlite);library(tidyr)})
out <- "analysis/molecular_origins_stage6"
th <- theme_bw(base_size=8)+theme(legend.position="bottom",
  panel.grid.minor=element_blank(),strip.background=element_rect(fill="#eeeeee"),
  plot.title=element_text(size=9,face="bold",margin=margin(b=5)),
  plot.margin=margin(6,8,6,6), legend.key.size=unit(.35,"cm"),
  legend.text=element_text(size=7), legend.title=element_blank())
cols <- c("permanent_g014"="#1b9e77","permanent_g050"="#d95f02","permanent_g178"="#7570b3",
          "sw_g005_lam1"="#e7298a","sw_g0178_lam1"="#66a61e","perturb_g014_lam1"="#e6ab02",
          "ws_only"="#444444","neutral"="#999999")
labs <- c(permanent_g014="Perm g=.014",permanent_g050="Perm g=.05",
          permanent_g178="Perm g=.178",sw_g005_lam1="Switch g=.05",
          sw_g0178_lam1="Switch g=.178",perturb_g014_lam1="Switch g=.014 (1st order)",
          ws_only="W/S-only",neutral="Neutral")
p <- read.delim(file.path(out,"stage6_predictions.tsv"))
sel <- c("neutral","ws_only","permanent_g014","permanent_g050","permanent_g178",
         "sw_g005_lam1","sw_g0178_lam1","perturb_g014_lam1")
d <- p %>% filter(scenario %in% sel) %>% mutate(scenario=factor(scenario,levels=sel))
cap <- 0.01643
lty <- c("solid","dashed","dotted","dotdash","longdash","twodash","solid","dashed")
g1 <- ggplot(d,aes(Nc,pi_total,colour=scenario,linetype=scenario))+
  geom_hline(yintercept=cap,colour="red",linetype="dotted")+
  geom_line(linewidth=.5)+scale_x_log10()+scale_y_log10(breaks=c(1e-5,1e-4,1e-3,1e-2,.01643,.1,.5))+
  scale_colour_manual(values=cols,labels=labs,name="Scenario")+scale_linetype_manual(values=lty,labels=labs,name="Scenario")+
  labs(x="Census size Nc",y=expression(pi[total]),title="A  Diversity across census size")+
  th
g2 <- ggplot(d %>% filter(Nc>=1e8),aes(Nc,pi_total,colour=scenario,linetype=scenario))+
  geom_hline(yintercept=cap,colour="red",linetype="dotted")+
  geom_line(linewidth=.6)+scale_x_log10()+scale_y_log10()+
  scale_colour_manual(values=cols,labels=labs,name="Scenario")+scale_linetype_manual(values=lty,labels=labs,name="Scenario")+
  labs(x="Census size Nc",y=expression(pi[total]),title="B  High-census five-decade zoom")+
  th
g3 <- ggplot(d,aes(Nc,beta_pi_total,colour=scenario,linetype=scenario))+
  geom_hline(yintercept=c(0,0.1),colour="red",linetype="dotted")+
  geom_line(linewidth=.5)+scale_x_log10()+
  scale_colour_manual(values=cols,labels=labs,name="Scenario")+scale_linetype_manual(values=lty,labels=labs,name="Scenario")+
  coord_cartesian(ylim=c(-.15,.75))+
  labs(x="Census size Nc",y="Elasticity β = d log π / d log Nc",title="C  Local elasticity")+
  th
fig1 <- ((g1 | g2) / g3) + plot_layout(guides="collect", heights=c(1,1)) + plot_annotation(theme=theme(legend.position="bottom"))
ggsave(file.path(out,"figures/fig_stage6_predictions.pdf"),fig1,width=8.8,height=8.2)
ggsave(file.path(out,"figures/fig_stage6_predictions.png"),fig1,width=8.8,height=8.2,dpi=190)

lc <- read.delim(file.path(out,"stage6_large_census_curve.tsv")) %>% filter(!is.na(dT_dloglambda),is.finite(lambda_rate),lambda_rate>0)
pb <- read.delim(file.path(out,"stage6_persistence_boundaries.tsv"))
lc$g_f <- factor(paste0("g=",lc$g),levels=c("g=0.014","g=0.05","g=0.178"))
pb$g_f <- factor(paste0("g=",pb$g),levels=c("g=0.014","g=0.05","g=0.178"))
pc <- c("g=0.014"="#1b9e77","g=0.05"="#d95f02","g=0.178"="#7570b3")
a <- ggplot(lc,aes(lambda_rate,pi_total_lim,colour=g_f))+geom_line(linewidth=.75)+
  geom_hline(yintercept=cap,colour="red",linetype="dotted")+
  geom_point(data=pb,aes(lambda_max,pi_total_at_lambda_max),size=1.8,show.legend=FALSE)+
  scale_x_log10()+scale_colour_manual(values=pc)+
  labs(x=expression("Flipping rate λ (generations"^{-1}*")"),y=expression(pi[total]^"lim"),title="A  Limiting diversity vs switching rate")+th
b <- ggplot(lc,aes(lambda_rate,dT_dloglambda,colour=g_f))+geom_line(linewidth=.75)+
  scale_x_log10()+scale_colour_manual(values=pc)+
  labs(x=expression("Flipping rate λ (generations"^{-1}*")"),y="d π_lim / d log λ",title="B  Monotonic derivative (>0)")+th
fig2 <- (a | b) + plot_layout(guides="collect") + plot_annotation(theme=theme(legend.position="bottom"))
ggsave(file.path(out,"figures/fig_stage6_persistence.pdf"),fig2,width=7.4,height=4.0)
ggsave(file.path(out,"figures/fig_stage6_persistence.png"),fig2,width=7.4,height=4.0,dpi=190)

qr <- read.delim(file.path(out,"stage6_qualifying_ranges.tsv"))
parse_ranges <- function(scen, jsontxt, type) {
  rr <- fromJSON(jsontxt, simplifyDataFrame=TRUE)
  if (length(rr)==0 || is.null(rr$start_log10Nc)) return(data.frame())
  data.frame(scenario=scen, type=type, start=rr$start_log10Nc, end=rr$end_log10Nc)
}
rlist <- list()
for (i in seq_len(nrow(qr))) {
  rlist[[length(rlist)+1]] <- parse_ranges(qr$scenario[i], qr$outer_ranges_json[i], "outer possible")
  rlist[[length(rlist)+1]] <- parse_ranges(qr$scenario[i], qr$central_ranges_json[i], "central point")
  rlist[[length(rlist)+1]] <- parse_ranges(qr$scenario[i], qr$inner_ranges_json[i], "inner simultaneous")
}
rdf <- bind_rows(rlist) %>% mutate(type=factor(type,levels=c("outer possible","central point","inner simultaneous")))
ordsc <- qr$scenario[order(qr$endpoint_status, qr$scenario)]
rdf$scenario <- factor(rdf$scenario, levels=rev(ordsc))
qrd <- qr %>% mutate(scenario=factor(scenario,levels=rev(ordsc)))
ra <- ggplot(rdf,aes(x=start,xend=end,y=scenario,colour=type))+
  geom_segment(linewidth=2.2,lineend="round")+
  geom_vline(xintercept=c(8,13),linetype="dashed",colour="#888888",linewidth=.3)+
  scale_colour_manual(values=c("outer possible"="#9ecae1","central point"="#fd8d3c","inner simultaneous"="#08519c"))+
  scale_x_continuous(limits=c(4,13),breaks=seq(4,13,1))+
  labs(x="log10 census size Nc",y=NULL,title="A  Contiguous qualifying range bounds (dense CubicSpline masks)")+th
rb <- p %>% filter(scenario %in% c("permanent_g050","sw_g0178_lam1"),Nc>=1e8) %>%
  select(scenario,Nc,beta_pi_total,beta_pi_Q,beta_pi_H,beta_pi_Q_lo,beta_pi_Q_hi) %>%
  mutate(scenario=factor(scenario,levels=c("permanent_g050","sw_g0178_lam1")))
rb2 <- bind_rows(
  rb %>% transmute(scenario,Nc,component="total beta",beta=beta_pi_total),
  rb %>% transmute(scenario,Nc,component="within-class Q beta",beta=beta_pi_Q),
  rb %>% transmute(scenario,Nc,component="class H beta",beta=beta_pi_H)
) %>% mutate(component=factor(component,levels=c("total beta","within-class Q beta","class H beta")))
rband <- rb %>% transmute(scenario,Nc,component="within-class Q beta",lo=beta_pi_Q_lo,hi=beta_pi_Q_hi)
rbb <- ggplot(rb2,aes(Nc,beta,colour=component,linetype=component))+
  geom_hline(yintercept=c(0,.1),colour="red",linetype="dotted")+
  geom_line(linewidth=.55)+scale_x_log10()+
  facet_wrap(~scenario,scales="free_y",ncol=2)+
  scale_colour_manual(values=c("total beta"="#333333","within-class Q beta"="#d95f02","class H beta"="#1b9e77"))+
  scale_linetype_manual(values=c("solid","dashed","dotdash"))+
  labs(x="Census size Nc",y="elasticity",title="B  Component elasticities (H, Q, total)")+th
fig3 <- ra / rbb + plot_layout(heights=c(1.25,1), guides="collect") + plot_annotation(theme=theme(legend.position="bottom"))
ggsave(file.path(out,"figures/fig_stage6_ranges.pdf"),fig3,width=7.6,height=8.2)
ggsave(file.path(out,"figures/fig_stage6_ranges.png"),fig3,width=7.6,height=8.2,dpi=190)

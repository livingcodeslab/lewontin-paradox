#!/usr/bin/env Rscript
# Rebuild S1-S15 from versioned inputs, in repository order.
source("analysis/theme_lewontin.R")
root <- "results/vgp500/v1"
readtab <- function(p) read.delim(p,quote="",comment.char="",na.strings=c("NA","None",""),stringsAsFactors=FALSE)
gettab <- function(p) readtab(file.path(root,p))
emit <- function(i,p,h=88) {
  save_fig(p,file.path(root,sprintf("figs/survey_s%02d.pdf",i)),180,h)
  message("Rendered S",i)
}
th <- theme_lewontin(9.5) + theme(legend.position="bottom",strip.background=element_blank(),
                                   plot.title=element_text(face="bold"))
blue <- "#18587F"
rust <- "#A44B32"
dot <- geom_point(size=1.65,alpha=.74,stroke=0)
trend <- geom_smooth(method="lm",formula=y~x,se=FALSE,linewidth=.5,colour="grey18")
ly <- function() scale_y_log10(labels=c('0.0001%','0.001%','0.01%','0.1%','1%','10%','100%'),breaks=10^seq(-6,0))
lx <- function() scale_x_log10(labels=label_log(),breaks=10^seq(-4,14,2))
hy <- "Survey SNV heterozygosity"
# Parse scalar gram values and "lo-hi" ranges (midpoint), including
# scientific notation. Unit errors and corrections are recorded in
# mass_range_corrections.tsv; each factor carries its evidence.
parsemass <- function(v) {
  s <- trimws(as.character(v))
  x <- suppressWarnings(as.numeric(s))
  pair <- grepl("^[0-9.]+-[0-9.]+$",s)
  x[pair] <- vapply(strsplit(s[pair],"-",fixed=TRUE),
                    function(w) mean(as.numeric(w)), numeric(1))
  x[!is.finite(x) | x<=0] <- NA_real_
  x
}
masskey <- function(s) {
  w <- strsplit(tolower(gsub("[()]", " ", s)), "[ _]+")
  vapply(w, function(z) paste(z[1], z[2]), character(1), USE.NAMES=FALSE)
}
massfactor <- function() {
  c <- gettab("mass_range_corrections.tsv")
  setNames(c$unit_factor, tolower(c$species))
}
massset <- function(n) {
  a <- gettab(paste0(if(n=="primary_swdef") "dataset/" else "", "analysis_dataset_",n,".tsv"))
  a$mass <- coalesce(parsemass(a$body_mass_g),parsemass(a$myhrvold_body_mass_g))
  fac <- massfactor()[masskey(a$species)]
  stopifnot(length(fac)==nrow(a))
  fac[is.na(fac)] <- 1
  a$mass <- a$mass / as.numeric(fac)
  a$group <- factor(case_when(
    a$class=="Aves" ~ "Birds", a$class=="Mammalia" ~ "Mammals",
    a$class %in% c("Actinopterygii","Teleostei","Actinopteri","Chondrostei","Holostei",
                   "Elasmobranchii","Holocephali","Petromyzonti","Myxini","Sarcopterygii") ~ "Fish",
    a$class %in% c("Reptilia","Squamata","Testudines","Lepidosauria") ~ "Reptiles",
    a$class %in% c("Amphibia","Batrachia","Lissamphibia") ~ "Amphibians",
    TRUE ~ "Other"),levels=CLADE_ORDER)
  subset(a,mass>0 & pi_snv>0)
}
# Check every corrected mass and compare survey and core estimates by label.
verify_masses <- function(a) {
  corr <- gettab("mass_range_corrections.tsv")
  k <- match(tolower(corr$species),masskey(a$species))
  stopifnot(nrow(corr)==16, !anyNA(k),
            all(abs(a$mass[k]-corr$corrected_midpoint_g)<1e-8))
}
m <- massset("primary_swdef")
verify_masses(m)
core_mass <- subset(read_fig_data(),has_mass)
idx <- match(core_mass$species,m$species)
stopifnot(nrow(core_mass)==430, !anyNA(idx),
          all(abs(m$mass[idx]-core_mass$mass_g) <= 1e-8*pmax(1,core_mass$mass_g)))

bc <- subset(m,is.finite(buffalo_log10Nc))
buf <- readtab("analysis/data/buffalo/combined_data.tsv")
b <- subset(buf,is.finite(diversity) & is.finite(pred_log10_N) & diversity>0 & pred_log10_N>0)
x <- b$pred_log10_N
y <- log10(b$diversity)
stopifnot(nrow(m)==434,nrow(bc)==30,nrow(b)==172)
p <- ggplot(bc,aes(buffalo_log10Nc,log10(pi_snv)))+geom_point(colour=blue)+trend+
  labs(x="log10 estimated census size",y="log10 SNV heterozygosity",title="A   Paired assemblies (30 entries)")+th
q <- ggplot(b,aes(pred_log10_N,log10(diversity)))+geom_point(colour=blue,alpha=.65)+trend+
  labs(x="log10 estimated census size",y="log10 published diversity",title="B   Buffalo compilation (172 taxa)")+th
emit(1,p|q)
m$rank <- rank(m$pi_snv,ties.method="first")
emit(2,ggplot(m,aes(rank,pi_snv,colour=group))+dot+clade_scale+ly()+labs(x="Rank within the mass-annotated sample",y=hy)+th)
g <- subset(m,group!="Other")
boxes <- function(d,key) {
  d$key <- droplevels(factor(key))
  sizes <- table(d$key)
  ggplot(d,aes(key,pi_snv))+
    geom_boxplot(outlier.shape=NA,width=.5,fill="#E4EFF5",linewidth=.42)+
    geom_point(position=position_jitter(width=.18,height=0,seed=14),colour=blue,alpha=.5,size=1.2,stroke=0)+
    scale_x_discrete(labels=function(z) sprintf("%s (%s)",z,sizes[z]))+ly()+labs(x=NULL,y=hy)+th
}
emit(3,boxes(g,g$group))
four <- subset(m,group %in% c("Mammals","Birds","Fish","Reptiles"))
emit(4,ggplot(four,aes(mass,pi_snv))+geom_point(aes(colour=group),size=1.4,alpha=.75,show.legend=FALSE)+
       trend+clade_scale+lx()+ly()+facet_wrap(~group,nrow=2)+labs(x="Body mass (g)",y=hy)+th,102)
cats <- c("LC","NT","VU","EN","CR","DD","NE")
ic <- subset(m,iucn_category %in% cats)
emit(5,boxes(ic,factor(ic$iucn_category,levels=cats)))
emit(6,ggplot(m,aes(mass,pi_snv/(4e-8),colour=group))+dot+clade_scale+lx()+
       scale_y_log10(breaks=10^(3:7),labels=label_log())+labs(x="Body mass (g)",y="Diversity-derived effective size")+th)
qc <- subset(gettab("pi_per_pair_qc.tsv"),direction_coverage=="both")
med <- median(qc$direction_discrepancy_snv)
stopifnot(nrow(qc)==523,round(100*med,2)==2.92)
emit(7,ggplot(qc,aes(direction_discrepancy_snv))+stat_ecdf(geom="step",colour=blue,linewidth=.64)+
       geom_vline(xintercept=med,colour=rust,linetype=2)+
       scale_x_continuous(labels=label_percent(),breaks=c(0,.1,.2,.4,.6,1,1.5,2))+
       scale_y_continuous(labels=label_percent())+labs(x="Absolute directional difference / pair mean",y="Cumulative fraction of pairs")+th)
cov <- gettab("base_coverage_per_pair.tsv")
stopifnot(nrow(cov)==527,round(cor(cov$mean_target_frac,cov$pi_snv_mean,method="spearman"),3)==-.356)
emit(8,ggplot(cov,aes(mean_target_frac,pi_snv_mean))+geom_point(na.rm=FALSE,colour=blue,alpha=.58,size=1.35)+
       scale_x_continuous(labels=label_percent())+ly()+labs(x="Mean fraction of target bases covered",y="Pair SNV heterozygosity")+th,78)
o <- m %>% filter(!is.na(order)) %>% group_by(group,order) %>%
  summarise(n=n(),mass=median(mass),h=median(pi_snv),.groups="drop") %>% filter(n>=4) %>% arrange(h)
o$id <- factor(paste0(o$order," (",o$n,")"),levels=paste0(o$order," (",o$n,")"))
a <- ggplot(o,aes(y=id))+th
emit(9,(a+geom_point(aes(x=mass),size=2,colour=blue)+lx()+labs(x="Median body mass (g)",y=NULL))|
       (a+geom_point(aes(x=h),size=2,colour=blue)+scale_x_log10(labels=label_percent(accuracy=.01))+
          labs(x="Median SNV heterozygosity",y=NULL)+theme(axis.text.y=element_blank(),axis.ticks.y=element_blank())),max(108,3.9*nrow(o)+15))
small <- subset(m,mass<100)
stopifnot(nrow(small)==162,!any(grepl("^Balaenoptera |^Elephas ",small$species)))
emit(10,ggplot(small,aes(pi_snv))+geom_histogram(bins=28,fill=blue,colour="white",linewidth=.2)+
       geom_vline(xintercept=.0165,linetype=2,colour=rust)+scale_x_log10(labels=label_percent(accuracy=.001))+
       labs(x=hy,y="Entries per log bin")+th)
# The same processing generation is required for both groups.
pri <- massset("primary")
sen <- massset("sensitivity")
verify_masses(pri)
stopifnot(nrow(pri)==434,nrow(sen)==46,sum(pri$pi_snv>.0165)==12,sum(sen$pi_snv>.0165)==18)
rr <- rbind(data.frame(group=sprintf("Primary (%d)",nrow(pri)),pri[c("mass","pi_snv")]),
            data.frame(group=sprintf("Set aside (%d)",nrow(sen)),sen[c("mass","pi_snv")]))
emit(11,ggplot(rr,aes(mass,pi_snv,colour=group,shape=group))+dot+geom_hline(yintercept=.0165,linetype=2)+
       scale_colour_manual(values=c(blue,rust))+lx()+ly()+
       labs(x="Body mass (g)",y="Whole-alignment SNV heterozygosity")+th)
dc <- subset(read_fig_data(),has_census)
z <- 10^seq(log10(min(dc$nc)),log10(max(dc$nc)),length.out=500)
fit <- gettab("swdef_audit/central_gbgc_fit.tsv")
f <- subset(fit,subset=="all" & nc_min==1e7)
u <- subset(fit,subset=="all_free_mu" & nc_min==0)
stopifnot(nrow(dc)==275,nrow(f)==1,nrow(u)==1,sum(dc$pi_ch>4e-8*dc$nc)==33)
fr <- data.frame(nc=z,ws=4*f$mu*z/(1+4*f$u_delta*z),neutral=4e-8*z,
                 total=4*u$mu*z/(1+4*u$u_delta*z))
core <- ggplot(dc,aes(x=nc))+lx()+ly()+labs(x="Estimated census size")+th
p <- core+geom_point(aes(y=pi_ch,colour=pi_ch>4e-8*nc),size=1.1,alpha=.8,show.legend=FALSE)+
  scale_colour_manual(values=c(blue,rust))+geom_line(data=fr,aes(y=neutral),linetype=2)+
  geom_line(data=fr,aes(y=ws))+coord_cartesian(ylim=c(min(dc$pi_ch),.035))+
  labs(title="A   Fixed mutation rate",y="GC-changing heterozygosity")
q <- core+geom_point(aes(y=pi_total),size=1.1,colour=blue,alpha=.8)+
  geom_line(data=fr,aes(y=total))+labs(title="B   Free mutation rate",y="Total core heterozygosity")
emit(12,p|q,100)
sf <- gettab("swdef_audit/central_gbgc_scaling_fit.tsv")
sf <- sf[match(c("free","fixed_1","measured_slope"),sf$model),]
ss <- do.call(rbind,lapply(1:3,function(i) data.frame(nc=z,ws=sf$A[i]/(1+(sf$K[i]/z)^sf$b[i]),
              ne=sf$a[i]*z^sf$b[i],model=sprintf("b = %.3f",sf$b[i]))))
cols <- scale_colour_manual(values=c("#24725B",blue,rust))
p <- core+geom_point(aes(y=pi_ch),size=1,colour="grey55")+
  geom_line(data=ss,aes(y=ws,colour=model),linewidth=.65)+cols+labs(y="GC-changing heterozygosity",title="A   Constrained fits")
q <- ggplot(ss,aes(nc,ne,colour=model))+geom_line(linewidth=.65)+
  geom_abline(linetype=2)+lx()+scale_y_log10(breaks=10^seq(0,25,5),labels=label_log())+
  labs(x="Estimated census size",y="Implied effective size",title="B   Effective sizes implied by each fit")+cols+th
emit(13,((p|q)+plot_layout(guides="collect")) & theme(legend.position="bottom"),105)
dd <- dc[order(dc$pi_ch),]
ed <- rbind(data.frame(x=dd$pi_ch,y=seq_len(nrow(dd))/nrow(dd),key="Equal weights"),
            data.frame(x=dd$pi_ch,y=cumsum(log10(dd$nc))/sum(log10(dd$nc)),key="Log census weights"))
cuts <- 10^(4:8)
ee <- data.frame(cut=cuts,rate=sapply(cuts,function(k) mean(dd$pi_ch[dd$nc>=k]>.0071)))
stopifnot(sum(dd$pi_ch>.0071)==23)
p <- ggplot(ed,aes(x,y,colour=key))+geom_step(linewidth=.62)+geom_vline(xintercept=.0071,linetype=2)+
  scale_x_log10(labels=label_percent(accuracy=.001))+scale_y_continuous(labels=label_percent())+cols+
  labs(x="GC-changing heterozygosity",y="Cumulative share",title="A   Position of the central scale")+th
q <- ggplot(ee,aes(cut,rate))+geom_col(fill=blue,width=.61)+scale_x_log10(breaks=cuts,labels=label_log())+
  scale_y_continuous(labels=label_percent())+labs(x="Minimum estimated census size",y="Fraction above 0.71%",title="B   Nested census subsets")+th
emit(14,p|q,100)
sat <- function(par,v) par[1]+par[2]*v-log10(1+10^(par[2]*(v-par[3])))
res <- optim(c(-4,.12,9),function(par) sum((y-sat(par,x))^2),method="L-BFGS-B",
             lower=c(-12,0,2),upper=c(2,2,16))
v <- seq(min(x),max(x),length.out=300)
ml <- subset(b,is.finite(map_length))
mr <- data.frame(x=resid(lm(map_length~pred_log10_N,ml)),y=resid(lm(log10(diversity)~pred_log10_N,ml)))
stopifnot(res$convergence==0,round(res$par[2],2)==.16,nrow(mr)==39,round(cor(mr$x,mr$y),2)==-.22)
p <- ggplot(data.frame(x,y),aes(x,y))+geom_point(size=1.2,colour=blue,alpha=.69)+trend+
  geom_line(data=data.frame(x=v,y=sat(res$par,v)),linetype=2,colour=rust,linewidth=.75)+
  labs(x="log10 estimated census size",y="log10 published diversity",title="A   Two fits to 172 taxa")+th
q <- ggplot(mr,aes(x,y))+geom_point(size=1.65,colour=blue)+trend+
  labs(x="Map length residual",y="log10 diversity residual",title="B   Map length subset (39 taxa)")+th
emit(15,p|q,98)

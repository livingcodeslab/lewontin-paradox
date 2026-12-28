#!/usr/bin/env Rscript
suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(scales); library(dplyr); library(jsonlite) })
source("analysis/theme_lewontin.R")

d <- read.delim("analysis/molecular_origins_stage5/stage5_predictions.tsv", sep="\t", stringsAsFactors=FALSE)
e <- read.delim("analysis/molecular_origins_stage5/stage5_exact_1d.tsv", sep="\t", stringsAsFactors=FALSE)
o <- read.delim("analysis/molecular_origins_stage5/stage5_orientation.tsv", sep="\t", stringsAsFactors=FALSE)
r <- read.delim("analysis/molecular_origins_stage5/stage5_qualifying_ranges.tsv", sep="\t", stringsAsFactors=FALSE)
rg <- read.delim("analysis/molecular_origins_stage5/stage5_preference_region.tsv", sep="\t", stringsAsFactors=FALSE)
lim <- read.delim("analysis/molecular_origins_stage5/stage5_large_M_limits.tsv", sep="\t", stringsAsFactors=FALSE)

primary_lab <- c(neutral="Neutral", ws_only="W/S-only (delta=0.178)",
                 single_W="Single W class (b_AT=0.178)", single_S="Single S class (b_GC=0.178)",
                 dual="Dual class (b_AT=b_GC=0.178)", dual_negative="Dual class, opposite sign")
primary_cols <- c("Neutral"="#555555","W/S-only (delta=0.178)"="#000000",
                  "Single W class (b_AT=0.178)"="#1B9E77","Single S class (b_GC=0.178)"="#D95F02",
                  "Dual class (b_AT=b_GC=0.178)"="#3288BD","Dual class, opposite sign"="#984EA3")
primary_lt <- c("Neutral"="solid","W/S-only (delta=0.178)"="solid",
                "Single W class (b_AT=0.178)"="dashed","Single S class (b_GC=0.178)"="dashed",
                "Dual class (b_AT=b_GC=0.178)"="solid","Dual class, opposite sign"="dotted")
d$scenario_lab <- factor(unname(primary_lab[d$scenario]), levels=unname(primary_lab))
fmt_nc <- function(x) parse(text=paste0("10^{", format(log10(x), trim=TRUE), "}"))
fmt_y <- function(x) format(x, scientific=TRUE, trim=TRUE)

mk_line <- function(y, ylab, title, subtitle, logy=TRUE, hline=NULL) {
  p <- ggplot(d, aes(Nc, .data[[y]], colour=scenario_lab, linetype=scenario_lab)) +
    geom_line(linewidth=0.65) + scale_x_log10(labels=fmt_nc) +
    scale_colour_manual(values=primary_cols, breaks=unname(primary_lab)) +
    scale_linetype_manual(values=primary_lt, breaks=unname(primary_lab)) +
    labs(x=expression(N[c]), y=ylab, colour=NULL, linetype=NULL) +
    ggtitle(title, subtitle=subtitle) + theme_lewontin() +
    theme(legend.position="bottom")
  if (logy) p <- p + scale_y_log10(labels=fmt_y) else p <- p + scale_y_continuous()
  if (!is.null(hline)) p <- p + geom_hline(yintercept=hline, linetype=2, colour="grey45", linewidth=0.3)
  p
}
pA <- mk_line("pi_H", expression(pi[ch]), "A  Focal W/S class diversity",
              "Autonomous class dynamics; identical across within-class biases")
pB <- mk_line("pi_Q", expression(pi[co]), "B  GC-conserving identity diversity",
              "Within-class bias suppresses Q only when its class carries mass")
pC <- mk_line("pi_total", expression(pi[total]), "C  Total diversity",
              "Dashed: diagnostic level benchmark 0.01643", hline=0.01643)
pD <- mk_line("beta_pi_total", expression(beta[total]), "D  Total log-log elasticity",
              "Dashed: diagnostic band [0, 0.1]", logy=FALSE, hline=c(0,0.1))
fig1 <- (pA | pB) / (pC | pD) + plot_layout(guides="collect") &
  theme(legend.position="bottom", legend.box="vertical",
        legend.text=element_text(size=7), legend.key.size=unit(3,"mm"))
save_fig(fig1, "analysis/molecular_origins_stage5/figures/fig_stage5_predictions.pdf", width_mm=180, height_mm=225)

# exact reduced curves
gsel <- c(0.013, 0.0135, 0.014, 0.016, 0.02, 0.05, 0.178)
ee <- e %>% filter(gamma %in% gsel)
g_lab <- function(x) paste0("gamma = ", format(x, trim=TRUE))
gcols <- setNames(c("#9E9E9E","#D7191C","#FDAE61","#1B9E77","#3288BD","#984EA3","#555555"), g_lab(gsel))
ee$glab <- factor(g_lab(ee$gamma), levels=g_lab(gsel))
pE <- ggplot(ee, aes(Nc, T_reduced_1d, colour=glab)) +
  geom_hline(yintercept=0.01643, linetype=2, colour="grey45", linewidth=0.3) +
  geom_line(linewidth=0.65) + scale_x_log10(labels=fmt_nc) + scale_y_log10(labels=fmt_y) +
  scale_colour_manual(values=gcols, breaks=levels(e$glab)) +
  labs(x=expression(N[c]), y=expression(pi[total]), colour=NULL) +
  ggtitle("A  Reduced diversity thresholds", subtitle="p=1 S-class diffusion + exact class H; dashed level benchmark") +
  theme_lewontin() + theme(legend.position="bottom")
pF <- ggplot(ee, aes(Nc, beta_total_reduced, colour=glab)) +
  geom_hline(yintercept=c(0,0.1), linetype=2, colour="grey45", linewidth=0.3) +
  geom_line(linewidth=0.65) + scale_x_log10(labels=fmt_nc) + scale_y_continuous(limits=c(0,1.0)) +
  scale_colour_manual(values=gcols, breaks=levels(e$glab)) +
  labs(x=expression(N[c]), y=expression(beta[total]), colour=NULL) +
  ggtitle("B  Reduced-model elasticity", subtitle="Dashed diagnostic band [0, 0.1]") +
  theme_lewontin() + theme(legend.position="bottom")
region_class <- function(g) {
  ag <- abs(g)
  ifelse(ag >= 0.013509870033523323, "High-census endpoint qualified",
  ifelse(ag >= 0.013090296021360763, "Intermediate-only simultaneous", "No simultaneous"))
}
rg$qual_class <- factor(region_class(rg$gamma), levels=c("High-census endpoint qualified","Intermediate-only simultaneous","No simultaneous"))
pG <- ggplot(rg, aes(abs_alpha, abs_gamma, fill=qual_class)) +
  geom_tile(width=0.05, height=0.04) +
  geom_hline(yintercept=c(0.013090296021360763,0.013509870033523323), linetype=2, colour="grey20", linewidth=0.25) +
  scale_fill_manual(values=c("High-census endpoint qualified"="#1B9E77","Intermediate-only simultaneous"="#FDAE61","No simultaneous"="#E0E0E0")) +
  labs(x=expression("|"*b[AT]*"|"), y=expression("|"*b[GC]*"|"), fill=NULL) +
  ggtitle("C  Preference-region map", subtitle="Nearly vertical b_GC thresholds; b_AT affects only within-W class Q") +
  coord_equal() + theme_lewontin() + theme(legend.position="bottom")
seg <- do.call(rbind, lapply(seq_len(nrow(r)), function(i) {
  js <- fromJSON(r$ranges_json[i]); if (length(js)==0) return(NULL)
  data.frame(gamma=r$gamma[i], start=js$start_Nc, end=js$end_Nc,
             endpoint=js$extends_to_high_census, span=js$end_log10Nc-js$start_log10Nc)
}))
if (!is.null(seg)) {
  seg$endpoint <- ifelse(seg$endpoint, "Reaches high-census endpoint", "Does not reach endpoint")
  pH <- ggplot(seg, aes(x=start, xend=end, y=gamma, yend=gamma, colour=endpoint)) +
    geom_segment(linewidth=1.2) +
    geom_point(aes(x=start, y=gamma, colour=endpoint), size=1.2, show.legend=FALSE) +
    scale_x_log10(labels=fmt_nc) +
    scale_colour_manual(values=c("Reaches high-census endpoint"="#1B9E77","Does not reach endpoint"="#D95F02")) +
    labs(x=expression(N[c]), y=expression(gamma==b[GC]), colour=NULL) +
    ggtitle("D  Qualifying ranges at fixed parameters", subtitle="Reduced exact model; longest span 6.25 decades") +
    theme_lewontin() + theme(legend.position="bottom")
} else pH <- ggplot() + theme_lewontin()
fig2 <- (pE | pF) / (pG | pH) + plot_layout(guides="collect") &
  theme(legend.position="bottom", legend.box="vertical", legend.text=element_text(size=7), legend.key.size=unit(3,"mm"))
save_fig(fig2, "analysis/molecular_origins_stage5/figures/fig_stage5_threshold_region.pdf", width_mm=180, height_mm=205)

ol <- bind_rows(
  data.frame(Nc=o$Nc, series="Persistent +/- sites (within-site average)", value=o$total_within_site_average),
  data.frame(Nc=o$Nc, series="Event-wise orientation average", value=o$total_eventwise_orientation_average),
  data.frame(Nc=o$Nc, series="Pooled allele frequencies", value=o$total_pooled_frequency_diversity))
ol$series <- factor(ol$series, levels=c("Persistent +/- sites (within-site average)","Event-wise orientation average","Pooled allele frequencies"))
pI <- ggplot(ol, aes(Nc, value, colour=series)) + geom_line(linewidth=0.7) +
  scale_x_log10(labels=fmt_nc) + scale_y_log10(labels=fmt_y) +
  scale_colour_manual(values=c("Persistent +/- sites (within-site average)"="#3288BD","Event-wise orientation average"="#000000","Pooled allele frequencies"="#D7191C")) +
  labs(x=expression(N[c]), y=expression(pi[total]), colour=NULL) +
  ggtitle("A  Orientation averaging vs persistent sites", subtitle="Equal +/- sites preserve suppression; pooled frequencies do not") +
  theme_lewontin() + theme(legend.position="bottom")
dq <- d %>% filter(scenario %in% c("ws_only","single_W","single_S","dual"))
pJ <- ggplot(dq, aes(Nc, pi_Q, colour=scenario_lab, linetype=scenario_lab)) +
  geom_line(linewidth=0.65) + scale_x_log10(labels=fmt_nc) + scale_y_log10(labels=fmt_y) +
  scale_colour_manual(values=primary_cols, breaks=unname(primary_lab)) +
  scale_linetype_manual(values=primary_lt, breaks=unname(primary_lab)) +
  labs(x=expression(N[c]), y=expression(pi[co]), colour=NULL, linetype=NULL) +
  ggtitle("B  Within-class controls: identity component", subtitle="W/S-only, single-W, single-S and dual biases") +
  theme_lewontin() + theme(legend.position="bottom")
# deterministic high-census limit comparison
limsel <- lim %>% filter(scenario %in% c("neutral","ws_only","single_W_ref","single_S_ref","dual_ref")) %>%
  mutate(scenario_lab=factor(c(neutral="Neutral",ws_only="W/S-only",single_W_ref="Single W",single_S_ref="Single S",dual_ref="Dual")[scenario],
                             levels=c("Neutral","W/S-only","Single W","Single S","Dual")))
pK <- ggplot(limsel, aes(scenario_lab, total, fill=scenario_lab)) + geom_col(width=0.65) +
  scale_fill_manual(values=c("Neutral"="#555555","W/S-only"="#000000","Single W"="#1B9E77","Single S"="#D95F02","Dual"="#3288BD")) +
  geom_hline(yintercept=0.01643, linetype=2, colour="grey30", linewidth=0.3) +
  labs(x=NULL, y=expression(pi[total]^infinity), fill=NULL) +
  ggtitle("C  High-census deterministic limits", subtitle="Neutral/W-S saturation vs mutation-selection ceiling") +
  theme_lewontin() + theme(legend.position="none", axis.text.x=element_text(angle=25, hjust=1)) + guides(fill="none")
fig3 <- (pI | pJ) / pK + plot_layout(guides="collect") &
  theme(legend.position="bottom", legend.box="vertical", legend.text=element_text(size=7), legend.key.size=unit(3,"mm"))
save_fig(fig3, "analysis/molecular_origins_stage5/figures/fig_stage5_orientation_limits.pdf", width_mm=180, height_mm=190)

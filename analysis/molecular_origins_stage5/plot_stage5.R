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
  scale_colour_manual(values=gcols, breaks=levels(ee$glab)) +
  guides(colour=guide_legend(nrow=2, byrow=TRUE)) +
  labs(x=expression(N[c]), y=expression(pi[total]), colour=NULL) +
  ggtitle("A  Reduced diversity thresholds", subtitle="p=1 S-class diffusion + exact class H; dashed level benchmark") +
  theme_lewontin() + theme(legend.position="bottom")
pF <- ggplot(ee, aes(Nc, beta_total_reduced, colour=glab)) +
  geom_hline(yintercept=c(0,0.1), linetype=2, colour="grey45", linewidth=0.3) +
  geom_line(linewidth=0.65) + scale_x_log10(labels=fmt_nc) + scale_y_continuous(limits=c(0,1.0)) +
  scale_colour_manual(values=gcols, breaks=levels(ee$glab), guide="none") +
  labs(x=expression(N[c]), y=expression(beta[total]), colour=NULL) +
  ggtitle("B  Reduced-model elasticity", subtitle="Dashed diagnostic band [0, 0.1]") +
  theme_lewontin()
region_class <- function(g) {
  ag <- abs(g)
  ifelse(ag >= 0.013509870033523323, "High-census endpoint qualified",
  ifelse(ag >= 0.013090296021360763, "Intermediate-only simultaneous", "No simultaneous"))
}
rg$qual_class <- factor(region_class(rg$gamma), levels=c("High-census endpoint qualified","Intermediate-only simultaneous","No simultaneous"))
# Unique absolute-value preference grid (avoids symmetric duplicate overplotting)
rg_abs <- rg %>% transmute(abs_alpha, abs_gamma, qual_class) %>% distinct()
rg_abs$qual_class <- factor(as.character(rg_abs$qual_class),
  levels=c("High-census endpoint qualified","Intermediate-only simultaneous","No simultaneous"))
rg_zoom <- rg_abs %>% filter(abs_gamma <= 0.025)
pG <- ggplot(rg_zoom, aes(abs_alpha, abs_gamma, fill=qual_class)) +
  geom_point(shape=22, size=3.4, colour="grey20") +
  geom_hline(yintercept=c(0.013090296021360763,0.013509870033523323), linetype=2, colour="grey20", linewidth=0.3) +
  scale_fill_manual(values=c("High-census endpoint qualified"="#1B9E77","Intermediate-only simultaneous"="#FDAE61","No simultaneous"="#D8D8D8"), guide="none") +
  scale_x_continuous(limits=c(0,0.52), breaks=c(0,0.1,0.2,0.3,0.4,0.5)) +
  scale_y_continuous(limits=c(0,0.025), breaks=c(0,0.005,0.01,0.02,0.025)) +
  labs(x=expression("|"*b[AT]*"|"), y=expression("|"*b[GC]*"|")) +
  ggtitle("C  Preference map (threshold zoom)", subtitle="Zoom; dashed thresholds 0.0131/0.0135; full admissible 0-0.5") +
  theme_lewontin()
seg <- do.call(rbind, lapply(seq_len(nrow(r)), function(i) {
  js <- fromJSON(r$ranges_json[i]); if (length(js)==0) return(NULL)
  data.frame(gamma=r$gamma[i], start=js$start_Nc, end=js$end_Nc,
             endpoint=js$extends_to_high_census, span=js$end_log10Nc-js$start_log10Nc)
}))
if (!is.null(seg)) {
  seg$endpoint <- ifelse(seg$endpoint, "Reaches high-census endpoint", "Does not reach endpoint")
  seg <- seg %>% arrange(gamma)
  pH <- ggplot(seg, aes(x=start, xend=end, y=gamma, yend=gamma, colour=endpoint)) +
    geom_segment(linewidth=1.1) +
    geom_point(aes(x=start, y=gamma, colour=endpoint), size=1.3, show.legend=FALSE) +
    scale_x_log10(labels=fmt_nc) + scale_y_log10(breaks=c(0.0135,0.02,0.05,0.1,0.178,0.5)) +
    scale_colour_manual(values=c("Reaches high-census endpoint"="#1B9E77","Does not reach endpoint"="#D95F02"), guide="none") +
    labs(x=expression(N[c]), y=expression(gamma==b[GC])) +
    ggtitle("D  Reduced qualifying ranges", subtitle="Green endpoint, orange intermediate (provisional p=1)") +
    theme_lewontin()
} else pH <- ggplot() + theme_lewontin()
ru <- read.delim("analysis/molecular_origins_stage5/stage5_range_uncertainty.tsv", sep="\t", stringsAsFactors=FALSE)
ru$scenario <- factor(ru$scenario,
  levels=c("single_S_ref","dual_ref","gamma_0135","gamma_0140","gamma_0200","gamma_0500"),
  labels=c("Single-S\n.178","Dual\n.178","gamma\n.0135","gamma\n.014","gamma\n.02","gamma\n.05"))
cc <- read.delim("analysis/molecular_origins_stage5/stage5_crossing_calibration.tsv", sep="\t", stringsAsFactors=FALSE)
cc$scenario <- factor(cc$scenario,
  levels=c("single_S_ref","dual_ref","gamma_0135","gamma_0140","gamma_0200","gamma_0500"),
  labels=c("Single-S\n.178","Dual\n.178","gamma\n.0135","gamma\n.014","gamma\n.02","gamma\n.05"))
pU <- ggplot(cc, aes(scenario, crossing_point_log10Nc)) +
  geom_errorbar(aes(ymin=boot_q025, ymax=boot_q975), width=0.18, colour="#3288BD", linewidth=0.5) +
  geom_point(colour="#3288BD", size=2) +
  geom_point(aes(y=reduced_continuous_log10Nc), shape=23, size=2.1, fill="#D7191C", colour="#D7191C") +
  scale_y_continuous(limits=c(6.4,8.0)) +
  labs(x=NULL, y="beta=0.1 crossing (log10 Nc)") +
  ggtitle("E  Calibrated beta=0.1 crossing", subtitle="Local 0.1-dex grid MC 95% (blue) vs reduced analytic (red diamond)") +
  theme_lewontin() + theme(axis.text.x=element_text(angle=20, hjust=1))
pV <- ggplot(ru, aes(scenario, endpoint_qual_prob)) +
  geom_col(width=0.55, fill="#1B9E77") + geom_point(colour="#1B9E77", size=1.5) +
  scale_y_continuous(limits=c(0,1)) +
  labs(x=NULL, y="P(endpoint qualifies)") +
  ggtitle("F  Endpoint qualification probability", subtitle="Corrected direct endpoint evaluation") +
  theme_lewontin() + theme(axis.text.x=element_text(angle=20, hjust=1))
fig2 <- ((pE | pF) / (pG | pH) / (pU | pV)) + plot_layout(guides="collect") &
  theme(legend.position="bottom", legend.box="vertical", legend.text=element_text(size=7), legend.key.size=unit(3,"mm"))
save_fig(fig2, "analysis/molecular_origins_stage5/figures/fig_stage5_threshold_region.pdf", width_mm=180, height_mm=330)

# Evidence-comparison figure
evm <- read.delim("analysis/molecular_origins_stage5/stage5_evidence_comparison.tsv", sep="\t", stringsAsFactors=FALSE)
status_rows <- data.frame(
  row=c("Within-class repair efficiency","Persistent within-class conversion bias","S-over-W conversion (delta=0.178)","Strand/orientation asymmetry","Mutation asymmetry","Naked-duplex thermodynamics"),
  Existence=c("Yes","No","Yes","Yes","Yes","Yes"),
  `Within-class direct`=c("Yes","No","No","No","No","Partial"),
  `Directional transmission`=c("No","No","Yes","Partial","No","No"),
  Persistence=c("No","No","Partial","No","Partial","No"),
  `Quantitative magnitude`=c("Partial","No","Yes","Partial","Yes","Partial"),
  check.names=FALSE
)
status_long <- tidyr::pivot_longer(status_rows, cols=-row, names_to="criterion", values_to="status")
status_long$row <- factor(status_long$row, levels=rev(status_rows$row))
status_long$criterion <- factor(status_long$criterion, levels=colnames(status_rows)[-1])
pEvA <- ggplot(status_long, aes(criterion, row, fill=status)) + geom_tile(colour="white", linewidth=0.6) +
  geom_text(aes(label=status), size=2.2) +
  scale_fill_manual(values=c(Yes="#1B9E77",Partial="#FDAE61",No="#D9D9D9")) +
  labs(x=NULL, y=NULL, fill=NULL) +
  ggtitle("A  Evidence assessment matrix", subtitle="Repair/context effects vs persistent within-class transmission") +
  theme_lewontin() + theme(axis.text.x=element_text(angle=25, hjust=1), legend.position="bottom")
bars <- data.frame(
  label=factor(c("Required within-class |b_GC|: any simultaneous","Required within-class |b_GC|: endpoint","Human marker-level W/S delta midpoint","Human W/S delta range (95% CI)","Avian Smeds W/S excess (59% transmission)"),
               levels=c("Required within-class |b_GC|: endpoint","Required within-class |b_GC|: any simultaneous","Human marker-level W/S delta midpoint","Human W/S delta range (95% CI)","Avian Smeds W/S excess (59% transmission)")),
  value=c(0.013090296,0.013509870,0.178,NA,0.09),
  lo=c(NA,NA,NA,0.08,NA), hi=c(NA,NA,NA,0.28,NA),
  kind=c("Within-class requirement","Within-class requirement","Cross-class W/S calibration","Cross-class W/S calibration","Cross-class W/S independent")
)
pEvB <- ggplot(bars, aes(x=value, y=label, colour=kind)) +
  geom_point(size=2.2) +
  geom_errorbarh(data=bars %>% filter(!is.na(lo)), aes(xmin=lo, xmax=hi), height=0.15) +
  geom_vline(xintercept=c(0.013090296,0.013509870), linetype=2, colour="grey45", linewidth=0.3) +
  scale_x_log10() +
  scale_colour_manual(values=c("Within-class requirement"="#3288BD","Cross-class W/S calibration"="#D7191C","Cross-class W/S independent"="#984EA3")) +
  labs(x="Bias magnitude (log scale)", y=NULL, colour=NULL) +
  ggtitle("B  Magnitude and scope comparison", subtitle="Cross-class W/S estimates do not establish persistent within-class bias") +
  theme_lewontin() + theme(legend.position="bottom")
dispar <- data.frame(
  dataset=c("Table 1 (his4-ATC)","Table 4 (Y55 zero-growth)"),
  FC_ratio=c(159/51,422/585), HC_ratio=c(78/78,19/43))
dispar_long <- tidyr::pivot_longer(dispar, cols=c(FC_ratio,HC_ratio), names_to="class", values_to="ratio")
dispar_long$class <- recode(dispar_long$class, FC_ratio="Full conversion (6:2 / 2:6)", HC_ratio="Half conversion (5:3 / 3:5)")
pEvC <- ggplot(dispar_long, aes(dataset, ratio, fill=class)) + geom_col(position="dodge", width=0.65) +
  geom_hline(yintercept=1, linetype=2, colour="grey30", linewidth=0.3) +
  scale_fill_manual(values=c("Full conversion (6:2 / 2:6)"="#3288BD","Half conversion (5:3 / 3:5)"="#FDAE61")) +
  labs(x=NULL, y="Conversion ratio", fill=NULL) +
  ggtitle("C  Yeast HIS4 conversion disparity", subtitle="Stahl 2016 Tables 1/4: DSB and MMR can oppose") +
  theme_lewontin() + theme(legend.position="bottom", axis.text.x=element_text(angle=15, hjust=1))
figEv <- wrap_plots(pEvA, pEvB, pEvC, ncol=1) + plot_layout(heights=c(1.3,1,1), guides="keep") &
  theme(legend.position="bottom", legend.text=element_text(size=7), legend.key.size=unit(3,"mm"))
save_fig(figEv, "analysis/molecular_origins_stage5/figures/fig_stage5_evidence_comparison.pdf", width_mm=180, height_mm=225)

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

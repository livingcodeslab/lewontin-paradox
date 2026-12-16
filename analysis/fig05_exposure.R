#!/usr/bin/env Rscript
# Fig 5 -- potential tract-mediated directional exposure of individual
# alleles. Sign-response histograms, mean squared exposure, opposition to
# the single-site direction, and neighboring GC reinforcement.
source("analysis/theme_lewontin.R")
suppressPackageStartupMessages({library(dplyr)})

args <- commandArgs(trailingOnly = TRUE)
dir <- if (length(args)) args[1] else "results/vgp500/v1/phase2_pilot/hap125"
entries <- read.delim(file.path(dir, "phase2_entries.tsv"),
                      stringsAsFactors = FALSE)
hist_sign <- read.delim(file.path(dir, "phase2_sign_hist.tsv"),
                        stringsAsFactors = FALSE)
dens <- read.delim("results/vgp500/v1/swdef_audit/tract_opportunity.tsv",
                   stringsAsFactors = FALSE)
dens <- dens[, c("species", "pi_ch_core")]
entries <- merge(entries, dens, by = "species", all.x = TRUE)
entries$pi_total <- entries$pi_ch_core
entries$cat <- as.integer(entries$cat)
entries$null <- as.integer(entries$null)

## Combine A/T and C/G into the GC-conserving category, using the
## appropriate complete-site denominator for each response.
combine_gc <- function(d) {
  d <- d[d$cat %in% c(0, 1), ]
  d %>% group_by(species, model, null, pi_total) %>%
    summarise(
      n_complete = sum(n_complete),
      sign_B2 = sum(sign_sumB2) / sum(n_complete),
      sign_abs = sum(sign_sumAbs) / sum(n_complete),
      null_sign_B2 = sum(null_sign_sumB2) / sum(n_complete),
      null_sign_abs = sum(null_sign_sumAbs) / sum(n_complete),
      lin_B2 = sum(lin_all_sumB2) / sum(lin_all_n),
      null_lin_B2 = sum(null_lin_all_sumB2) / sum(lin_all_n),
      .groups = "drop")
}
gc <- combine_gc(entries)
gc <- gc[gc$model == "human_2comp", ]
gc$class <- "GC-conserving"
gc$sign_meanB2 <- gc$sign_B2
gc$null_sign_meanB2 <- gc$null_sign_B2
ws <- entries[entries$cat == 2 & entries$model == "human_2comp", ]
ws$class <- "GC-changing"
b_dat <- rbind(
  gc[, c("species", "pi_total", "class", "sign_meanB2", "null_sign_meanB2")],
  ws[, c("species", "pi_total", "class", "sign_meanB2", "null_sign_meanB2")]
)
b_dat$class <- factor(b_dat$class, levels = c("GC-conserving", "GC-changing"))

## A: distribution of per-site |B_i| estimates. Combine A/T and C/G
## before normalizing each entry's histogram.
h <- hist_sign[hist_sign$model == "human_2comp", ]
h <- h %>% group_by(species, cat, null, bin) %>% summarise(n = sum(n), .groups = "drop")
gc_hist <- h[h$cat %in% c(0,1), ] %>%
  group_by(species, null, bin) %>% summarise(n = sum(n), .groups = "drop") %>%
  group_by(species, null) %>% mutate(frac = n / sum(n)) %>% ungroup()
ws_hist <- h[h$cat == 2, ] %>%
  group_by(species, null) %>% mutate(frac = n / sum(n)) %>% ungroup()
for (dat in list(gc_hist, ws_hist)) {
  sums <- dat %>% group_by(species, null) %>% summarise(total = sum(frac), .groups = "drop")
  stopifnot(all(is.finite(sums$total)), all(abs(sums$total - 1) < 1e-10))
}
hist_summary <- function(d) {
  d %>% filter(is.finite(frac)) %>% group_by(null, bin) %>%
    summarise(mid = median(frac), lo = quantile(frac, .25, na.rm = TRUE),
              hi = quantile(frac, .75, na.rm = TRUE), .groups = "drop")
}
pa_gc <- hist_summary(gc_hist)
pa_ws <- hist_summary(ws_hist)
pa_gc$class <- "GC-conserving"
pa_ws$class <- "GC-changing"
pa_dat <- rbind(pa_gc, pa_ws)
pa_dat$class <- factor(pa_dat$class, levels = c("GC-conserving", "GC-changing"))
pa <- ggplot(pa_dat, aes((bin + .5) / 20, mid, colour = factor(null),
                         fill = factor(null))) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = .10, colour = NA) +
  geom_line(aes(linetype=factor(null)),linewidth=.56) +
  scale_linetype_manual(values=c("0"="solid","1"="22"),guide="none") +
  facet_wrap(~class, scales = "free_y") +
  scale_colour_manual(values = c("0" = "#145176", "1" = "#A45432"),
                      labels = c("observed", "local permutation")) +
  scale_fill_manual(values = c("0" = "#145176", "1" = "#A45432"),
                    labels = c("observed", "local permutation")) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, .25)) +
  labs(x = expression(paste("per-site directional exposure  ", abs(B[i]))),
       y = "fraction of sites", title = "A  Absolute exposure") +
  theme_lewontin(8.6) +
  theme(legend.position = "bottom", strip.background = element_blank(), plot.title=element_text(face="bold"))

## B: Mean squared exposure against core W/S heterozygosity, with
## the local sign-permutation reference.
pb <- ggplot(b_dat, aes(pi_total, sign_meanB2)) +
  geom_segment(aes(xend = pi_total, yend = null_sign_meanB2),
               colour = "grey80", linewidth = .25) +
  geom_point(aes(y = null_sign_meanB2), colour = "#A45432", size = 1.1,
             alpha = .65, stroke = 0) +
  geom_point(colour = "#145176", size = 1.05, alpha = .8, stroke = 0) +
  facet_wrap(~class, scales = "free_y", ncol = 1) +
  scale_x_log10(breaks=10^c(-6,-4,-2),labels=label_log()) +
  labs(x = "core GC-changing heterozygosity", y = expression(mean(B[i]^2)),
       title = "B  Mean squared exposure") +
  theme_lewontin(8.6) +
  theme(strip.background = element_blank(), plot.title=element_text(face="bold"))

## C: the fraction of W/S variants whose local W allele sits on the
## GC-richer tract under the sign and linear responses.
ws_long <- rbind(
  data.frame(species = ws$species, pi_total = ws$pi_total,
             response = "sign", series = "observed",
             pct = 100 * ws$ws_sign_opposes_single),
  data.frame(species = ws$species, pi_total = ws$pi_total,
             response = "sign", series = "local permutation",
             pct = 100 * ws$null_ws_sign_opposes_single),
  data.frame(species = ws$species, pi_total = ws$pi_total,
             response = "linear", series = "observed",
             pct = 100 * ws$ws_linear_opposes_single),
  data.frame(species = ws$species, pi_total = ws$pi_total,
             response = "linear", series = "local permutation",
             pct = 100 * ws$null_ws_linear_opposes_single)
)
ws_long$response <- factor(ws_long$response, levels = c("sign", "linear"))
pc <- ggplot(ws_long, aes(pi_total, pct, colour = series)) +
  geom_point(size = .85, alpha = .55, stroke = 0) +
  facet_wrap(~response, scales = "free_y") +
  scale_x_log10(breaks=10^c(-6,-4,-2),labels=label_log()) +
  scale_colour_manual(values = c(observed = "#145176",
                                 `local permutation` = "#A45432"),
                      guide = "none") +
  labs(x = "core GC-changing heterozygosity",
       y = "W/S sites with reversal (%)",
       title = "C  Predicted reversals") +
  theme_lewontin(8.6) +
  theme(strip.background = element_blank(), plot.title=element_text(face="bold"))

## S28: exact run-local linear response under the four tract-length models.
lin <- entries[entries$cat %in% c(0,1,2), ]
lin <- lin %>% group_by(species, model) %>%
  summarise(pi_total = first(pi_total),
            lin_B2 = sum(lin_all_sumB2) / sum(lin_all_n), .groups = "drop")
human <- lin[lin$model == "human_2comp", c("species", "lin_B2")]
names(human)[2] <- "human_B2"
lin <- merge(lin, human, by = "species")
lin$ratio <- lin$lin_B2 / lin$human_B2
lin$model <- factor(lin$model,
                    levels = c("short_only","mean_only","long_shift","human_2comp"),
                    labels = c("short only", "mean-matched", "2% long", "human mixture"))
d_dat <- lin[lin$model != "human mixture", ]
# Keep the original tract-model comparison in the supplement.

old <- ggplot(d_dat,aes(pi_total,ratio,colour=model)) +
  geom_hline(yintercept=1,linetype="dotted") +
  geom_point(size=1.35,alpha=.72,stroke=0) +
  scale_x_log10(labels=label_log()) +
  scale_colour_manual(values=c("short only"="#3288BD","mean-matched"="#23856A","2% long"="#B34236")) +
  labs(x="Core GC-changing heterozygosity", y="Mean square relative to human model") +
  theme_lewontin(10) + theme(legend.position="bottom")
save_fig(old,"results/vgp500/v1/figs/figS_exposure_length.pdf",width_mm=180,height_mm=88)

# Each point is an entry, not a focal site. Summarise within-entry differences.
r <- read.delim(file.path(dirname(dir),"reinforcement","reinforcement_entries.tsv"))
r <- subset(r,assembly_class=="haplotype_labelled" & model=="human_2comp")
r$eligibility <- factor(r$eligibility, levels=c("all","complete"),
                        labels=c("All callable","Complete sites"))
stopifnot(all(table(r$eligibility)==125), !anyDuplicated(r[c("species","eligibility")]))
s <- r %>% group_by(eligibility) %>% summarise(
  mid=median(delta), q1=quantile(delta,.25), q3=quantile(delta,.75),
  tag=sprintf("%d/%d positive",sum(delta>0),n()),.groups="drop")
pd <- ggplot(r,aes(eligibility,delta)) +
  geom_hline(yintercept=0,linetype="dashed",colour="grey40",linewidth=.36) +
  geom_point(position=position_jitter(width=.22,height=0,seed=8),
             colour="#145176",size=.88,alpha=.52,stroke=0) +
  geom_linerange(data=s,aes(y=mid,ymin=q1,ymax=q3),colour="grey12",linewidth=.9) +
  geom_point(data=s,aes(y=mid),shape=21,size=2.2,colour="grey12",fill="white",stroke=.5) +
  geom_text(data=s,aes(y=.058,label=tag),size=2.48) +
  labs(x=NULL,y="Excess (weighted GC bases)",title="D  Neighbouring GC reinforcement") +
  theme_lewontin(8.6) + theme(plot.title=element_text(face="bold"))
fig <- (pa | pb) / (pc | pd)
save_fig(fig, "results/vgp500/v1/figs/fig05_exposure.pdf",
         width_mm = 180, height_mm = 154)
cat("wrote fig05_exposure\n")

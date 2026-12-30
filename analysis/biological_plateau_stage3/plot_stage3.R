#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(ggplot2);library(dplyr);library(patchwork)})
source("analysis/theme_lewontin.R")
out <- "analysis/biological_plateau_stage3"
ms <- read.delim(file.path(out,"stage3_matched_species.tsv"), stringsAsFactors=FALSE)
req <- read.delim(file.path(out,"stage3_case_requirements.tsv"), stringsAsFactors=FALSE)
sc <- read.delim(file.path(out,"stage3_scaled_neutral.tsv"), stringsAsFactors=FALSE)
stopifnot(nrow(ms) == 89, nrow(req) == 608, sum(sc$gc_bound_label == "matched_empirical_union") == 608)
# Figure 1: matched-site empirical assay and benchmark discrepancy
mis <- read.delim(file.path(out,"stage3_missing_scenarios.tsv"), stringsAsFactors=FALSE)
pA <- ggplot(ms, aes(x=genome_gc_over_all_fasta_bases, y=matched_all_gc_frac)) +
  geom_abline(slope=1, intercept=0, linetype="dashed", colour="grey40", linewidth=.4) +
  geom_point(aes(colour=clade_reported_primary), size=1.0, alpha=.75) +
  labs(x="Whole-assembly FASTA GC", y="Matched-site all-callable GC",
       title="A  Matched-site vs whole-assembly composition") + theme_lewontin()
d1 <- data.frame(value=c(ms$legacy_benchmark_pi_core, ms$matched_core_pi, ms$exact_pair_pi_snv_mean),
                 series=factor(rep(c("Legacy core benchmark","Matched core","Exact-pair directional"), each=nrow(ms)),
                               levels=c("Legacy core benchmark","Matched core","Exact-pair directional")))
pB <- ggplot(d1, aes(x=series, y=value, fill=series)) +
  geom_boxplot(width=.55, outlier.size=.5, linewidth=.3, alpha=.75) +
  scale_y_log10() + coord_flip() +
  scale_fill_manual(values=c("Legacy core benchmark"="#1b9e77","Matched core"="#7570b3","Exact-pair directional"="#d95f02"), guide="none") +
  labs(x=NULL, y="Pairwise diversity (log scale)", title="B  Diversity discrepancy across coordinate sets") +
  theme_lewontin()
fig1 <- pA | pB
save_fig(fig1, file.path(out,"figures/fig_stage3_empirical.pdf"), width_mm=180, height_mm=95)

# Figure 2: ordinary-background GC requirements and residual suppression
rlong <- bind_rows(
  data.frame(scenario=req$scenario, model="Symmetric p_bg=0.5", gc=req$sym_gc_min, feasible=req$sym_feasible),
  data.frame(scenario=req$scenario, model="Best asymmetric", gc=req$asym_gc_min, feasible=req$asym_feasible)) %>%
  mutate(feasible=as.logical(feasible), gc=as.numeric(gc)) %>%
  filter(feasible & is.finite(gc))
pA2 <- ggplot(rlong, aes(x=scenario, y=gc, fill=model)) +
  geom_boxplot(width=.6, outlier.size=.5, linewidth=.3, alpha=.75, position=position_dodge(width=.7)) +
  geom_hline(yintercept=0.457614508077, linetype="dashed", colour="#cc3333", linewidth=.4) +
  geom_hline(yintercept=0.775852112814, linetype="dotted", colour="#cc3333", linewidth=.4) +
  coord_flip(ylim=c(0,1)) +
  scale_fill_manual(values=c("Symmetric p_bg=0.5"="#1b9e77","Best asymmetric"="#7570b3"), name=NULL) +
  labs(x=NULL, y="Required matched-site GC composition",
       title="A  Ordinary-background minimum GC requirement", subtitle="Dashed: direct matched max; dotted: conservative overlap upper") +
  theme_lewontin()
sx <- sc %>% filter(gc_bound_label=="matched_empirical_union", s_max_scale1 > 0)
pB2 <- ggplot(sx, aes(x=scenario, y=s_max_scale1, fill=scenario)) +
  geom_boxplot(width=.55, outlier.size=.5, linewidth=.3) +
  geom_hline(yintercept=0.01, linetype="dotted", colour="#cc3333", linewidth=.4) +
  scale_y_log10() + coord_flip() +
  labs(x=NULL, y="Max neutral scale s (matched GC envelope)",
       title="B  Residual scaled-neutral suppression", subtitle=sprintf("%d/608 feasible; 155 reach s=0.01; none s=1", nrow(sx))) +
  theme_lewontin() + theme(legend.position="none")
fig2 <- pA2 | pB2
save_fig(fig2, file.path(out,"figures/fig_stage3_feasibility.pdf"), width_mm=180, height_mm=120)

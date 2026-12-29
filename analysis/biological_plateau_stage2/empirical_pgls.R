#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(ape)})
args <- commandArgs(trailingOnly=TRUE)
infile <- if (length(args) >= 1) args[1] else "analysis/biological_plateau_stage2/stage2_empirical_gc_89.tsv"
outfile <- if (length(args) >= 2) args[2] else "analysis/biological_plateau_stage2/stage2_empirical_pgls.tsv"
treefile <- "results/vgp500/v1/pgls/vgp_official_pruned_ours.nwk"
d <- read.delim(infile, sep="\t", quote="", stringsAsFactors=FALSE)
tree <- read.tree(treefile)
FISH <- c("actinopterygii","teleostei","chondrostei","holostei","actinopteri",
          "elasmobranchii","holocephali","myxini","petromyzonti")
prep_clade <- function(x) {
  x <- tolower(as.character(x))
  x[x %in% FISH] <- "fish"
  x[x %in% c("reptilia","squamata","testudines")] <- "reptilia"
  x
}
d$clade_rep2 <- prep_clade(d$clade_reported_primary)
d$clade_full2 <- prep_clade(d$clade_full_514)
stopifnot(all(d$tree_tip %in% tree$tip.label), length(unique(d$tree_tip)) == nrow(d))
run <- function(clade_col, group) {
  ss <- if (group == "all") d else d[!is.na(d[[clade_col]]) & d[[clade_col]] == group, ]
  ss <- ss[is.finite(ss$genome_gc_over_all_fasta_bases) & is.finite(ss$census_nc) & !is.na(ss$tree_tip), ]
  ss <- ss[!duplicated(ss$tree_tip), ]
  tr <- drop.tip(tree, setdiff(tree$tip.label, ss$tree_tip))
  o <- match(tr$tip.label, ss$tree_tip)
  y <- pic(ss$genome_gc_over_all_fasta_bases[o], tr)
  x <- pic(log10(ss$census_nc)[o], tr)
  f <- lm(y ~ x + 0); cf <- summary(f)$coefficients
  data.frame(clade_source=clade_col, group=group, n=nrow(ss),
             n_contrasts=length(x), slope=cf[1,1], se=cf[1,2],
             t=cf[1,3], p=cf[1,4],
             ci_lo=cf[1,1] - qt(0.975, df=length(x)-1) * cf[1,2],
             ci_hi=cf[1,1] + qt(0.975, df=length(x)-1) * cf[1,2])
}
out <- rbind(run("clade_rep2","all"), run("clade_rep2","mammalia"),
             run("clade_rep2","aves"), run("clade_rep2","fish"),
             run("clade_full2","all"), run("clade_full2","mammalia"),
             run("clade_full2","aves"), run("clade_full2","fish"))
write.table(out, outfile, sep="\t", quote=FALSE, row.names=FALSE)
cat("empirical pgls rows", nrow(out), "\n")

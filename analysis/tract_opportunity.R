#!/usr/bin/env Rscript
# Tract-coverage opportunity: how often does a GC-conserving heterozygote share a
# conversion tract with a GC-changing (W/S) mismatch at which biased repair can act?
#
# For a tract of length L covering a focal site, the probability it also covers a
# second site d bp away is  K(d) = E[(L-d)_+]/E[L].  Conditional on a tract
# covering the focal site, the probability it contains at least one W/S mismatch
# with nearest neighbours at distances a and b is exactly
#
#     K(a) + K(b) - K(a + b),
#
# the last term removing tracts covering both neighbours. Averaging that over a
# species' conserving variants uses the OBSERVED clustering of heterozygotes --
# no assumption that variants are evenly or randomly spaced.
#
# Input: one pass of analysis/vc_count_tract.c over the existing 1:1 PAFs,
# emitting a joint (a,b) histogram per pair (24 logarithmic distance bins, 4
# per decade, plus a no-neighbour bin). Because the histogram is joint, any
# tract-length distribution can be applied here without re-reading alignments.
#
# Usage: Rscript analysis/tract_opportunity.R [INPUT.tsv]
source("analysis/theme_lewontin.R")

IN  <- if (length(commandArgs(TRUE))) commandArgs(TRUE)[1] else
         "results/vgp500/v1/tract_opportunity.tsv.gz"
OUT <- "results/vgp500/v1/swdef_audit/tract_opportunity.tsv"
NB  <- 25                      # bins 1..24 used; 25 = no neighbour on that side
NONE <- 25

## ---- tract-length models -----------------------------------------------
## Masaki & Browning human noncrossovers: two exponential components.
## f = event fraction, m = mean length (bp)
tract_models <- list(
  human_2comp = list(f = c(0.99475, 0.00525), m = c(16.9, 724.7)),
  short_only  = list(f = 1,                  m = c(16.9)),
  long_shift  = list(f = c(0.98, 0.02),      m = c(16.9, 724.7)),
  mean_only   = list(f = 1,                  m = c(20.6))
)
k_fun <- function(d, model) {
  f <- model$f; m <- model$m
  EL <- sum(f * m)
  ## Masaki & Browning's components are geometric with means m, so for d >= 0
  ## E[(L-d)+] = m (1 - 1/m)^d exactly (not an exponential approximation).
  vapply(d, function(x) if (x < 0) 0 else
         sum(f * m * (1 - 1 / m)^x) / EL, 0)
}
random_opportunity <- function(rho, model) {
  f <- model$f; m <- model$m; EL <- sum(f * m)
  w <- f * m / EL
  lq <- log1p(-1 / m)
  vapply(rho, function(r) {
    if (!is.finite(r) || r <= 0) return(0)
    z <- lq / (r - lq)
    1 - sum(w * z^2)
  }, 0)
}

## bin midpoint (geometric) for bins 1..24
bin_mid <- function(b) 10^((b - 0.5) / 4)

## ---- read the pass -----------------------------------------------------
d <- read.delim(IN, sep = "\t", header = FALSE,
                col.names = c("pair", "dir", "kind", "v1", "v2", "v3"),
                stringsAsFactors = FALSE)
cons <- d[d$kind == "con_sites", c("pair", "dir", "v1")]
names(cons)[3] <- "con_sites"
tr <- d[d$kind == "tract", c("pair", "dir", "v1", "v2", "v3")]
names(tr) <- c("pair", "dir", "ia", "ib", "n")
tr$ia <- as.integer(tr$ia); tr$ib <- as.integer(tr$ib); tr$n <- as.numeric(tr$n)
cons$con_sites <- as.numeric(cons$con_sites)

## pair -> species (the inventory keys the two accessions, not a pair id)
inv <- read.delim("/moosefs/erikg/vgp/pri_alt/pair_inventory_species.tsv",
                  sep = "\t", stringsAsFactors = FALSE)
inv$pair <- paste(inv$acc_a, inv$acc_b, sep = "__")
inv$species <- ifelse(is.na(inv$org_a) | inv$org_a == "?",
                       inv$org_b, inv$org_a)

## ---- opportunity per histogram cell, per tract model -------------------
cells <- tr
cells$a <- ifelse(cells$ia == NONE, NA_real_, bin_mid(cells$ia))
cells$b <- ifelse(cells$ib == NONE, NA_real_, bin_mid(cells$ib))

for (nm in names(tract_models)) {
  mdl <- tract_models[[nm]]
  ka <- ifelse(is.na(cells$a), 0, k_fun(ifelse(is.na(cells$a), 1, cells$a), mdl))
  kb <- ifelse(is.na(cells$b), 0, k_fun(ifelse(is.na(cells$b), 1, cells$b), mdl))
  kab <- ifelse(is.na(cells$a) | is.na(cells$b), 0,
                k_fun(ifelse(is.na(cells$a), 1, cells$a) +
                      ifelse(is.na(cells$b), 1, cells$b), mdl))
  cells[[paste0("opp_", nm)]] <- ka + kb - kab
}

## ---- aggregate by pair, then species ----------------------------------
per_dir <- do.call(rbind, lapply(split(cells, list(cells$pair, cells$dir)), function(g) {
  n <- sum(g$n)
  if (n == 0) return(NULL)
  out <- data.frame(pair = g$pair[1], dir = g$dir[1], n = n,
                    none_frac = sum(g$n[g$ia == NONE | g$ib == NONE]) / n)
  for (nm in names(tract_models))
    out[[nm]] <- sum(g$n * g[[paste0("opp_", nm)]]) / n
  out
}))

per_pair <- do.call(rbind, lapply(split(per_dir, per_dir$pair), function(g) {
  out <- data.frame(pair = g$pair[1], n = sum(g$n),
                    none_frac = weighted.mean(g$none_frac, g$n))
  for (nm in names(tract_models)) out[[nm]] <- weighted.mean(g[[nm]], g$n)
  out
}))
per_pair$species <- inv$species[match(per_pair$pair, inv$pair)]

## Species can have several assembly pairs; pool directions and pairs by the
## number of conserving sites they contribute.
per_sp <- do.call(rbind, lapply(split(per_pair, per_pair$species), function(g) {
  out <- data.frame(species = g$species[1], pairs = nrow(g), n = sum(g$n),
                    none_frac = weighted.mean(g$none_frac, g$n))
  for (nm in names(tract_models)) out[[nm]] <- weighted.mean(g[[nm]], g$n)
  out
}))
## A homogeneous-Poisson reference on the W/S density, for comparison only.
## The observed-opportunity calculation itself makes no spacing assumption.
key2 <- function(s) vapply(strsplit(tolower(gsub("[()]", "", s)), "[ _]+"),
                           function(w) paste(w[1], w[2], sep = "_"), "")
## The tract histogram is whole-genome, so the random-spacing reference must
## use whole-genome W/S density from the authoritative count table, not the
## core-stratum pi_ch used by the plateau analysis.
rt <- read.delim("results/vgp500/v1/variant_classes/species_rates_from_counts.tsv",
                  sep = "\t", stringsAsFactors = FALSE)
per_sp$pi_ch_wg <- rt$pi_ch[match(per_sp$species, rt$species)]
miss <- is.na(per_sp$pi_ch_wg)
if (any(miss)) {
  rkey <- key2(rt$species)
  per_sp$pi_ch_wg[miss] <- rt$pi_ch[match(key2(per_sp$species[miss]), rkey)]
}
fd <- read.delim("results/vgp500/v1/swdef_audit/figure_data_species.tsv",
                  sep = "\t", stringsAsFactors = FALSE)
per_sp$clade <- fd$clade[match(per_sp$species, fd$species)]
miss <- is.na(per_sp$clade)
if (any(miss)) {
  fkey <- key2(fd$species)
  per_sp$clade[miss] <- fd$clade[match(key2(per_sp$species[miss]), fkey)]
}
per_sp$clade[is.na(per_sp$clade)] <- "Other"
per_sp$random_human_2comp <- ifelse(is.finite(per_sp$pi_ch_wg),
  random_opportunity(per_sp$pi_ch_wg, tract_models$human_2comp), NA_real_)
per_sp <- per_sp[order(per_sp$species), ]

write.table(per_sp, OUT, sep = "\t", row.names = FALSE, quote = FALSE)
write.table(per_pair, sub("\\.tsv$", "_by_pair.tsv", OUT),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(per_dir, sub("\\.tsv$", "_by_direction.tsv", OUT),
            sep = "\t", row.names = FALSE, quote = FALSE)

cat(sprintf("species with data: %d (%d pairs)   conserving sites: %.3g\n",
            nrow(per_sp), nrow(per_pair), sum(per_sp$n)))
cat(sprintf("edge mass (a or b missing): median %.3f\n", median(per_sp$none_frac)))
for (nm in names(tract_models))
  cat(sprintf("  %-12s opportunity: median %.3f  IQR [%.3f, %.3f]\n", nm,
              median(per_sp[[nm]]), quantile(per_sp[[nm]], .25), quantile(per_sp[[nm]], .75)))
dd <- split(per_dir$human_2comp, per_dir$pair)
delta <- vapply(dd, function(x) if (length(x) == 2) abs(x[1] - x[2]) else NA_real_, 0)
cat(sprintf("direction check: %d pairs, median |delta| %.4f, max %.4f\n",
            sum(is.finite(delta)), median(delta, na.rm = TRUE), max(delta, na.rm = TRUE)))
ok <- is.finite(per_sp$pi_ch_wg)
cat(sprintf("  random reference (n=%d with W/S density): median %.3f; observed > random in %d/%d\n",
            sum(ok), median(per_sp$random_human_2comp[ok]),
            sum(per_sp$human_2comp[ok] > per_sp$random_human_2comp[ok]), sum(ok)))

sm <- data.frame(
  metric = c("species", "pairs", "median_edge_fraction",
             paste0("median_", names(tract_models)),
             paste0("q25_", names(tract_models)),
             paste0("q75_", names(tract_models)),
             "random_n", "random_median", "random_q25", "random_q75",
             "observed_gt_random", "direction_pairs", "direction_median_abs_delta",
             "direction_max_abs_delta"),
  value = c(nrow(per_sp), nrow(per_pair), median(per_sp$none_frac),
            vapply(names(tract_models), function(nm) median(per_sp[[nm]]), 0),
            vapply(names(tract_models), function(nm) quantile(per_sp[[nm]], .25), 0),
            vapply(names(tract_models), function(nm) quantile(per_sp[[nm]], .75), 0),
            sum(ok), median(per_sp$random_human_2comp[ok]),
            quantile(per_sp$random_human_2comp[ok], .25),
            quantile(per_sp$random_human_2comp[ok], .75),
            sum(per_sp$human_2comp[ok] > per_sp$random_human_2comp[ok]),
            sum(is.finite(delta)), median(delta, na.rm = TRUE),
            max(delta, na.rm = TRUE)))
write.table(sm, sub("\\.tsv$", "_summary.tsv", OUT), sep = "\t",
            row.names = FALSE, quote = FALSE)

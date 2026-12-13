#!/usr/bin/env Rscript
# Tract-sharing opportunity from the observed spacing of heterozygotes.
#
# One pass of analysis/vc_count_tract.c over the existing 1:1 PAFs emits a
# joint (a,b) histogram of the nearest GC-changing neighbours of every
# GC-conserving site. With K(d) = E[(L-d)+]/E[L], the probability that a tract
# covering a focal site also covers a site d bp away, the probability that it
# carries at least one W/S mismatch is K(a) + K(b) - K(a + b). The same
# calculation is done after removing non-core windows, so the result is
# available on the orthologous-core compartment used by the plateau analysis.
#
# Input: results/vgp500/v1/tract_opportunity.tsv.gz (or pass a path).
source("analysis/theme_lewontin.R")

IN <- if (length(commandArgs(TRUE))) commandArgs(TRUE)[1] else
        "results/vgp500/v1/tract_opportunity.tsv.gz"
OUT <- "results/vgp500/v1/swdef_audit/tract_opportunity.tsv"
NONE <- 25

tract_models <- list(
  human_2comp = list(f = c(0.99475, 0.00525), m = c(16.9, 724.7)),
  short_only  = list(f = 1, m = 16.9),
  long_shift  = list(f = c(0.98, 0.02), m = c(16.9, 724.7)),
  mean_only   = list(f = 1, m = 20.6)
)
k_fun <- function(d, model) {
  f <- model$f; m <- model$m; EL <- sum(f * m)
  ## Masaki & Browning's components are geometric: E[(L-d)+] = m(1-1/m)^d.
  vapply(d, function(x) if (x < 0) 0 else
         sum(f * m * (1 - 1 / m)^x) / EL, 0)
}
bin_mid <- function(b) 10^((b - 0.5) / 4)

read_hist <- function(kind) {
  z <- d[d$kind == kind, c("pair", "dir", "v1", "v2", "v3")]
  names(z) <- c("pair", "dir", "ia", "ib", "n")
  z$ia <- as.integer(z$ia); z$ib <- as.integer(z$ib); z$n <- as.numeric(z$n)
  z
}

make_cells <- function(tr) {
  cells <- tr
  cells$a <- ifelse(cells$ia == NONE, NA_real_, bin_mid(cells$ia))
  cells$b <- ifelse(cells$ib == NONE, NA_real_, bin_mid(cells$ib))
  for (nm in names(tract_models)) {
    mdl <- tract_models[[nm]]
    ka  <- ifelse(is.na(cells$a), 0, k_fun(ifelse(is.na(cells$a), 1, cells$a), mdl))
    kb  <- ifelse(is.na(cells$b), 0, k_fun(ifelse(is.na(cells$b), 1, cells$b), mdl))
    kab <- ifelse(is.na(cells$a) | is.na(cells$b), 0,
                  k_fun(ifelse(is.na(cells$a), 1, cells$a) +
                        ifelse(is.na(cells$b), 1, cells$b), mdl))
    cells[[paste0("opp_", nm)]] <- ka + kb - kab
  }
  cells
}

## pair -> species map, with unresolved labels retained rather than dropped
inv <- read.delim("/moosefs/erikg/vgp/pri_alt/pair_inventory_species.tsv",
                  sep = "\t", stringsAsFactors = FALSE)
inv$pair <- paste(inv$acc_a, inv$acc_b, sep = "__")
inv$species <- ifelse(is.na(inv$org_a) | inv$org_a == "?", inv$org_b, inv$org_a)

aggregate <- function(cells, prefix) {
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
    out$species <- inv$species[match(g$pair[1], inv$pair)]
    out
  }))
  per_sp <- do.call(rbind, lapply(split(per_pair, per_pair$species), function(g) {
    out <- data.frame(species = g$species[1], pairs = nrow(g), n = sum(g$n),
                      none_frac = weighted.mean(g$none_frac, g$n))
    for (nm in names(tract_models)) out[[nm]] <- weighted.mean(g[[nm]], g$n)
    out
  }))
  list(per_dir = per_dir, per_pair = per_pair, per_sp = per_sp)
}

d <- read.delim(IN, sep = "\t", header = FALSE,
                col.names = c("pair", "dir", "kind", "v1", "v2", "v3"),
                stringsAsFactors = FALSE)
all <- aggregate(make_cells(read_hist("tract")), "")
core <- aggregate(make_cells(read_hist("core_tract")), "core_")

# Merge all-site and core summaries, preserving both denominators.
sp <- merge(all$per_sp, core$per_sp, by = "species", all = TRUE,
            suffixes = c("", ".core"))
for (nm in c("pairs", "n", "none_frac", names(tract_models))) {
  old <- if (nm %in% c("pairs", "n", "none_frac")) paste0(nm, ".core") else paste0(nm, ".core")
  new <- if (nm %in% c("pairs", "n", "none_frac")) paste0("core_", nm) else paste0("core_", nm)
  if (old %in% names(sp)) names(sp)[names(sp) == old] <- new
}
pair <- merge(all$per_pair, core$per_pair, by = c("pair", "species"), all = TRUE,
              suffixes = c("", ".core"))
for (nm in c("n", "none_frac", names(tract_models))) {
  old <- paste0(nm, ".core")
  if (old %in% names(pair)) names(pair)[names(pair) == old] <- paste0("core_", nm)
}
dir <- merge(all$per_dir, core$per_dir, by = c("pair", "dir"), all = TRUE,
             suffixes = c("", ".core"))
for (nm in c("n", "none_frac", names(tract_models))) {
  old <- paste0(nm, ".core")
  if (old %in% names(dir)) names(dir)[names(dir) == old] <- paste0("core_", nm)
}

## Whole-genome W/S density is the reference for the all-site statistic;
## core W/S density is the like-for-like reference for the core statistic.
key2 <- function(s) vapply(strsplit(tolower(gsub("[()]", "", s)), "[ _]+"),
                           function(w) paste(w[1], w[2], sep = "_"), "")
rt <- read.delim("results/vgp500/v1/variant_classes/species_rates_from_counts.tsv",
                  sep = "\t", stringsAsFactors = FALSE)
sp$pi_ch_wg <- rt$pi_ch[match(sp$species, rt$species)]
miss <- is.na(sp$pi_ch_wg)
if (any(miss)) sp$pi_ch_wg[miss] <- rt$pi_ch[match(key2(sp$species[miss]), key2(rt$species))]

fd <- read.delim("results/vgp500/v1/swdef_audit/figure_data_species.tsv",
                  sep = "\t", stringsAsFactors = FALSE)
cur <- read.delim("results/vgp500/v1/swdef_audit/current_core_mask_species_summary.tsv",
                  sep = "\t", stringsAsFactors = FALSE)
cur$pi_ch_core <- cur$pi_core - cur$pi_core / (1 + cur$ratio_core)
sp$pi_ch_core <- cur$pi_ch_core[match(sp$species, cur$species)]
sp$current_f_junk <- cur$f_junk[match(sp$species, cur$species)]
sp$clade <- fd$clade[match(sp$species, fd$species)]
sp$flag <- fd$flag[match(sp$species, fd$species)]
sp$has_census <- fd$has_census[match(sp$species, fd$species)]
sp$f_junk <- fd$f_junk[match(sp$species, fd$species)]
miss <- is.na(sp$clade)
if (any(miss)) {
  fkey <- key2(fd$species)
  sp$pi_ch_core[miss] <- cur$pi_ch_core[match(key2(sp$species[miss]), key2(cur$species))]
  sp$clade[miss] <- fd$clade[match(key2(sp$species[miss]), fkey)]
  sp$flag[miss] <- fd$flag[match(key2(sp$species[miss]), fkey)]
  sp$has_census[miss] <- fd$has_census[match(key2(sp$species[miss]), fkey)]
  sp$f_junk[miss] <- fd$f_junk[match(key2(sp$species[miss]), fkey)]
}
sp$clade[is.na(sp$clade)] <- "Other"

random_opportunity <- function(rho, model) {
  f <- model$f; m <- model$m; EL <- sum(f * m)
  w <- f * m / EL; lq <- log1p(-1 / m)
  vapply(rho, function(r) {
    if (!is.finite(r) || r <= 0) return(NA_real_)
    z <- lq / (r - lq)
    1 - sum(w * z^2)
  }, 0)
}
sp$random_human_2comp <- random_opportunity(sp$pi_ch_wg, tract_models$human_2comp)
sp$core_random_human_2comp <- random_opportunity(sp$pi_ch_core, tract_models$human_2comp)
sp <- sp[order(sp$species), ]

write.table(sp, OUT, sep = "\t", row.names = FALSE, quote = FALSE)
write.table(pair, sub("\\.tsv$", "_by_pair.tsv", OUT),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(dir, sub("\\.tsv$", "_by_direction.tsv", OUT),
            sep = "\t", row.names = FALSE, quote = FALSE)

summarize <- function(x, prefix) {
  data.frame(
    metric = c(paste0(prefix, "species"), paste0(prefix, "pairs"),
               paste0(prefix, "median_edge_fraction"),
               paste0(prefix, "median_", names(tract_models)),
               paste0(prefix, "q25_", names(tract_models)),
               paste0(prefix, "q75_", names(tract_models))),
    value = c(sum(is.finite(x[[paste0(prefix, "human_2comp")]])),
              if (prefix == "") nrow(pair) else sum(is.finite(x[[paste0(prefix, "human_2comp")]])),
              median(x[[paste0(prefix, "none_frac")]], na.rm = TRUE),
              vapply(names(tract_models), function(nm) median(x[[paste0(prefix, nm)]], na.rm = TRUE), 0),
              vapply(names(tract_models), function(nm) quantile(x[[paste0(prefix, nm)]], .25, na.rm = TRUE), 0),
              vapply(names(tract_models), function(nm) quantile(x[[paste0(prefix, nm)]], .75, na.rm = TRUE), 0)))
}
sm <- rbind(summarize(sp, ""), summarize(sp, "core_"))
for (which in c("all", "core")) {
  qcol <- if (which == "all") "human_2comp" else "core_human_2comp"
  rcol <- if (which == "all") "random_human_2comp" else "core_random_human_2comp"
  ok <- is.finite(sp[[rcol]]) & is.finite(sp[[qcol]])
  add <- data.frame(
    metric = paste0(which, "_", c("random_n","random_median","random_q25","random_q75",
                                  "observed_gt_random","direction_pairs",
                                  "direction_median_abs_delta","direction_max_abs_delta")),
    value = c(sum(ok), median(sp[[rcol]][ok]),
              quantile(sp[[rcol]][ok], .25), quantile(sp[[rcol]][ok], .75),
              sum(sp[[qcol]][ok] > sp[[rcol]][ok]),
              sum(is.finite(dir[[qcol]])),
              median(abs(dir[[qcol]][dir$pair %in% names(which(table(dir$pair) == 2))]), na.rm = TRUE),
              NA))
  sm <- rbind(sm, add)
}
# Direction concordance, computed directly rather than through the summary
# placeholders above.
dir_delta <- function(col) {
  z <- split(dir[[col]], dir$pair)
  vapply(z, function(x) if (length(x) == 2) abs(x[1] - x[2]) else NA_real_, 0)
}
for (nm in c("human_2comp", "core_human_2comp")) {
  dd <- dir_delta(nm)
  sm$value[sm$metric == paste0(if (nm == "human_2comp") "all_" else "core_",
                               "direction_median_abs_delta")] <- median(dd, na.rm = TRUE)
  sm$value[sm$metric == paste0(if (nm == "human_2comp") "all_" else "core_",
                               "direction_max_abs_delta")] <- max(dd, na.rm = TRUE)
}
is_true <- function(x) x == TRUE | x == "True" | x == "true" | x == "1"
screened <- is_true(sp$has_census) & sp$flag %in% 0 & is.finite(sp$core_human_2comp)
sm <- rbind(sm, data.frame(
  metric = c("screened_core_n", "screened_core_median",
             "screened_core_random_n", "screened_core_random_median",
             "screened_all_n", "screened_all_median",
             "screened_all_random_n", "screened_all_random_median",
             "all_junk_rho", "core_junk_rho", "core_current_junk_rho"),
  value = c(sum(screened), median(sp$core_human_2comp[screened]),
            sum(screened & is.finite(sp$core_random_human_2comp)),
            median(sp$core_random_human_2comp[screened & is.finite(sp$core_random_human_2comp)]),
            sum(is_true(sp$has_census) & sp$flag %in% 0 & is.finite(sp$human_2comp)),
            median(sp$human_2comp[is_true(sp$has_census) & sp$flag %in% 0]),
            sum(is_true(sp$has_census) & sp$flag %in% 0 & is.finite(sp$random_human_2comp)),
            median(sp$random_human_2comp[is_true(sp$has_census) & sp$flag %in% 0 &
                                           is.finite(sp$random_human_2comp)]),
            cor(sp$human_2comp, sp$f_junk, method="spearman", use="complete.obs"),
            cor(sp$core_human_2comp, sp$f_junk, method="spearman", use="complete.obs"),
            cor(sp$core_human_2comp, sp$current_f_junk, method="spearman", use="complete.obs"))))
write.table(sm, sub("\\.tsv$", "_summary.tsv", OUT),
            sep = "\t", row.names = FALSE, quote = FALSE)

for (which in c("", "core_")) {
  cat(sprintf("%sn=%d species; median opportunity %.3f (IQR %.3f-%.3f)\n",
              which, sum(is.finite(sp[[paste0(which, "human_2comp")]])),
              median(sp[[paste0(which, "human_2comp")]], na.rm = TRUE),
              quantile(sp[[paste0(which, "human_2comp")]], .25, na.rm = TRUE),
              quantile(sp[[paste0(which, "human_2comp")]], .75, na.rm = TRUE)))
}
cat(sprintf("screened core census species: n=%d median opportunity %.3f; random reference n=%d median %.3f\n",
            sum(screened), median(sp$core_human_2comp[screened]),
            sum(screened & is.finite(sp$core_random_human_2comp)),
            median(sp$core_random_human_2comp[screened & is.finite(sp$core_random_human_2comp)])))

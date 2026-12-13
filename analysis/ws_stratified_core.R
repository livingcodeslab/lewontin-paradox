#!/usr/bin/env Rscript
# Core-stratum PGLS using only the committed figure table, so the total-
# diversity, W/S-stratified and tract analyses share one species set.
#
#   pi_ch, pi_co, Ne_gc, census, clade and flags:
#     results/vgp500/v1/swdef_audit/figure_data_species.tsv
#   tree:
#     results/vgp500/v1/pgls/vgp_official_pruned_ours.nwk
#
# Outputs:
#   results/vgp500/v1/pgls/ws_stratified_core_results.tsv
#   results/vgp500/v1/pgls/ws_stratified_core_ne_axis.tsv
suppressPackageStartupMessages({ library(ape) })
d <- read.delim("results/vgp500/v1/swdef_audit/figure_data_species.tsv",
                 sep="\t", stringsAsFactors=FALSE)
tree <- read.tree("results/vgp500/v1/pgls/vgp_official_pruned_ours.nwk")
d$sp <- tolower(gsub(" ", "_", sapply(strsplit(d$species, " \\("), `[`, 1)))
d$sp <- sub(" aff\\..*$| cf\\..*$", "", d$sp)
d$tip <- ifelse(d$sp %in% tree$tip.label, d$sp, NA_character_)
d$nc <- suppressWarnings(as.numeric(d$nc))
d$flag <- as.integer(d$flag)
d$has_census <- as.logical(d$has_census)
d <- d[d$has_census & is.finite(d$nc) & d$nc > 0 & !is.na(d$tip) &
       is.finite(d$pi_ch) & d$pi_ch > 0 & is.finite(d$pi_co) & d$pi_co > 0, ]
d <- d[!duplicated(d$tip), ]

pgls_fit <- function(dat, yvar) {
  dat <- dat[!duplicated(dat$tip), ]
  tr <- drop.tip(tree, setdiff(tree$tip.label, dat$tip))
  o <- match(tr$tip.label, dat$tip)
  f <- lm(pic(log10(dat[[yvar]])[o], tr) ~ pic(log10(dat$nc)[o], tr) + 0)
  cf <- summary(f)$coefficients
  list(n=nrow(dat), slope=cf[1,1], p=cf[1,4])
}
fit_one <- function(dat, yvar, label) {
  z <- pgls_fit(dat, yvar)
  out <- data.frame(set=label, stratum=yvar, n=z$n, slope=z$slope,
                    p=z$p, high_n=NA_integer_, high_slope=NA_real_, high_p=NA_real_)
  hi <- dat[dat$nc > 1e7, ]
  if (nrow(hi) >= 10) {
    h <- pgls_fit(hi, yvar)
    out$high_n <- h$n; out$high_slope <- h$slope; out$high_p <- h$p
  }
  out
}
res <- do.call(rbind, lapply(c("all","screened"), function(set) {
  dd <- if (set == "screened") d[d$flag == 0, ] else d
  rbind(fit_one(dd, "pi_ch", set), fit_one(dd, "pi_co", set))
}))
res$slope <- signif(res$slope, 4); res$p <- signif(res$p, 3)
res$high_slope <- signif(res$high_slope, 4); res$high_p <- signif(res$high_p, 3)
print(res, row.names=FALSE)
write.table(res, "results/vgp500/v1/pgls/ws_stratified_core_results.tsv",
            sep="\t", row.names=FALSE, quote=FALSE)

# Theory-native axis: pi_ch against Ne_gc, screened species only.
ne <- d[d$flag == 0 & is.finite(d$Ne_gc) & d$Ne_gc > 0, ]
ne_res <- do.call(rbind, lapply(c("Fish","Mammals","Birds"), function(g) {
  dd <- ne[ne$clade == g & !is.na(ne$clade) & !duplicated(ne$tip), ]
  if (nrow(dd) < 20) return(NULL)
  tr <- drop.tip(tree, setdiff(tree$tip.label, dd$tip)); o <- match(tr$tip.label, dd$tip)
  if (any(is.na(o))) return(NULL)
  f <- lm(pic(log10(dd$pi_ch)[o], tr) ~ pic(log10(dd$Ne_gc)[o], tr) + 0)
  cf <- summary(f)$coefficients
  data.frame(clade=g, n=nrow(dd), slope=cf[1,1], p=cf[1,4],
             ne_span=log10(max(dd$Ne_gc))-log10(min(dd$Ne_gc)))
}))
ne_res$slope <- signif(ne_res$slope, 4); ne_res$p <- signif(ne_res$p, 3)
print(ne_res, row.names=FALSE)
write.table(ne_res, "results/vgp500/v1/pgls/ws_stratified_core_ne_axis.tsv",
            sep="\t", row.names=FALSE, quote=FALSE)

# High-census sensitivity to the most influential bat.
no_bat <- d[d$flag == 0 & !grepl("^Pipistrellus pipistrellus", d$species), ]
sens <- rbind(fit_one(no_bat, "pi_ch", "screened_no_pipistrellus"),
              fit_one(no_bat, "pi_co", "screened_no_pipistrellus"))
sens$slope <- signif(sens$slope, 4); sens$p <- signif(sens$p, 3)
sens$high_slope <- signif(sens$high_slope, 4); sens$high_p <- signif(sens$high_p, 3)
print(sens, row.names=FALSE)
write.table(sens, "results/vgp500/v1/pgls/ws_core_high_census_sensitivity.tsv",
            sep="\t", row.names=FALSE, quote=FALSE)

#!/usr/bin/env Rscript
# Sensitivity of the upper-quantile fits to the alignment set, on species
# measured in both the legacy and current compartment tables.
suppressPackageStartupMessages({ library(ape) })
legacy <- read.delim("results/vgp500/v1/swdef_audit/two_compartment_1mb.tsv",
                      sep="\t", stringsAsFactors=FALSE)
current <- read.delim("results/vgp500/v1/swdef_audit/current_core_mask_species_summary.tsv",
                       sep="\t", stringsAsFactors=FALSE)
ds <- read.delim("results/vgp500/v1/dataset/analysis_dataset_primary_swdef.tsv",
                  sep="\t", stringsAsFactors=FALSE)
key_of <- function(s){
  z <- tolower(gsub("[()]", " ", s))
  z <- gsub("[^a-z0-9 ]", "", z)
  w <- strsplit(z, " +")[[1]]
  paste(w[1], w[2], sep="_")
}
ds$k2 <- vapply(ds$species, key_of, "")
ds$nc <- suppressWarnings(as.numeric(ds$nc_value))
nc_map <- ds[!duplicated(ds$k2) & is.finite(ds$nc), c("k2","nc")]
prep <- function(d) {
  d$k2 <- vapply(d$species, key_of, "")
  d$pi_total <- d$pi_core
  d$pi_co <- d$pi_core / (1 + d$ratio_core)
  d$pi_ch <- d$pi_total - d$pi_co
  d
}
legacy <- prep(legacy); current <- prep(current)
common <- intersect(legacy$k2, current$k2)
fit_one <- function(d, yvar) {
  z <- merge(d[, c("k2", yvar)], nc_map, by = "k2")
  z$nc <- suppressWarnings(as.numeric(z$nc)); z[[yvar]] <- suppressWarnings(as.numeric(z[[yvar]]))
  z <- z[is.finite(z$nc) & z$nc > 0 & is.finite(z[[yvar]]) & z[[yvar]] > 0, ]
  z <- z[z$k2 %in% common, ]
  nc <- z$nc; y <- z[[yvar]]
  w <- log10(nc); w <- w / sum(w)
  obj <- function(logud) {
    ud <- exp(logud)
    f <- 4 * nc * 1e-8 / (1 + 4 * nc * ud)
    res <- y - f
    sum(w * pmax(0.99 * res, (0.99 - 1) * res))
  }
  opt <- optimize(obj, log(10^c(-13.5, -3)), tol = 1e-12)
  ud <- exp(opt$minimum)
  c(n = nrow(z), A = 1e-8 / ud, max_y = max(y))
}
rows <- list()
for (nm in c("total", "ws")) {
  yvar <- if (nm == "total") "pi_total" else "pi_ch"
  a <- fit_one(legacy, yvar); b <- fit_one(current, yvar)
  rows[[nm]] <- data.frame(stratum=nm, legacy_n=a["n"], current_n=b["n"],
                           legacy_A=a["A"], current_A=b["A"],
                           legacy_max=a["max_y"], current_max=b["max_y"])
}
out <- do.call(rbind, rows)
print(out, row.names=FALSE)
write.table(out, "results/vgp500/v1/swdef_audit/alignment_sensitivity.tsv",
            sep="\t", row.names=FALSE, quote=FALSE)

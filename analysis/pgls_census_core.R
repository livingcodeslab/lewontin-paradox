#!/usr/bin/env Rscript
# Total-core-diversity PGLS on the official VGP Phase 1 tree, using the same
# committed figure table as the plateau analysis (core pi_total, census, mass).
# Output: results/vgp500/v1/pgls/pgls_census_core_results.tsv
suppressPackageStartupMessages({ library(ape) })
TREE <- "results/vgp500/v1/pgls/vgp_official_pruned_ours.nwk"
DATA <- "results/vgp500/v1/swdef_audit/figure_data_species.tsv"
OUT  <- "results/vgp500/v1/pgls/pgls_census_core_results.tsv"
tre2 <- read.tree(TREE)
d <- read.delim(DATA, sep="\t", stringsAsFactors=FALSE)
d$sp <- tolower(gsub(" ", "_", sapply(strsplit(d$species, " \\("), `[`, 1)))
d$sp <- sub(" aff\\..*$| cf\\..*$", "", d$sp)
d$tip <- ifelse(d$sp %in% tre2$tip.label, d$sp, NA_character_)
d$lognc <- suppressWarnings(log10(as.numeric(d$nc)))
d$logmass <- suppressWarnings(log10(as.numeric(d$mass_g)))
d$logpi <- suppressWarnings(log10(as.numeric(d$pi_total)))
d <- d[!is.na(d$tip) & !duplicated(d$tip) & as.integer(d$flag) == 0, ]

ic_run <- function(sub, xcol) {
  s <- sub[!is.na(sub[[xcol]]) & is.finite(sub$logpi), ]
  if (nrow(s) < 8) return(c(n=nrow(s), slope=NA, p=NA))
  tr <- drop.tip(tre2, setdiff(tre2$tip.label, s$tip)); o <- match(tr$tip.label, s$tip)
  fit <- lm(pic(s$logpi[o], tr) ~ pic(s[[xcol]][o], tr) + 0)
  c(n=nrow(s), slope=unname(coef(fit)[1]), p=summary(fit)$coefficients[1,4])
}
vertebrates <- d[d$clade %in% c("Fish", "Mammals", "Birds", "Reptiles", "Amphibians"), ]
groups <- list(
  ALL = vertebrates,
  aves = d[d$clade == "Birds", ],
  mammalia = d[d$clade == "Mammals", ],
  `ray-finned` = d[d$clade == "Fish" &
                  !d$clade_raw %in% c("Elasmobranchii", "Petromyzonti",
                                       "Holocephali", "Myxini"), ],
  reptilia = d[d$clade == "Reptiles", ],
  amphibia = d[d$clade == "Amphibians", ]
)
res <- data.frame()
for (g in names(groups)) for (x in c("lognc","logmass")) {
  r <- ic_run(groups[[g]], x)
  res <- rbind(res, data.frame(group=paste0(g,":",x), n=r["n"],
                               slope=signif(r["slope"],4), p=signif(r["p"],3)))
}
print(res, row.names=FALSE)
write.table(res, OUT, sep="\t", row.names=FALSE, quote=FALSE)

# Check influence of the inferred coqui factor and all range-valued records.
# The screened sample is the primary analysis.
ranges <- read.delim("results/vgp500/v1/mass_range_corrections.tsv",quote="",comment.char="")
no_coqui <- subset(vertebrates,species_short!="Eleutherodactylus coqui")
no_ranges <- subset(vertebrates,!species_short %in% ranges$species)
mass_check <- rbind(no_coqui=ic_run(no_coqui,"logmass"),
                    no_ranges=ic_run(no_ranges,"logmass"))
print(mass_check)
stopifnot(all(mass_check[,"n"]==c(328,317)),
          all(round(mass_check[,"slope"],4)==c(-.1374,-.1397)))

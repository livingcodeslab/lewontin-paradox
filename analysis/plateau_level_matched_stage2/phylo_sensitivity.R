#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(ape)})
args <- commandArgs(trailingOnly=TRUE)
d <- read.delim(args[1], sep="\t", stringsAsFactors=FALSE)
tree <- read.tree(args[2])
out <- list()
for (m in unique(d$mask)) {
  dm <- d[d$mask == m, , drop=FALSE]
  dm <- dm[dm$key %in% tree$tip.label, , drop=FALSE]
  dm <- dm[!duplicated(dm$key), , drop=FALSE]
  if (nrow(dm) < 3) next
  htr <- keep.tip(tree, dm$key)
  dm <- dm[match(htr$tip.label, dm$key), , drop=FALSE]
  stopifnot(all(dm$key == htr$tip.label))
  x <- dm$X; names(x) <- dm$key
  y <- dm$Y_adj; names(y) <- dm$key
  px <- pic(x, htr); py <- pic(y, htr)
  fit <- lm(py ~ px - 1); sm <- summary(fit)
  ols <- lm(dm$Y_adj ~ dm$X)
  out[[length(out)+1]] <- data.frame(mask=m, n_high_taxa=nrow(dm), n_contrasts=length(px),
    raw_slope_ols=as.numeric(coef(ols)[2]),
    pic_slope_logNc=as.numeric(coef(fit)[1]),
    pic_slope_se=as.numeric(sm$coefficients[1,"Std. Error"]),
    pic_resid_sd=sd(residuals(fit)),
    pic_r_squared=as.numeric(sm$r.squared),
    high_taxa=paste(dm$key, collapse="|"),
    method="named-tip phylogenetic independent contrasts on minimum subtree",
    note="exploratory phylogenetic sensitivity; high-census n=9; small clade sample; not used for primary compatibility",
    stringsAsFactors=FALSE)
}
res <- do.call(rbind, out)
write.table(res, args[3], sep="\t", row.names=FALSE, quote=FALSE)

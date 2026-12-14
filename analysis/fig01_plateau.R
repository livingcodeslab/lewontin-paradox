#!/usr/bin/env Rscript
# Fig 1 -- Lewontin's Plateau: the observed census/diversity plane and a
# descriptive rising/saturating scale fitted to its upper conditional
# quantile. One full-width panel; the molecular W/S model lives in Fig. 3.
source("analysis/theme_lewontin.R")

d  <- read_fig_data()
dc <- subset(d, has_census & !is.na(pi_total) & pi_total > 0)
MU <- 1e-8

## Keep the total-face tau sweep for supplementary diagnostics, but draw only
## the tau = 0.99 descriptive curve in the main figure.
UD <- 10^seq(-13.5, -3, length.out = 30000)
fit_ceiling <- function(tau) {
  f <- 4 * dc$nc %o% rep(1, length(UD)) * MU /
       (1 + 4 * dc$nc %o% UD)
  y <- dc$pi_total
  w <- log10(dc$nc); w <- w / sum(w)
  res <- y - f
  loss <- colSums(w * pmax(tau * res, (tau - 1) * res))
  ud <- UD[which.min(loss)]
  c(u_delta = ud, A = MU / ud)
}
tau_tab <- data.frame(tau = c(0.5, 0.6, 0.7, 0.8, 0.9, 0.95, 0.99))
tau_tab <- cbind(tau_tab, t(vapply(tau_tab$tau, fit_ceiling,
                                   c(u_delta = 0, A = 0))))
write.table(tau_tab, "results/vgp500/v1/swdef_audit/ceiling_total_quantile_fit.tsv",
            sep = "\t", row.names = FALSE, quote = FALSE)
fit <- fit_ceiling(0.99)
A <- unname(fit["A"])
ud <- unname(fit["u_delta"])
curve <- function(x) 4 * MU * x / (1 + 4 * MU * x / A)
half_x <- A / (4 * MU)
above <- mean(dc$pi_total > curve(dc$nc))
write.table(data.frame(n = nrow(dc), mu = MU, A = A, u_delta = ud,
                       half_height_nc = half_x, fraction_above = above,
                       n_below_1e4 = sum(dc$nc < 1e4),
                       n_below_1e4_above = sum(dc$nc < 1e4 & dc$pi_total > curve(dc$nc)),
                       n_above_1e7 = sum(dc$nc >= 1e7),
                       n_above_1e7_above = sum(dc$nc >= 1e7 & dc$pi_total > curve(dc$nc))),
            "results/vgp500/v1/swdef_audit/fig01_curve.tsv",
            sep = "\t", row.names = FALSE, quote = FALSE)

xl <- 10^seq(log10(min(dc$nc)), log10(max(dc$nc)), length.out = 500)
curve_d <- data.frame(nc = xl, y = curve(xl))
# Direct data anchors avoid shifts from the label repulsion algorithm.
lab <- dc[match(c("Spea bombifrons","Electrona antarctica"), dc$species_short), ]
stopifnot(nrow(dc)==275, all(is.finite(lab$nc)))
lab$tx <- c(4e4, 1.3e12)
lab$ty <- c(.031, .031)
lab$value <- sprintf("%.2f%%", 100*lab$pi_total)
lab$tag <- paste0(lab$species_short,"\n",lab$value, "   ·   ",
                  c("550,000","8.83 × 10¹²"))
p <- ggplot(dc, aes(nc, pi_total)) +
  geom_line(data=curve_d, aes(nc,y), linewidth=.82, colour="grey18") +
  geom_point(aes(colour=clade), size=1.28, alpha=.68, stroke=0) +
  geom_segment(data=lab,aes(x=tx, y=ty/1.32, xend=nc, yend=pi_total),
               linewidth=.27,colour="grey30") +
  geom_point(data=lab,aes(fill=clade), shape=21, size=2.25, stroke=.45,
             colour="grey15",show.legend=FALSE) +
  geom_text(data=lab,aes(tx,ty,label=tag),size=2.7,lineheight=.95) +
  annotate("text", x=3e8, y=.021, label="Fitted upper scale ≈ 1.5%",
           size=2.75, colour="grey15") +
  scale_x_log10(breaks=10^seq(2,14,2), labels=label_log(),
                expand=expansion(mult=c(.025,.065))) +
  scale_y_log10(breaks=c(1e-5,1e-4,1e-3,.005,.01,.02),
                labels=c("0.001%","0.01%","0.1%","0.5%","1%","2%"),
                expand=expansion(mult=c(.04,.055))) +
  clade_scale + clade_fill +
  labs(x=expression(paste("Estimated census size ",italic(N)[c])),
       y="Core heterozygosity (% of aligned columns)") +
  theme_lewontin(9) + theme(legend.position="bottom")

save_fig(p, "results/vgp500/v1/figs/fig01_plateau.pdf",
         width_mm = 180, height_mm = 105)
cat(sprintf("wrote fig01_plateau: A=%.5f, half-height Nc=%.0f, above=%d/%d\n",
            A, half_x, sum(dc$pi_total > curve(dc$nc)), nrow(dc)))

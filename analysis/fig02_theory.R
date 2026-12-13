#!/usr/bin/env Rscript
# Fig 2 -- one noncrossover repair event, its single-site marginalization,
# phase reversal, and a local outcome opposing aggregate GC bias.
source("analysis/theme_lewontin.R")

arrow <- grid::arrow(length = unit(1.25, "mm"), type = "closed")
base_col <- c(A = "grey35", T = "grey35", G = "#3288BD", C = "#3288BD")

theme_schema <- function() {
  theme_void(base_size = 8, base_family = "sans") +
    theme(plot.title = element_text(size = 8.5, hjust = 0,
                                    margin = margin(b = 3)),
          plot.margin = margin(3, 4, 3, 4))
}

## ---- A: noncrossover repair, left to right -------------------------------
# The recipient's flanking sequence is retained; only the synthesized tract
# is copied from the homolog. The repeated-invasion arrow is a possibility,
# not a claim that every event uses it.
recipient <- data.frame(x = c(0.5, 3.9, 5.7, 9.4), y = 4.55)
template <- data.frame(x = c(0.5, 9.4), y = 3.25)
tract <- data.frame(xmin = 5.0, xmax = 7.1, ymin = 4.43, ymax = 4.67)
dloop <- data.frame(
  x = 5.75 + 1.15 * cos(seq(0, 2 * pi, length.out = 100)),
  y = 3.20 + 0.38 * sin(seq(0, 2 * pi, length.out = 100))
)
flanks <- data.frame(xmin = c(0.5, 7.1), xmax = c(5.0, 9.4),
                     ymin = 1.55, ymax = 1.79)
pA <- ggplot() +
  annotate("segment", x = 0.5, xend = 3.9, y = 4.55, yend = 4.55,
           linewidth = 2.1, colour = "grey65", lineend = "round") +
  annotate("segment", x = 5.7, xend = 9.4, y = 4.55, yend = 4.55,
           linewidth = 2.1, colour = "grey65", lineend = "round") +
  annotate("segment", x = 0.5, xend = 9.4, y = 3.25, yend = 3.25,
           linewidth = 2.1, colour = "#3288BD", lineend = "round") +
  annotate("text", x = 4.8, y = 4.95, label = "double-strand break", size = 2.2) +
  geom_segment(aes(x = 4.68, xend = 4.68, y = 4.75, yend = 4.47),
               arrow = arrow, linewidth = 0.35) +
  geom_curve(aes(x = 4.05, y = 4.43, xend = 5.12, yend = 3.44),
             curvature = 0.28, arrow = arrow, linewidth = 0.45,
             colour = "grey30") +
  annotate("text", x = 3.65, y = 3.95, label = "strand invasion", size = 2.2,
           hjust = 1) +
  geom_path(data = dloop, aes(x, y), linewidth = 0.4, colour = "grey30") +
  annotate("text", x = 6.95, y = 3.55, label = "D-loop / heteroduplex",
           size = 2.2, hjust = 0) +
  geom_segment(aes(x = 5.2, xend = 6.9, y = 3.02, yend = 3.02),
               arrow = arrow, linewidth = 0.5, colour = "#D53E4F") +
  annotate("text", x = 6.05, y = 2.72, label = "DNA synthesis", size = 2.2,
           colour = "#D53E4F") +
  geom_curve(aes(x = 6.9, y = 3.45, xend = 6.9, yend = 4.40),
             curvature = -0.25, arrow = arrow, linewidth = 0.45,
             colour = "grey30") +
  annotate("text", x = 7.15, y = 3.95, label = "annealing", size = 2.2,
           hjust = 0) +
  geom_curve(aes(x = 5.45, y = 5.15, xend = 6.55, yend = 5.15),
             curvature = -0.5, arrow = arrow, linewidth = 0.3,
             colour = "grey45") +
  annotate("text", x = 6.0, y = 5.43, label = "possible repeated invasion",
           size = 2.05, colour = "grey35") +
  annotate("text", x = 0.45, y = 4.95, label = "broken recipient",
           size = 2.2, hjust = 0) +
  annotate("text", x = 0.45, y = 2.85, label = "homologous template",
           size = 2.2, hjust = 0, colour = "#3288BD") +
  geom_rect(data = flanks, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            fill = "grey65") +
  geom_rect(data = tract, aes(xmin = xmin, xmax = xmax, ymin = 1.55, ymax = 1.79),
            fill = "#3288BD") +
  annotate("text", x = 0.45, y = 2.05, label = "repaired chromosome; original flanks retained",
           size = 2.2, hjust = 0) +
  annotate("text", x = 6.05, y = 1.20, label = "transmitted tract",
           size = 2.2, colour = "#3288BD") +
  coord_cartesian(xlim = c(0.2, 9.7), ylim = c(0.95, 5.58)) +
  labs(title = "A  Noncrossover repair") + theme_schema()

## ---- B: phase reversal at a GC-conserving passenger ----------------------
# Top row: the A/G mismatch is fixed; the C/G passenger is in opposite phase.
# Bottom row: the two possible products when the G-bearing tract is copied.
phase <- data.frame(
  cx = c(1.75, 4.55),
  donor = c("G C", "G G"),
  recipient = c("A G", "A C"),
  product = c("G C", "G G"),
  passenger = c("C rides", "G rides")
)
seq_tokens <- function(cx, txt, y, row) {
  z <- strsplit(txt, " ")[[1]]
  data.frame(x = cx + c(-0.35, 0.35), y = y, base = z,
             strong = z %in% c("G", "C"), row = row)
}
parents <- do.call(rbind, lapply(seq_len(nrow(phase)), function(i) {
  rbind(seq_tokens(phase$cx[i], phase$recipient[i], 3.15, "recipient"),
        seq_tokens(phase$cx[i], phase$donor[i], 2.45, "donor"))
}))
products <- do.call(rbind, lapply(seq_len(nrow(phase)), function(i)
  seq_tokens(phase$cx[i], phase$product[i], 1.10, "product")))
seqs <- rbind(parents, products)
pB <- ggplot() +
  geom_rect(data = phase, aes(xmin = cx - 0.78, xmax = cx + 0.78,
                              ymin = 2.14, ymax = 2.75),
            fill = "#3288BD", alpha = 0.10, colour = "#3288BD",
            linetype = "22", linewidth = 0.35) +
  geom_text(data = seqs, aes(x, y, label = base, colour = strong),
            size = 3.5, fontface = "bold") +
  geom_segment(data = phase,
               aes(x = cx, xend = cx, y = 2.06, yend = 1.47),
               arrow = arrow, linewidth = 0.45, colour = "grey30") +
  annotate("text", x = 0.42, y = 3.15, label = "recipient", size = 2.2,
           hjust = 0) +
  annotate("text", x = 0.42, y = 2.45, label = "G-bearing\ndonor", size = 2.2,
           hjust = 0, colour = "#3288BD") +
  annotate("text", x = 0.42, y = 1.10, label = "product", size = 2.2,
           hjust = 0) +
  annotate("text", x = phase$cx, y = 0.67, label = phase$passenger,
           size = 2.35, fontface = "bold") +
  annotate("text", x = phase$cx, y = 3.62, label = c("phase 1", "phase 2"),
           size = 2.2) +
  annotate("text", x = c(1.40, 2.10, 4.20, 4.90), y = 1.85,
           label = c("1", "2", "1", "2"), size = 1.9, colour = "grey35") +
  scale_colour_manual(values = c(`TRUE` = "#3288BD", `FALSE` = "grey35"),
                      guide = "none") +
  coord_cartesian(xlim = c(0.20, 5.60), ylim = c(0.42, 3.82)) +
  labs(title = "B  Phase reversal") + theme_schema()

## ---- C: a local outcome opposing aggregate GC bias -----------------------
# Donor GCT has two GC alleles, recipient ATG one. Complete copying of the
# donor is favored under this particular net-GC model, yet site 3 transmits
# T in place of G. This is a prediction, not an established biochemical sign.
three <- data.frame(
  x = rep(c(2.0, 3.0, 4.0), 2),
  y = rep(c(2.75, 1.95), each = 3),
  base = c(strsplit("GCT", "")[[1]], strsplit("ATG", "")[[1]])
)
three$strong <- three$base %in% c("G", "C")
product3 <- data.frame(x = c(2, 3, 4), y = 0.85,
                       base = strsplit("GCT", "")[[1]])
product3$strong <- product3$base %in% c("G", "C")
pC <- ggplot() +
  geom_rect(aes(xmin = 1.55, xmax = 4.45, ymin = 2.43, ymax = 3.06),
            fill = "#3288BD", alpha = 0.10, colour = "#3288BD",
            linetype = "22", linewidth = 0.35) +
  geom_text(data = three, aes(x, y, label = base, colour = strong),
            size = 3.7, fontface = "bold") +
  geom_text(data = product3, aes(x, y, label = base, colour = strong),
            size = 3.7, fontface = "bold") +
  geom_segment(aes(x = 3.0, xend = 3.0, y = 1.69, yend = 1.15),
               arrow = arrow, linewidth = 0.45, colour = "grey30") +
  annotate("text", x = 1.45, y = 2.75, label = "favored donor", size = 2.2,
           hjust = 1, colour = "#3288BD") +
  annotate("text", x = 1.45, y = 1.95, label = "recipient", size = 2.2,
           hjust = 1) +
  annotate("text", x = 1.45, y = 0.85, label = "complete-copy product", size = 2.2,
           hjust = 1) +
  annotate("text", x = c(2, 3, 4), y = 3.32, label = c("1", "2", "3"),
           size = 2.0, colour = "grey35") +
  annotate("text", x = 4.0, y = 0.40,
           label = "site 3: T replaces G—local outcome opposes GC bias",
           size = 2.15, hjust = 0.5) +
  scale_colour_manual(values = c(`TRUE` = "#3288BD", `FALSE` = "grey35"),
                      guide = "none") +
  coord_cartesian(xlim = c(0.15, 5.65), ylim = c(0.18, 3.50)) +
  labs(title = "C  Opposing signals") + theme_schema()

fig <- pA / (pB | pC) + plot_layout(heights = c(1.12, 1))
save_fig(fig, "results/vgp500/v1/figs/fig02_theory.pdf",
         width_mm = 180, height_mm = 170)
cat("wrote fig02_theory: noncrossover, phase reversal, opposing signals\n")

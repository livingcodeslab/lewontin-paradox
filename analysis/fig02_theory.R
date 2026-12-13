#!/usr/bin/env Rscript
# Fig 2 -- strand-resolved noncrossover repair, the conditional-persistence
# hypothesis for an extending D-loop, and its linked-allele predictions.
#
# The editable source is the supplied, fully vector SVG draft.  It is
# exported, never rasterized, through the shared theme's SVG helper so the
# normal figure workflow cannot fall back to the obsolete R schematic.
source("analysis/theme_lewontin.R")

svg <- "docs/figure2-draft/Figure-2.svg"
panels <- file.path("docs/figure2-draft",
                    c("A-Repeated-strand-invasion.svg",
                      "B-Donor-GC-and-D-loop-stability.svg",
                      "C-Linked-alleles.svg"))
stopifnot(all(file.exists(panels)))
save_svg_fig(svg, "results/vgp500/v1/figs/fig02_theory.pdf",
             width_mm = 180, dpi = 600)
cat("wrote fig02_theory from editable vector source\n")

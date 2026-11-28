#!/usr/bin/env Rscript
#
# Visualize orthogonal guide homology check results.
#
# Shows that all HIGH-impact variants outside on-target loci have
# >= 8 mismatches to any guide sequence, far beyond Cas9 editing range.
#
# Usage:
#   Rscript scripts/plot_guide_homology.R \
#     --homology analysis/sensitivity/guide_homology_check.tsv \
#     --outdir analysis/figures/

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(ggrepel)
  library(egg)
  library(grid)
})

# ── Custom theme (consistent with plot_manuscript_panels.R) ──────────────────
theme_manuscript <- function(base_size = 9) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      strip.background = element_rect(fill = "grey95", colour = "grey80"),
      plot.title = element_text(face = "bold", size = base_size + 2),
      plot.subtitle = element_text(size = base_size, colour = "grey40"),
      legend.background = element_rect(fill = "transparent"),
      axis.title = element_text(size = base_size),
      axis.text = element_text(size = base_size - 1)
    )
}

# ── Parse arguments ──────────────────────────────────────────────────────────
args <- commandArgs(trailingOnly = TRUE)
parse_arg <- function(flag) {
  idx <- which(args == flag)
  if (length(idx) == 0) stop(paste("Missing required argument:", flag))
  args[idx + 1]
}

homology_path <- parse_arg("--homology")
outdir        <- parse_arg("--outdir")

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# ── Load data ────────────────────────────────────────────────────────────────
cat("Loading guide homology data...\n")
hom <- read.delim(homology_path, stringsAsFactors = FALSE)

# Normalize clone names (strip _vs_wt suffix)
hom$clone <- sub("_vs_wt$", "", hom$clone)

# Flag on-target variants (0 mismatches)
hom$on_target <- hom$min_mismatches == 0

cat(sprintf("  Total HIGH-impact variants: %d\n", nrow(hom)))
cat(sprintf("  On-target (0MM): %d\n", sum(hom$on_target)))
cat(sprintf("  Off-target minimum mismatches: %d\n",
            min(hom$min_mismatches[!hom$on_target])))

# ── Plot ─────────────────────────────────────────────────────────────────────
cat("\n-- Generating guide homology dot plot --\n")

set.seed(42)

p <- ggplot(hom, aes(x = min_mismatches, y = 0, color = clone)) +
  # Shaded region: Cas9 editing range (0-5 MM)
  # Rationale: SpCas9 tolerates up to ~5 mismatches for detectable cleavage

  # (Hsu et al., 2013, Nat Biotechnol; Tsai et al., 2015, Nat Biotechnol;
  #  Kim et al., 2015, Nat Methods). Beyond 5 MM, cleavage is negligible.
  annotate("rect", xmin = -0.5, xmax = 5.5, ymin = -Inf, ymax = Inf,
           fill = "#fee0d2", alpha = 0.4) +
  # Threshold lines
  geom_vline(xintercept = 3.5, linetype = "dashed", color = "grey40", linewidth = 0.4) +
  # Points
  geom_jitter(aes(shape = on_target), size = 2, alpha = 0.8,
              width = 0.2, height = 0.3) +
  # Label on-target variants
  geom_text_repel(
    data = hom %>% filter(on_target),
    aes(label = gene),
    size = 7 / .pt, fontface = "bold",
    box.padding = 0.4, point.padding = 0.2,
    segment.color = "grey50", max.overlaps = 20,
    nudge_y = 0.5
  ) +
  # Scales
  scale_color_manual(
    values = c("O2-sKO_1" = "#D1D3D4", "O2T2-dKO" = "#59595C"),
    name = "Clone"
  ) +
  scale_shape_manual(
    values = c("TRUE" = 17, "FALSE" = 16),
    labels = c("TRUE" = "On-target", "FALSE" = "Off-target"),
    name = NULL
  ) +
  scale_x_continuous(breaks = 0:12) +
  # Annotations
  annotate("text", x = 1.5, y = -0.7, label = "Cas9 editing\nrange (\u22645 MM)",
           size = 7 / .pt, color = "#cb181d", fontface = "italic") +
  annotate("text", x = 3.5, y = 0.85, label = "Cas-OFFinder\nthreshold (\u22643 MM)",
           size = 7 / .pt, color = "grey40", fontface = "italic", hjust = 0.5) +
  annotate("text", x = 10, y = -0.7,
           label = "All off-target HIGH-impact\nvariants: \u22658 mismatches",
           size = 7 / .pt, color = "grey30", fontface = "bold") +
  # Labels
  labs(
    x = "Minimum mismatches to nearest guide sequence",
    y = NULL,
    title = "Orthogonal Guide Homology Check",
    subtitle = "HIGH-impact somatic variants tested for guide sequence similarity"
  ) +
  coord_cartesian(xlim = c(-0.5, 12.5), ylim = c(-1, 1)) +
  theme_manuscript(base_size = 7) +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    panel.grid.major.y = element_blank(),
    axis.title = element_text(size = 9),
    plot.title = element_text(size = 9, face = "bold"),
    plot.subtitle = element_text(size = 7, colour = "grey40"),
    legend.text = element_text(size = 7)
  )

# Save — 120mm × 40mm
hom_w <- 120 / 25.4
hom_h <- 40 / 25.4

out_pdf <- file.path(outdir, "guide_homology_dotplot.pdf")
ggsave(out_pdf, p, width = hom_w, height = hom_h, dpi = 300)
cat(sprintf("  Saved: %s\n", out_pdf))

out_png <- file.path(outdir, "guide_homology_dotplot.png")
ggsave(out_png, p, width = hom_w, height = hom_h, dpi = 300)
cat(sprintf("  Saved: %s\n", out_png))

cat("\n=== Guide homology plot complete ===\n")

#!/usr/bin/env Rscript
#
# Generate mutation spectrum and trinucleotide context plots in R/ggplot2.
# Replaces the Python version for consistency with other manuscript panels.
#
# Outputs:
#   1. Panel A: 6-class mutation spectrum (C>A, C>G, C>T, T>A, T>C, T>G)
#   2. Panel B: 16-bin trinucleotide context (NCC motifs)
#   3. Combined figure for manuscript
#
# Usage:
#   Rscript scripts/plot_mutation_spectrum.R \
#     --classified analysis/circos/O2-ko_vs_wt.classified_variants.tsv \
#                  analysis/circos/O2T2-dko_vs_wt.classified_variants.tsv \
#     --trinuc-summary analysis/tables/O2-ko_vs_wt.trinuc_context_summary.tsv \
#                      analysis/tables/O2T2-dko_vs_wt.trinuc_context_summary.tsv \
#     --labels "O2-ko" "O2T2-dko" \
#     --outdir analysis/figures/

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
})

# ── Custom theme ─────────────────────────────────────────────────────────────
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

# Multi-value argument parser
parse_multi_arg <- function(flag) {
  idx <- which(args == flag)
  if (length(idx) == 0) stop(paste("Missing required argument:", flag))
  vals <- c()
  for (i in seq(idx + 1, length(args))) {
    if (startsWith(args[i], "--")) break
    vals <- c(vals, args[i])
  }
  vals
}

classified_paths <- parse_multi_arg("--classified")
trinuc_paths     <- parse_multi_arg("--trinuc-summary")
labels           <- parse_multi_arg("--labels")
outdir           <- parse_multi_arg("--outdir")

stopifnot(length(classified_paths) == length(labels))
stopifnot(length(trinuc_paths) == length(labels))

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# ── Constants ────────────────────────────────────────────────────────────────
SUB_TYPES <- c("C>A", "C>G", "C>T", "T>A", "T>C", "T>G")

# COSMIC SBS-style colors for substitution type annotations
SUB_COLORS <- c(
  "C>A" = "#1EBFF0", "C>G" = "#050708", "C>T" = "#E62725",
  "T>A" = "#CBCACB", "T>C" = "#A1CF64", "T>G" = "#EDC8C5"
)

# Clone colors
CLONE_COLORS <- c("#2c7bb6", "#d7191c", "#fdae61", "#abd9e9")

# Complement map
COMP <- c("A" = "T", "T" = "A", "C" = "G", "G" = "C")

normalize_sub <- function(ref, alt) {
  ifelse(ref %in% c("C", "T"),
         paste0(ref, ">", alt),
         paste0(COMP[ref], ">", COMP[alt]))
}

# ── Load and process data ────────────────────────────────────────────────────
cat("Loading classified variants and trinucleotide summaries...\n")

all_spectrum <- data.frame()
all_trinuc <- data.frame()

for (i in seq_along(labels)) {
  # Load classified variants for spectrum
  d <- read.delim(classified_paths[i], stringsAsFactors = FALSE)
  snvs <- d %>% filter(nchar(ref) == 1, nchar(alt) == 1, ref != alt)
  snvs$sub <- normalize_sub(snvs$ref, snvs$alt)

  total <- nrow(snvs)
  spec <- snvs %>%
    count(sub) %>%
    mutate(fraction = n / total * 100, clone = labels[i])

  # Ensure all 6 types present
  missing <- setdiff(SUB_TYPES, spec$sub)
  if (length(missing) > 0) {
    spec <- bind_rows(spec, data.frame(sub = missing, n = 0, fraction = 0, clone = labels[i]))
  }
  all_spectrum <- bind_rows(all_spectrum, spec)

  # Load trinuc summary
  trinuc <- read.delim(trinuc_paths[i], stringsAsFactors = FALSE)
  trinuc$clone <- labels[i]
  all_trinuc <- bind_rows(all_trinuc, trinuc)

  cat(sprintf("  %s: %d SNVs, C>T = %.1f%%\n",
              labels[i], total,
              spec$fraction[spec$sub == "C>T"]))
}

# ── AC context frequency for main text ───────────────────────────────────────
cat("\n  AC context (5'-AC) frequency of C>T edits:\n")
for (lbl in labels) {
  ac_trinucs <- all_trinuc %>%
    filter(clone == lbl, trinuc_ref %in% c("ACA", "ACC", "ACG", "ACT"))
  ac_total <- sum(ac_trinucs$fraction) * 100
  cat(sprintf("    %s: %.1f%%\n", lbl, ac_total))
}

# ── Panel A: 6-class mutation spectrum ───────────────────────────────────────
cat("\n-- Generating mutation spectrum --\n")

all_spectrum$sub <- factor(all_spectrum$sub, levels = SUB_TYPES)
all_spectrum$clone <- factor(all_spectrum$clone, levels = labels)

clone_cols <- setNames(CLONE_COLORS[seq_along(labels)], labels)

p_spectrum <- ggplot(all_spectrum, aes(x = sub, y = fraction, fill = clone)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6,
           color = "white", linewidth = 0.3) +
  scale_fill_manual(values = clone_cols, name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05)),
                     limits = c(0, NA)) +
  labs(
    x = NULL,
    y = "Fraction of SNVs (%)",
    title = "A. Mutation Spectrum (6-class)"
  ) +
  theme_manuscript() +
  theme(
    legend.position.inside = c(0.85, 0.85),
    legend.text = element_text(size = 8),
    axis.text.x = element_text(size = 10, face = "bold")
  )

# ── Panel B: Trinucleotide context (16 NCC motifs) ───────────────────────────
cat("-- Generating trinucleotide context --\n")

bases <- c("A", "C", "G", "T")
all_trinucs <- sort(paste0(rep(bases, each = 4), "C", rep(bases, 4)))

# Format labels as N[C>T]N
trinuc_labels_fmt <- paste0(
  substr(all_trinucs, 1, 1),
  "[C>T]",
  substr(all_trinucs, 3, 3)
)

all_trinuc$trinuc_ref <- factor(all_trinuc$trinuc_ref, levels = all_trinucs)
all_trinuc$clone <- factor(all_trinuc$clone, levels = labels)
all_trinuc$fraction_pct <- all_trinuc$fraction * 100

# 5' base group for shading
all_trinuc$base5 <- substr(as.character(all_trinuc$trinuc_ref), 1, 1)

# Create shading rectangles for alternating 5' base groups
shade_df <- data.frame(
  xmin = c(0.5, 4.5, 8.5, 12.5),
  xmax = c(4.5, 8.5, 12.5, 16.5),
  base5 = bases,
  shade = c(TRUE, FALSE, TRUE, FALSE)
)

# Group labels
group_labels <- data.frame(
  x = c(2.5, 6.5, 10.5, 14.5),
  label = paste0("5'-", bases, "C")
)

p_trinuc <- ggplot(all_trinuc, aes(x = trinuc_ref, y = fraction_pct, fill = clone)) +
  # Alternating background shading
  geom_rect(data = shade_df %>% filter(shade),
            aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
            fill = "grey92", inherit.aes = FALSE) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6,
           color = "white", linewidth = 0.3) +
  # 5' base group labels at top
  geom_text(data = group_labels,
            aes(x = x, y = Inf, label = label),
            vjust = 1.5, size = 3, fontface = "bold", color = "dimgray",
            inherit.aes = FALSE) +
  scale_fill_manual(values = clone_cols, name = NULL) +
  scale_x_discrete(labels = trinuc_labels_fmt) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(
    x = NULL,
    y = "Fraction of C>T SNVs (%)",
    title = "B. Trinucleotide Context (5'-N[C>T]N-3')"
  ) +
  theme_manuscript() +
  theme(
    legend.position = "none",
    axis.text.x = element_text(size = 7, angle = 45, hjust = 1)
  )

# ── Combine panels ───────────────────────────────────────────────────────────
p_combined <- p_spectrum / p_trinuc +
  plot_layout(heights = c(1, 1.2))

out_pdf <- file.path(outdir, "mutation_spectrum.pdf")
ggsave(out_pdf, p_combined, width = 10, height = 8, dpi = 300)
cat(sprintf("  Saved: %s\n", out_pdf))

out_png <- file.path(outdir, "mutation_spectrum.png")
ggsave(out_png, p_combined, width = 10, height = 8, dpi = 300)
cat(sprintf("  Saved: %s\n", out_png))

# ── Trinucleotide-only panel (compressed height for supplementary) ──────────
trinuc_pdf <- file.path(outdir, "trinuc_context.pdf")
ggsave(trinuc_pdf, p_trinuc, width = 10, height = 3.5, dpi = 300)
cat(sprintf("  Saved: %s\n", trinuc_pdf))

trinuc_png <- file.path(outdir, "trinuc_context.png")
ggsave(trinuc_png, p_trinuc, width = 10, height = 3.5, dpi = 300)
cat(sprintf("  Saved: %s\n", trinuc_png))

cat("\n=== Mutation spectrum plots complete ===\n")

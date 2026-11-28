#!/usr/bin/env Rscript
#
# Mutation spectrum (6-class) and trinucleotide context panels.
#
# Outputs (manuscript-ready, Helvetica, greyscale palette):
#   mutation_spectrum.{pdf,png}  -- 6-class spectrum  (Main Fig A, 160 x 34 mm)
#   trinuc_context.{pdf,png}     -- 16-bin trinuc     (Supp Fig 1C, 160 x 57 mm)
#
# Colours are keyed by display label; pass labels exactly as below.
#
# Usage:
#   Rscript scripts/plot_mutation_spectrum.R \
#     --classified <f1> <f2> ... --trinuc-summary <t1> <t2> ... \
#     --labels "DeamCtrl" "O2-sKO 1" "O2T2-dKO" "O2T1T2-tKO" \
#     --outdir analysis/figures

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(patchwork)
})

# ── Greyscale palette (keyed by display label) ───────────────────────────────
CLONE_COLORS <- c(
  "DeamCtrl"   = "#F1F2F2",
  "O2-sKO 1"   = "#D1D3D4",
  "O2-sKO 2"   = "#A7A9AC",
  "O2T2-dKO"   = "#59595C",
  "O2T1T2-tKO" = "#221F1F"
)
BASE_FAMILY <- "Helvetica"

theme_ms <- function() {
  theme_bw(base_size = 7, base_family = BASE_FAMILY) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      axis.title = element_text(size = 9, face = "bold"),
      axis.text = element_text(size = 7),
      legend.text = element_text(size = 7),
      legend.title = element_blank(),
      legend.key.size = unit(3, "mm"),
      plot.title = element_blank(),
      plot.subtitle = element_blank()
    )
}

mm <- function(x) x / 25.4   # mm -> inches for ggsave

# ── Parse arguments ──────────────────────────────────────────────────────────
args <- commandArgs(trailingOnly = TRUE)
parse_multi <- function(flag) {
  i <- which(args == flag); if (!length(i)) stop(paste("Missing", flag))
  v <- c(); for (j in seq(i + 1, length(args))) { if (startsWith(args[j], "--")) break; v <- c(v, args[j]) }; v
}
classified_paths <- parse_multi("--classified")
trinuc_paths     <- parse_multi("--trinuc-summary")
labels           <- parse_multi("--labels")
outdir           <- parse_multi("--outdir")[1]
stopifnot(length(classified_paths) == length(labels), length(trinuc_paths) == length(labels))
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

clone_cols <- CLONE_COLORS[labels]
if (any(is.na(clone_cols))) stop("No colour for: ", paste(labels[is.na(clone_cols)], collapse = ", "))

SUB_TYPES <- c("C>A", "C>G", "C>T", "T>A", "T>C", "T>G")
COMP <- c("A" = "T", "T" = "A", "C" = "G", "G" = "C")
normalize_sub <- function(ref, alt)
  ifelse(ref %in% c("C", "T"), paste0(ref, ">", alt), paste0(COMP[ref], ">", COMP[alt]))

# ── Load ─────────────────────────────────────────────────────────────────────
all_spectrum <- data.frame(); all_trinuc <- data.frame()
for (i in seq_along(labels)) {
  d <- read.delim(classified_paths[i], stringsAsFactors = FALSE)
  snvs <- d %>% filter(nchar(ref) == 1, nchar(alt) == 1, ref != alt)
  snvs$sub <- normalize_sub(snvs$ref, snvs$alt)
  total <- nrow(snvs)
  spec <- snvs %>% count(sub) %>% mutate(fraction = n / total * 100, clone = labels[i])
  miss <- setdiff(SUB_TYPES, spec$sub)
  if (length(miss)) spec <- bind_rows(spec, data.frame(sub = miss, n = 0, fraction = 0, clone = labels[i]))
  all_spectrum <- bind_rows(all_spectrum, spec)
  tr <- read.delim(trinuc_paths[i], stringsAsFactors = FALSE); tr$clone <- labels[i]
  all_trinuc <- bind_rows(all_trinuc, tr)
  cat(sprintf("  %s: %d SNVs, C>T = %.1f%%\n", labels[i], total, spec$fraction[spec$sub == "C>T"]))
}
all_spectrum$sub <- factor(all_spectrum$sub, levels = SUB_TYPES)
all_spectrum$clone <- factor(all_spectrum$clone, levels = labels)

# ── Panel A: 6-class spectrum (160 x 34 mm) ──────────────────────────────────
p_spectrum <- ggplot(all_spectrum, aes(sub, fraction, fill = clone)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75,
           colour = "grey35", linewidth = 0.2) +
  scale_fill_manual(values = clone_cols) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05)), limits = c(0, NA)) +
  labs(x = NULL, y = "Fraction of SNVs (%)") +
  theme_ms() +
  theme(axis.text.x = element_text(size = 7, face = "bold"),
        legend.position = "right")
ggsave(file.path(outdir, "mutation_spectrum.pdf"), p_spectrum, width = mm(160), height = mm(34))
ggsave(file.path(outdir, "mutation_spectrum.png"), p_spectrum, width = mm(160), height = mm(34), dpi = 600)
cat("  Saved mutation_spectrum (160x34mm)\n")

# ── Supp 1C: trinucleotide context (160 x 57 mm) ─────────────────────────────
bases <- c("A", "C", "G", "T")
all_tn <- sort(paste0(rep(bases, each = 4), "C", rep(bases, 4)))
tn_lab <- paste0(substr(all_tn, 1, 1), "[C>T]", substr(all_tn, 3, 3))
all_trinuc$trinuc_ref <- factor(all_trinuc$trinuc_ref, levels = all_tn)
all_trinuc$clone <- factor(all_trinuc$clone, levels = labels)
all_trinuc$fraction_pct <- all_trinuc$fraction * 100
shade_df <- data.frame(xmin = c(0.5, 4.5, 8.5, 12.5), xmax = c(4.5, 8.5, 12.5, 16.5), shade = c(TRUE, FALSE, TRUE, FALSE))
group_labels <- data.frame(x = c(2.5, 6.5, 10.5, 14.5), label = paste0("5'-", bases, "C"))

p_trinuc <- ggplot(all_trinuc, aes(trinuc_ref, fraction_pct, fill = clone)) +
  geom_rect(data = shade_df %>% filter(shade),
            aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
            fill = "grey92", inherit.aes = FALSE) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75, colour = "grey35", linewidth = 0.2) +
  geom_text(data = group_labels, aes(x = x, y = Inf, label = label),
            vjust = 1.4, size = 7 / .pt, fontface = "bold", colour = "grey30",
            family = BASE_FAMILY, inherit.aes = FALSE) +
  scale_fill_manual(values = clone_cols) +
  scale_x_discrete(labels = tn_lab) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = NULL, y = "Fraction of C>T SNVs (%)") +
  theme_ms() +
  theme(axis.text.x = element_text(size = 7, angle = 45, hjust = 1), legend.position = "right")
ggsave(file.path(outdir, "trinuc_context.pdf"), p_trinuc, width = mm(160), height = mm(57))
ggsave(file.path(outdir, "trinuc_context.png"), p_trinuc, width = mm(160), height = mm(57), dpi = 600)
cat("  Saved trinuc_context (160x57mm)\n")

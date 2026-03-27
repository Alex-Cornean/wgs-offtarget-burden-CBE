#!/usr/bin/env Rscript
#
# Generate manuscript figure panels using ggplot2
#
# Outputs:
#   1. Venn/Euler diagram of variant overlap between clones (Supp Fig S1C)
#   2. C>T odds ratio bar chart (Supp Fig S2A)
#   3. Read depth distribution: Tier 1+2 vs background (Supp Fig S2B)
#   4. Filtering funnel TSV for Illustrator styling
#
# Usage:
#   Rscript scripts/plot_manuscript_panels.R \
#     --depth-o2 analysis/tables/O2-ko_vs_wt.classified_with_depth.tsv \
#     --depth-o2t2 analysis/tables/O2T2-dko_vs_wt.classified_with_depth.tsv \
#     --odds-ratio analysis/tables/odds_ratio_summary.tsv \
#     --outdir analysis/figures/

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(scales)
  library(patchwork)
  library(eulerr)
  library(grid)
})

# ── Parse arguments ──────────────────────────────────────────────────────────
args <- commandArgs(trailingOnly = TRUE)
parse_arg <- function(flag) {
  idx <- which(args == flag)
  if (length(idx) == 0) stop(paste("Missing required argument:", flag))
  args[idx + 1]
}

depth_o2_path   <- parse_arg("--depth-o2")
depth_o2t2_path <- parse_arg("--depth-o2t2")
odds_path       <- parse_arg("--odds-ratio")
outdir          <- parse_arg("--outdir")

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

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

# ── Load data ────────────────────────────────────────────────────────────────
cat("Loading data...\n")

d_o2 <- read.delim(depth_o2_path, stringsAsFactors = FALSE)
d_o2$clone <- "O2-ko"
d_o2t2 <- read.delim(depth_o2t2_path, stringsAsFactors = FALSE)
d_o2t2$clone <- "O2T2-dko"

# Combine
dall <- bind_rows(d_o2, d_o2t2)

odds <- read.delim(odds_path, stringsAsFactors = FALSE)

cat(sprintf("  O2-ko variants: %d\n", nrow(d_o2)))
cat(sprintf("  O2T2-dko variants: %d\n", nrow(d_o2t2)))

# ══════════════════════════════════════════════════════════════════════════════
# Panel 1: Venn / Euler diagram
# ══════════════════════════════════════════════════════════════════════════════
cat("\n── Generating Venn diagram ──\n")

keys_o2 <- d_o2$variant_key
keys_o2t2 <- d_o2t2$variant_key
shared <- intersect(keys_o2, keys_o2t2)

n_o2_only   <- length(setdiff(keys_o2, keys_o2t2))
n_o2t2_only <- length(setdiff(keys_o2t2, keys_o2))
n_shared    <- length(shared)

cat(sprintf("  O2-ko only: %d\n", n_o2_only))
cat(sprintf("  O2T2-dko only: %d\n", n_o2t2_only))
cat(sprintf("  Shared: %d (%.1f%%)\n", n_shared,
            100 * n_shared / length(union(keys_o2, keys_o2t2))))

# Euler diagram (proportional areas)
fit <- euler(c(
  "O2-ko" = n_o2_only,
  "O2T2-dko" = n_o2t2_only,
  "O2-ko&O2T2-dko" = n_shared
))

venn_out <- file.path(outdir, "venn_overlap.pdf")
pdf(venn_out, width = 5, height = 4)

plot(fit,
     fills = list(fill = c("#2c7bb6", "#d7191c"), alpha = 0.5),
     labels = list(fontsize = 11, font = 2),
     quantities = list(fontsize = 10, type = "counts"),
     main = NULL)

# Add annotation text
grid.text(
  sprintf("Shared: %d variants (%.1f%%)\nOnly 1 at predicted OT site\n(on-target OCaR2)",
          n_shared, 100 * n_shared / length(union(keys_o2, keys_o2t2))),
  x = 0.5, y = 0.08,
  gp = gpar(fontsize = 8, col = "grey30")
)

dev.off()
cat(sprintf("  Saved: %s\n", venn_out))

# Also PNG
venn_png <- file.path(outdir, "venn_overlap.png")
png(venn_png, width = 5, height = 4, units = "in", res = 300)
plot(fit,
     fills = list(fill = c("#2c7bb6", "#d7191c"), alpha = 0.5),
     labels = list(fontsize = 11, font = 2),
     quantities = list(fontsize = 10, type = "counts"),
     main = NULL)
grid.text(
  sprintf("Shared: %d variants (%.1f%%)\nOnly 1 at predicted OT site\n(on-target OCaR2)",
          n_shared, 100 * n_shared / length(union(keys_o2, keys_o2t2))),
  x = 0.5, y = 0.08,
  gp = gpar(fontsize = 8, col = "grey30")
)
dev.off()
cat(sprintf("  Saved: %s\n", venn_png))


# ══════════════════════════════════════════════════════════════════════════════
# Panel 2: C>T Odds Ratio bar chart
# ══════════════════════════════════════════════════════════════════════════════
cat("\n── Generating C>T odds ratio plot ──\n")

odds_df <- data.frame(
  clone = odds$label,
  odds_ratio = as.numeric(odds$odds_ratio),
  ci_lower = as.numeric(odds$ci_lower),
  ci_upper = as.numeric(odds$ci_upper),
  fold = as.numeric(odds$fold_enrichment),
  ct_frac = as.numeric(odds$ct_fraction)
)
odds_df$clone <- factor(odds_df$clone, levels = c("O2-ko", "O2T2-dko"))

p_odds <- ggplot(odds_df, aes(x = clone, y = odds_ratio, fill = clone)) +
  geom_col(width = 0.6, show.legend = FALSE) +
  geom_errorbar(aes(ymin = ci_lower, ymax = ci_upper), width = 0.15, linewidth = 0.5) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.1fx", odds_ratio)), vjust = -0.8, size = 3.5, fontface = "bold") +
  scale_fill_manual(values = c("O2-ko" = "#2c7bb6", "O2T2-dko" = "#d7191c")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(
    x = NULL,
    y = "C>T Odds Ratio\n(vs. null 1/6 model)",
    title = "C>T Mutation Enrichment",
    subtitle = "Relative to equal-probability null model"
  ) +
  annotate("text", x = 1.5, y = 5, label = "Null expectation (OR = 1)",
           size = 2.5, colour = "grey50", fontface = "italic") +
  theme_manuscript() +
  theme(panel.grid.major.x = element_blank())

or_out <- file.path(outdir, "odds_ratio_barplot.pdf")
ggsave(or_out, p_odds, width = 4, height = 4.5, dpi = 300)
cat(sprintf("  Saved: %s\n", or_out))

or_png <- file.path(outdir, "odds_ratio_barplot.png")
ggsave(or_png, p_odds, width = 4, height = 4.5, dpi = 300)
cat(sprintf("  Saved: %s\n", or_png))


# ══════════════════════════════════════════════════════════════════════════════
# Panel 3: Read depth distribution — Tier 1+2 vs background
# ══════════════════════════════════════════════════════════════════════════════
cat("\n── Generating read depth distribution ──\n")

# Prepare data
depth_plot <- dall %>%
  filter(!is.na(tumor_DP), tumor_DP != ".") %>%
  mutate(
    tumor_DP = as.numeric(tumor_DP),
    tumor_AF = as.numeric(tumor_AF),
    tier_group = case_when(
      tier %in% c("1", "2") ~ "Tier 1+2\n(at predicted site)",
      tier == "3" ~ "Tier 3\n(CBE background)",
      tier == "4" ~ "Tier 4\n(non-CBE)",
      TRUE ~ "Other"
    )
  ) %>%
  filter(tier_group != "Other")

depth_plot$tier_group <- factor(depth_plot$tier_group,
  levels = c("Tier 1+2\n(at predicted site)",
             "Tier 3\n(CBE background)",
             "Tier 4\n(non-CBE)"))

# Color palette
tier_cols <- c(
  "Tier 1+2\n(at predicted site)" = "#d7191c",
  "Tier 3\n(CBE background)"      = "#fdae61",
  "Tier 4\n(non-CBE)"             = "#abd9e9"
)

# A: Tumor depth boxplot by tier
p_dp <- ggplot(depth_plot, aes(x = tier_group, y = tumor_DP, fill = tier_group)) +
  geom_boxplot(outlier.size = 0.3, outlier.alpha = 0.3, width = 0.6) +
  scale_fill_manual(values = tier_cols) +
  scale_y_continuous(limits = c(0, quantile(depth_plot$tumor_DP, 0.99, na.rm = TRUE) * 1.1)) +
  labs(x = NULL, y = "Tumor Read Depth (DP)") +
  theme_manuscript() +
  theme(legend.position = "none")

# B: Tumor AF (allele fraction) by tier
p_af <- ggplot(depth_plot %>% filter(!is.na(tumor_AF)),
               aes(x = tier_group, y = tumor_AF, fill = tier_group)) +
  geom_boxplot(outlier.size = 0.3, outlier.alpha = 0.3, width = 0.6) +
  scale_fill_manual(values = tier_cols) +
  scale_y_continuous(limits = c(0, 1.05), labels = percent_format(accuracy = 1)) +
  labs(x = NULL, y = "Tumor Allele Fraction (AF)") +
  theme_manuscript() +
  theme(legend.position = "none")

# Combine with patchwork
p_depth_combined <- p_dp + p_af +
  plot_annotation(
    title = "Read Depth & Allele Fraction by Variant Tier",
    subtitle = "Both clones combined",
    theme = theme(
      plot.title = element_text(face = "bold", size = 11),
      plot.subtitle = element_text(size = 9, colour = "grey40")
    )
  )

depth_out <- file.path(outdir, "depth_distribution.pdf")
ggsave(depth_out, p_depth_combined, width = 7, height = 4.5, dpi = 300)
cat(sprintf("  Saved: %s\n", depth_out))

depth_png <- file.path(outdir, "depth_distribution.png")
ggsave(depth_png, p_depth_combined, width = 7, height = 4.5, dpi = 300)
cat(sprintf("  Saved: %s\n", depth_png))

# Summary stats
cat("\n  Depth summary by tier:\n")
depth_plot %>%
  group_by(tier_group) %>%
  summarise(
    n = n(),
    median_DP = median(tumor_DP, na.rm = TRUE),
    median_AF = median(tumor_AF, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  as.data.frame() %>%
  print()


# ══════════════════════════════════════════════════════════════════════════════
# Panel 4: Filtering funnel TSV
# ══════════════════════════════════════════════════════════════════════════════
cat("\n── Generating filtering funnel table ──\n")

# Compute funnel stats per clone
make_funnel <- function(d, clone_name) {
  total <- nrow(d)
  snvs <- sum(d$class == "SNV", na.rm = TRUE)
  indels <- total - snvs
  cbe_like <- sum(d$substitution %in% c("C>T", "G>A"), na.rm = TRUE)
  cbe_pct <- sprintf("%.1f%%", 100 * cbe_like / total)
  at_predicted <- sum(d$tier %in% c("1", "2"), na.rm = TRUE)
  tier1 <- sum(d$tier == "1", na.rm = TRUE)
  tier1_coding <- 0  # from QC report: 0 for both

  data.frame(
    step = c(
      "Total somatic variants (Kim-filtered)",
      "  SNVs",
      "  Indels",
      "CBE signature (C>T / G>A)",
      "  % CBE signature",
      "At predicted OT site (Tier 1+2)",
      "  In editing window (Tier 1)",
      "  Tier 1 coding (HIGH/MODERATE)"
    ),
    value = c(
      format(total, big.mark = ","),
      format(snvs, big.mark = ","),
      format(indels, big.mark = ","),
      format(cbe_like, big.mark = ","),
      cbe_pct,
      as.character(at_predicted),
      as.character(tier1),
      as.character(tier1_coding)
    ),
    stringsAsFactors = FALSE
  ) %>%
    setNames(c("Filtering Step", clone_name))
}

funnel_o2 <- make_funnel(d_o2, "O2-ko")
funnel_o2t2 <- make_funnel(d_o2t2, "O2T2-dko")

funnel <- merge(funnel_o2, funnel_o2t2, by = "Filtering Step", sort = FALSE)
# Preserve order
funnel <- funnel[match(funnel_o2$`Filtering Step`, funnel$`Filtering Step`), ]

funnel_out <- file.path(outdir, "filtering_funnel.tsv")
write.table(funnel, funnel_out, sep = "\t", row.names = FALSE, quote = FALSE)
cat(sprintf("  Saved: %s\n", funnel_out))

cat("\n  Filtering funnel:\n")
print(funnel, row.names = FALSE)

# Also create a visual funnel plot
funnel_plot_data <- data.frame(
  step = factor(c(
    "Total somatic\nvariants",
    "CBE signature\n(C>T / G>A)",
    "At predicted\nOT site",
    "In editing\nwindow (Tier 1)",
    "Tier 1\ncoding impact"
  ), levels = rev(c(
    "Total somatic\nvariants",
    "CBE signature\n(C>T / G>A)",
    "At predicted\nOT site",
    "In editing\nwindow (Tier 1)",
    "Tier 1\ncoding impact"
  ))),
  O2_ko = c(nrow(d_o2),
             sum(d_o2$substitution %in% c("C>T", "G>A")),
             sum(d_o2$tier %in% c("1", "2")),
             sum(d_o2$tier == "1"),
             0),
  O2T2_dko = c(nrow(d_o2t2),
               sum(d_o2t2$substitution %in% c("C>T", "G>A")),
               sum(d_o2t2$tier %in% c("1", "2")),
               sum(d_o2t2$tier == "1"),
               0)
)

funnel_long <- funnel_plot_data %>%
  pivot_longer(cols = c(O2_ko, O2T2_dko), names_to = "clone", values_to = "count") %>%
  mutate(clone = recode(clone, "O2_ko" = "O2-ko", "O2T2_dko" = "O2T2-dko"))

p_funnel <- ggplot(funnel_long, aes(x = step, y = count, fill = clone)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6) +
  geom_text(aes(label = ifelse(count > 100, format(count, big.mark = ","), as.character(count))),
            position = position_dodge(width = 0.7), hjust = -0.1, size = 3) +
  scale_fill_manual(values = c("O2-ko" = "#2c7bb6", "O2T2-dko" = "#d7191c")) +
  scale_y_continuous(trans = "pseudo_log", labels = comma_format(),
                     expand = expansion(mult = c(0, 0.3)),
                     breaks = c(0, 1, 3, 6, 100, 1000, 10000, 20000)) +
  coord_flip() +
  labs(
    x = NULL,
    y = "Number of variants (log scale)",
    title = "Variant Filtering Funnel",
    subtitle = "Progressive filtering from total somatic to coding off-targets",
    fill = "Clone"
  ) +
  theme_manuscript() +
  theme(
    panel.grid.major.y = element_blank(),
    legend.position.inside = c(0.85, 0.2)
  )

funnel_fig_out <- file.path(outdir, "filtering_funnel.pdf")
ggsave(funnel_fig_out, p_funnel, width = 7, height = 4, dpi = 300)
cat(sprintf("  Saved: %s\n", funnel_fig_out))

funnel_fig_png <- file.path(outdir, "filtering_funnel.png")
ggsave(funnel_fig_png, p_funnel, width = 7, height = 4, dpi = 300)
cat(sprintf("  Saved: %s\n", funnel_fig_png))


# ══════════════════════════════════════════════════════════════════════════════
# Panel 5: Variant Landscape — Tier × AF × Impact
# ══════════════════════════════════════════════════════════════════════════════
cat("\n── Generating variant landscape plot ──\n")

# Load variant-level tables for IMPACT annotation
vl_o2 <- read.delim(sub("classified_with_depth", "variant_level.with_af",
                         depth_o2_path), stringsAsFactors = FALSE)
vl_o2t2 <- read.delim(sub("classified_with_depth", "variant_level.with_af",
                           depth_o2t2_path), stringsAsFactors = FALSE)

# Build lookup: variant_key -> IMPACT
impact_lookup <- setNames(
  c(vl_o2$IMPACT, vl_o2t2$IMPACT),
  c(vl_o2$VARIANT_KEY, vl_o2t2$VARIANT_KEY)
)

# Prepare landscape data from classified_with_depth (dall already loaded)
landscape <- dall %>%
  filter(!is.na(tumor_AF), tumor_AF != ".", !is.na(tier), tier != ".") %>%
  mutate(
    tumor_AF = as.numeric(tumor_AF),
    tier = as.integer(tier),
    IMPACT = impact_lookup[variant_key]
  ) %>%
  filter(!is.na(tier), !is.na(tumor_AF))

# Assign impact size category
landscape <- landscape %>%
  mutate(
    impact_group = case_when(
      IMPACT == "HIGH"     ~ "HIGH",
      IMPACT == "MODERATE" ~ "MODERATE",
      TRUE                 ~ "LOW/MODIFIER"
    ),
    impact_group = factor(impact_group,
                          levels = c("HIGH", "MODERATE", "LOW/MODIFIER"))
  )

# Point sizes: HIGH = 3, MODERATE = 1, LOW/MODIFIER = 0.3
impact_sizes <- c("HIGH" = 3, "MODERATE" = 1, "LOW/MODIFIER" = 0.3)

# Tier colors
tier_colors <- c("1" = "#d62728", "2" = "#ff7f0e", "3" = "#ffbb78", "4" = "#aec7e8")

cat(sprintf("  Landscape data: %d variants\n", nrow(landscape)))
cat(sprintf("  Impact breakdown: HIGH=%d, MODERATE=%d, LOW/MODIFIER=%d\n",
            sum(landscape$impact_group == "HIGH"),
            sum(landscape$impact_group == "MODERATE"),
            sum(landscape$impact_group == "LOW/MODIFIER")))

# Plot: one facet per clone
set.seed(42)  # reproducible jitter
# Create descriptive tier labels for x-axis
tier_labels <- c("1" = "Tier 1\nEditing\nwindow",
                 "2" = "Tier 2\nPredicted\nsite",
                 "3" = "Tier 3\nCBE\nbackground",
                 "4" = "Tier 4\nNon-CBE")

p_landscape <- ggplot(landscape,
                      aes(x = factor(tier), y = tumor_AF,
                          size = impact_group, color = factor(tier))) +
  geom_jitter(alpha = 0.25, width = 0.35, height = 0, shape = 16) +
  scale_size_manual(values = impact_sizes, name = "VEP Impact") +
  scale_x_discrete(labels = tier_labels) +
  scale_color_manual(values = tier_colors, name = "Tier", guide = "none") +
  scale_y_continuous(limits = c(0, 1.05), labels = percent_format(accuracy = 1)) +
  facet_wrap(~clone, ncol = 2) +
  labs(
    x = NULL,
    y = "Tumor Allele Fraction (AF)",
    title = "Variant Landscape",
    subtitle = "Point size reflects VEP functional impact; larger = more severe"
  ) +
  guides(
    size = guide_legend(override.aes = list(alpha = 1, color = "grey30"))
  ) +
  theme_manuscript() +
  theme(
    panel.grid.major.x = element_blank(),
    legend.position = "right",
    legend.box = "vertical",
    axis.text.x = element_text(size = 7, lineheight = 0.9)
  )

landscape_out <- file.path(outdir, "variant_landscape.pdf")
ggsave(landscape_out, p_landscape, width = 10, height = 5.5, dpi = 300)
cat(sprintf("  Saved: %s\n", landscape_out))

landscape_png <- file.path(outdir, "variant_landscape.png")
ggsave(landscape_png, p_landscape, width = 10, height = 5.5, dpi = 300)
cat(sprintf("  Saved: %s\n", landscape_png))


cat("\n═══ All panels generated ═══\n")

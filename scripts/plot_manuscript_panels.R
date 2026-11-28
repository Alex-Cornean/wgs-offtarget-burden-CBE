#!/usr/bin/env Rscript
#
# Manuscript panels (Helvetica, greyscale; manuscript clone labels).
#
# Pass 5 datasets in this exact label order:
#   DeamCtrl, "O2-sKO 1", "O2T2-dKO", "O2T1T2-tKO", "O2-sKO 2"
# Main-figure panels use the first 4; "O2-sKO 2" appears only in the
# supplementary landscape and the second (clone-to-clone) Venn.
#
# Outputs:
#   venn_main4.{pdf,png}              Main Fig B  (74 x 70 mm)
#   venn_sKO1_sKO7.{pdf,png}          Main Fig B  (74 x 40 mm)
#   filtering_funnel.{pdf,png}        Main Fig C  (85 x 70.6 mm)
#   variant_landscape_main.{pdf,png}  Main Fig D  (160 x 90 mm)
#   variant_landscape_sKO7.{pdf,png}  Supp        (90 x 90 mm)
#   supp2_depth.{pdf,png}             Supp Fig 2A (52 x 50 mm)
#   supp2_af.{pdf,png}                Supp Fig 2B (55 x 50 mm)
#   supp2_oddsratio.{pdf,png}         Supp Fig 2C (55 x 50 mm)

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(scales)
  library(eulerr); library(grid); library(ggrepel)
})

CLONE_COLORS <- c(
  "DeamCtrl"   = "#F1F2F2", "O2-sKO 1" = "#D1D3D4", "O2-sKO 2" = "#A7A9AC",
  "O2T2-dKO"   = "#59595C", "O2T1T2-tKO" = "#221F1F"
)
BASE_FAMILY <- "Helvetica"
mm <- function(x) x / 25.4
# odds-ratio table uses run-derived keys; map to manuscript display labels
ODDS_REMAP <- c("DeamCtrl" = "DeamCtrl", "O2-sKO_1" = "O2-sKO 1", "O2T2-dKO" = "O2T2-dKO",
                "O2T1T2-tKO" = "O2T1T2-tKO", "O2-sKO_2" = "O2-sKO 2")

theme_ms <- function() {
  theme_bw(base_size = 7, base_family = BASE_FAMILY) +
    theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
          axis.title = element_text(size = 9, face = "bold"), axis.text = element_text(size = 7),
          legend.text = element_text(size = 7), legend.title = element_blank(),
          legend.key.size = unit(3, "mm"), plot.title = element_blank(), plot.subtitle = element_blank())
}

args <- commandArgs(trailingOnly = TRUE)
parse_one <- function(f) { i <- which(args == f); if (!length(i)) stop(paste("Missing", f)); args[i + 1] }
parse_multi <- function(f) { i <- which(args == f); if (!length(i)) stop(paste("Missing", f))
  v <- c(); for (j in seq(i + 1, length(args))) { if (startsWith(args[j], "--")) break; v <- c(v, args[j]) }; v }
depth_paths <- parse_multi("--depth"); labels <- parse_multi("--labels")
odds_path <- parse_one("--odds-ratio"); outdir <- parse_one("--outdir")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
MAIN <- labels[1:4]                       # DeamCtrl, O2-sKO 1, O2T2-dKO, O2T1T2-tKO
clone_cols <- CLONE_COLORS[labels]

# ── Load depth tables + impact/symbol lookups ────────────────────────────────
depth_list <- list(); dall <- data.frame(); impact_lookup <- c(); symbol_lookup <- c()
for (i in seq_along(labels)) {
  d <- read.delim(depth_paths[i], stringsAsFactors = FALSE, colClasses = "character"); d$clone <- labels[i]
  depth_list[[labels[i]]] <- d; dall <- bind_rows(dall, d)
  vl <- sub("classified_with_depth", "variant_level.with_af", depth_paths[i])
  if (file.exists(vl)) { v <- read.delim(vl, stringsAsFactors = FALSE)
    impact_lookup[v$VARIANT_KEY] <- v$IMPACT; symbol_lookup[v$VARIANT_KEY] <- v$SYMBOL }
}
dall$clone <- factor(dall$clone, levels = labels)

# ── Main Fig B: 4-way Venn (standard, all regions labelled) ──────────────────
venn_counts <- function(sets) {
  nm <- names(sets); n <- length(nm); out <- c()
  for (k in 1:n) for (cmb in combn(n, k, simplify = FALSE)) {
    inside <- Reduce(intersect, sets[cmb]); outside <- setdiff(seq_len(n), cmb)
    if (length(outside)) for (o in outside) inside <- setdiff(inside, sets[[o]])
    out[paste(nm[cmb], collapse = "&")] <- length(inside)
  }
  out
}
save_grob <- function(fn, drawf, w, h) for (ext in c("pdf", "png")) {
  fp <- file.path(outdir, paste0(fn, ".", ext))
  if (ext == "pdf") pdf(fp, width = mm(w), height = mm(h)) else png(fp, width = mm(w), height = mm(h), units = "in", res = 600)
  drawf(); dev.off(); cat(sprintf("  Saved: %s\n", fp))
}
is_high <- function(keys) sum(impact_lookup[keys] == "HIGH", na.rm = TRUE)
annot <- function(txt) grid.text(txt, x = 0.5, y = 0.05,
                                 gp = gpar(fontsize = 6, fontfamily = BASE_FAMILY, col = "grey25"))

keysets <- lapply(MAIN, function(l) depth_list[[l]]$variant_key); names(keysets) <- MAIN
v4 <- venn(venn_counts(keysets))
allshared <- Reduce(intersect, keysets); uni4 <- length(Reduce(union, keysets))
high_unique <- sapply(MAIN, function(l) is_high(Reduce(setdiff, c(list(keysets[[l]]), keysets[setdiff(MAIN, l)]))))
save_grob("venn_main4",
  function() { print(plot(v4, fills = list(fill = CLONE_COLORS[MAIN], alpha = 0.6),
                          labels = list(fontsize = 8, font = 2, fontfamily = BASE_FAMILY),
                          quantities = list(fontsize = 6, fontfamily = BASE_FAMILY), main = NULL))
    annot(sprintf("HIGH-impact unique: %s\nShared by all four: %d / %d (%.2f%%)",
                  paste(sprintf("%s %d", MAIN, high_unique), collapse = " | "),
                  length(allshared), uni4, 100 * length(allshared) / uni4)) },
  74, 70)
cat(sprintf("  4-way regions: %s\n", paste(names(venn_counts(keysets)), venn_counts(keysets), sep = "=", collapse = ", ")))

# ── Main Fig B (2): clone-to-clone sKO1 vs sKO7 ──────────────────────────────
if (all(c("O2-sKO 1", "O2-sKO 2") %in% labels)) {
  ka <- depth_list[["O2-sKO 1"]]$variant_key; kb <- depth_list[["O2-sKO 2"]]$variant_key
  ns <- length(intersect(ka, kb)); uni <- length(union(ka, kb))
  e2 <- euler(c("O2-sKO 1" = length(setdiff(ka, kb)), "O2-sKO 2" = length(setdiff(kb, ka)),
                "O2-sKO 1&O2-sKO 2" = ns))
  save_grob("venn_sKO1_sKO7",
    function() { print(plot(e2, fills = list(fill = CLONE_COLORS[c("O2-sKO 1", "O2-sKO 2")], alpha = 0.6),
                            labels = list(fontsize = 8, font = 2, fontfamily = BASE_FAMILY),
                            quantities = list(fontsize = 7, type = "counts", fontfamily = BASE_FAMILY), main = NULL))
      annot(sprintf("O2-sKO 1 HIGH-only %d | O2-sKO 2 HIGH-only %d | shared %d (%d HIGH)\nShared %d / %d (%.1f%%)",
                    is_high(setdiff(ka, kb)), is_high(setdiff(kb, ka)), ns, is_high(intersect(ka, kb)),
                    ns, uni, 100 * ns / uni)) },
    74, 45)
}

# ── Main Fig C: filtering funnel (4 clones, 85 x 70.6 mm) ─────────────────────
steps <- c("Total somatic\nvariants", "CBE signature\n(C>T / G>A)",
           "At predicted\nOT site (Tier 1+2)", "HIGH impact at\npredicted OT site")
funnel <- do.call(rbind, lapply(MAIN, function(l) {
  d <- depth_list[[l]]; d$IMPACT <- impact_lookup[d$variant_key]
  data.frame(step = factor(steps, levels = rev(steps)), clone = l,
             count = c(nrow(d), sum(d$substitution %in% c("C>T", "G>A")),
                       sum(d$tier %in% c("1", "2")),
                       sum(d$tier %in% c("1", "2") & d$IMPACT == "HIGH", na.rm = TRUE)))
}))
funnel$clone <- factor(funnel$clone, levels = MAIN)
p_funnel <- ggplot(funnel, aes(step, count, fill = clone)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.72, colour = "grey35", linewidth = 0.2) +
  scale_fill_manual(values = CLONE_COLORS[MAIN]) +
  scale_y_continuous(trans = "pseudo_log", labels = comma_format(),
                     expand = expansion(mult = c(0, 0.25)), breaks = c(0, 1, 3, 6, 100, 1000, 10000, 20000)) +
  coord_flip() + labs(x = NULL, y = "Number of variants (pseudo-log)") +
  theme_ms() + theme(panel.grid.major.y = element_blank(), legend.position = "right")
ggsave(file.path(outdir, "filtering_funnel.pdf"), p_funnel, width = mm(85), height = mm(70.6))
ggsave(file.path(outdir, "filtering_funnel.png"), p_funnel, width = mm(85), height = mm(70.6), dpi = 600)
cat("  Saved filtering_funnel (85x70.6mm)\n")

# ── Variant landscape ────────────────────────────────────────────────────────
build_landscape <- function(df) df %>%
  filter(!is.na(tumor_AF), tumor_AF != ".", !is.na(tier), tier != ".") %>%
  mutate(tumor_AF = as.numeric(tumor_AF), tier = as.integer(tier),
         IMPACT = impact_lookup[variant_key], SYMBOL = symbol_lookup[variant_key],
         impact_group = factor(ifelse(IMPACT == "HIGH", "HIGH", ifelse(IMPACT == "MODERATE", "MODERATE", "LOW/MODIFIER")),
                               levels = c("HIGH", "MODERATE", "LOW/MODIFIER")))
tier_labels <- c("4" = "Tier 4\nNon-CBE", "3" = "Tier 3\nCBE\nbackground",
                 "2" = "Tier 2\nPredicted\nsite", "1" = "Tier 1\nEditing\nwindow")
make_landscape <- function(df, ncol_facet) {
  ld <- build_landscape(df)
  lab <- ld %>% filter((tier %in% c(1, 2)) | (impact_group == "HIGH" & tier %in% c(1, 2, 3) & tumor_AF >= 0.4)) %>%
    filter(!is.na(SYMBOL), SYMBOL != ".", SYMBOL != "")
  ggplot(ld, aes(factor(tier, levels = c(4, 3, 2, 1)), tumor_AF,
                 size = impact_group, color = impact_group, alpha = factor(tier))) +
    geom_jitter(width = 0.35, height = 0, shape = 16) +
    geom_text_repel(data = lab, aes(factor(tier, levels = c(4, 3, 2, 1)), tumor_AF, label = SYMBOL),
                    size = 2, fontface = "bold", color = "black", bg.color = "white", bg.r = 0.12,
                    family = BASE_FAMILY, segment.size = 0.3, max.overlaps = 20, inherit.aes = FALSE) +
    scale_size_manual(values = c("HIGH" = 2.5, "MODERATE" = 1, "LOW/MODIFIER" = 0.3), guide = "none") +
    scale_color_manual(values = c("HIGH" = "#dd1c77", "MODERATE" = "#c994c7", "LOW/MODIFIER" = "#e7e1ef"), name = NULL) +
    scale_alpha_manual(values = c("1" = 1, "2" = 0.8, "3" = 0.6, "4" = 0.4), guide = "none") +
    scale_x_discrete(labels = tier_labels) +
    scale_y_continuous(limits = c(0, 1.05), labels = percent_format(accuracy = 1)) +
    facet_wrap(~clone, ncol = ncol_facet) +
    labs(x = NULL, y = "Allele Fraction (AF)") +
    guides(color = guide_legend(override.aes = list(alpha = 1, size = c(2.5, 1.5, 0.8)))) +
    theme_ms() + theme(panel.grid.major.x = element_blank(), legend.position = "right",
                       axis.text.x = element_text(size = 6, lineheight = 0.9),
                       strip.background = element_rect(fill = "grey95", colour = "grey80"),
                       strip.text = element_text(size = 7, face = "bold"))
}
dmain <- dall %>% filter(clone %in% MAIN) %>% mutate(clone = factor(clone, levels = MAIN))
ggsave(file.path(outdir, "variant_landscape_main.pdf"), make_landscape(dmain, 4), width = mm(160), height = mm(90))
ggsave(file.path(outdir, "variant_landscape_main.png"), make_landscape(dmain, 4), width = mm(160), height = mm(90), dpi = 600)
cat("  Saved variant_landscape_main (160x90mm)\n")
if ("O2-sKO 2" %in% labels) {
  d7 <- dall %>% filter(clone == "O2-sKO 2") %>% mutate(clone = factor(clone))
  ggsave(file.path(outdir, "variant_landscape_sKO7.pdf"), make_landscape(d7, 1), width = mm(90), height = mm(90))
  ggsave(file.path(outdir, "variant_landscape_sKO7.png"), make_landscape(d7, 1), width = mm(90), height = mm(90), dpi = 600)
  cat("  Saved variant_landscape_sKO7 (90x90mm)\n")
}

# ── Supp Fig 2 A/B: depth + AF by tier (4 main clones combined) ──────────────
dp <- dall %>% filter(clone %in% MAIN, !is.na(tumor_DP), tumor_DP != ".") %>%
  mutate(tumor_DP = as.numeric(tumor_DP), tumor_AF = as.numeric(tumor_AF),
         tg = case_when(tier %in% c("1", "2") ~ "Tier 1+2", tier == "3" ~ "Tier 3", tier == "4" ~ "Tier 4", TRUE ~ "x")) %>%
  filter(tg != "x")
dp$tg <- factor(dp$tg, levels = c("Tier 4", "Tier 3", "Tier 1+2"))
set.seed(42)
p_dp <- ggplot(dp, aes(tg, tumor_DP, fill = tg)) +
  geom_violin(trim = FALSE, alpha = 0.4, color = NA) +
  geom_jitter(alpha = 0.12, size = 0.3, width = 0.2, height = 0, shape = 16) +
  scale_fill_brewer(palette = "Greys") +
  scale_y_continuous(limits = c(0, quantile(dp$tumor_DP, 0.99, na.rm = TRUE) * 1.1)) +
  labs(x = NULL, y = "Read Depth (DP)") + theme_ms() + theme(legend.position = "none")
ggsave(file.path(outdir, "supp2_depth.pdf"), p_dp, width = mm(52), height = mm(50))
ggsave(file.path(outdir, "supp2_depth.png"), p_dp, width = mm(52), height = mm(50), dpi = 600)
p_af <- ggplot(dp %>% filter(!is.na(tumor_AF)), aes(tg, tumor_AF, fill = tg)) +
  geom_violin(trim = FALSE, alpha = 0.4, color = NA) +
  geom_jitter(alpha = 0.12, size = 0.3, width = 0.2, height = 0, shape = 16) +
  scale_fill_brewer(palette = "Greys") +
  scale_y_continuous(limits = c(0, 1.05), labels = percent_format(accuracy = 1)) +
  labs(x = NULL, y = "Allele Fraction (AF)") + theme_ms() + theme(legend.position = "none")
ggsave(file.path(outdir, "supp2_af.pdf"), p_af, width = mm(55), height = mm(50))
ggsave(file.path(outdir, "supp2_af.png"), p_af, width = mm(55), height = mm(50), dpi = 600)
cat("  Saved supp2_depth / supp2_af\n")

# ── Supp Fig 2C: C>T odds ratio (4 main clones) ──────────────────────────────
odds <- read.delim(odds_path, stringsAsFactors = FALSE)
odds$clone <- ODDS_REMAP[odds$label]
odds <- odds[odds$clone %in% MAIN, ]
odds$clone <- factor(odds$clone, levels = MAIN)
p_or <- ggplot(odds, aes(clone, as.numeric(odds_ratio), fill = clone)) +
  geom_col(width = 0.72, colour = "grey35", linewidth = 0.2, show.legend = FALSE) +
  geom_errorbar(aes(ymin = as.numeric(ci_lower), ymax = as.numeric(ci_upper)), width = 0.15, linewidth = 0.3) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey50", linewidth = 0.3) +
  geom_text(aes(label = sprintf("%.0f", as.numeric(odds_ratio))), vjust = -0.5, size = 6 / .pt, family = BASE_FAMILY) +
  scale_fill_manual(values = CLONE_COLORS[MAIN]) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(x = NULL, y = "C>T Odds Ratio") +
  theme_ms() + theme(axis.text.x = element_text(size = 7, angle = 30, hjust = 1))
ggsave(file.path(outdir, "supp2_oddsratio.pdf"), p_or, width = mm(55), height = mm(50))
ggsave(file.path(outdir, "supp2_oddsratio.png"), p_or, width = mm(55), height = mm(50), dpi = 600)
cat("  Saved supp2_oddsratio (55x50mm)\n")

cat("\n=== All panels generated ===\n")

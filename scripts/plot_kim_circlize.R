#!/usr/bin/env Rscript
#
# Generate Kim et al. 2025-style circular genome plot (circlize)
#
# Layers:
# 1. Ideogram (chromosomes)
# 2. Predicted off-target windows (outer track, gray rectangles)
# 3. Observed edits at predicted sites (points, colored by C>T vs. other)
# 4. CNV segments (inner track, loss = blue, gain = red)
# 5. SV links (inner connections)
#
# Required R packages:
#   install.packages(c("circlize", "RColorBrewer", "optparse"))
#

suppressPackageStartupMessages({
  library(circlize)
  library(RColorBrewer)
  library(optparse)
})

# Parse command-line arguments
option_list <- list(
  make_option(c("--pair"), type = "character", help = "Pair identifier"),
  make_option(c("--chrom-sizes"), type = "character", help = "Chromosome sizes file (chr<TAB>length)"),
  make_option(c("--predicted"), type = "character", help = "Predicted off-target sites BED (chr, start, end)"),
  make_option(c("--observed"), type = "character", help = "Observed variants TSV at predicted sites"),
  make_option(c("--sv-links"), type = "character", default = NULL, help = "SV links TSV (chr1, pos1, chr2, pos2, sv_type)"),
  make_option(c("--cnv-segments"), type = "character", default = NULL, help = "CNV segments TSV (chr, start, end, call, log2)"),
  make_option(c("--out"), type = "character", help = "Output PDF path"),
  make_option(c("--width"), type = "numeric", default = 10, help = "PDF width in inches (default: 10)"),
  make_option(c("--height"), type = "numeric", default = 10, help = "PDF height in inches (default: 10)"),
  make_option(c("--on-targets"), type = "character", default = NULL, help = "On-target sites BED (chr, start, end, guide, mismatches, strand)"),
  make_option(c("--guides"), type = "character", default = NULL, help = "Comma-separated guide IDs to show (e.g. g1,g2,g3); overrides pair-based filtering")
)

opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)

# Validate required arguments
if (is.null(opt$pair) || is.null(opt$`chrom-sizes`) || is.null(opt$predicted) ||
    is.null(opt$observed) || is.null(opt$out)) {
  print_help(opt_parser)
  stop("Missing required arguments")
}

cat("Loading data...\n")

# Load chromosome sizes
chrom_sizes <- read.table(opt$`chrom-sizes`, header = FALSE, sep = "\t", stringsAsFactors = FALSE)
colnames(chrom_sizes) <- c("chr", "length")

# Filter to canonical chromosomes (chr1-22, X, Y)
canonical <- paste0("chr", c(1:22, "X", "Y"))
chrom_sizes <- chrom_sizes[chrom_sizes$chr %in% canonical, ]
chrom_sizes <- chrom_sizes[order(match(chrom_sizes$chr, canonical)), ]

cat(sprintf("  Chromosomes: %d canonical\n", nrow(chrom_sizes)))

# Load predicted off-target sites (BED with optional guide column)
predicted <- read.table(opt$predicted, header = FALSE, sep = "\t", stringsAsFactors = FALSE,
                        col.names = c("chr", "start", "end", "guide", "V5", "V6")[1:max(3, ncol(
                          read.table(opt$predicted, header = FALSE, sep = "\t", nrows = 1)))])
predicted <- predicted[predicted$chr %in% canonical, ]

# Map guide IDs to display names
guide_labels <- c(g1 = "O2-3", g2 = "TPC1", g3 = "T2-1")
if ("guide" %in% colnames(predicted)) {
  predicted$guide_label <- ifelse(predicted$guide %in% names(guide_labels),
                                  guide_labels[predicted$guide], predicted$guide)
} else {
  predicted$guide <- "unknown"
  predicted$guide_label <- "unknown"
}
# Filter predicted sites by guide. --guides overrides the pair-based default.
# O2-sKO_1 only has g1 (OCaR2 guide); O2T2-dKO has both g1 + g3.
pair_guides <- if (!is.null(opt$guides)) {
  trimws(strsplit(opt$guides, ",")[[1]])
} else if (grepl("O2.?ko", opt$pair, ignore.case = TRUE) &&
           !grepl("O2T2", opt$pair, ignore.case = TRUE)) {
  c("g1")
} else {
  c("g1", "g3")
}
predicted <- predicted[predicted$guide %in% pair_guides, ]
cat(sprintf("  Predicted sites: %d (guides: %s, filtered for pair)\n", nrow(predicted),
            paste(unique(predicted$guide_label), collapse = ", ")))

# Load observed variants (supports both classified and unclassified TSV)
observed <- read.table(opt$observed, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
# If tier column exists (classified_variants.tsv), use it for coloring
# Otherwise, infer from substitution (legacy obs_variants.tsv)
if (!"tier" %in% colnames(observed)) {
  if ("substitution" %in% colnames(observed)) {
    observed$is_cbe_like <- ifelse(observed$substitution %in% c("C>T", "G>A"), 1, 0)
  } else {
    observed$is_cbe_like <- 0
  }
  observed$tier <- ifelse(observed$is_cbe_like == 1, 3, 4)
}
observed <- observed[observed$chr %in% canonical, ]
cat(sprintf("  Observed variants: %d (Tier 1: %d, Tier 2: %d, Tier 3: %d, Tier 4: %d)\n",
            nrow(observed),
            sum(observed$tier == 1), sum(observed$tier == 2),
            sum(observed$tier == 3), sum(observed$tier == 4)))

# Load SV links (optional)
sv_links <- NULL
if (!is.null(opt$`sv-links`) && file.exists(opt$`sv-links`)) {
  sv_links <- read.table(opt$`sv-links`, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  # Expected: chr1, pos1, chr2, pos2, sv_type
  sv_links <- sv_links[sv_links$chr1 %in% canonical & sv_links$chr2 %in% canonical, ]
  cat(sprintf("  SV links: %d\n", nrow(sv_links)))
}

# Load on-target sites (optional)
on_targets <- NULL
on_target_guide_labels <- c(g1 = "O2-3", g2 = "TPC1", g3 = "T2-1")
if (!is.null(opt$`on-targets`) && file.exists(opt$`on-targets`)) {
  on_targets <- read.table(opt$`on-targets`, header = FALSE, sep = "\t", stringsAsFactors = FALSE,
                           col.names = c("chr", "start", "end", "guide", "mismatches", "strand"))
  on_targets <- on_targets[on_targets$chr %in% canonical, ]
  # Filter on-targets by guide for this pair (same as predicted sites)
  on_targets <- on_targets[on_targets$guide %in% pair_guides, ]
  on_targets$guide_label <- ifelse(on_targets$guide %in% names(on_target_guide_labels),
                                   on_target_guide_labels[on_targets$guide], on_targets$guide)
  cat(sprintf("  On-target sites: %d (guides: %s, filtered for pair)\n", nrow(on_targets),
              paste(on_targets$guide_label, collapse = ", ")))
}

# Load CNV segments (optional)
cnv_segments <- NULL
if (!is.null(opt$`cnv-segments`) && file.exists(opt$`cnv-segments`)) {
  cnv_segments <- read.table(opt$`cnv-segments`, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  # Expected: chr, start, end, call, log2
  cnv_segments <- cnv_segments[cnv_segments$chr %in% canonical, ]
  cat(sprintf("  CNV segments: %d\n", nrow(cnv_segments)))
}

# Initialize circlize
cat("\nGenerating circular plot...\n")

pdf(opt$out, width = opt$width, height = opt$height)

# Set circos parameters
circos.clear()
circos.par(
  start.degree = 90,
  gap.degree = 2,
  track.margin = c(0.01, 0.01),
  cell.padding = c(0.02, 0, 0.02, 0)
)

# Initialize plot with chromosome sizes (circlize expects chr, start, end)
chrom_bed <- data.frame(chr = chrom_sizes$chr, start = 0, end = chrom_sizes$length)
circos.genomicInitialize(chrom_bed, plotType = NULL)

# Track 1: Ideogram (chromosome bands)
circos.track(
  ylim = c(0, 1),
  panel.fun = function(x, y) {
    chr <- CELL_META$sector.index
    xlim <- CELL_META$xlim
    ylim <- CELL_META$ylim
    circos.rect(xlim[1], 0, xlim[2], 1, col = "grey90", border = "grey50")
    circos.text(mean(xlim), mean(ylim), chr, cex = 0.7, col = "black",
                facing = "bending.inside", niceFacing = TRUE)
  },
  track.height = 0.05,
  bg.border = NA
)

# On-target site markers — red triangles on ideogram, labels below
if (!is.null(on_targets) && nrow(on_targets) > 0) {
  for (i in 1:nrow(on_targets)) {
    ot <- on_targets[i, ]
    midpoint <- (ot$start + ot$end) / 2
    # Draw red upward-pointing triangle (pch=24) at top of ideogram
    circos.points(midpoint, 0.85, sector.index = ot$chr, track.index = 1,
                  pch = 24, cex = 1.2, col = "red", bg = "red")
  }
}

# Track 2: Predicted off-target windows (outer track), colored by guide
if (nrow(predicted) > 0) {
  # Guide color palette
  guide_colors <- c("O2-3" = "darkorange", "TPC1" = "seagreen3", "T2-1" = "mediumpurple3")
  guide_borders <- c("O2-3" = "darkorange3", "TPC1" = "seagreen4", "T2-1" = "purple4")

  pred_df <- data.frame(chr = predicted$chr, start = predicted$start, end = predicted$end, value = 1)
  pred_cols <- ifelse(predicted$guide_label %in% names(guide_colors),
                      guide_colors[predicted$guide_label], "grey50")
  pred_borders <- ifelse(predicted$guide_label %in% names(guide_borders),
                         guide_borders[predicted$guide_label], "grey30")

  circos.genomicTrack(
    pred_df,
    ylim = c(0, 1),
    panel.fun = function(region, value, ...) {
      idx <- which(pred_df$chr == CELL_META$sector.index &
                   pred_df$start >= CELL_META$xlim[1] &
                   pred_df$end <= CELL_META$xlim[2])
      if (length(idx) > 0) {
        circos.genomicRect(region, value, ytop = 1, ybottom = 0,
                           col = adjustcolor(pred_cols[idx], alpha.f = 0.7),
                           border = pred_borders[idx], ...)
      }
    },
    track.height = 0.10,
    bg.col = "white",
    bg.border = "grey80"
  )
}

# Track 3: Observed variants — Tier 1+2 only
obs_t12 <- observed[observed$tier %in% c(1, 2), ]
cat(sprintf("  Plotting Tier 1+2 variants: %d\n", nrow(obs_t12)))

# Always draw this ring (even when empty, e.g. the unedited deaminase control)
# so all circos panels share the same ring structure for the figure.
tier_colors <- c("1" = "red2", "2" = "darkorange")
tier_cex    <- c("1" = 1.8, "2" = 1.4)
# Sort: Tier 2 first, then Tier 1 on top
obs_t12_sorted <- if (nrow(obs_t12) > 0) obs_t12[order(obs_t12$tier, decreasing = TRUE), ] else obs_t12
circos.track(
  ylim = c(0, 1),
  track.height = 0.06,
  bg.col = "white",
  bg.border = "grey80",
  panel.fun = function(x, y) {
    chr <- CELL_META$sector.index
    sub <- obs_t12_sorted[obs_t12_sorted$chr == chr, ]
    if (nrow(sub) > 0) {
      circos.points(sub$pos, rep(0.5, nrow(sub)), pch = 16,
                    cex = tier_cex[as.character(sub$tier)],
                    col = tier_colors[as.character(sub$tier)])
    }
  }
)

# Track 4: CNV segments (inner track)
if (!is.null(cnv_segments) && nrow(cnv_segments) > 0) {
  cnv_df <- data.frame(
    chr = cnv_segments$chr,
    start = cnv_segments$start,
    end = cnv_segments$end,
    log2 = cnv_segments$log2
  )

  # Color by call: loss = blue, gain = red
  cnv_colors <- ifelse(cnv_segments$call == "loss", "blue3", "red3")

  circos.genomicTrack(
    cnv_df,
    ylim = c(-2, 2),
    panel.fun = function(region, value, ...) {
      idx <- which(cnv_df$chr == CELL_META$sector.index &
                   cnv_df$start >= CELL_META$xlim[1] &
                   cnv_df$end <= CELL_META$xlim[2])
      if (length(idx) > 0) {
        circos.genomicRect(region, value,
                           ytop = value[[1]], ybottom = 0,
                           col = cnv_colors[idx], border = NA, ...)
      }
    },
    track.height = 0.12,
    bg.col = "grey98",
    bg.border = "grey80"
  )
}

# Track 5: SV links (inner connections)
if (!is.null(sv_links) && nrow(sv_links) > 0) {
  for (i in 1:nrow(sv_links)) {
    link <- sv_links[i, ]
    # Color by SV type (if available), otherwise grey
    link_col <- ifelse("sv_type" %in% colnames(sv_links) && !is.na(link$sv_type),
                       "darkgreen", "grey60")

    circos.link(
      link$chr1, link$pos1,
      link$chr2, link$pos2,
      col = adjustcolor(link_col, alpha.f = 0.3),
      lwd = 1
    )
  }
}

# Add title
title(main = sprintf("Kim-style Circos Plot: %s", opt$pair),
      cex.main = 1.2, font.main = 2)

# Add legend — build dynamically based on which guides are active
legend_labels <- c()
legend_cols <- c()
legend_pch <- c()
legend_lty <- c()
legend_pt_bg <- c()

# Predicted site entries (only for active guides)
if ("g1" %in% pair_guides) {
  legend_labels <- c(legend_labels, "Predicted OCaR2 (g1)")
  legend_cols <- c(legend_cols, "darkorange")
  legend_pch <- c(legend_pch, 15)
  legend_lty <- c(legend_lty, NA)
  legend_pt_bg <- c(legend_pt_bg, NA)
}
if ("g2" %in% pair_guides) {
  legend_labels <- c(legend_labels, "Predicted TPC1 (g2)")
  legend_cols <- c(legend_cols, "seagreen3")
  legend_pch <- c(legend_pch, 15)
  legend_lty <- c(legend_lty, NA)
  legend_pt_bg <- c(legend_pt_bg, NA)
}
if ("g3" %in% pair_guides) {
  legend_labels <- c(legend_labels, "Predicted TPC2 (g3)")
  legend_cols <- c(legend_cols, "mediumpurple3")
  legend_pch <- c(legend_pch, 15)
  legend_lty <- c(legend_lty, NA)
  legend_pt_bg <- c(legend_pt_bg, NA)
}

# Tier 1+2 variant entries
legend_labels <- c(legend_labels,
                   "Tier 1: in editing window",
                   "Tier 2: at predicted site")
legend_cols <- c(legend_cols, "red2", "darkorange")
legend_pch <- c(legend_pch, 16, 16)
legend_lty <- c(legend_lty, NA, NA)
legend_pt_bg <- c(legend_pt_bg, NA, NA)

# CNV + SV entries
legend_labels <- c(legend_labels, "CNV loss", "CNV gain", "SV link")
legend_cols <- c(legend_cols, "blue3", "red3", "darkgreen")
legend_pch <- c(legend_pch, 15, 15, NA)
legend_lty <- c(legend_lty, NA, NA, 1)
legend_pt_bg <- c(legend_pt_bg, NA, NA, NA)

# Add on-target entry to legend if on-targets were provided
if (!is.null(on_targets) && nrow(on_targets) > 0) {
  legend_labels <- c("On-target site", legend_labels)
  legend_cols <- c("red", legend_cols)
  legend_pch <- c(25, legend_pch)
  legend_lty <- c(NA, legend_lty)
  legend_pt_bg <- c("red", legend_pt_bg)
}

legend("bottomright",
       legend = legend_labels,
       col = legend_cols,
       pch = legend_pch,
       pt.bg = legend_pt_bg,
       lty = legend_lty,
       bty = "n",
       cex = 0.8)

circos.clear()
dev.off()

cat(sprintf("\nPlot saved to: %s\n", opt$out))

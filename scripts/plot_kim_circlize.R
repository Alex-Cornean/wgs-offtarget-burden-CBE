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
  make_option(c("--on-targets"), type = "character", default = NULL, help = "On-target sites BED (chr, start, end, guide, mismatches, strand)")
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
guide_labels <- c(g1 = "O2-3", g3 = "T2-1")
if ("guide" %in% colnames(predicted)) {
  predicted$guide_label <- ifelse(predicted$guide %in% names(guide_labels),
                                  guide_labels[predicted$guide], predicted$guide)
} else {
  predicted$guide <- "unknown"
  predicted$guide_label <- "unknown"
}
cat(sprintf("  Predicted sites: %d (guides: %s)\n", nrow(predicted),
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
on_target_guide_labels <- c(g1 = "O2-3", g2 = "TPC2", g3 = "T2-1")
if (!is.null(opt$`on-targets`) && file.exists(opt$`on-targets`)) {
  on_targets <- read.table(opt$`on-targets`, header = FALSE, sep = "\t", stringsAsFactors = FALSE,
                           col.names = c("chr", "start", "end", "guide", "mismatches", "strand"))
  on_targets <- on_targets[on_targets$chr %in% canonical, ]
  on_targets$guide_label <- ifelse(on_targets$guide %in% names(on_target_guide_labels),
                                   on_target_guide_labels[on_targets$guide], on_targets$guide)
  cat(sprintf("  On-target sites: %d (guides: %s)\n", nrow(on_targets),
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

# On-target site markers on ideogram track (red triangles + labels)
if (!is.null(on_targets) && nrow(on_targets) > 0) {
  for (i in 1:nrow(on_targets)) {
    ot <- on_targets[i, ]
    midpoint <- (ot$start + ot$end) / 2
    # Draw red filled downward-pointing triangle (pch=25) on the ideogram track (track 1)
    circos.points(midpoint, 0.5, sector.index = ot$chr, track.index = 1,
                  pch = 25, cex = 1.4, col = "red", bg = "red")
    # Add guide name label just outside the triangle
    circos.text(midpoint, -0.3, labels = ot$guide_label, sector.index = ot$chr,
                track.index = 1, cex = 0.6, col = "red", adj = c(0.5, 1),
                facing = "bending.outside", niceFacing = TRUE)
  }
}

# Track 2: Predicted off-target windows (outer track), colored by guide
if (nrow(predicted) > 0) {
  # Guide color palette
  guide_colors <- c("O2-3" = "darkorange", "T2-1" = "mediumpurple3")
  guide_borders <- c("O2-3" = "darkorange3", "T2-1" = "purple4")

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

# Track 3: Observed variants (colored by tier)
if (nrow(observed) > 0) {
  obs_df <- data.frame(
    chr = observed$chr,
    start = observed$pos - 1,
    end = observed$pos,
    tier = observed$tier
  )

  # Tier-based colors:
  #   Tier 1 (CBE off-target, in editing window) = red
  #   Tier 2 (at predicted site, outside window)  = darkorange
  #   Tier 3 (CBE-like background C>T/G>A)        = grey70
  #   Tier 4 (non-CBE background)                 = grey85
  tier_colors <- c("1" = "red2", "2" = "darkorange", "3" = "grey70", "4" = "grey85")
  tier_cex    <- c("1" = 1.8, "2" = 1.4, "3" = 0.4, "4" = 0.3)
  obs_colors <- tier_colors[as.character(obs_df$tier)]
  obs_cex    <- tier_cex[as.character(obs_df$tier)]

  # Draw background variants first (Tier 3+4), then overlay Tier 1+2 on top
  draw_order <- order(obs_df$tier, decreasing = TRUE)

  circos.genomicTrack(
    obs_df[draw_order, ],
    ylim = c(0, 1),
    panel.fun = function(region, value, ...) {
      idx <- which(obs_df$chr[draw_order] == CELL_META$sector.index &
                   obs_df$start[draw_order] >= CELL_META$xlim[1] &
                   obs_df$end[draw_order] <= CELL_META$xlim[2])
      if (length(idx) > 0) {
        circos.genomicPoints(region, value, pch = 16,
                             cex = obs_cex[draw_order][idx],
                             col = obs_colors[draw_order][idx], ...)
      }
    },
    track.height = 0.10,
    bg.col = "white",
    bg.border = "grey80"
  )
}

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

# Add legend
legend_labels <- c("Predicted O2 (g1)", "Predicted T2 (g3)",
                   "Tier 1: CBE off-target (in window)",
                   "Tier 2: at predicted site",
                   "Tier 3: C>T/G>A background",
                   "Tier 4: non-CBE background",
                   "CNV loss", "CNV gain", "SV link")
legend_cols <- c("darkorange", "mediumpurple3",
                 "red2", "darkorange",
                 "grey70", "grey85",
                 "blue3", "red3", "darkgreen")
legend_pch <- c(15, 15, 16, 16, 16, 16, 15, 15, NA)
legend_lty <- c(NA, NA, NA, NA, NA, NA, NA, NA, 1)
legend_pt_bg <- c(NA, NA, NA, NA, NA, NA, NA, NA, NA)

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

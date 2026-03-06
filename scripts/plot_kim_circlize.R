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
  make_option(c("--height"), type = "numeric", default = 10, help = "PDF height in inches (default: 10)")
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

# Load predicted off-target sites
predicted <- read.table(opt$predicted, header = FALSE, sep = "\t", stringsAsFactors = FALSE)
colnames(predicted) <- c("chr", "start", "end")
predicted <- predicted[predicted$chr %in% canonical, ]
cat(sprintf("  Predicted sites: %d\n", nrow(predicted)))

# Load observed variants at predicted sites
observed <- read.table(opt$observed, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
# Expected columns: chr, pos, ref, alt, variant_key, class, substitution, pred_chr, pred_start, pred_end, is_cbe_like
# If is_cbe_like doesn't exist, infer from substitution
if (!"is_cbe_like" %in% colnames(observed)) {
  if ("substitution" %in% colnames(observed)) {
    observed$is_cbe_like <- ifelse(observed$substitution %in% c("C>T", "G>A"), 1, 0)
  } else {
    observed$is_cbe_like <- 0
  }
}
observed <- observed[observed$chr %in% canonical, ]
cat(sprintf("  Observed variants: %d\n", nrow(observed)))

# Load SV links (optional)
sv_links <- NULL
if (!is.null(opt$`sv-links`) && file.exists(opt$`sv-links`)) {
  sv_links <- read.table(opt$`sv-links`, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  # Expected: chr1, pos1, chr2, pos2, sv_type
  sv_links <- sv_links[sv_links$chr1 %in% canonical & sv_links$chr2 %in% canonical, ]
  cat(sprintf("  SV links: %d\n", nrow(sv_links)))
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

# Initialize plot with chromosome sizes
circos.genomicInitialize(chrom_sizes, plotType = NULL)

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

# Track 2: Predicted off-target windows (outer track)
if (nrow(predicted) > 0) {
  circos.genomicTrack(
    predicted,
    ylim = c(0, 1),
    panel.fun = function(region, value, ...) {
      circos.genomicRect(region, value, col = "grey70", border = NA, ...)
    },
    track.height = 0.08,
    bg.col = "grey95",
    bg.border = "grey80"
  )
}

# Track 3: Observed variants at predicted sites
if (nrow(observed) > 0) {
  obs_df <- data.frame(
    chr = observed$chr,
    start = observed$pos - 1,  # 0-based for circlize
    end = observed$pos,
    is_cbe = observed$is_cbe_like
  )

  # Color: C>T/G>A = red, others = blue
  obs_df$color <- ifelse(obs_df$is_cbe == 1, "red3", "steelblue")

  circos.genomicTrack(
    obs_df[, c("chr", "start", "end")],
    ylim = c(0, 1),
    panel.fun = function(region, value, ...) {
      circos.genomicPoints(region, value, pch = 16, cex = 0.4, col = obs_df$color, ...)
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
  cnv_df$color <- ifelse(cnv_segments$call == "loss", "blue3", "red3")

  circos.genomicTrack(
    cnv_df[, c("chr", "start", "end")],
    ylim = c(-2, 2),  # log2 scale
    panel.fun = function(region, value, ...) {
      circos.genomicRect(region, value,
                         ytop = cnv_df$log2, ybottom = 0,
                         col = cnv_df$color, border = NA, ...)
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
legend("bottomright",
       legend = c("Predicted off-target", "Observed C>T/G>A", "Observed other", "CNV loss", "CNV gain", "SV link"),
       col = c("grey70", "red3", "steelblue", "blue3", "red3", "darkgreen"),
       pch = c(15, 16, 16, 15, 15, NA),
       lty = c(NA, NA, NA, NA, NA, 1),
       bty = "n",
       cex = 0.8)

circos.clear()
dev.off()

cat(sprintf("\nPlot saved to: %s\n", opt$out))

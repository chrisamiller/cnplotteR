#!/usr/bin/env Rscript
## Command-line interface for cnplot. Run `Rscript cnplot.R --help` for
## options, and see README.md for input formats.

suppressPackageStartupMessages(library(optparse))

## Locate R/cnplot.R relative to this script so it can be run from anywhere.
get_script_dir <- function() {
    file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE),
                     value = TRUE)
    if (length(file_arg) == 0) {
        return(getwd())
    }
    return(dirname(normalizePath(sub("^--file=", "", file_arg[1]))))
}
source(file.path(get_script_dir(), "R", "cnplot.R"))

option_list <- list(
    make_option(c("-s", "--segments"), help = "Segment file (required)"),
    make_option(c("-o", "--output"), default = "cnplot.pdf",
                help = "Output PDF [default %default]"),
    make_option("--log2", action = "store_true", default = FALSE,
                help = "Segment values are log2 ratios, not copy number"),
    make_option("--purity", type = "double", default = 1,
                help = "Tumor purity, used to rescale CN [default %default]"),
    make_option(c("-e", "--entrypoints"),
                help = "Entrypoints file (chr, length, ploidy). Default: built-in hg38"),
    make_option("--sex", default = "male",
                help = "Sex for built-in hg38 entrypoints: male/female [default %default]"),
    make_option("--pages", default = "genome",
                help = paste("What to plot: 'genome' (one genome-wide page),",
                             "'chroms' (one page per chromosome), 'both',",
                             "or a region like chr8:120000000-135000000",
                             "[default %default]")),
    make_option(c("-t", "--tumor-windows"),
                help = "Tumor read-count window file (adds coverage tracks)"),
    make_option(c("-n", "--normal-windows"),
                help = "Normal read-count window file (adds coverage tracks)"),
    make_option(c("-c", "--corrected-windows"),
                help = "Per-window corrected copy number, drawn as points"),
    make_option(c("-g", "--gaps"), help = "BED file of assembly gaps to shade"),
    make_option("--highlights", help = "BED file of regions to highlight"),
    make_option("--annotations",
                help = "BED file of labels (chr, start, end, label)"),
    make_option("--gain", type = "double", default = 2.5,
                help = "CN above this is a gain [default %default]"),
    make_option("--loss", type = "double", default = 1.5,
                help = "CN below this is a loss [default %default]"),
    make_option("--ymin", type = "double", default = NULL, help = "Y-axis minimum"),
    make_option("--ymax", type = "double", default = NULL, help = "Y-axis maximum"),
    make_option("--min-width", type = "double", default = 3e6,
                help = "Widen genome-view segments narrower than this (bp) [default %default]"),
    make_option("--hide-neutral", action = "store_true", default = FALSE,
                help = "Don't draw copy-neutral segments"),
    make_option("--title", default = NULL, help = "Plot title"),
    make_option("--width", type = "double", default = 12,
                help = "PDF width in inches [default %default]"),
    make_option("--height", type = "double", default = 6,
                help = "PDF height in inches [default %default]")
)

parser <- OptionParser(usage = "%prog -s segments.tsv -o out.pdf [options]",
                       option_list = option_list)
opt <- parse_args(parser, convert_hyphens_to_underscores = TRUE)

if (is.null(opt$segments)) {
    print_help(parser)
    stop("--segments is required", call. = FALSE)
}

read_optional <- function(path, reader) {
    if (is.null(path)) {
        return(NULL)
    }
    return(reader(path))
}

segs <- read_segments(opt$segments,
                      value_type = if (opt$log2) "log2" else "cn",
                      purity = opt$purity)
entrypoints <- if (is.null(opt$entrypoints)) {
    get_hg38_entrypoints(opt$sex)
} else {
    read_entrypoints(opt$entrypoints)
}
validate_chromosomes(segs, entrypoints)

gaps <- read_optional(opt$gaps, read_regions)
highlights <- read_optional(opt$highlights, read_regions)
annotations <- read_optional(opt$annotations, read_regions)
corrected <- read_optional(opt$corrected_windows, read_windows)
tumor <- read_optional(opt$tumor_windows, read_windows)
normal <- read_optional(opt$normal_windows, read_windows)
if (xor(is.null(tumor), is.null(normal))) {
    stop("--tumor-windows and --normal-windows must be given together",
         call. = FALSE)
}

shared_args <- list(baseline = 2, gain_thresh = opt$gain,
                    loss_thresh = opt$loss, ymin = opt$ymin, ymax = opt$ymax,
                    show_neutral = !opt$hide_neutral, highlights = highlights,
                    annotations = annotations)

## Builds a chromosome page, with coverage tracks when window files exist.
build_chrom_page <- function(chr, xmin = NULL, xmax = NULL, title = NULL) {
    args <- c(list(segs = segs, chr = chr, entrypoints = entrypoints,
                   xmin = xmin, xmax = xmax, gaps = gaps,
                   corrected_windows = corrected, title = title),
              shared_args)
    if (is.null(tumor)) {
        return(do.call(plot_chromosome, args))
    }
    args$tumor_windows <- tumor
    args$normal_windows <- normal
    args$tumor_normal_ratio <- tn_ratio
    return(do.call(plot_chromosome_with_coverage, args))
}

if (!is.null(tumor)) {
    tn_ratio <- compute_tumor_normal_ratio(tumor, normal)
    message(sprintf("Tumor/normal depth ratio: %.3f", tn_ratio))
}

plots <- list()
if (opt$pages %in% c("genome", "both")) {
    plots <- c(plots, list(do.call(plot_genome,
                                   c(list(segs = segs,
                                          entrypoints = entrypoints,
                                          title = opt$title,
                                          min_width = opt$min_width),
                                     shared_args))))
}
if (opt$pages %in% c("chroms", "both")) {
    chroms <- entrypoints$chr[entrypoints$chr %in% segs$chr]
    plots <- c(plots, lapply(chroms, build_chrom_page))
}
if (!opt$pages %in% c("genome", "chroms", "both")) {
    region <- parse_region(opt$pages)
    plots <- list(build_chrom_page(region$chr, region$start, region$end,
                                   title = opt$title))
}

write_plots_pdf(plots, opt$output, width = opt$width, height = opt$height)
message("Wrote ", length(plots), " page(s) to ", opt$output)

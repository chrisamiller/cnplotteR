#!/usr/bin/env Rscript
## Command-line interface for cnplot. Run `Rscript cnplot.R --help` for
## options, and see README.md for input formats.

suppressPackageStartupMessages(library(optparse))

## Locate the R/ library relative to this script so it can be run from
## anywhere.
get_script_dir <- function() {
    file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE),
                     value = TRUE)
    if (length(file_arg) == 0) {
        return(getwd())
    }
    return(dirname(normalizePath(sub("^--file=", "", file_arg[1]))))
}
for (lib_file in list.files(file.path(get_script_dir(), "R"),
                            pattern = "\\.R$", full.names = TRUE)) {
    source(lib_file)
}

option_list <- list(
    make_option(c("-s", "--segments"),
                help = "Segment file: five-column or CNVkit .cns (required)"),
    make_option(c("-o", "--output"), default = "cnplot.pdf",
                help = "Output PDF [default %default]"),

    make_option("--view", default = "genome",
                help = paste("'genome' (one genome-wide page, segments only),",
                             "'chroms' (one page per chromosome, with",
                             "windows) or 'both' [default %default]")),
    make_option(c("-r", "--region"),
                help = paste("Plot one region instead: chr1:12345:98775,",
                             "chr1:12345-98775 or chr1")),
    make_option(c("-R", "--regions-bed"),
                help = "Plot each region in this BED file, one per page"),
    make_option("--pad", type = "double", default = 0,
                help = "bp to add on each side of plotted regions [default %default]"),

    make_option(c("-G", "--genome"), default = "hg38",
                help = paste("Genome build (hg18, hg19, b37, hg38, b38,",
                             "t2t-chm13, mm9, mm10, mm39) or a .genome file",
                             "of chr<TAB>length [default %default]")),
    make_option("--sample-sex",
                help = paste("male/M (X and Y expected at 1 copy) or female/F",
                             "(X at 2, chrY dropped); without it every",
                             "chromosome is expected at 2")),
    make_option("--male-reference", action = "store_true", default = FALSE,
                help = paste("The CNVkit reference was built with -y, so",
                             "log2 0 on X means 1 copy (by default CNVkit",
                             "log2 0 is 2 copies of X and 1 of Y)")),

    make_option("--value-type", default = "auto",
                help = "Five-column segment values: auto, cn or log2 [default %default]"),
    make_option("--log2", action = "store_true", default = FALSE,
                help = "Shorthand for --value-type log2"),
    make_option("--purity", type = "double", default = 1,
                help = "Tumor purity, used to rescale CN [default %default]"),

    make_option(c("-w", "--windows"),
                help = paste("Window/bin evidence: a CNVkit .cnr, one",
                             "read-count file, or tumor,normal read-count",
                             "files separated by a comma")),
    make_option(c("-c", "--corrected-windows"),
                help = "Per-window copy number (chr, start, CN), drawn as points"),
    make_option(c("-H", "--highlights"), help = "BED file of regions to highlight"),
    make_option(c("-a", "--annotations"),
                help = "BED file of labels (chr, start, end, label)"),
    make_option(c("-g", "--gaps"), help = "BED file of assembly gaps to shade"),

    make_option("--gain", type = "double", default = 2.5,
                help = "CN above this is a gain [default %default]"),
    make_option("--loss", type = "double", default = 1.5,
                help = "CN below this is a loss [default %default]"),
    make_option("--ymin", type = "double", default = NULL, help = "Y-axis minimum"),
    make_option("--ymax", type = "double", default = NULL, help = "Y-axis maximum"),
    make_option("--hide-neutral", action = "store_true", default = FALSE,
                help = "Don't draw copy-neutral segments"),
    make_option("--min-width", type = "double", default = 2e6,
                help = "Genome view: widen segments narrower than this (bp) [default %default]"),
    make_option("--widen-above", type = "double", default = 1e5,
                help = "Genome view: only widen segments at least this long (bp) [default %default]"),
    make_option("--max-points", type = "double", default = 5000,
                help = "Most window points drawn per page; more are binned [default %default]"),
    make_option("--title", default = NULL, help = "Plot title"),
    make_option("--width", type = "double", default = NULL,
                help = "PDF width in inches [default 10 for genome view, else 12]"),
    make_option("--height", type = "double", default = NULL,
                help = "PDF height in inches [default 3.5 for genome view, else 6]")
)

parser <- OptionParser(usage = "%prog -s segments.tsv -o out.pdf [options]",
                       option_list = option_list)
opt <- parse_args(parser, convert_hyphens_to_underscores = TRUE)

if (is.null(opt$segments)) {
    print_help(parser)
    stop("--segments is required", call. = FALSE)
}
if (!opt$view %in% c("genome", "chroms", "both")) {
    stop("--view must be genome, chroms or both", call. = FALSE)
}

windows <- if (is.null(opt$windows)) NULL else
    trimws(strsplit(opt$windows, ",", fixed = TRUE)[[1]])
ev <- load_evidence(opt$segments, windows = windows,
                    corrected_windows = opt$corrected_windows,
                    highlights = opt$highlights,
                    annotations = opt$annotations, gaps = opt$gaps,
                    genome = opt$genome, sample_sex = opt$sample_sex,
                    value_type = if (opt$log2) "log2" else opt$value_type,
                    purity = opt$purity,
                    male_reference = opt$male_reference)

regions <- NULL
if (!is.null(opt[["region"]]) || !is.null(opt$regions_bed)) {
    regions <- read_plot_regions(opt[["region"]], opt$regions_bed, ev$genome)
}

plots <- build_pages(ev, view = opt$view, regions = regions, pad = opt$pad,
                     title = opt$title, min_width = opt$min_width,
                     ignore_below = opt$widen_above,
                     max_points = opt$max_points, gain_thresh = opt$gain,
                     loss_thresh = opt$loss, ymin = opt$ymin,
                     ymax = opt$ymax, show_neutral = !opt$hide_neutral)

## A genome-only PDF is a wide strip; anything with chromosome pages needs
## room for the coverage tracks.
genome_only <- is.null(regions) && opt$view == "genome"
width <- if (is.null(opt$width)) (if (genome_only) 10 else 12) else opt$width
height <- if (is.null(opt$height)) (if (genome_only) 3.5 else 6) else
    opt$height

write_plots_pdf(plots, opt$output, width = width, height = height)
message("Wrote ", length(plots), " page(s) to ", opt$output)

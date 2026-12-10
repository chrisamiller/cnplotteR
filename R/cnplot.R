## cnplot: copy-number segment plotting with ggplot2.
##
## Source this file to get the functions; see cnplot.R for the command-line
## interface and README.md for input formats and examples.

suppressPackageStartupMessages({
    library(ggplot2)
    library(patchwork)
})


##=====================================================================
## Reference data
##=====================================================================

#' Built-in hg38 chromosome lengths
#'
#' @param sex "male" includes chrY with ploidy 1 and chrX with ploidy 1;
#'   "female" omits chrY and gives chrX ploidy 2.
#' @return data.frame with columns chr, length, ploidy.
get_hg38_entrypoints <- function(sex = c("male", "female")) {
    sex <- match.arg(sex)
    lengths <- c(
        chr1 = 248956422, chr2 = 242193529, chr3 = 198295559,
        chr4 = 190214555, chr5 = 181538259, chr6 = 170805979,
        chr7 = 159345973, chr8 = 145138636, chr9 = 138394717,
        chr10 = 133797422, chr11 = 135086622, chr12 = 133275309,
        chr13 = 114364328, chr14 = 107043718, chr15 = 101991189,
        chr16 = 90338345, chr17 = 83257441, chr18 = 80373285,
        chr19 = 58617616, chr20 = 64444167, chr21 = 46709983,
        chr22 = 50818468, chrX = 156040895, chrY = 57227415
    )
    entrypoints <- data.frame(chr = names(lengths), length = unname(lengths),
                              ploidy = 2, stringsAsFactors = FALSE)
    if (sex == "male") {
        entrypoints$ploidy[entrypoints$chr %in% c("chrX", "chrY")] <- 1
    } else {
        entrypoints <- entrypoints[entrypoints$chr != "chrY", ]
    }
    return(entrypoints)
}


##=====================================================================
## Input
##=====================================================================

#' Read an entrypoints file (chr, length, ploidy; tab-separated, no header)
read_entrypoints <- function(file) {
    entrypoints <- utils::read.table(file, sep = "\t", quote = "",
                                     comment.char = "#",
                                     colClasses = c("character", "numeric",
                                                    "numeric"),
                                     col.names = c("chr", "length", "ploidy"))
    return(entrypoints)
}

#' Add a cumulative genome offset column, in file order
add_offsets <- function(entrypoints) {
    entrypoints$offset <- c(0, cumsum(entrypoints$length)[-nrow(entrypoints)])
    return(entrypoints)
}

#' Convert log2 ratios to absolute copy number
log2_to_cn <- function(log2_ratio, ploidy = 2) {
    return(ploidy * 2^log2_ratio)
}

#' Rescale copy number to account for normal contamination
#'
#' A tumor fraction `purity` dilutes deviations from `ploidy` towards it,
#' so we stretch the observed deviation back out.
adjust_for_purity <- function(cn, purity = 1, ploidy = 2) {
    if (purity <= 0 || purity > 1) {
        stop("purity must be in (0, 1], got ", purity)
    }
    return(ploidy + (cn - ploidy) / purity)
}

#' Read a segment file
#'
#' Expects five tab-separated columns: chr, start, end, number of
#' bins/probes, and a value that is either copy number or log2 ratio.
#' A header line (first field "chrom"/"chr"/"Chr") is detected and skipped.
#'
#' @param value_type "cn" if column 5 is copy number, "log2" if log2 ratio.
#' @param purity tumor purity used to rescale copy number.
#' @param ploidy baseline ploidy used for log2 conversion and purity scaling.
#' @return data.frame with columns chr, start, end, nbins, cn.
read_segments <- function(file, value_type = c("cn", "log2"), purity = 1,
                          ploidy = 2) {
    value_type <- match.arg(value_type)
    first_line <- readLines(file, n = 1)
    first_field <- strsplit(first_line, "\t")[[1]][1]
    has_header <- tolower(first_field) %in% c("chrom", "chr", "chromosome")

    segs <- utils::read.table(file, sep = "\t", header = FALSE,
                              skip = if (has_header) 1 else 0,
                              comment.char = "#", stringsAsFactors = FALSE)
    if (ncol(segs) < 5) {
        stop("segment file must have at least 5 columns, found ", ncol(segs))
    }
    segs <- segs[, 1:5]
    names(segs) <- c("chr", "start", "end", "nbins", "value")
    segs$chr <- as.character(segs$chr)

    if (value_type == "log2") {
        segs$cn <- log2_to_cn(segs$value, ploidy)
    } else {
        segs$cn <- segs$value
    }
    segs$cn <- adjust_for_purity(segs$cn, purity, ploidy)
    segs$value <- NULL
    return(segs)
}

#' Read a BED-like region file (chr, start, end, [label], [extra...])
#'
#' Used for gaps, highlighted regions and annotation labels.
read_regions <- function(file) {
    regions <- utils::read.table(file, sep = "\t", header = FALSE,
                                 comment.char = "#", quote = "",
                                 stringsAsFactors = FALSE)
    col_names <- c("chr", "start", "end", "label")
    names(regions)[seq_len(min(4, ncol(regions)))] <-
        col_names[seq_len(min(4, ncol(regions)))]
    regions$chr <- as.character(regions$chr)
    return(regions)
}

#' Read a read-count window file
#'
#' Window files have a header; the first column is chromosome, the second is
#' window start, and every remaining column is a count (e.g. one per library)
#' that is summed into a single value.
#'
#' @return data.frame with columns chr, start, value.
read_windows <- function(file) {
    winds <- data.table::fread(file, sep = "\t", header = TRUE,
                               data.table = FALSE)
    if (ncol(winds) < 3) {
        stop("window file must have at least 3 columns: ", file)
    }
    value <- if (ncol(winds) > 3) {
        rowSums(winds[, 3:ncol(winds), drop = FALSE])
    } else {
        winds[[3]]
    }
    winds <- data.frame(chr = as.character(winds[[1]]), start = winds[[2]],
                        value = suppressWarnings(as.numeric(value)),
                        stringsAsFactors = FALSE)
    winds <- winds[is.finite(winds$value), ]
    return(winds)
}

#' Parse a region string like "chr1:1000-2000" (or just "chr1")
parse_region <- function(region) {
    parts <- strsplit(region, ":", fixed = TRUE)[[1]]
    if (length(parts) == 1) {
        return(list(chr = parts[1], start = NULL, end = NULL))
    }
    coords <- suppressWarnings(as.numeric(
        strsplit(gsub(",", "", parts[2]), "-", fixed = TRUE)[[1]]))
    if (length(coords) != 2 || any(is.na(coords)) || coords[1] > coords[2]) {
        stop("could not parse region '", region, "'; expected chr:start-end")
    }
    return(list(chr = parts[1], start = coords[1], end = coords[2]))
}


##=====================================================================
## Data manipulation
##=====================================================================

#' Stop with a helpful message if any segment chromosome lacks an entrypoint
validate_chromosomes <- function(segs, entrypoints) {
    missing_chrs <- setdiff(unique(segs$chr), entrypoints$chr)
    if (length(missing_chrs) > 0) {
        stop("no entrypoint found for chromosome(s) ",
             paste(missing_chrs, collapse = ", "),
             " in segment file. Check chromosome naming (chr1 vs 1), ",
             "or whether male entrypoints are needed.", call. = FALSE)
    }
    return(invisible(TRUE))
}

#' Label each copy-number value as gain, loss or neutral
classify_cn <- function(cn, gain_thresh = 2.5, loss_thresh = 1.5) {
    cn_class <- ifelse(cn > gain_thresh, "gain",
                       ifelse(cn < loss_thresh, "loss", "neutral"))
    return(factor(cn_class, levels = c("gain", "loss", "neutral")))
}

#' Keep features (segments, windows, regions) overlapping chr:xmin-xmax
subset_region <- function(df, chr, xmin = NULL, xmax = NULL) {
    keep <- df$chr == chr
    end_col <- if ("end" %in% names(df)) df$end else df$start
    if (!is.null(xmin)) {
        keep <- keep & end_col >= xmin
    }
    if (!is.null(xmax)) {
        keep <- keep & df$start <= xmax
    }
    return(df[keep, , drop = FALSE])
}

#' Add genome-wide coordinates (gstart, gend) using chromosome offsets
add_genome_coords <- function(df, entrypoints) {
    if (!"offset" %in% names(entrypoints)) {
        entrypoints <- add_offsets(entrypoints)
    }
    offsets <- entrypoints$offset[match(df$chr, entrypoints$chr)]
    df$gstart <- df$start + offsets
    df$gend <- (if ("end" %in% names(df)) df$end else df$start) + offsets
    return(df)
}

#' Widen features narrower than `min_width` around their midpoint
#'
#' On a genome-wide plot, a focal 50 kb amplification is far below one pixel
#' wide; widening it keeps it visible.
widen_small_features <- function(df, min_width, start_col = "gstart",
                                 end_col = "gend") {
    if (is.null(min_width) || min_width <= 0 || nrow(df) == 0) {
        return(df)
    }
    narrow <- (df[[end_col]] - df[[start_col]]) < min_width
    mid <- (df[[start_col]][narrow] + df[[end_col]][narrow]) / 2
    df[[start_col]][narrow] <- mid - min_width / 2
    df[[end_col]][narrow] <- mid + min_width / 2
    return(df)
}

#' Sort segments so neutral ones are drawn first, underneath
#'
#' Widened neutral segments would otherwise paint over adjacent focal
#' gains and losses.
order_for_drawing <- function(segs) {
    return(segs[order(segs$cn_class != "neutral"), , drop = FALSE])
}

#' Ratio of total tumor reads to total normal reads, for depth normalization
compute_tumor_normal_ratio <- function(tumor_winds, normal_winds) {
    return(sum(tumor_winds$value) / sum(normal_winds$value))
}

#' Default y-limits: just beyond the data, always including the baseline
compute_ylim <- function(cn, baseline = 2, ymin = NULL, ymax = NULL) {
    if (is.null(ymin)) {
        ymin <- min(c(cn, baseline)) * 0.9
    }
    if (is.null(ymax)) {
        ymax <- max(c(cn, baseline)) * 1.1
    }
    return(c(ymin, ymax))
}


##=====================================================================
## Plotting
##=====================================================================

#' Shared theme for all cnplot panels
theme_cnplot <- function(base_size = 11) {
    return(theme_bw(base_size = base_size) +
           theme(panel.grid.minor = element_blank(),
                 panel.grid.major = element_line(color = "grey85",
                                                 linetype = "dotted"),
                 legend.position = "none",
                 plot.title = element_text(hjust = 0.5)))
}

cn_colors <- function(gain_color, loss_color, neutral_color) {
    return(c(gain = gain_color, loss = loss_color, neutral = neutral_color))
}

#' Format base-pair positions as megabases for axis labels
label_mb <- function(x) {
    return(format(x / 1e6, trim = TRUE, scientific = FALSE))
}

#' Build gene/region label layers that point at the segment beneath them
#'
#' Labels sit near the top (or bottom) of the panel with a leader line to the
#' height of the segment under the region's midpoint. ggrepel is used when
#' available to keep labels from colliding.
build_annotation_layers <- function(annos, segs, ylim, top = TRUE,
                                    x_col = "start", baseline = 2) {
    if (is.null(annos) || nrow(annos) == 0) {
        return(list())
    }
    annos$mid <- (annos$start + annos$end) / 2
    annos$xplot <- if (x_col == "gstart") annos$gmid else annos$mid
    annos$ytip <- vapply(seq_len(nrow(annos)), function(i) {
        hits <- segs$cn[segs$chr == annos$chr[i] & segs$start <= annos$mid[i] &
                        segs$end >= annos$mid[i]]
        if (length(hits) == 0) {
            return(baseline)
        }
        return(if (top) max(hits) else min(hits))
    }, numeric(1))
    annos$ytip <- pmin(pmax(annos$ytip, ylim[1]), ylim[2])
    annos$ylabel <- if (top) ylim[1] + 0.9 * diff(ylim) else
        ylim[1] + 0.1 * diff(ylim)

    if (requireNamespace("ggrepel", quietly = TRUE)) {
        return(list(ggrepel::geom_text_repel(
            data = annos,
            aes(x = .data$xplot, y = .data$ytip, label = .data$label),
            nudge_y = annos$ylabel - annos$ytip, direction = "x",
            size = 2.8, fontface = "italic", segment.color = "grey30",
            min.segment.length = 0, inherit.aes = FALSE)))
    }
    return(list(
        geom_segment(data = annos,
                     aes(x = .data$xplot, xend = .data$xplot,
                         y = .data$ytip, yend = .data$ylabel),
                     color = "grey30", inherit.aes = FALSE),
        geom_text(data = annos,
                  aes(x = .data$xplot, y = .data$ylabel, label = .data$label),
                  vjust = if (top) -0.3 else 1.3, size = 2.8,
                  fontface = "italic", inherit.aes = FALSE)))
}

#' Genome-wide copy-number plot
#'
#' Segments are drawn as bars from the baseline to their copy number,
#' colored by gain/loss status, with chromosomes laid end to end.
#'
#' @param segs output of read_segments().
#' @param entrypoints chromosome lengths; also determines chromosome order.
#'   Chromosomes absent from `segs` are still shown (empty).
#' @param min_width widen segments narrower than this (bp) so they remain
#'   visible; NULL disables.
#' @param show_neutral draw segments between the thresholds in grey.
#' @param highlights,annotations optional data.frames from read_regions().
#' @return a ggplot object.
plot_genome <- function(segs, entrypoints, title = NULL, baseline = 2,
                        gain_thresh = 2.5, loss_thresh = 1.5,
                        ymin = NULL, ymax = NULL, show_neutral = TRUE,
                        min_width = 3e6, gain_color = "indianred4",
                        loss_color = "blue", neutral_color = "grey60",
                        highlights = NULL, annotations = NULL,
                        ylab = "Copy Number") {
    validate_chromosomes(segs, entrypoints)
    entrypoints <- add_offsets(entrypoints)
    ylim <- compute_ylim(segs$cn, baseline, ymin, ymax)

    segs$cn_class <- classify_cn(segs$cn, gain_thresh, loss_thresh)
    if (!show_neutral) {
        segs <- segs[segs$cn_class != "neutral", ]
    }
    segs <- order_for_drawing(segs)
    segs <- add_genome_coords(segs, entrypoints)
    segs <- widen_small_features(segs, min_width)
    ## Squish rather than drop off-scale segments so deep losses and high
    ## amplifications still show up at the panel edge.
    segs$cn_plot <- pmin(pmax(segs$cn, ylim[1]), ylim[2])

    entrypoints$mid <- entrypoints$offset + entrypoints$length / 2
    entrypoints$end <- entrypoints$offset + entrypoints$length
    ## Alternate background shading makes chromosome boundaries readable
    ## without a forest of vertical lines.
    stripes <- entrypoints[seq(2, nrow(entrypoints), by = 2), , drop = FALSE]

    p <- ggplot() +
        geom_rect(data = stripes,
                  aes(xmin = .data$offset, xmax = .data$end,
                      ymin = -Inf, ymax = Inf),
                  fill = "grey95")

    if (!is.null(highlights) && nrow(highlights) > 0) {
        highlights <- highlights[highlights$chr %in% entrypoints$chr, ]
        highlights <- add_genome_coords(highlights, entrypoints)
        highlights <- widen_small_features(highlights, min_width)
        p <- p + geom_rect(data = highlights,
                           aes(xmin = .data$gstart, xmax = .data$gend,
                               ymin = -Inf, ymax = Inf),
                           fill = "gold", alpha = 0.6)
    }

    p <- p +
        geom_hline(yintercept = baseline, color = "grey25") +
        geom_rect(data = segs,
                  aes(xmin = .data$gstart, xmax = .data$gend,
                      ymin = baseline, ymax = .data$cn_plot,
                      fill = .data$cn_class)) +
        geom_vline(xintercept = c(0, entrypoints$end), color = "grey75",
                   linewidth = 0.3)

    if (!is.null(annotations) && nrow(annotations) > 0) {
        annotations <- annotations[annotations$chr %in% entrypoints$chr, ]
        annotations <- add_genome_coords(annotations, entrypoints)
        annotations$gmid <- (annotations$gstart + annotations$gend) / 2
        p <- p + build_annotation_layers(annotations, segs, ylim,
                                         x_col = "gstart", baseline = baseline)
    }

    p <- p +
        scale_fill_manual(values = cn_colors(gain_color, loss_color,
                                             neutral_color), drop = FALSE) +
        scale_x_continuous(breaks = entrypoints$mid,
                           labels = sub("^chr", "", entrypoints$chr),
                           expand = c(0, 0)) +
        coord_cartesian(ylim = ylim) +
        labs(x = NULL, y = ylab, title = title) +
        theme_cnplot() +
        theme(panel.grid.major.x = element_blank(),
              axis.ticks.x = element_blank())
    return(p)
}

#' Single-chromosome (or sub-region) copy-number plot
#'
#' Segments are drawn as horizontal lines at their copy number. Optional
#' layers: gap regions (grey), highlighted regions (gold), corrected
#' per-window copy-number points, and gene/region labels.
#'
#' @param chr chromosome to plot.
#' @param xmin,xmax optional region bounds in bp; default is the whole
#'   chromosome.
#' @param corrected_windows data.frame (chr, start, value) of per-window
#'   copy number estimates, from read_windows().
#' @param min_width widen segments narrower than this (bp); defaults to
#'   1/400 of the plotted span so short segments are not invisible.
#' @return a ggplot object.
plot_chromosome <- function(segs, chr, entrypoints, xmin = NULL, xmax = NULL,
                            title = NULL, baseline = 2, gain_thresh = 2.5,
                            loss_thresh = 1.5, ymin = NULL, ymax = NULL,
                            show_neutral = TRUE, gain_color = "indianred4",
                            loss_color = "blue", neutral_color = "grey60",
                            gaps = NULL, highlights = NULL,
                            corrected_windows = NULL, annotations = NULL,
                            min_width = NULL, ylab = "Copy Number") {
    validate_chromosomes(segs, entrypoints)
    if (!chr %in% entrypoints$chr) {
        stop("chromosome ", chr, " not found in entrypoints")
    }
    chr_length <- entrypoints$length[entrypoints$chr == chr]
    xlim <- c(if (is.null(xmin)) 1 else xmin,
              if (is.null(xmax)) chr_length else xmax)

    segs <- subset_region(segs, chr, xlim[1], xlim[2])
    ylim <- compute_ylim(segs$cn, baseline, ymin, ymax)
    segs$cn_class <- classify_cn(segs$cn, gain_thresh, loss_thresh)
    if (!show_neutral) {
        segs <- segs[segs$cn_class != "neutral", ]
    }
    segs$cn_plot <- pmin(pmax(segs$cn, ylim[1]), ylim[2])
    if (is.null(min_width)) {
        min_width <- diff(xlim) / 400
    }
    segs_drawn <- widen_small_features(order_for_drawing(segs), min_width,
                                       start_col = "start", end_col = "end")

    p <- ggplot() +
        layer_regions(gaps, chr, xlim, fill = "grey80") +
        layer_regions(highlights, chr, xlim, fill = "gold", alpha = 0.6) +
        geom_hline(yintercept = baseline, color = "grey25")

    if (!is.null(corrected_windows)) {
        winds <- subset_region(corrected_windows, chr, xlim[1], xlim[2])
        winds$value <- pmin(pmax(winds$value, ylim[1]), ylim[2])
        p <- p + geom_point(data = winds, aes(x = .data$start, y = .data$value),
                            color = "black", alpha = 0.3, size = 0.8,
                            stroke = 0)
    }

    p <- p +
        geom_segment(data = segs_drawn,
                     aes(x = .data$start, xend = .data$end,
                         y = .data$cn_plot, yend = .data$cn_plot,
                         color = .data$cn_class),
                     linewidth = 1.2, lineend = "butt") +
        build_annotation_layers(subset_region(annotations, chr, xlim[1],
                                              xlim[2]),
                                segs, ylim, baseline = baseline) +
        scale_color_manual(values = cn_colors(gain_color, loss_color,
                                              neutral_color), drop = FALSE) +
        scale_x_continuous(labels = label_mb, expand = c(0.01, 0)) +
        coord_cartesian(xlim = xlim, ylim = ylim) +
        labs(x = paste(chr, "position (Mb)"), y = ylab,
             title = if (is.null(title)) chr else title) +
        theme_cnplot()
    return(p)
}

#' Shaded rectangles for regions (gaps, highlights) on one chromosome
layer_regions <- function(regions, chr, xlim, fill, alpha = 1) {
    if (is.null(regions)) {
        return(NULL)
    }
    regions <- subset_region(regions, chr, xlim[1], xlim[2])
    if (nrow(regions) == 0) {
        return(NULL)
    }
    return(geom_rect(data = regions,
                     aes(xmin = .data$start, xmax = .data$end,
                         ymin = -Inf, ymax = Inf),
                     fill = fill, alpha = alpha, inherit.aes = FALSE))
}

#' Read-depth track for one chromosome region, drawn as bars per window
plot_coverage_track <- function(windows, chr, xlim, ymax, ylab,
                                fill = "darkgreen", gaps = NULL,
                                scale_factor = 1, xlab = NULL) {
    winds <- subset_region(windows, chr, xlim[1], xlim[2])
    winds$value <- winds$value / scale_factor
    ## Window size is inferred from spacing because window files store
    ## only start positions.
    window_size <- if (nrow(winds) > 1) {
        stats::median(diff(sort(winds$start)))
    } else {
        1
    }
    p <- ggplot() +
        layer_regions(gaps, chr, xlim, fill = "grey80") +
        geom_rect(data = winds,
                  aes(xmin = .data$start, xmax = .data$start + window_size,
                      ymin = 0, ymax = .data$value),
                  fill = fill) +
        scale_x_continuous(labels = if (is.null(xlab)) NULL else label_mb,
                           expand = c(0.01, 0)) +
        coord_cartesian(xlim = xlim, ylim = c(0, ymax)) +
        labs(x = xlab, y = ylab) +
        theme_cnplot(base_size = 9)
    return(p)
}

#' Chromosome copy-number plot stacked above normal and tumor depth tracks
#'
#' @param tumor_windows,normal_windows data.frames from read_windows().
#' @param tumor_normal_ratio divisor applied to tumor depth so both tracks
#'   share a scale; computed from the supplied windows if NULL.
#' @param ... passed to plot_chromosome().
#' @return a patchwork object.
plot_chromosome_with_coverage <- function(segs, chr, entrypoints,
                                          tumor_windows, normal_windows,
                                          xmin = NULL, xmax = NULL,
                                          tumor_normal_ratio = NULL,
                                          gaps = NULL, ...) {
    chr_length <- entrypoints$length[entrypoints$chr == chr]
    xlim <- c(if (is.null(xmin)) 1 else xmin,
              if (is.null(xmax)) chr_length else xmax)
    if (is.null(tumor_normal_ratio)) {
        tumor_normal_ratio <- compute_tumor_normal_ratio(tumor_windows,
                                                         normal_windows)
    }

    ## The position axis moves to the bottom track.
    cn_panel <- plot_chromosome(segs, chr, entrypoints, xmin = xlim[1],
                                xmax = xlim[2], gaps = gaps, ...) +
        theme(axis.title.x = element_blank(), axis.text.x = element_blank())
    tumor_sub <- subset_region(tumor_windows, chr, xlim[1], xlim[2])
    normal_sub <- subset_region(normal_windows, chr, xlim[1], xlim[2])
    depths <- c(tumor_sub$value / tumor_normal_ratio, normal_sub$value)
    ## Use the 99th percentile so a few pileups in repeats don't flatten
    ## the rest of the track.
    depth_max <- if (length(depths) > 0) {
        stats::quantile(depths, 0.99, names = FALSE)
    } else {
        1
    }

    normal_panel <- plot_coverage_track(normal_windows, chr, xlim, depth_max,
                                        "Normal\ncoverage",
                                        fill = "darkgreen", gaps = gaps)
    tumor_panel <- plot_coverage_track(tumor_windows, chr, xlim, depth_max,
                                       "Tumor\ncoverage", fill = "sienna4",
                                       gaps = gaps,
                                       scale_factor = tumor_normal_ratio,
                                       xlab = paste(chr, "position (Mb)"))
    combined <- cn_panel / normal_panel / tumor_panel +
        plot_layout(heights = c(4, 1, 1))
    return(combined)
}

#' Write a list of plots to a multi-page PDF, one plot per page
write_plots_pdf <- function(plots, file, width = 12, height = 6) {
    grDevices::pdf(file, width = width, height = height)
    on.exit(grDevices::dev.off())
    for (p in plots) {
        print(p)
    }
    return(invisible(file))
}

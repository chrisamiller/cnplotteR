## ggplot2 builders for the genome-wide and chromosome/region views.

suppressPackageStartupMessages({
    library(ggplot2)
    library(patchwork)
})


##=====================================================================
## Shared pieces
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
    return(format(x / 1e6, trim = TRUE, scientific = FALSE, big.mark = ","))
}

#' Format a region as "chr1:1,000-2,000" for page titles
format_region <- function(chr, start, end) {
    return(sprintf("%s:%s-%s", chr,
                   format(start, big.mark = ",", scientific = FALSE,
                          trim = TRUE),
                   format(end, big.mark = ",", scientific = FALSE,
                          trim = TRUE)))
}

#' Prepare segments for drawing: classify, filter, and clamp to the y-limits
#'
#' Off-scale segments are squished rather than dropped so deep losses and
#' high amplifications still show up at the panel edge.
#'
#' @param expected each segment's expected copy number (one value or one
#'   per row).
prepare_segments <- function(segs, ylim, gain_thresh, loss_thresh,
                             show_neutral, expected = 2, baseline = 2) {
    ## The thresholds are written for the baseline; shifting by each
    ## chromosome's expected copy number keeps the same margin on haploid
    ## chromosomes, so a male's single X reads as neutral.
    segs$cn_class <- classify_cn(segs$cn - expected + baseline, gain_thresh,
                                 loss_thresh)
    if (!show_neutral) {
        segs <- segs[segs$cn_class != "neutral", , drop = FALSE]
    }
    segs$cn_plot <- pmin(pmax(segs$cn, ylim[1]), ylim[2])
    return(order_for_drawing(segs))
}

#' Build gene/region label layers that point at the segment beneath them
#'
#' Labels sit near the top of the panel with a leader line to the height of
#' the segment under the region's midpoint. ggrepel is used when available
#' to keep labels from colliding.
build_annotation_layers <- function(annos, segs, ylim, top = TRUE,
                                    x_col = "start", baseline = 2) {
    if (is.null(annos) || nrow(annos) == 0) {
        return(list())
    }
    if (!"label" %in% names(annos)) {
        annos$label <- format_region(annos$chr, annos$start, annos$end)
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

#' Shaded rectangles for regions (gaps, highlights) on one chromosome
layer_regions <- function(regions, chr, xlim, fill, alpha = 1) {
    regions <- subset_region(regions, chr, xlim[1], xlim[2])
    if (is.null(regions) || nrow(regions) == 0) {
        return(NULL)
    }
    return(geom_rect(data = regions,
                     aes(xmin = .data$start, xmax = .data$end,
                         ymin = -Inf, ymax = Inf),
                     fill = fill, alpha = alpha, inherit.aes = FALSE))
}


##=====================================================================
## Genome view
##=====================================================================

#' Genome-wide copy-number plot
#'
#' Segments are drawn as bars from the baseline to their copy number,
#' colored by gain/loss status, with chromosomes laid end to end. This view
#' shows segments only; per-window evidence is too dense to read at this
#' scale.
#'
#' @param segs output of read_segments().
#' @param genome chromosome lengths (see load_genome()); also sets
#'   chromosome order. Chromosomes absent from `segs` are still shown.
#' @param min_width widen segments narrower than this (bp) so they remain
#'   visible; NULL or 0 disables.
#' @param ignore_below segments shorter than this are not widened.
#' @param show_neutral draw segments between the thresholds in grey.
#' @param highlights,annotations optional data.frames from read_regions().
#' @return a ggplot object.
plot_genome <- function(segs, genome, title = NULL, baseline = 2,
                        gain_thresh = 2.5, loss_thresh = 1.5,
                        ymin = NULL, ymax = NULL, show_neutral = TRUE,
                        min_width = 2e6, ignore_below = 1e5,
                        gain_color = "red", loss_color = "blue",
                        neutral_color = "grey70", highlights = NULL,
                        annotations = NULL, ylab = "Copy Number") {
    validate_chromosomes(segs, genome)
    genome <- add_offsets(genome)
    genome$expected <- expected_cn_for(genome$chr, genome, baseline)
    segs$expected <- expected_cn_for(segs$chr, genome, baseline)
    ylim <- compute_ylim(c(segs$cn, genome$expected), baseline, ymin, ymax)

    segs <- prepare_segments(segs, ylim, gain_thresh, loss_thresh,
                             show_neutral, segs$expected, baseline)
    segs <- add_genome_coords(segs, genome)
    segs <- widen_small_features(segs, min_width, ignore_below = ignore_below)

    genome$mid <- genome$offset + genome$length / 2
    genome$end <- genome$offset + genome$length
    ## Alternate background shading makes chromosome boundaries readable
    ## without a forest of vertical lines.
    stripes <- genome[seq(2, nrow(genome), by = 2), , drop = FALSE]

    p <- ggplot() +
        geom_rect(data = stripes,
                  aes(xmin = .data$offset, xmax = .data$end,
                      ymin = -Inf, ymax = Inf),
                  fill = "grey97")

    highlights <- subset_to_genome(highlights, genome)
    if (!is.null(highlights) && nrow(highlights) > 0) {
        highlights <- add_genome_coords(highlights, genome)
        highlights <- widen_small_features(highlights, min_width)
        p <- p + geom_rect(data = highlights,
                           aes(xmin = .data$gstart, xmax = .data$gend,
                               ymin = -Inf, ymax = Inf),
                           fill = "gold", alpha = 0.6)
    }

    p <- p +
        geom_segment(data = genome,
                     aes(x = .data$offset, xend = .data$end,
                         y = .data$expected, yend = .data$expected),
                     color = "grey25") +
        geom_rect(data = segs,
                  aes(xmin = .data$gstart, xmax = .data$gend,
                      ymin = .data$expected, ymax = .data$cn_plot,
                      fill = .data$cn_class)) +
        geom_vline(xintercept = c(0, genome$end), color = "grey75",
                   linewidth = 0.3)

    annotations <- subset_to_genome(annotations, genome)
    if (!is.null(annotations) && nrow(annotations) > 0) {
        annotations <- add_genome_coords(annotations, genome)
        annotations$gmid <- (annotations$gstart + annotations$gend) / 2
        p <- p + build_annotation_layers(annotations, segs, ylim,
                                         x_col = "gstart", baseline = baseline)
    }

    p <- p +
        scale_fill_manual(values = cn_colors(gain_color, loss_color,
                                             neutral_color), drop = FALSE) +
        scale_x_continuous(breaks = genome$mid,
                           labels = sub("^chr", "", genome$chr),
                           expand = c(0, 0)) +
        coord_cartesian(ylim = ylim) +
        labs(x = NULL, y = ylab, title = title) +
        theme_cnplot() +
        theme(panel.grid.major.x = element_blank(),
              axis.ticks.x = element_blank())
    return(p)
}


##=====================================================================
## Chromosome / region view
##=====================================================================

#' Resolve region bounds, defaulting to the whole chromosome
region_xlim <- function(chr, genome, xmin = NULL, xmax = NULL) {
    if (!chr %in% genome$chr) {
        stop("chromosome ", chr, " not found in the genome", call. = FALSE)
    }
    chr_length <- genome$length[genome$chr == chr]
    return(c(if (is.null(xmin)) 1 else xmin,
             if (is.null(xmax)) chr_length else xmax))
}

#' Single-chromosome (or sub-region) copy-number plot
#'
#' Segments are drawn as horizontal lines at their copy number, over
#' optional per-window copy-number points, gap regions (grey) and
#' highlighted regions (gold), with gene/region labels on top.
#'
#' @param chr chromosome to plot.
#' @param xmin,xmax optional region bounds in bp; default is the whole
#'   chromosome.
#' @param cn_points data.frame (chr, start, cn) of per-window copy number,
#'   e.g. CNVkit bins or windows_to_cn() output.
#' @param max_points thin cn_points to at most this many per page; NULL
#'   draws every point.
#' @param min_width widen segments narrower than this (bp); defaults to
#'   1/400 of the plotted span so short segments are not invisible.
#' @return a ggplot object.
plot_chromosome <- function(segs, chr, genome, xmin = NULL, xmax = NULL,
                            title = NULL, baseline = 2, gain_thresh = 2.5,
                            loss_thresh = 1.5, ymin = NULL, ymax = NULL,
                            show_neutral = TRUE, gain_color = "darkred",
                            loss_color = "blue3", neutral_color = "grey15",
                            gaps = NULL, highlights = NULL, cn_points = NULL,
                            max_points = 5000, annotations = NULL,
                            min_width = NULL, ylab = "Copy Number") {
    validate_chromosomes(segs, genome)
    xlim <- region_xlim(chr, genome, xmin, xmax)

    segs <- subset_region(segs, chr, xlim[1], xlim[2])
    points <- subset_region(cn_points, chr, xlim[1], xlim[2])
    has_points <- !is.null(points) && nrow(points) > 0
    ## the bulk of the bins should be visible, but a few wild outliers
    ## shouldn't flatten everything else
    point_range <- if (has_points) {
        stats::quantile(points$cn, c(0.01, 0.99), names = FALSE)
    } else {
        NULL
    }
    chr_baseline <- expected_cn_for(chr, genome, baseline)
    ## A fixed 0-4 floor keeps chromosome pages comparable; only
    ## high-level gains stretch the axis.
    ylim <- compute_ylim(c(segs$cn, point_range), chr_baseline, ymin, ymax,
                         min_range = c(0, 4))
    segs <- prepare_segments(segs, ylim, gain_thresh, loss_thresh,
                             show_neutral, chr_baseline, baseline)
    if (is.null(min_width)) {
        min_width <- diff(xlim) / 400
    }
    segs_drawn <- widen_small_features(segs, min_width, start_col = "start",
                                       end_col = "end")

    p <- ggplot() +
        layer_regions(gaps, chr, xlim, fill = "grey80") +
        layer_regions(highlights, chr, xlim, fill = "gold", alpha = 0.6) +
        geom_hline(yintercept = chr_baseline, color = "grey25")

    if (has_points) {
        points <- thin_points(points, max_points)
        points$cn <- pmin(pmax(points$cn, ylim[1]), ylim[2])
        p <- p + geom_point(data = points, aes(x = .data$start, y = .data$cn),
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
                                segs, ylim, baseline = chr_baseline) +
        scale_color_manual(values = cn_colors(gain_color, loss_color,
                                              neutral_color), drop = FALSE) +
        scale_x_continuous(labels = label_mb, expand = c(0.01, 0)) +
        coord_cartesian(xlim = xlim, ylim = ylim) +
        labs(x = paste(chr, "position (Mb)"), y = ylab,
             title = if (is.null(title)) chr else title) +
        theme_cnplot()
    return(p)
}

#' Read-depth track for one region, drawn as a bar per window
#'
#' @param track list(windows, label, fill, scale_factor), as made by
#'   load_evidence().
plot_coverage_track <- function(track, chr, xlim, ymax, gaps = NULL,
                                xlab = NULL) {
    winds <- subset_region(track$windows, chr, xlim[1], xlim[2])
    winds$value <- winds$value / track$scale_factor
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
                  fill = track$fill) +
        scale_x_continuous(labels = if (is.null(xlab)) NULL else label_mb,
                           expand = c(0.01, 0)) +
        coord_cartesian(xlim = xlim, ylim = c(0, ymax)) +
        labs(x = xlab, y = track$label) +
        theme_cnplot(base_size = 9)
    return(p)
}

#' Chromosome copy-number plot stacked above read-depth tracks
#'
#' All tracks share one y-scale so normal and (library-size-scaled) tumor
#' depth can be compared by eye.
#'
#' @param tracks list of coverage tracks (see plot_coverage_track()).
#' @param ... passed to plot_chromosome().
#' @return a patchwork object, or a plain ggplot when `tracks` is empty.
plot_chromosome_with_tracks <- function(segs, chr, genome, tracks,
                                        xmin = NULL, xmax = NULL,
                                        gaps = NULL, ...) {
    if (length(tracks) == 0) {
        return(plot_chromosome(segs, chr, genome, xmin = xmin, xmax = xmax,
                               gaps = gaps, ...))
    }
    xlim <- region_xlim(chr, genome, xmin, xmax)

    ## The position axis moves to the bottom track.
    cn_panel <- plot_chromosome(segs, chr, genome, xmin = xlim[1],
                                xmax = xlim[2], gaps = gaps, ...) +
        theme(axis.title.x = element_blank(), axis.text.x = element_blank())

    depths <- unlist(lapply(tracks, function(track) {
        sub <- subset_region(track$windows, chr, xlim[1], xlim[2])
        return(sub$value / track$scale_factor)
    }))
    ## Use the 99th percentile so a few pileups in repeats don't flatten
    ## the rest of the track.
    depth_max <- if (length(depths) > 0 && any(depths > 0)) {
        stats::quantile(depths, 0.99, names = FALSE)
    } else {
        1
    }

    panels <- lapply(seq_along(tracks), function(i) {
        is_last <- i == length(tracks)
        return(plot_coverage_track(tracks[[i]], chr, xlim, depth_max,
                                   gaps = gaps,
                                   xlab = if (is_last) paste(chr,
                                                             "position (Mb)")))
    })
    combined <- wrap_plots(c(list(cn_panel), panels), ncol = 1,
                           heights = c(4, rep(1, length(panels))))
    return(combined)
}


##=====================================================================
## Output
##=====================================================================

#' Write a list of plots to a multi-page PDF, one plot per page
write_plots_pdf <- function(plots, file, width = 12, height = 6) {
    grDevices::pdf(file, width = width, height = height)
    on.exit(grDevices::dev.off())
    for (p in plots) {
        print(p)
    }
    return(invisible(file))
}

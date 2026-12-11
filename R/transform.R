## Data manipulation shared by the genome and chromosome views.


##=====================================================================
## Chromosome bookkeeping
##=====================================================================

#' Stop with a helpful message if any feature's chromosome isn't in the genome
validate_chromosomes <- function(df, genome) {
    missing_chrs <- setdiff(unique(df$chr), genome$chr)
    if (length(missing_chrs) > 0) {
        stop("chromosome(s) not in the genome: ",
             paste(missing_chrs, collapse = ", "),
             ". Check chromosome naming (chr1 vs 1) or the --genome choice.",
             call. = FALSE)
    }
    return(invisible(TRUE))
}

#' Match a table's chromosome naming (chr1 vs 1) to the genome's
#'
#' Applied only when none of the names match as given, so mixed files are
#' left alone.
harmonize_chr_names <- function(df, genome) {
    if (is.null(df) || nrow(df) == 0 || any(df$chr %in% genome$chr)) {
        return(df)
    }
    for (candidate in list(sub("^chr", "", df$chr), paste0("chr", df$chr))) {
        if (any(candidate %in% genome$chr)) {
            df$chr <- candidate
            return(df)
        }
    }
    return(df)
}

#' Drop features on chromosomes the genome doesn't have, saying so
#'
#' Built-in genomes omit alt contigs and chrM, which CNVkit output often
#' includes; those rows are dropped rather than treated as errors.
drop_unknown_chromosomes <- function(df, genome, what = "features") {
    if (is.null(df)) {
        return(NULL)
    }
    unknown <- !df$chr %in% genome$chr
    if (any(unknown)) {
        message(sprintf("Dropping %d %s on chromosomes not in the genome: %s",
                        sum(unknown), what,
                        paste(utils::head(unique(df$chr[unknown]), 10),
                              collapse = ", ")))
    }
    return(df[!unknown, , drop = FALSE])
}


##=====================================================================
## Classification and subsetting
##=====================================================================

#' Label each copy-number value as gain, loss or neutral
classify_cn <- function(cn, gain_thresh = 2.5, loss_thresh = 1.5) {
    cn_class <- ifelse(cn > gain_thresh, "gain",
                       ifelse(cn < loss_thresh, "loss", "neutral"))
    return(factor(cn_class, levels = c("gain", "loss", "neutral")))
}

#' Keep features (segments, windows, regions) overlapping chr:xmin-xmax
subset_region <- function(df, chr, xmin = NULL, xmax = NULL) {
    if (is.null(df)) {
        return(NULL)
    }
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

#' Widen a region by `pad` bp on each side, staying on the chromosome
pad_region <- function(start, end, chr_length, pad = 0) {
    return(c(max(1, start - pad), min(chr_length, end + pad)))
}


##=====================================================================
## Coordinates
##=====================================================================

#' Add genome-wide coordinates (gstart, gend) using chromosome offsets
add_genome_coords <- function(df, genome) {
    if (!"offset" %in% names(genome)) {
        genome <- add_offsets(genome)
    }
    offsets <- genome$offset[match(df$chr, genome$chr)]
    df$gstart <- df$start + offsets
    df$gend <- (if ("end" %in% names(df)) df$end else df$start) + offsets
    return(df)
}

#' Widen features narrower than `min_width` around their midpoint
#'
#' On a genome-wide plot a focal 50 kb amplification is far below one
#' pixel wide; widening it keeps it visible. Features shorter than
#' `ignore_below` are left alone: at that size a single-segment call is
#' more likely noise than a real event, and widening would make it look
#' important.
widen_small_features <- function(df, min_width, start_col = "gstart",
                                 end_col = "gend", ignore_below = 0) {
    if (is.null(min_width) || min_width <= 0 || nrow(df) == 0) {
        return(df)
    }
    width <- df[[end_col]] - df[[start_col]]
    narrow <- width < min_width & width >= ignore_below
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


##=====================================================================
## Windows
##=====================================================================

#' Ratio of total tumor reads to total normal reads, for depth normalization
compute_tumor_normal_ratio <- function(tumor_winds, normal_winds) {
    return(sum(tumor_winds$value) / sum(normal_winds$value))
}

#' Per-window copy number from paired tumor and normal read counts
#'
#' Tumor depth is first scaled by the library-size ratio so that a window
#' with equal relative depth in both samples comes out at `ploidy`.
#' Windows with no normal reads carry no information and are dropped.
windows_to_cn <- function(tumor_winds, normal_winds, ratio = NULL,
                          ploidy = 2, purity = 1) {
    if (is.null(ratio)) {
        ratio <- compute_tumor_normal_ratio(tumor_winds, normal_winds)
    }
    paired <- merge(tumor_winds, normal_winds, by = c("chr", "start"),
                    suffixes = c("_tumor", "_normal"))
    paired <- paired[paired$value_normal > 0, ]
    cn <- ploidy * (paired$value_tumor / ratio) / paired$value_normal
    points <- data.frame(chr = paired$chr, start = paired$start,
                         cn = adjust_for_purity(cn, purity, ploidy),
                         stringsAsFactors = FALSE)
    return(points[order(points$chr, points$start), ])
}

#' Reduce a large set of points to at most `max_points` by binning
#'
#' A whole chromosome of 2 kb CNVkit bins is >100,000 points, which makes
#' PDFs huge and slow without showing anything a few thousand medians
#' don't. Consecutive points are grouped and summarized by their median.
thin_points <- function(points, max_points = 5000) {
    if (is.null(max_points) || nrow(points) <= max_points) {
        return(points)
    }
    points <- points[order(points$chr, points$start), ]
    group_size <- ceiling(nrow(points) / max_points)
    dt <- data.table::as.data.table(points)
    ## integer starts give double medians in some groups, which data.table rejects
    dt$start <- as.numeric(dt$start)
    dt$grp <- paste(dt$chr, (seq_len(nrow(dt)) - 1) %/% group_size)
    thinned <- dt[, list(start = stats::median(start),
                         cn = stats::median(cn)),
                  by = list(grp, chr)]
    thinned$grp <- NULL
    return(as.data.frame(thinned)[, c("chr", "start", "cn")])
}

#' Default y-limits: just beyond the data, always including the baseline
#'
#' @param min_range optional c(low, high) the default limits always cover,
#'   so the axis only grows past it when the data do. `ymin`/`ymax`
#'   override it.
compute_ylim <- function(cn, baseline = 2, ymin = NULL, ymax = NULL,
                         min_range = NULL) {
    if (is.null(ymin)) {
        ymin <- min(c(cn, baseline)) * 0.9
        if (!is.null(min_range)) {
            ymin <- min(ymin, min_range[1])
        }
    }
    if (is.null(ymax)) {
        ymax <- max(c(cn, baseline)) * 1.1
        if (!is.null(min_range)) {
            ymax <- max(ymax, min_range[2])
        }
    }
    return(c(ymin, ymax))
}

#' Keep features on chromosomes in the genome (NULL-safe, silent)
subset_to_genome <- function(df, genome) {
    if (is.null(df)) {
        return(NULL)
    }
    return(df[df$chr %in% genome$chr, , drop = FALSE])
}

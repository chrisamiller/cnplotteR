## Load all copy-number evidence for a sample and turn it into PDF pages.
##
## This is the layer the command-line script uses; it is also the easiest
## entry point from R.


#' Read every input for one sample into a single list
#'
#' @param segments path to a segment file (five-column or CNVkit .cns).
#' @param windows NULL, or one or two window files:
#'   * one CNVkit .cnr: per-bin copy number drawn as points;
#'   * one read-count file: a single coverage track;
#'   * two read-count files (tumor, normal): normal and tumor coverage
#'     tracks, plus per-window copy number from their ratio.
#' @param corrected_windows optional read-count-format file whose value
#'   column is already copy number, drawn as points.
#' @param highlights,annotations,gaps optional BED files.
#' @param genome a build name (see list_genomes()) or a .genome file.
#' @param sample_sex NULL (every chromosome expected at `ploidy`), "male"
#'   (X and Y expected at half of `ploidy`) or "female" (chrY dropped);
#'   "m"/"f" and any capitalization are accepted.
#'   The expected copy number sets each chromosome's baseline, gain/loss
#'   calls and purity scaling; it is stored as genome$expected.
#' @param male_reference the CNVkit reference was built with `-y`, so
#'   CNVkit log2 ratios put a haploid X at 0.
#' @return list(genome, segs, cn_points, tracks, highlights, annotations,
#'   gaps).
load_evidence <- function(segments, windows = NULL, corrected_windows = NULL,
                          highlights = NULL, annotations = NULL, gaps = NULL,
                          genome = "hg38", sample_sex = NULL,
                          value_type = "auto", purity = 1, ploidy = 2,
                          male_reference = FALSE) {
    sample_sex <- normalize_sample_sex(sample_sex)
    genome_df <- load_genome(genome,
                             if (identical(sample_sex, "female")) "female"
                             else "male")
    genome_df <- add_expected_cn(genome_df, sample_sex, ploidy)
    ## Every table gets the same treatment: match chr naming to the
    ## genome, then drop anything on a chromosome the genome lacks.
    conform <- function(df, what) {
        return(drop_unknown_chromosomes(harmonize_chr_names(df, genome_df),
                                        genome_df, what))
    }

    ## Purity is applied after reading, once each row's expected copy
    ## number is known: impure haploid X is diluted towards 1, not 2.
    segs <- read_segments(segments, value_type, purity = 1, ploidy = ploidy,
                          male_reference = male_reference)
    message(sprintf("Read %d segments (%s format, %s values)", nrow(segs),
                    attr(segs, "format"), attr(segs, "value_type")))
    segs <- conform(segs, "segments")
    if (nrow(segs) == 0) {
        stop("no segments are on chromosomes in the genome; check --genome",
             call. = FALSE)
    }
    segs$cn <- adjust_for_purity(segs$cn, purity,
                                 expected_cn_for(segs$chr, genome_df))

    window_evidence <- load_window_evidence(windows, purity = 1, ploidy,
                                            male_reference)
    cn_points <- conform(window_evidence$cn_points, "windows")
    if (!is.null(cn_points) && nrow(cn_points) > 0) {
        expected <- expected_cn_for(cn_points$chr, genome_df)
        ## A matched normal has the sample's own sex chromosomes, so a
        ## male's single X gives a tumor/normal ratio of 1, not 1/2.
        if (isTRUE(window_evidence$matched_normal)) {
            cn_points$cn <- cn_points$cn * expected / ploidy
        }
        cn_points$cn <- adjust_for_purity(cn_points$cn, purity, expected)
    }
    tracks <- lapply(window_evidence$tracks, function(track) {
        track$windows <- conform(track$windows, "windows")
        return(track)
    })

    if (!is.null(corrected_windows)) {
        corrected <- read_windows(corrected_windows)
        if (attr(corrected, "format") == "counts") {
            names(corrected)[names(corrected) == "value"] <- "cn"
        }
        corrected <- conform(corrected[, c("chr", "start", "cn")],
                             "corrected windows")
        cn_points <- rbind(cn_points, corrected)
    }

    read_bed <- function(path, what) {
        if (is.null(path)) {
            return(NULL)
        }
        return(conform(read_regions(path), what))
    }
    return(list(genome = genome_df, segs = segs, cn_points = cn_points,
                tracks = tracks,
                highlights = read_bed(highlights, "highlights"),
                annotations = read_bed(annotations, "annotations"),
                gaps = read_bed(gaps, "gaps")))
}

#' Turn zero, one or two window files into points and coverage tracks
load_window_evidence <- function(windows, purity = 1, ploidy = 2,
                                 male_reference = FALSE) {
    none <- list(cn_points = NULL, tracks = list())
    if (length(windows) == 0) {
        return(none)
    }
    if (length(windows) > 2) {
        stop("give at most two window files (tumor, normal)", call. = FALSE)
    }
    winds <- lapply(windows, read_windows, purity = purity, ploidy = ploidy,
                    male_reference = male_reference)
    formats <- vapply(winds, attr, character(1), which = "format")

    if (length(winds) == 1 && formats == "cnr") {
        message(sprintf("Read %d CNVkit bins", nrow(winds[[1]])))
        return(list(cn_points = winds[[1]][, c("chr", "start", "cn")],
                    tracks = list()))
    }
    if (any(formats == "cnr")) {
        stop("a CNVkit .cnr file already holds tumor/normal ratios; ",
             "give it as the only window file", call. = FALSE)
    }
    if (length(winds) == 1) {
        return(list(cn_points = NULL,
                    tracks = list(list(windows = winds[[1]],
                                       label = "Coverage", fill = "sienna4",
                                       scale_factor = 1))))
    }

    tumor <- winds[[1]]
    normal <- winds[[2]]
    ratio <- compute_tumor_normal_ratio(tumor, normal)
    message(sprintf("Tumor/normal depth ratio: %.3f", ratio))
    return(list(
        cn_points = windows_to_cn(tumor, normal, ratio, ploidy, purity),
        matched_normal = TRUE,
        tracks = list(
            list(windows = normal, label = "Normal\ncoverage",
                 fill = "darkgreen", scale_factor = 1),
            list(windows = tumor, label = "Tumor\ncoverage",
                 fill = "sienna4", scale_factor = ratio))))
}

#' Regions to plot, one per page, from a region string or a BED file
#'
#' @return data.frame(chr, start, end, label); start/end are NA for a bare
#'   chromosome name.
read_plot_regions <- function(region = NULL, bed = NULL, genome = NULL) {
    regions <- NULL
    if (!is.null(region)) {
        parsed <- parse_region(region)
        regions <- data.frame(chr = parsed$chr,
                              start = if (is.null(parsed$start)) NA else
                                  parsed$start,
                              end = if (is.null(parsed$end)) NA else
                                  parsed$end,
                              label = NA, stringsAsFactors = FALSE)
    }
    if (!is.null(bed)) {
        bed_regions <- read_regions(bed)
        if (!"label" %in% names(bed_regions)) {
            bed_regions$label <- NA
        }
        regions <- rbind(regions,
                         bed_regions[, c("chr", "start", "end", "label")])
    }
    if (!is.null(genome)) {
        regions <- harmonize_chr_names(regions, genome)
        validate_chromosomes(regions, genome)
    }
    return(regions)
}

#' Build the list of plots for a sample
#'
#' @param ev output of load_evidence().
#' @param view "genome" (one genome-wide page of segments), "chroms" (one
#'   page per chromosome with window evidence) or "both". Ignored when
#'   `regions` is given.
#' @param regions optional data.frame from read_plot_regions(); one page
#'   each, with window evidence.
#' @param pad bp added to each side of every region.
#' @param title genome-page title; chromosome and region pages use it as a
#'   prefix.
#' @param min_width,ignore_below genome-view segment widening.
#' @param max_points cap on window points drawn per page.
#' @param ... shared styling passed to plot_genome() and plot_chromosome(),
#'   e.g. gain_thresh, ymin, show_neutral.
#' @return list of plots.
build_pages <- function(ev, view = c("genome", "chroms", "both"),
                        regions = NULL, pad = 0, title = NULL,
                        min_width = 2e6, ignore_below = 1e5,
                        max_points = 5000, ...) {
    view <- match.arg(view)
    page_title <- function(name) {
        return(if (is.null(title)) name else paste0(title, ": ", name))
    }
    region_page <- function(chr, start = NULL, end = NULL, name = chr) {
        return(plot_chromosome_with_tracks(
            ev$segs, chr, ev$genome, ev$tracks, xmin = start, xmax = end,
            gaps = ev$gaps, title = page_title(name), cn_points = ev$cn_points,
            max_points = max_points, highlights = ev$highlights,
            annotations = ev$annotations, ...))
    }

    if (!is.null(regions)) {
        return(lapply(seq_len(nrow(regions)), function(i) {
            chr <- regions$chr[i]
            if (is.na(regions$start[i])) {
                return(region_page(chr))
            }
            chr_length <- ev$genome$length[ev$genome$chr == chr]
            bounds <- pad_region(regions$start[i], regions$end[i], chr_length,
                                 pad)
            name <- if (is.na(regions$label[i])) {
                format_region(chr, regions$start[i], regions$end[i])
            } else {
                regions$label[i]
            }
            return(region_page(chr, bounds[1], bounds[2], name))
        }))
    }

    pages <- list()
    if (view %in% c("genome", "both")) {
        pages <- c(pages, list(plot_genome(
            ev$segs, ev$genome, title = title, min_width = min_width,
            ignore_below = ignore_below, highlights = ev$highlights,
            annotations = ev$annotations, ...)))
    }
    if (view %in% c("chroms", "both")) {
        chroms <- ev$genome$chr[ev$genome$chr %in% ev$segs$chr]
        pages <- c(pages, lapply(chroms, region_page))
    }
    return(pages)
}

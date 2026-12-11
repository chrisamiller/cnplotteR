## Readers for copy-number evidence: segments, windows/bins and regions.
##
## Every reader returns a plain data.frame with a character `chr` column so
## the rest of the code never has to care which tool produced the file.


##=====================================================================
## Value conversion
##=====================================================================

#' Convert log2 ratios to absolute copy number
log2_to_cn <- function(log2_ratio, ploidy = 2) {
    return(ploidy * 2^log2_ratio)
}

#' Copies each chromosome has in a CNVkit reference, i.e. at log2 = 0
#'
#' CNVkit reports log2 ratios relative to a diploid X and a haploid Y,
#' whatever controls built the reference; with `cnvkit.py reference -y`
#' (male_reference) X is haploid too.
cnvkit_reference_cn <- function(chr, ploidy = 2, male_reference = FALSE) {
    bare_chr <- sub("^chr", "", chr)
    haploid <- if (male_reference) c("X", "Y") else "Y"
    return(ifelse(bare_chr %in% haploid, ploidy / 2, ploidy))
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

#' Guess whether segment values are log2 ratios or copy number
#'
#' Copy number is never negative and sits around 2, whereas log2 ratios
#' center on 0, so either a negative value or a median below 1 means log2.
guess_value_type <- function(values) {
    values <- values[is.finite(values)]
    if (length(values) == 0) {
        return("cn")
    }
    is_log2 <- any(values < 0) || stats::median(values) < 1
    return(if (is_log2) "log2" else "cn")
}


##=====================================================================
## Tables
##=====================================================================

#' Read a tab-separated table, skipping leading "#" comment lines
#'
#' A header is assumed when the second field of the first line isn't a
#' number (a start coordinate always is). Header names are lowercased.
read_tsv_table <- function(file) {
    head_lines <- readLines(file, n = 200)
    n_comments <- 0
    while (n_comments < length(head_lines) &&
           startsWith(head_lines[n_comments + 1], "#")) {
        n_comments <- n_comments + 1
    }
    if (n_comments == length(head_lines)) {
        stop("no data in ", file, call. = FALSE)
    }
    first_fields <- strsplit(head_lines[n_comments + 1], "\t")[[1]]
    has_header <- length(first_fields) < 2 ||
        is.na(suppressWarnings(as.numeric(first_fields[2])))

    tab <- data.table::fread(file, sep = "\t", header = has_header,
                             skip = n_comments, data.table = FALSE,
                             colClasses = list(character = 1))
    if (has_header) {
        names(tab) <- tolower(names(tab))
    }
    attr(tab, "has_header") <- has_header
    return(tab)
}

#' Is this a CNVkit table (.cns segments or .cnr bins)?
is_cnvkit_table <- function(tab) {
    return(all(c("chromosome", "start", "end", "log2") %in% names(tab)))
}


##=====================================================================
## Segments
##=====================================================================

#' Read a copy-number segment file
#'
#' Two formats are detected automatically:
#'   * CNVkit .cns: a header with chromosome, start, end, log2 and
#'     (optionally) probes columns. Values are always log2 ratios, against
#'     CNVkit's reference (see cnvkit_reference_cn()).
#'   * Five columns: chr, start, end, number of bins/probes, and a value
#'     that is either copy number or log2 ratio, with an optional header.
#'
#' @param value_type for five-column files, "log2" or "cn"; "auto" guesses
#'   with guess_value_type(). Ignored for CNVkit files.
#' @param purity tumor purity used to rescale copy number.
#' @param ploidy baseline ploidy used for log2 conversion and purity scaling.
#' @param male_reference CNVkit files only: the reference was built with
#'   `-y`, so X is haploid at log2 = 0.
#' @return data.frame with columns chr, start, end, nbins, cn. The detected
#'   format and value type are kept in attributes "format" and "value_type".
read_segments <- function(file, value_type = c("auto", "cn", "log2"),
                          purity = 1, ploidy = 2, male_reference = FALSE) {
    value_type <- match.arg(value_type)
    tab <- read_tsv_table(file)

    if (is_cnvkit_table(tab)) {
        format <- "cnvkit"
        nbins <- if ("probes" %in% names(tab)) tab$probes else NA
        segs <- data.frame(chr = tab$chromosome, start = tab$start,
                           end = tab$end, nbins = nbins, value = tab$log2,
                           stringsAsFactors = FALSE)
        value_type <- "log2"
    } else {
        format <- "five_column"
        if (ncol(tab) < 5) {
            stop("segment file must have at least 5 columns, found ",
                 ncol(tab), call. = FALSE)
        }
        segs <- tab[, 1:5]
        names(segs) <- c("chr", "start", "end", "nbins", "value")
        if (value_type == "auto") {
            value_type <- guess_value_type(segs$value)
        }
    }

    segs$cn <- if (format == "cnvkit") {
        log2_to_cn(segs$value,
                   cnvkit_reference_cn(segs$chr, ploidy, male_reference))
    } else if (value_type == "log2") {
        log2_to_cn(segs$value, ploidy)
    } else {
        segs$value
    }
    segs$cn <- adjust_for_purity(segs$cn, purity, ploidy)
    segs$value <- NULL
    attr(segs, "format") <- format
    attr(segs, "value_type") <- value_type
    return(segs)
}


##=====================================================================
## Windows / bins
##=====================================================================

#' Read a window/bin file, detecting its format
#'
#'   * CNVkit .cnr: per-bin log2 ratios, returned as copy-number points
#'     (format "cnr": chr, start, end, cn).
#'   * Read-count windows: a header, then chr, start and one or more count
#'     columns (e.g. one per library) that are summed (format "counts":
#'     chr, start, value).
#'
#' Rows with non-finite values are dropped.
#' @param male_reference as for read_segments().
#' @return data.frame with attribute "format".
read_windows <- function(file, purity = 1, ploidy = 2,
                         male_reference = FALSE) {
    tab <- read_tsv_table(file)
    if (is_cnvkit_table(tab)) {
        reference_cn <- cnvkit_reference_cn(tab$chromosome, ploidy,
                                            male_reference)
        winds <- data.frame(chr = tab$chromosome, start = tab$start,
                            end = tab$end,
                            cn = adjust_for_purity(log2_to_cn(tab$log2,
                                                              reference_cn),
                                                   purity, ploidy),
                            stringsAsFactors = FALSE)
        winds <- winds[is.finite(winds$cn), ]
        attr(winds, "format") <- "cnr"
        return(winds)
    }

    if (ncol(tab) < 3) {
        stop("window file must have at least 3 columns: ", file,
             call. = FALSE)
    }
    counts <- as.matrix(tab[, 3:ncol(tab), drop = FALSE])
    counts <- suppressWarnings(matrix(as.numeric(counts),
                                      nrow = nrow(counts)))
    winds <- data.frame(chr = tab[[1]], start = as.numeric(tab[[2]]),
                        value = rowSums(counts), stringsAsFactors = FALSE)
    winds <- winds[is.finite(winds$value), ]
    attr(winds, "format") <- "counts"
    return(winds)
}


##=====================================================================
## Regions
##=====================================================================

#' Read a BED-like region file (chr, start, end, [label], [extra...])
#'
#' Used for gaps, highlighted regions, annotation labels and regions to
#' plot.
read_regions <- function(file) {
    lines <- readLines(file)
    ## Real BED files often start with "track" or "browser" lines, which
    ## have a different number of fields and would break read.table().
    lines <- lines[!grepl("^(track|browser)([ \t]|$)", lines) &
                   !startsWith(lines, "#") & nzchar(trimws(lines))]
    if (length(lines) == 0) {
        stop("no regions in ", file, call. = FALSE)
    }
    ## fill = TRUE so that labeled and unlabeled rows can be mixed.
    regions <- utils::read.table(text = lines, sep = "\t", header = FALSE,
                                 quote = "", comment.char = "", fill = TRUE,
                                 na.strings = "", stringsAsFactors = FALSE)
    col_names <- c("chr", "start", "end", "label")
    names(regions)[seq_len(min(4, ncol(regions)))] <-
        col_names[seq_len(min(4, ncol(regions)))]
    regions$chr <- as.character(regions$chr)
    regions$start <- as.numeric(regions$start)
    regions$end <- as.numeric(regions$end)
    return(regions)
}

#' Parse a region string
#'
#' Accepts "chr1:12345:98775", "chr1:12345-98775" (commas allowed in
#' numbers) or a bare chromosome name.
#' @return list(chr, start, end); start and end are NULL for a bare name.
parse_region <- function(region) {
    parts <- strsplit(gsub(",", "", region), ":", fixed = TRUE)[[1]]
    if (length(parts) == 1) {
        return(list(chr = parts[1], start = NULL, end = NULL))
    }
    coords <- if (length(parts) == 3) {
        parts[2:3]
    } else if (length(parts) == 2) {
        strsplit(parts[2], "-", fixed = TRUE)[[1]]
    } else {
        character()
    }
    coords <- suppressWarnings(as.numeric(coords))
    if (length(coords) != 2 || any(is.na(coords)) || coords[1] > coords[2]) {
        stop("could not parse region '", region,
             "'; expected chr:start:end or chr:start-end", call. = FALSE)
    }
    return(list(chr = parts[1], start = coords[1], end = coords[2]))
}

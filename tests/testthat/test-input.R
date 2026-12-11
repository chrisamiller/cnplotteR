test_that("log2_to_cn and adjust_for_purity are correct", {
    expect_equal(log2_to_cn(c(-1, 0, 1)), c(1, 2, 4))
    expect_equal(log2_to_cn(0, ploidy = 1), 1)
    expect_equal(adjust_for_purity(3, purity = 0.5), 4)
    expect_equal(adjust_for_purity(2, purity = 0.3), 2)
    expect_equal(adjust_for_purity(c(1, 3), purity = 1), c(1, 3))
    expect_error(adjust_for_purity(2, purity = 0), "purity")
    expect_error(adjust_for_purity(2, purity = 1.5), "purity")
})

test_that("guess_value_type tells log2 from copy number", {
    expect_equal(guess_value_type(c(-0.5, 0, 0.1)), "log2")
    expect_equal(guess_value_type(c(0, 0.1, 1)), "log2")
    expect_equal(guess_value_type(c(2, 2.1, 4, 0)), "cn")
    expect_equal(guess_value_type(c(NA, Inf)), "cn")
})

test_that("read_segments reads five-column copy number with a header", {
    segs <- read_segments(fixture("segs_cn_header.tsv"))
    expect_equal(names(segs), c("chr", "start", "end", "nbins", "cn"))
    expect_equal(nrow(segs), 5)
    expect_type(segs$chr, "character")
    expect_equal(segs$cn, c(2, 4.2, 2.1, 1, 2))
    expect_equal(attr(segs, "format"), "five_column")
    expect_equal(attr(segs, "value_type"), "cn")
})

test_that("read_segments detects log2 values and applies purity", {
    segs <- read_segments(fixture("segs_log2.tsv"))
    expect_equal(attr(segs, "value_type"), "log2")
    expect_equal(segs$cn, c(2, 4, 1))
    pure <- read_segments(fixture("segs_log2.tsv"), value_type = "log2",
                          purity = 0.5)
    expect_equal(pure$cn, c(2, 6, 0))
    forced <- read_segments(fixture("segs_log2.tsv"), value_type = "cn")
    expect_equal(forced$cn, c(0, 1, -1))
})

test_that("read_segments reads CNVkit .cns files", {
    segs <- read_segments(fixture("tumor.cns"))
    expect_equal(attr(segs, "format"), "cnvkit")
    expect_equal(attr(segs, "value_type"), "log2")
    expect_equal(nrow(segs), 43)
    expect_equal(segs$chr[1], "chr17")
    expect_equal(segs$nbins[1:2], c(36, 7957))
    expect_equal(segs$cn[2], 2 * 2^-0.642144)
})

test_that("the example data is auto-detected as five-column log2", {
    segs <- read_segments(example_segs_file())
    expect_equal(nrow(segs), 1077)
    expect_equal(attr(segs, "value_type"), "log2")
})

test_that("read_segments rejects files with too few columns", {
    bad <- withr::local_tempfile(fileext = ".tsv")
    writeLines("chr1\t1\t100", bad)
    expect_error(read_segments(bad), "at least 5 columns")
})

test_that("read_windows sums count columns and drops non-finite values", {
    tumor <- read_windows(fixture("tumor.wind"))
    expect_equal(attr(tumor, "format"), "counts")
    expect_equal(names(tumor), c("chr", "start", "value"))
    raw <- utils::read.table(fixture("tumor.wind"), header = TRUE)
    expect_equal(tumor$value, raw$lib1 + raw$lib2)

    corrected <- read_windows(fixture("corrected.wind"))
    expect_true(all(is.finite(corrected$value)))
    expect_equal(nrow(corrected), 100)
})

test_that("read_windows reads CNVkit .cnr bins as copy number", {
    bins <- read_windows(fixture("tumor.cnr"))
    expect_equal(attr(bins, "format"), "cnr")
    expect_equal(names(bins), c("chr", "start", "end", "cn"))
    expect_equal(nrow(bins), 244)
    expect_equal(bins$cn[1], 2 * 2^-0.807762)
})

test_that("read_regions names columns and skips track lines", {
    annos <- read_regions(fixture("annotations.bed"))
    expect_equal(names(annos), c("chr", "start", "end", "label"))
    gaps <- read_regions(fixture("gaps.bed"))
    expect_equal(names(gaps), c("chr", "start", "end"))
    regions <- read_regions(fixture("regions.bed"))
    expect_equal(regions$label, c("regionA", "regionB"))
    expect_type(regions$start, "double")
})

test_that("parse_region handles both separators, commas and bare names", {
    expected <- list(chr = "chr1", start = 12345, end = 98775)
    expect_equal(parse_region("chr1:12345:98775"), expected)
    expect_equal(parse_region("chr1:12345-98775"), expected)
    expect_equal(parse_region("chr8:1,000-2,000"),
                 list(chr = "chr8", start = 1000, end = 2000))
    expect_equal(parse_region("chrX"), list(chr = "chrX", start = NULL,
                                            end = NULL))
    expect_error(parse_region("chr1:200-100"), "could not parse")
    expect_error(parse_region("chr1:abc"), "could not parse")
})

test_that("cnvkit_reference_cn follows CNVkit's diploid-X, haploid-Y default", {
    chrs <- c("chr1", "chrX", "chrY", "1", "X", "Y")
    expect_equal(cnvkit_reference_cn(chrs), c(2, 2, 1, 2, 2, 1))
    expect_equal(cnvkit_reference_cn(chrs, male_reference = TRUE),
                 c(2, 1, 1, 2, 1, 1))
    expect_equal(cnvkit_reference_cn("chrY", ploidy = 4), 2)
})

## A male sample against CNVkit's default reference: X at -1, Y at 0.
write_cnvkit_male <- function(ext) {
    path <- withr::local_tempfile(fileext = ext, .local_envir = parent.frame())
    writeLines(c("chromosome\tstart\tend\tgene\tlog2\tprobes",
                 "chr1\t1\t1000\t-\t0\t10",
                 "chrX\t1\t1000\t-\t-1\t10",
                 "chrY\t1\t1000\t-\t0\t10"), path)
    return(path)
}

test_that("CNVkit segments and bins put log2 0 on chrY at one copy", {
    segs <- read_segments(write_cnvkit_male(".cns"))
    expect_equal(segs$cn, c(2, 1, 1))
    bins <- read_windows(write_cnvkit_male(".cnr"))
    expect_equal(bins$cn, c(2, 1, 1))
})

test_that("male_reference makes log2 0 on chrX one copy", {
    segs <- read_segments(write_cnvkit_male(".cns"), male_reference = TRUE)
    expect_equal(segs$cn, c(2, 0.5, 1))
})

test_that("five-column log2 values keep a diploid reference everywhere", {
    path <- withr::local_tempfile(fileext = ".tsv")
    writeLines(c("chrY\t1\t1000\t10\t0"), path)
    expect_equal(read_segments(path, value_type = "log2")$cn, 2)
})

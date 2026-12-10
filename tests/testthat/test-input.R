test_that("read_entrypoints skips comments and names columns", {
    ep <- read_entrypoints(fixture("entrypoints.tsv"))
    expect_equal(names(ep), c("chr", "length", "ploidy"))
    expect_equal(ep$chr, c("chr1", "chr2", "chrX"))
    expect_equal(ep$length, c(1e6, 5e5, 8e5))
})

test_that("add_offsets gives cumulative start positions", {
    ep <- add_offsets(read_entrypoints(fixture("entrypoints.tsv")))
    expect_equal(ep$offset, c(0, 1e6, 1.5e6))
})

test_that("hg38 entrypoints differ by sex", {
    male <- get_hg38_entrypoints("male")
    female <- get_hg38_entrypoints("female")
    expect_equal(nrow(male), 24)
    expect_false("chrY" %in% female$chr)
    expect_equal(male$ploidy[male$chr == "chrX"], 1)
    expect_equal(female$ploidy[female$chr == "chrX"], 2)
    expect_equal(sum(male$length), 3088269832)
})

test_that("log2_to_cn and adjust_for_purity are correct", {
    expect_equal(log2_to_cn(c(-1, 0, 1)), c(1, 2, 4))
    expect_equal(log2_to_cn(0, ploidy = 1), 1)
    expect_equal(adjust_for_purity(3, purity = 0.5), 4)
    expect_equal(adjust_for_purity(2, purity = 0.3), 2)
    expect_equal(adjust_for_purity(c(1, 3), purity = 1), c(1, 3))
    expect_error(adjust_for_purity(2, purity = 0), "purity")
    expect_error(adjust_for_purity(2, purity = 1.5), "purity")
})

test_that("read_segments handles header lines and copy-number values", {
    segs <- read_segments(fixture("segs_cn_header.tsv"))
    expect_equal(names(segs), c("chr", "start", "end", "nbins", "cn"))
    expect_equal(nrow(segs), 5)
    expect_type(segs$chr, "character")
    expect_equal(segs$cn, c(2, 4.2, 2.1, 1, 2))
})

test_that("read_segments converts log2 and applies purity", {
    segs <- read_segments(fixture("segs_log2.tsv"), value_type = "log2")
    expect_equal(segs$cn, c(2, 4, 1))
    pure <- read_segments(fixture("segs_log2.tsv"), value_type = "log2",
                          purity = 0.5)
    expect_equal(pure$cn, c(2, 6, 0))
})

test_that("read_segments rejects files with too few columns", {
    bad <- withr::local_tempfile(fileext = ".tsv")
    writeLines("chr1\t1\t100", bad)
    expect_error(read_segments(bad), "at least 5 columns")
})

test_that("read_windows sums count columns and drops non-finite values", {
    tumor <- read_windows(fixture("tumor.wind"))
    expect_equal(names(tumor), c("chr", "start", "value"))
    raw <- utils::read.table(fixture("tumor.wind"), header = TRUE)
    expect_equal(tumor$value, raw$lib1 + raw$lib2)

    corrected <- read_windows(fixture("corrected.wind"))
    expect_true(all(is.finite(corrected$value)))
    expect_equal(nrow(corrected), 100)
})

test_that("read_regions names the standard columns", {
    annos <- read_regions(fixture("annotations.bed"))
    expect_equal(names(annos), c("chr", "start", "end", "label"))
    gaps <- read_regions(fixture("gaps.bed"))
    expect_equal(names(gaps), c("chr", "start", "end"))
})

test_that("parse_region handles full regions, commas and bare chromosomes", {
    expect_equal(parse_region("chr8:1,000-2,000"),
                 list(chr = "chr8", start = 1000, end = 2000))
    expect_equal(parse_region("chrX"), list(chr = "chrX", start = NULL,
                                            end = NULL))
    expect_error(parse_region("chr1:200-100"), "could not parse")
    expect_error(parse_region("chr1:abc"), "could not parse")
})

small_evidence <- function(...) {
    return(suppressMessages(load_evidence(
        fixture("segs_cn_header.tsv"), genome = fixture("small.genome"),
        ...)))
}

test_that("load_evidence reports the detected segment format", {
    expect_message(load_evidence(fixture("tumor.cns")),
                   "Read 43 segments \\(cnvkit format, log2 values\\)")
})

test_that("load_evidence matches chr naming and drops other contigs", {
    segs_file <- withr::local_tempfile(fileext = ".tsv")
    writeLines(c("1\t1\t1000\t5\t2", "2\t1\t1000\t5\t3",
                 "GL000192.1\t1\t1000\t5\t2"), segs_file)
    expect_message(ev <- load_evidence(segs_file, genome = "hg38"),
                   "Dropping 1 segments")
    expect_equal(ev$segs$chr, c("chr1", "chr2"))

    expect_error(suppressMessages(load_evidence(segs_file,
                                                genome = "mm10_typo")),
                 "unknown genome")
})

test_that("load_evidence fails when no segments fit the genome", {
    expect_error(suppressMessages(load_evidence(fixture("tumor.cns"),
                                                genome = fixture("small.genome"))),
                 "no segments")
})

test_that("a single .cnr gives copy-number points and no tracks", {
    ev <- suppressMessages(load_evidence(fixture("tumor.cns"),
                                         windows = fixture("tumor.cnr")))
    expect_equal(nrow(ev$cn_points), 244)
    expect_length(ev$tracks, 0)
})

test_that("a single counts file gives one coverage track", {
    ev <- small_evidence(windows = fixture("tumor.wind"))
    expect_null(ev$cn_points)
    expect_length(ev$tracks, 1)
    expect_equal(ev$tracks[[1]]$label, "Coverage")
})

test_that("paired counts files give two tracks and ratio-based points", {
    expect_message(load_evidence(fixture("segs_cn_header.tsv"),
                                 windows = c(fixture("tumor.wind"),
                                             fixture("normal.wind")),
                                 genome = fixture("small.genome")),
                   "depth ratio")
    ev <- small_evidence(windows = c(fixture("tumor.wind"),
                                     fixture("normal.wind")))
    expect_length(ev$tracks, 2)
    expect_gt(ev$tracks[[2]]$scale_factor, 0)
    expect_equal(names(ev$cn_points), c("chr", "start", "cn"))
    expect_gt(nrow(ev$cn_points), 0)
})

test_that("bad window combinations are rejected", {
    expect_error(small_evidence(windows = c(fixture("tumor.cnr"),
                                            fixture("normal.wind"))),
                 "only window file")
    expect_error(small_evidence(windows = rep(fixture("tumor.wind"), 3)),
                 "at most two")
})

test_that("corrected windows are added as points", {
    ev <- small_evidence(corrected_windows = fixture("corrected.wind"))
    expect_equal(nrow(ev$cn_points), 100)
})

test_that("read_plot_regions combines a region string and a BED file", {
    regions <- read_plot_regions("chr2:1000:2000", fixture("regions.bed"),
                                 small_genome())
    expect_equal(regions$chr, c("chr2", "chr1", "chr2"))
    expect_equal(regions$start, c(1000, 100000, 50000))
    expect_equal(regions$label, c(NA, "regionA", "regionB"))

    whole <- read_plot_regions("chrX")
    expect_true(is.na(whole$start))
    expect_error(read_plot_regions("chr9:1-10", genome = small_genome()),
                 "not in the genome")
    expect_equal(read_plot_regions("1:5-10", genome = get_genome("hg38"))$chr,
                 "chr1")
})

test_that("build_pages makes the requested views", {
    ev <- small_evidence(windows = c(fixture("tumor.wind"),
                                     fixture("normal.wind")))
    genome_pages <- build_pages(ev, "genome", min_width = 0)
    expect_length(genome_pages, 1)
    expect_false(inherits(genome_pages[[1]], "patchwork"))

    chrom_pages <- build_pages(ev, "chroms")
    expect_length(chrom_pages, 2)
    expect_s3_class(chrom_pages[[1]], "patchwork")

    expect_length(build_pages(ev, "both", title = "S1"), 3)
})

test_that("build_pages makes one page per region, padded and titled", {
    ev <- small_evidence()
    regions <- read_plot_regions("chr1:300000-400000", fixture("regions.bed"),
                                 ev$genome)
    pages <- build_pages(ev, regions = regions, pad = 50000, title = "S1")
    expect_length(pages, 3)
    expect_equal(pages[[1]]$labels$title, "S1: chr1:300,000-400,000")
    expect_equal(pages[[2]]$labels$title, "S1: regionA")
    xlim <- ggplot_build(pages[[1]])$layout$coord$limits$x
    expect_equal(xlim, c(250000, 450000))
})

sex_chrom_segs <- function() {
    segs_file <- withr::local_tempfile(fileext = ".tsv",
                                       .local_envir = parent.frame())
    writeLines(c("chr1\t1\t1000000\t50\t2", "chrX\t1\t800000\t40\t1",
                 "chrY\t1\t50000\t5\t1"), segs_file)
    return(segs_file)
}

test_that("sample_sex sets expected copy number and drops Y for females", {
    segs_file <- sex_chrom_segs()
    male <- suppressMessages(load_evidence(segs_file, genome = "hg38",
                                           sample_sex = "male"))
    expect_equal(expected_cn_for(c("chr1", "chrX", "chrY"), male$genome),
                 c(2, 1, 1))
    female <- suppressMessages(load_evidence(segs_file, genome = "hg38",
                                             sample_sex = "female"))
    expect_false("chrY" %in% female$genome$chr)
    expect_false("chrY" %in% female$segs$chr)
    expect_equal(expected_cn_for("chrX", female$genome), 2)

    unset <- suppressMessages(load_evidence(segs_file, genome = "hg38"))
    expect_true("chrY" %in% unset$genome$chr)
    expect_equal(unique(unset$genome$expected), 2)

    expect_error(load_evidence(segs_file, sample_sex = "x"), "male or female")
})

test_that("purity dilutes towards each chromosome's expected copy number", {
    segs_file <- withr::local_tempfile(fileext = ".tsv")
    writeLines(c("chr1\t1\t1000\t5\t3", "chrX\t1\t1000\t5\t1.5"), segs_file)
    male <- suppressMessages(load_evidence(segs_file, genome = "hg38",
                                           sample_sex = "male",
                                           value_type = "cn", purity = 0.5))
    ## chr1: 2 + (3 - 2) / 0.5; chrX: 1 + (1.5 - 1) / 0.5
    expect_equal(male$segs$cn, c(4, 2))
    unset <- suppressMessages(load_evidence(segs_file, genome = "hg38",
                                            value_type = "cn", purity = 0.5))
    expect_equal(unset$segs$cn, c(4, 1))
})

test_that("matched-normal window CN is scaled to the expected copy number", {
    tumor_file <- withr::local_tempfile(fileext = ".wind")
    normal_file <- withr::local_tempfile(fileext = ".wind")
    ## equal depth everywhere: a male X has one copy in tumor and normal
    rows <- c("chr1\t1\t100", "chr1\t10001\t100", "chrX\t1\t100")
    writeLines(c("Chr\tStart\tlib1", rows), tumor_file)
    writeLines(c("Chr\tStart\tlib1", rows), normal_file)
    load_male <- function(sample_sex) {
        ev <- suppressMessages(load_evidence(
            fixture("segs_cn_header.tsv"), genome = fixture("small.genome"),
            windows = c(tumor_file, normal_file), sample_sex = sample_sex))
        return(ev$cn_points)
    }
    male <- load_male("male")
    expect_equal(male$cn[male$chr == "chrX"], 1)
    expect_equal(male$cn[male$chr == "chr1"], c(2, 2))
    expect_equal(load_male(NULL)$cn, c(2, 2, 2))
})

test_that("CNVkit bins are not rescaled for sample sex", {
    ev <- suppressMessages(load_evidence(fixture("tumor.cns"),
                                         windows = fixture("tumor.cnr")))
    male <- suppressMessages(load_evidence(fixture("tumor.cns"),
                                           windows = fixture("tumor.cnr"),
                                           sample_sex = "male"))
    expect_equal(male$cn_points$cn, ev$cn_points$cn)
})

test_that("a normal male CNVkit sample is all neutral with --sample-sex male", {
    path <- withr::local_tempfile(fileext = ".cns")
    writeLines(c("chromosome\tstart\tend\tgene\tlog2\tprobes",
                 "chr1\t1\t1000\t-\t0\t10",
                 "chrX\t1\t1000\t-\t-1\t10",
                 "chrY\t1\t1000\t-\t0\t10"), path)
    ev <- suppressMessages(load_evidence(path, sample_sex = "male"))
    expected <- expected_cn_for(ev$segs$chr, ev$genome)
    expect_equal(ev$segs$cn, expected)

    female <- suppressMessages(load_evidence(path, sample_sex = "female"))
    expect_false("chrY" %in% female$segs$chr)
})

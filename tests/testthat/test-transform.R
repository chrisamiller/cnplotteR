test_that("validate_chromosomes reports missing chromosomes", {
    segs <- data.frame(chr = c("chr1", "chr7", "chrY"), start = 1, end = 2,
                       cn = 2)
    expect_error(validate_chromosomes(segs, small_genome()), "chr7, chrY")
    expect_true(validate_chromosomes(segs[1, ], small_genome()))
})

test_that("harmonize_chr_names matches the genome's naming", {
    df <- data.frame(chr = c("1", "X"), start = 1)
    expect_equal(harmonize_chr_names(df, get_genome("hg38"))$chr,
                 c("chr1", "chrX"))
    df_chr <- data.frame(chr = c("chr1", "chrX"), start = 1)
    expect_equal(harmonize_chr_names(df_chr, get_genome("b37"))$chr,
                 c("1", "X"))
    expect_identical(harmonize_chr_names(df_chr, get_genome("hg38")), df_chr)
    expect_null(harmonize_chr_names(NULL, get_genome("hg38")))
})

test_that("drop_unknown_chromosomes drops and reports extra contigs", {
    df <- data.frame(chr = c("chr1", "chrM", "chr1_KI270706v1_random"),
                     start = 1)
    expect_message(kept <- drop_unknown_chromosomes(df, get_genome("hg38"),
                                                    "segments"),
                   "Dropping 2 segments")
    expect_equal(kept$chr, "chr1")
    expect_silent(drop_unknown_chromosomes(df[1, , drop = FALSE],
                                           get_genome("hg38")))
    expect_null(drop_unknown_chromosomes(NULL, get_genome("hg38")))
})

test_that("classify_cn uses strict thresholds", {
    cn_class <- classify_cn(c(1.0, 1.5, 2.0, 2.5, 3.0))
    expect_equal(as.character(cn_class),
                 c("loss", "neutral", "neutral", "neutral", "gain"))
    expect_equal(levels(cn_class), c("gain", "loss", "neutral"))
})

test_that("subset_region keeps overlapping features only", {
    segs <- read_segments(fixture("segs_cn_header.tsv"))
    sub <- subset_region(segs, "chr1", 420000, 460000)
    expect_equal(sub$start, c(400001, 450001))
    expect_equal(nrow(subset_region(segs, "chr2")), 2)

    winds <- read_windows(fixture("normal.wind"))
    sub_winds <- subset_region(winds, "chr2", 1, 50000)
    expect_equal(sub_winds$start, c(1, 10001, 20001, 30001, 40001))
    expect_null(subset_region(NULL, "chr1"))
})

test_that("pad_region stays on the chromosome", {
    expect_equal(pad_region(1000, 2000, 1e6, pad = 500), c(500, 2500))
    expect_equal(pad_region(100, 2000, 2100, pad = 500), c(1, 2100))
})

test_that("add_genome_coords offsets by preceding chromosome lengths", {
    segs <- read_segments(fixture("segs_cn_header.tsv"))
    gsegs <- add_genome_coords(segs, small_genome())
    expect_equal(gsegs$gstart[segs$chr == "chr2"], c(1, 250001) + 1e6)
    expect_equal(gsegs$gend[1], 400000)
})

test_that("widen_small_features widens only narrow features, centered", {
    df <- data.frame(gstart = c(0, 1000), gend = c(10, 5000))
    out <- widen_small_features(df, min_width = 100)
    expect_equal(out$gstart, c(-45, 1000))
    expect_equal(out$gend, c(55, 5000))
    expect_identical(widen_small_features(df, NULL), df)
    expect_identical(widen_small_features(df, 0), df)
})

test_that("widen_small_features leaves tiny features alone", {
    df <- data.frame(gstart = c(0, 1000), gend = c(10, 1200))
    out <- widen_small_features(df, min_width = 1000, ignore_below = 100)
    expect_equal(out$gstart, c(0, 600))
    expect_equal(out$gend, c(10, 1600))
})

test_that("order_for_drawing puts neutral segments first", {
    segs <- data.frame(cn = c(4, 2, 1, 2))
    segs$cn_class <- classify_cn(segs$cn)
    expect_equal(order_for_drawing(segs)$cn, c(2, 2, 4, 1))
})

test_that("compute_tumor_normal_ratio uses total depth", {
    tumor <- data.frame(value = c(10, 30))
    normal <- data.frame(value = c(5, 15))
    expect_equal(compute_tumor_normal_ratio(tumor, normal), 2)
})

test_that("windows_to_cn scales by depth ratio and skips empty normals", {
    tumor <- data.frame(chr = "chr1", start = c(1, 101, 201),
                        value = c(40, 80, 10))
    normal <- data.frame(chr = "chr1", start = c(1, 101, 201),
                         value = c(10, 10, 0))
    points <- windows_to_cn(tumor, normal, ratio = 4)
    expect_equal(names(points), c("chr", "start", "cn"))
    expect_equal(points$start, c(1, 101))
    expect_equal(points$cn, c(2, 4))
})

test_that("thin_points caps the number of points with medians", {
    points <- data.frame(chr = "chr1", start = seq_len(1000),
                         cn = rep(c(1, 3), 500))
    thinned <- thin_points(points, max_points = 100)
    expect_lte(nrow(thinned), 100)
    expect_equal(unique(thinned$cn), 2)
    expect_identical(thin_points(points, max_points = 5000), points)
    expect_identical(thin_points(points, max_points = NULL), points)
})

test_that("thin_points copes with integer coordinates", {
    points <- data.frame(chr = "chr1", start = seq_len(1001),
                         cn = 2)
    expect_no_error(thin_points(points, max_points = 10))
})

test_that("compute_ylim includes the baseline and honors overrides", {
    expect_equal(compute_ylim(c(2.5, 3)), c(1.8, 3.3))
    expect_equal(compute_ylim(c(2.5, 3), ymin = 0, ymax = 6), c(0, 6))
})

test_that("subset_to_genome drops features off the genome", {
    df <- data.frame(chr = c("chr1", "chr9"), start = 1)
    expect_equal(subset_to_genome(df, small_genome())$chr, "chr1")
    expect_null(subset_to_genome(NULL, small_genome()))
})

test_that("compute_ylim min_range is a floor that data can expand upwards", {
    expect_equal(compute_ylim(c(1.5, 2.5), min_range = c(0, 4)), c(0, 4))
    expect_equal(compute_ylim(c(1.5, 6), min_range = c(0, 4)), c(0, 6.6))
    expect_equal(compute_ylim(c(1.5, 6), ymin = 1, ymax = 3,
                              min_range = c(0, 4)), c(1, 3))
})

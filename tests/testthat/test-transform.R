test_that("validate_chromosomes reports missing chromosomes", {
    ep <- read_entrypoints(fixture("entrypoints.tsv"))
    segs <- data.frame(chr = c("chr1", "chr7", "chrY"), start = 1, end = 2,
                       cn = 2)
    expect_error(validate_chromosomes(segs, ep), "chr7, chrY")
    expect_true(validate_chromosomes(segs[1, ], ep))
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
})

test_that("add_genome_coords offsets by preceding chromosome lengths", {
    ep <- read_entrypoints(fixture("entrypoints.tsv"))
    segs <- read_segments(fixture("segs_cn_header.tsv"))
    gsegs <- add_genome_coords(segs, ep)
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

test_that("compute_ylim includes the baseline and honors overrides", {
    expect_equal(compute_ylim(c(2.5, 3)), c(1.8, 3.3))
    expect_equal(compute_ylim(c(2.5, 3), ymin = 0, ymax = 6), c(0, 6))
})

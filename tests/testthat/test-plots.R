## These are smoke tests: they check that plots build and contain the
## expected data, not pixel-exact output.

layer_data_by_geom <- function(p, geom_class) {
    built <- ggplot_build(p)
    idx <- which(vapply(p$layers, function(l) inherits(l$geom, geom_class),
                        logical(1)))
    return(lapply(idx, function(i) built$data[[i]]))
}

test_that("plot_genome builds and colors segments by class", {
    ep <- read_entrypoints(fixture("entrypoints.tsv"))
    segs <- read_segments(fixture("segs_cn_header.tsv"))
    p <- plot_genome(segs, ep, title = "test", min_width = 0)
    expect_s3_class(p, "ggplot")
    expect_equal(p$labels$title, "test")

    rects <- layer_data_by_geom(p, "GeomRect")
    seg_rects <- rects[[length(rects)]]
    expect_equal(nrow(seg_rects), 5)
    expect_setequal(seg_rects$fill, c("indianred4", "blue", "grey60"))
})

test_that("plot_genome can hide neutral segments", {
    ep <- read_entrypoints(fixture("entrypoints.tsv"))
    segs <- read_segments(fixture("segs_cn_header.tsv"))
    p <- plot_genome(segs, ep, show_neutral = FALSE)
    rects <- layer_data_by_geom(p, "GeomRect")
    expect_equal(nrow(rects[[length(rects)]]), 2)
})

test_that("plot_genome squishes off-scale values to the y-limits", {
    ep <- read_entrypoints(fixture("entrypoints.tsv"))
    segs <- read_segments(fixture("segs_cn_header.tsv"))
    p <- plot_genome(segs, ep, ymin = 1.5, ymax = 3)
    expect_equal(max(p$layers[[3]]$data$cn_plot), 3)
    expect_equal(min(p$layers[[3]]$data$cn_plot), 1.5)
})

test_that("plot_genome fails clearly on unknown chromosomes", {
    ep <- read_entrypoints(fixture("entrypoints.tsv"))
    segs <- read_segments(example_segs_file(), value_type = "log2")
    expect_error(plot_genome(segs, ep), "no entrypoint")
})

test_that("plot_chromosome restricts to the requested region", {
    ep <- read_entrypoints(fixture("entrypoints.tsv"))
    segs <- read_segments(fixture("segs_cn_header.tsv"))
    p <- plot_chromosome(segs, "chr1", ep, xmin = 300000, xmax = 460000,
                         gaps = read_regions(fixture("gaps.bed")),
                         corrected_windows = read_windows(
                             fixture("corrected.wind")),
                         annotations = read_regions(
                             fixture("annotations.bed")))
    expect_s3_class(p, "ggplot")
    expect_equal(p$labels$title, "chr1")
    segments <- layer_data_by_geom(p, "GeomSegment")
    expect_true(length(segments) >= 1)
    expect_no_error(ggplot_build(p))
})

test_that("plot_chromosome errors on an unknown chromosome", {
    ep <- read_entrypoints(fixture("entrypoints.tsv"))
    segs <- read_segments(fixture("segs_cn_header.tsv"))
    expect_error(plot_chromosome(segs, "chr9", ep), "not found")
})

test_that("plot_chromosome_with_coverage stacks three panels", {
    ep <- read_entrypoints(fixture("entrypoints.tsv"))
    segs <- read_segments(fixture("segs_cn_header.tsv"))
    p <- plot_chromosome_with_coverage(
        segs, "chr1", ep,
        tumor_windows = read_windows(fixture("tumor.wind")),
        normal_windows = read_windows(fixture("normal.wind")),
        gaps = read_regions(fixture("gaps.bed")))
    expect_s3_class(p, "patchwork")
    expect_length(p$patches$plots, 2)
})

test_that("example data renders genome and chromosome PDFs", {
    segs <- read_segments(example_segs_file(), value_type = "log2")
    ep <- get_hg38_entrypoints("male")
    expect_equal(nrow(segs), 1077)
    expect_true(all(segs$chr %in% ep$chr))
    ## Every segment should fall within its chromosome on hg38.
    expect_true(all(segs$end <= ep$length[match(segs$chr, ep$chr)]))

    annos <- data.frame(chr = c("chr8", "chr17"),
                        start = c(127735434, 7661779),
                        end = c(127742951, 7687538), label = c("MYC", "TP53"))
    plots <- list(plot_genome(segs, ep, annotations = annos),
                  plot_chromosome(segs, "chr17", ep, annotations = annos))
    out <- withr::local_tempfile(fileext = ".pdf")
    write_plots_pdf(plots, out)
    expect_true(file.exists(out))
    expect_gt(file.size(out), 1000)
})

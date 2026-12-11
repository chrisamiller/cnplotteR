## These are smoke tests: they check that plots build and contain the
## expected data, not pixel-exact output.

layer_data_by_geom <- function(p, geom_class) {
    built <- ggplot_build(p)
    idx <- which(vapply(p$layers, function(l) inherits(l$geom, geom_class),
                        logical(1)))
    return(lapply(idx, function(i) built$data[[i]]))
}

segment_layer <- function(p) {
    idx <- which(vapply(p$layers, function(l) "cn_plot" %in% names(l$data),
                        logical(1)))
    return(p$layers[[idx[1]]])
}

test_that("plot_genome builds and colors segments by class", {
    segs <- read_segments(fixture("segs_cn_header.tsv"))
    p <- plot_genome(segs, small_genome(), title = "test", min_width = 0)
    expect_s3_class(p, "ggplot")
    expect_equal(p$labels$title, "test")

    rects <- layer_data_by_geom(p, "GeomRect")
    seg_rects <- rects[[length(rects)]]
    expect_equal(nrow(seg_rects), 5)
    expect_setequal(seg_rects$fill, c("red", "blue", "grey70"))
})

test_that("plot_genome can hide neutral segments", {
    segs <- read_segments(fixture("segs_cn_header.tsv"))
    p <- plot_genome(segs, small_genome(), show_neutral = FALSE)
    rects <- layer_data_by_geom(p, "GeomRect")
    expect_equal(nrow(rects[[length(rects)]]), 2)
})

test_that("plot_genome squishes off-scale values to the y-limits", {
    segs <- read_segments(fixture("segs_cn_header.tsv"))
    p <- plot_genome(segs, small_genome(), ymin = 1.5, ymax = 3)
    cn_plot <- segment_layer(p)$data$cn_plot
    expect_equal(max(cn_plot), 3)
    expect_equal(min(cn_plot), 1.5)
})

test_that("plot_genome widens focal segments but not tiny ones", {
    segs <- data.frame(chr = "chr1", start = c(1, 200001, 300001),
                       end = c(200000, 210000, 300050), nbins = 1,
                       cn = c(2, 4, 4))
    p <- plot_genome(segs, small_genome(), min_width = 50000,
                     ignore_below = 1000)
    drawn <- segment_layer(p)$data
    widths <- (drawn$gend - drawn$gstart)[order(drawn$start)]
    expect_equal(widths, c(199999, 50000, 49))
})

test_that("plot_genome draws highlights and ignores off-genome ones", {
    segs <- read_segments(fixture("segs_cn_header.tsv"))
    highlights <- data.frame(chr = c("chr1", "chr9"), start = c(1e5, 1),
                             end = c(2e5, 10))
    p <- plot_genome(segs, small_genome(), highlights = highlights,
                     min_width = 0)
    rects <- layer_data_by_geom(p, "GeomRect")
    expect_length(rects, 3)
    expect_equal(nrow(rects[[2]]), 1)
})

test_that("plot_genome fails clearly on unknown chromosomes", {
    segs <- read_segments(example_segs_file())
    expect_error(plot_genome(segs, small_genome()), "not in the genome")
})

test_that("plot_chromosome restricts to the requested region", {
    segs <- read_segments(fixture("segs_cn_header.tsv"))
    corrected <- read_windows(fixture("corrected.wind"))
    names(corrected)[3] <- "cn"
    p <- plot_chromosome(segs, "chr1", small_genome(), xmin = 300000,
                         xmax = 460000,
                         gaps = read_regions(fixture("gaps.bed")),
                         cn_points = corrected,
                         annotations = read_regions(
                             fixture("annotations.bed")))
    expect_s3_class(p, "ggplot")
    expect_equal(p$labels$title, "chr1")
    expect_true(length(layer_data_by_geom(p, "GeomSegment")) >= 1)
    expect_length(layer_data_by_geom(p, "GeomPoint"), 1)
    expect_no_error(ggplot_build(p))
})

test_that("plot_chromosome thins dense CNVkit bins", {
    segs <- read_segments(fixture("tumor.cns"))
    bins <- read_windows(fixture("tumor.cnr"))
    p <- plot_chromosome(segs, "chr17", get_genome("hg38"), xmin = 7e6,
                         xmax = 7.5e6, cn_points = bins, max_points = 50)
    points <- layer_data_by_geom(p, "GeomPoint")[[1]]
    expect_lte(nrow(points), 50)
})

test_that("plot_chromosome errors on an unknown chromosome", {
    segs <- read_segments(fixture("segs_cn_header.tsv"))
    expect_error(plot_chromosome(segs, "chr9", small_genome()), "not found")
})

test_that("plot_chromosome_with_tracks stacks one panel per track", {
    segs <- read_segments(fixture("segs_cn_header.tsv"))
    ev <- load_window_evidence(c(fixture("tumor.wind"),
                                 fixture("normal.wind")))
    p <- plot_chromosome_with_tracks(segs, "chr1", small_genome(), ev$tracks,
                                     gaps = read_regions(fixture("gaps.bed")),
                                     cn_points = ev$cn_points)
    expect_s3_class(p, "patchwork")
    expect_length(p$patches$plots, 2)

    one <- plot_chromosome_with_tracks(segs, "chr1", small_genome(),
                                       ev$tracks[1])
    expect_length(one$patches$plots, 1)

    none <- plot_chromosome_with_tracks(segs, "chr1", small_genome(), list())
    expect_false(inherits(none, "patchwork"))
    expect_s3_class(none, "ggplot")
})

test_that("example data renders genome and chromosome PDFs", {
    segs <- read_segments(example_segs_file())
    genome <- get_genome("hg38")
    expect_true(all(segs$chr %in% genome$chr))
    ## Every segment should fall within its chromosome on hg38.
    expect_true(all(segs$end <= genome$length[match(segs$chr, genome$chr)]))

    annos <- data.frame(chr = c("chr8", "chr17"),
                        start = c(127735434, 7661779),
                        end = c(127742951, 7687538), label = c("MYC", "TP53"))
    plots <- list(plot_genome(segs, genome, annotations = annos),
                  plot_chromosome(segs, "chr17", genome, annotations = annos))
    out <- withr::local_tempfile(fileext = ".pdf")
    write_plots_pdf(plots, out)
    expect_true(file.exists(out))
    expect_gt(file.size(out), 1000)
})

test_that("a male's single X is neutral and drawn from a baseline of 1", {
    segs <- data.frame(chr = c("chr1", "chrX", "chrX"), start = 1,
                       end = c(1e6, 4e5, 8e5), nbins = 10, cn = c(2, 1, 2))
    segs$start[3] <- 400001
    male <- add_expected_cn(small_genome(), "male")
    p <- plot_genome(segs, male, min_width = 0)
    drawn <- segment_layer(p)$data
    drawn <- drawn[order(drawn$chr, drawn$start), ]
    expect_equal(as.character(drawn$cn_class), c("neutral", "neutral", "gain"))
    expect_equal(drawn$expected, c(2, 1, 1))

    ## without a sample sex the same X is a loss
    unset <- segment_layer(plot_genome(segs, small_genome(), min_width = 0))
    x_class <- unset$data$cn_class[unset$data$chr == "chrX" &
                                   unset$data$cn == 1]
    expect_equal(as.character(x_class), "loss")

    chr_x <- plot_chromosome(segs, "chrX", male)
    hline <- layer_data_by_geom(chr_x, "GeomHline")[[1]]
    expect_equal(hline$yintercept, 1)
    expect_equal(as.character(segment_layer(chr_x)$data$cn_class),
                 c("neutral", "gain"))
})

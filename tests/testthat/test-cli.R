run_cli <- function(args) {
    script <- normalizePath(test_path("..", "..", "cnplot.R"))
    rscript <- file.path(R.home("bin"), "Rscript")
    output <- suppressWarnings(system2(rscript, c(script, args),
                                       stdout = TRUE, stderr = TRUE))
    status <- attr(output, "status")
    return(list(status = if (is.null(status)) 0 else status,
                output = paste(output, collapse = "\n")))
}

test_that("CLI writes genome and per-chromosome pages", {
    out <- withr::local_tempfile(fileext = ".pdf")
    res <- run_cli(c("-s", normalizePath(example_segs_file()), "-o", out,
                     "--view", "both"))
    expect_equal(res$status, 0, info = res$output)
    expect_match(res$output, "five_column format, log2 values")
    expect_match(res$output, "Wrote 25 page")
    expect_true(file.exists(out))
})

test_that("CLI draws a region with paired coverage tracks", {
    out <- withr::local_tempfile(fileext = ".pdf")
    res <- run_cli(c("-s", normalizePath(fixture("segs_cn_header.tsv")),
                     "-G", normalizePath(fixture("small.genome")),
                     "-w", paste(normalizePath(fixture("tumor.wind")),
                                 normalizePath(fixture("normal.wind")),
                                 sep = ","),
                     "-g", normalizePath(fixture("gaps.bed")),
                     "-H", normalizePath(fixture("regions.bed")),
                     "-o", out, "-r", "chr1:100000:900000"))
    expect_equal(res$status, 0, info = res$output)
    expect_match(res$output, "depth ratio")
    expect_match(res$output, "Wrote 1 page")
})

test_that("CLI plots CNVkit output, one page per BED region", {
    out <- withr::local_tempfile(fileext = ".pdf")
    bed <- withr::local_tempfile(fileext = ".bed")
    writeLines(c("chr17\t7000000\t7200000\tTP53_upstream",
                 "chr17\t7200000\t7500000"), bed)
    res <- run_cli(c("-s", normalizePath(fixture("tumor.cns")),
                     "-w", normalizePath(fixture("tumor.cnr")),
                     "-R", bed, "-o", out))
    expect_equal(res$status, 0, info = res$output)
    expect_match(res$output, "Read 244 CNVkit bins")
    expect_match(res$output, "Wrote 2 page")
})

test_that("CLI fails clearly on bad input", {
    expect_false(run_cli(character())$status == 0)
    res <- run_cli(c("-s", normalizePath(fixture("tumor.cns")),
                     "-G", "hg42"))
    expect_false(res$status == 0)
    expect_match(res$output, "unknown genome")
})

test_that("CLI accepts --sample-sex and rejects bad values", {
    out <- withr::local_tempfile(fileext = ".pdf")
    res <- run_cli(c("-s", normalizePath(example_segs_file()), "-o", out,
                     "--sample-sex", "F"))
    expect_equal(res$status, 0, info = res$output)
    expect_match(res$output, "Dropping .* segments")

    res <- run_cli(c("-s", normalizePath(example_segs_file()), "-o", out,
                     "--sample-sex", "unknown"))
    expect_false(res$status == 0)
    expect_match(res$output, "male or female")
})

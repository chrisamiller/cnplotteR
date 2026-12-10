run_cli <- function(args) {
    script <- normalizePath(test_path("..", "..", "cnplot.R"))
    rscript <- file.path(R.home("bin"), "Rscript")
    output <- suppressWarnings(system2(rscript, c(script, args),
                                       stdout = TRUE, stderr = TRUE))
    status <- attr(output, "status")
    return(list(status = if (is.null(status)) 0 else status,
                output = output))
}

test_that("CLI writes genome and per-chromosome pages", {
    out <- withr::local_tempfile(fileext = ".pdf")
    res <- run_cli(c("-s", normalizePath(example_segs_file()), "--log2",
                     "-o", out, "--pages", "both"))
    expect_equal(res$status, 0)
    expect_match(paste(res$output, collapse = "\n"), "Wrote 25 page")
    expect_true(file.exists(out))
})

test_that("CLI draws a region with coverage tracks", {
    out <- withr::local_tempfile(fileext = ".pdf")
    res <- run_cli(c("-s", normalizePath(fixture("segs_cn_header.tsv")),
                     "-e", normalizePath(fixture("entrypoints.tsv")),
                     "-t", normalizePath(fixture("tumor.wind")),
                     "-n", normalizePath(fixture("normal.wind")),
                     "-c", normalizePath(fixture("corrected.wind")),
                     "-g", normalizePath(fixture("gaps.bed")),
                     "-o", out, "--pages", "chr1:100000-900000"))
    expect_equal(res$status, 0)
    expect_match(paste(res$output, collapse = "\n"), "depth ratio")
    expect_true(file.exists(out))
})

test_that("CLI fails without a segment file", {
    res <- run_cli(character())
    expect_false(res$status == 0)
})

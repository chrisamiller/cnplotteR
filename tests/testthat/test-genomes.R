test_that("built-in genomes have the UCSC totals for autosomes, X and Y", {
    totals <- c(hg18 = 3080419480, hg19 = 3095677412, hg38 = 3088269832,
                t2t_chm13 = 3117275501, mm9 = 2654895218, mm10 = 2725521370,
                mm39 = 2723414844)
    for (build in names(totals)) {
        genome <- get_genome(sub("_", "-", build))
        expect_equal(sum(genome$length), totals[[build]], info = build)
    }
    expect_equal(nrow(get_genome("hg38")), 24)
    expect_equal(nrow(get_genome("mm10")), 21)
    expect_equal(get_genome("mm39")$chr[c(1, 20, 21)],
                 c("chr1", "chrX", "chrY"))
})

test_that("aliases resolve case-insensitively", {
    expect_identical(get_genome("GRCh38"), get_genome("hg38"))
    expect_identical(get_genome("b38"), get_genome("hg38"))
    expect_identical(get_genome("hs1"), get_genome("t2t-chm13"))
    expect_identical(get_genome("GRCm39"), get_genome("mm39"))
    expect_true(all(c("b37", "b38", "mm9", "hg18") %in% list_genomes()))
})

test_that("b37 is hg19 without the chr prefix", {
    b37 <- get_genome("b37")
    hg19 <- get_genome("hg19")
    expect_equal(b37$chr[1:3], c("1", "2", "3"))
    expect_equal(b37$length, hg19$length)
    expect_equal(paste0("chr", b37$chr), hg19$chr)
})

test_that("female genomes drop Y", {
    expect_false("chrY" %in% get_genome("hg38", "female")$chr)
    expect_false("Y" %in% get_genome("b37", "female")$chr)
    expect_equal(nrow(get_genome("hg38", "female")), 23)
})

test_that("unknown genomes fail with the valid choices", {
    expect_error(get_genome("hg42"), "unknown genome 'hg42'.*hg38")
})

test_that("read_genome_file skips comments and extra columns", {
    genome <- read_genome_file(fixture("small.genome"))
    expect_equal(names(genome), c("chr", "length"))
    expect_equal(genome$chr, c("chr1", "chr2", "chrX"))
    expect_equal(genome$length, c(1e6, 5e5, 8e5))
})

test_that("read_genome_file tolerates a header row", {
    file <- withr::local_tempfile(fileext = ".genome")
    writeLines(c("chrom\tsize", "chr1\t100", "chr2\t50"), file)
    expect_equal(read_genome_file(file)$length, c(100, 50))
})

test_that("load_genome takes a file or a build name", {
    expect_equal(load_genome(fixture("small.genome"))$chr,
                 c("chr1", "chr2", "chrX"))
    expect_equal(nrow(load_genome("mm10", "female")), 20)
})

test_that("add_offsets gives cumulative start positions", {
    expect_equal(add_offsets(small_genome())$offset, c(0, 1e6, 1.5e6))
})

test_that("add_expected_cn halves X and Y only for males", {
    genome <- get_genome("hg38")
    expect_equal(unique(add_expected_cn(genome)$expected), 2)
    expect_equal(unique(add_expected_cn(genome, "female")$expected), 2)
    male <- add_expected_cn(genome, "male")
    expect_equal(male$expected[male$chr %in% c("chrX", "chrY")], c(1, 1))
    expect_equal(unique(male$expected[1:22]), 2)
    b37 <- add_expected_cn(get_genome("b37"), "male")
    expect_equal(b37$expected[b37$chr == "X"], 1)
})

test_that("expected_cn_for falls back to the baseline", {
    male <- add_expected_cn(small_genome(), "male")
    expect_equal(expected_cn_for(c("chrX", "chr1"), male), c(1, 2))
    expect_equal(expected_cn_for(c("chrX", "chr1"), small_genome()), c(2, 2))
})

test_that("normalize_sample_sex accepts M/F and any capitalization", {
    for (sex in c("M", "m", "Male", "MALE", "male")) {
        expect_equal(normalize_sample_sex(sex), "male")
    }
    for (sex in c("F", "f", "Female", "FEMALE", "female")) {
        expect_equal(normalize_sample_sex(sex), "female")
    }
    expect_null(normalize_sample_sex(NULL))
    expect_error(normalize_sample_sex("x"), "male or female.*'x'")
    expect_error(normalize_sample_sex(c("m", "f")), "male or female")
})

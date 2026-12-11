## Load the cnplot functions; tests run with the working directory set to
## tests/testthat, so the library lives two levels up.
for (lib_file in sort(list.files(test_path("..", "..", "R"), pattern = "\\.R$",
                                 full.names = TRUE))) {
    source(lib_file)
}

fixture <- function(name) {
    return(test_path("fixtures", name))
}

## Three segments per chromosome (hg38, log2), enough for genome-wide pages
example_segs_file <- function() {
    return(fixture("genome_segs_log2.tsv"))
}

small_genome <- function() {
    return(read_genome_file(fixture("small.genome")))
}

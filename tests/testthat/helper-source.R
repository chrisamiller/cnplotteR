## Load the cnplot functions; tests run with the working directory set to
## tests/testthat, so the library lives two levels up.
for (lib_file in sort(list.files(test_path("..", "..", "R"), pattern = "\\.R$",
                                 full.names = TRUE))) {
    source(lib_file)
}

fixture <- function(name) {
    return(test_path("fixtures", name))
}

example_segs_file <- function() {
    return(test_path("..", "..", "cn_segs.tsv"))
}

small_genome <- function() {
    return(read_genome_file(fixture("small.genome")))
}

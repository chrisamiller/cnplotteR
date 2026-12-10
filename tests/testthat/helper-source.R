## Load the cnplot functions; tests run with the working directory set to
## tests/testthat, so the library lives two levels up.
source(test_path("..", "..", "R", "cnplot.R"))

fixture <- function(name) {
    return(test_path("fixtures", name))
}

example_segs_file <- function() {
    return(test_path("..", "..", "cn_segs.tsv"))
}

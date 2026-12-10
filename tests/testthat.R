## Run from the repository root with:  Rscript tests/testthat.R
library(testthat)
test_dir(file.path("tests", "testthat"), stop_on_failure = TRUE)

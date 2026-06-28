## Code to prepare the DAdata dataset

DAdata <- read.csv(
  "data-raw/DAdata.csv",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

expected_names <- c(
  "PHQ1", "PHQ2", "PHQ3", "PHQ4", "PHQ5",
  "PHQ6", "PHQ7", "PHQ8", "PHQ9",
  "GAD1", "GAD2", "GAD3", "GAD4", "GAD5",
  "GAD6", "GAD7"
)

if (!identical(names(DAdata), expected_names)) {
  stop(
    "Column names of DAdata are not as expected.\n",
    "Expected: ", paste(expected_names, collapse = ", "), "\n",
    "Found: ", paste(names(DAdata), collapse = ", ")
  )
}

DAdata[] <- lapply(DAdata, function(x) {
  as.numeric(as.character(x))
})

if (anyNA(DAdata)) {
  warning("DAdata contains missing values after numeric conversion.")
}

usethis::use_data(
  DAdata,
  overwrite = TRUE,
  compress = "xz"
)

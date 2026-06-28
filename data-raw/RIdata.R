## Code to prepare the RIdata dataset

RIdata <- read.csv(
  "data-raw/RIdata.csv",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

expected_names <- c(
  "NF1", "SC1", "OT1", "CB1",
  "NF2", "SC2", "OT2", "CB2"
)

if (!identical(names(RIdata), expected_names)) {
  stop(
    "Column names of RIdata are not as expected.\n",
    "Expected: ", paste(expected_names, collapse = ", "), "\n",
    "Found: ", paste(names(RIdata), collapse = ", ")
  )
}

RIdata[] <- lapply(RIdata, function(x) {
  as.numeric(as.character(x))
})

if (anyNA(RIdata)) {
  warning("RIdata contains missing values after numeric conversion.")
}

usethis::use_data(
  RIdata,
  overwrite = TRUE,
  compress = "xz"
)

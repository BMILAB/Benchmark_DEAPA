# Fill in the input file and comparison groups, then click Source in RStudio.

# Input RDS: one PACdataset or a named list of PACdatasets.
data_file <- ""

# Leave NULL for one PACdataset; otherwise enter the list element name.
dataset_name <- NULL

# Two condition names from the sample metadata.
group1 <- ""
group2 <- ""

output_dir <- "results"

# Python executable for LABRAT_bulk; replace this if Python is not on PATH.
python_bin <- Sys.which("python")

# Keep the methods to run.
methods <- c(
  "satuRn", "edgeR", "DTUrtle", "limma", "swish",
  "satuRn_bulk", "edgeR_bulk", "DTUrtle_bulk", "limma_bulk", "swish_bulk",
  "DEXSeq_bulk", "DoubleExpSeq_bulk", "rats_bulk", "NBSplice_bulk",
  "fisher.test_DEPA_bulk", "SCAPE", "PASTA",
  "RUD", "sRUD", "RUP", "PSI", "wPSI", "LinearTD",
  "LABRAT_bulk", "fisher.test_DEAPA_bulk"
)

# Load functions from the same directory as this script.
script_file <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
script_dir <- if (is.null(script_file)) getwd() else {
  dirname(normalizePath(script_file, winslash = "/", mustWork = TRUE))
}
resolve_path <- function(path) {
  if (grepl("^([A-Za-z]:|/|\\\\)", path)) path else file.path(script_dir, path)
}
source(file.path(script_dir, "DEAPA_25_methods.R"), encoding = "UTF-8")

if (!nzchar(data_file) || !nzchar(group1) || !nzchar(group2)) {
  stop("Fill in data_file, group1 and group2 at the top of this script.")
}

# Read the selected dataset.
input <- readRDS(resolve_path(data_file))
if (inherits(input, "PACdataset")) {
  pac <- input
} else if (is.list(input) && !is.null(dataset_name) &&
           dataset_name %in% names(input)) {
  pac <- input[[dataset_name]]
} else {
  stop("For a dataset list, set dataset_name to one of: ",
       paste(names(input), collapse = ", "))
}
rm(input)

# Run selected methods and save results.
results <- run_DEAPA_25(
  pac = pac,
  groups = c(group1, group2),
  methods = methods,
  num_splits = 6L,
  seed = 1L,
  max_cells_per_chunk = 4000L,
  out_dir = resolve_path(output_dir),
  py_bin = python_bin,
  labrat_script = file.path(script_dir, "LABRAT_25.py")
)

print(results$status[, c("method", "status", "rows", "error")], row.names = FALSE)

#!/usr/bin/env Rscript

main <- function() {
args <- commandArgs(trailingOnly = TRUE)
output_dir <- if (length(args) >= 1L) args[[1L]] else "data/tonsil_atlas_v2"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

if (getRversion() < "4.3.0") {
  stop("HCATonsilData requires R 4.3 or later.", call. = FALSE)
}

required <- c("HCATonsilData", "ExperimentHub", "anndataR", "SingleCellExperiment")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
  stop(
    "Install the required Bioconductor packages first: ",
    paste(missing, collapse = ", "),
    call. = FALSE
  )
}

data_version <- "2.0"
package_version <- as.character(utils::packageVersion("HCATonsilData"))
cell_types <- c("epithelial", "myeloid")
available_cell_types <- HCATonsilData::listCellTypes(
  assayType = "RNA",
  version = data_version
)
if (!all(cell_types %in% available_cell_types)) {
  stop("One or more requested RNA compartments are unavailable in version ", data_version, ".")
}

manifest_path <- file.path(output_dir, "compartments.tsv")
manifest <- data.frame(
  cell_type = character(),
  annotation_version = character(),
  HCATonsilData_package_version = character(),
  h5ad_path = character(),
  cells = integer(),
  genes = integer(),
  stringsAsFactors = FALSE
)

previous_cache <- ExperimentHub::getExperimentHubOption("CACHE")
cache_dir <- tempfile("HCATonsilData-ExperimentHub-")
dir.create(cache_dir, recursive = TRUE)
on.exit({
  unlink(cache_dir, recursive = TRUE, force = TRUE)
  ExperimentHub::setExperimentHubOption("CACHE", previous_cache)
}, add = TRUE)
ExperimentHub::setExperimentHubOption("CACHE", cache_dir)

for (cell_type in cell_types) {
  if (identical(cell_type, "All")) {
    stop("Refusing to load cellType = 'All'.")
  }

  output_file <- file.path(output_dir, paste0(cell_type, "_RNA_v2.0.h5ad"))
  if (file.exists(output_file) && file.info(output_file)$size > 0) {
    message("Already present; skipping: ", output_file)
    manifest <- rbind(
      manifest,
      data.frame(
        cell_type = cell_type,
        annotation_version = data_version,
        HCATonsilData_package_version = package_version,
        h5ad_path = output_file,
        cells = NA_integer_,
        genes = NA_integer_,
        stringsAsFactors = FALSE
      )
    )
    write.table(manifest, manifest_path, sep = "\t", quote = FALSE, row.names = FALSE)
    next
  }

  message("Downloading RNA compartment: ", cell_type, " (annotation ", data_version, ")")
  sce <- HCATonsilData::HCATonsilData(
    assayType = "RNA",
    cellType = cell_type,
    version = data_version,
    processedCounts = FALSE
  )

  if (!"counts" %in% SummarizedExperiment::assayNames(sce)) {
    stop("No raw counts assay found for compartment: ", cell_type)
  }
  SummarizedExperiment::assay(sce, "counts") <- as.matrix(
    SummarizedExperiment::assay(sce, "counts")
  )
  sce$annotation_version <- data_version
  S4Vectors::metadata(sce)$annotation_version <- data_version
  S4Vectors::metadata(sce)$HCATonsilData_package_version <- package_version

  temp_file <- tempfile(
    pattern = paste0(".", cell_type, "_"),
    tmpdir = output_dir,
    fileext = ".h5ad"
  )
  write_compartment <- function() {
    on.exit(unlink(temp_file), add = TRUE)
    anndataR::write_h5ad(
      sce,
      temp_file,
      compression = "gzip",
      x_mapping = "counts",
      layers_mapping = FALSE
    )
    if (!file.rename(temp_file, output_file)) {
      stop("Could not move completed H5AD into place: ", output_file)
    }
  }
  write_compartment()

  manifest <- rbind(
    manifest,
    data.frame(
      cell_type = cell_type,
      annotation_version = data_version,
      HCATonsilData_package_version = package_version,
      h5ad_path = output_file,
      cells = ncol(sce),
      genes = nrow(sce),
      stringsAsFactors = FALSE
    )
  )
  write.table(manifest, manifest_path, sep = "\t", quote = FALSE, row.names = FALSE)
  message(
    "Saved ", output_file, " (",
    format(ncol(sce), big.mark = ","), " cells x ",
    format(nrow(sce), big.mark = ","), " genes)"
  )

  rm(sce)
  invisible(gc())
}

message("Finished. Compartment files and annotation versions are recorded in: ", manifest_path)
}

main()

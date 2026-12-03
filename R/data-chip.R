#' Clonal haematopoiesis hotspot coordinates
#'
#' Genomic ranges for the hotspot positions shipped with TINC.
#'
#' @format A named list of two `GRanges` objects, one for each reference
#'   assembly (`hg19` and `hg38`). Each range covers one base.
"chip_hotspots"

#' Clonal haematopoiesis variant coordinates
#'
#' Variant annotations used by [check_CHIP_variants()] to look up selected
#' clonal haematopoiesis variants in sequencing files.
#'
#' @format A named list of two tibbles, one for each reference assembly
#'   (`hg19` and `hg38`). Columns give chromosome (`chr`), nucleotide
#'   position (`pos`), reference and alternate alleles (`ref`, `alt`),
#'   transcript accession (`geneAccession`), gene symbol (`gene`),
#'   consequence (`consequence`) and protein change (`AAchange`).
"chip_mutations"

#' Example dataset for lefser
#'
#' The ZellerG_2014 dataset contains microbiome count data for CRC patients and
#' controls (MetaPhlAn2 profiles at all taxonomic levels). It was obtained from
#' the legacy curatedMetagenomicData resource on ExperimentHub (EH1954) using
#' `system.file("scripts", "zeller14.R", package = "lefser")`.
#'
#' @usage data("zeller14")
#' @format A [SummarizedExperiment][SummarizedExperiment::SummarizedExperiment-class]
#' with 1585 features, 199 samples
#' \describe{
#'   \item{study_condition}{adenoma, control, CRC}
#'   \item{age_category}{adult, senior}
#' }
#' @source \url{https://pubmed.ncbi.nlm.nih.gov/25432777/}
"zeller14"

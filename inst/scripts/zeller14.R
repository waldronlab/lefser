## Code to regenerate the `zeller14` example dataset (data/zeller14.rda)
##
## `zeller14` was created with curatedMetagenomicData < 3.0, whose
## `curatedMetagenomicData("ZellerG_2014.metaphlan_bugs_list.stool",
## counts = TRUE)` interface no longer exists. Current versions of
## curatedMetagenomicData provide re-processed (MetaPhlAn3, terminal nodes
## only) data with different features, so they cannot reproduce this dataset.
##
## The legacy MetaPhlAn2 resource is still available from ExperimentHub as
## EH1954 ("20181025.ZellerG_2014.metaphlan_bugs_list.stool"). This script
## retrieves it and applies the same conversion to counts that
## `curatedMetagenomicData(..., counts = TRUE)` used: relative abundance
## (percent) multiplied by the number of reads per sample / 100, rounded.
## The result is identical to the `zeller14` object shipped with lefser.

library(ExperimentHub)
library(SummarizedExperiment)
library(Biobase)

eh <- ExperimentHub()
eset <- eh[["EH1954"]]

exprs(eset) <- round(sweep(exprs(eset), 2L, eset$number_reads / 100, "*"))
zeller14 <- as(eset, "SummarizedExperiment")

## Check against the shipped dataset (all colData columns are kept); remove
## this check only when intentionally changing the dataset
e <- new.env()
data("zeller14", package = "lefser", envir = e)
stopifnot(isTRUE(all.equal(zeller14, e$zeller14)))

usethis::use_data(zeller14, overwrite = TRUE)

library(lefser)
zeller14 <- load_lefser_dataset("zeller14")

z14 <- zeller14[, zeller14$study_condition != "adenoma"]
tn <- get_terminal_nodes(rownames(z14))
z14tn <- z14[tn, ]
z14tn_ra <- relativeAb(z14tn)

res <- lefser(z14tn_ra, classCol = "study_condition")

z14_input <- rowNames2RowData(z14tn_ra)
test_that("lefserClades works", {
    resClades <<- expect_no_warning(
        lefserClades(z14_input, classCol = "study_condition")
    )
    expect_s3_class(resClades, "lefser_df_clades")
})

test_that("lefserPlotClad works", {
    ggt <- expect_no_warning(
        lefserPlotClad(df = resClades)
    )
    expect_s3_class(ggt, "ggtree")
})

test_that("lefserClades requires taxonomy in the rowData (#70)", {
    expect_error(
        lefserClades(z14tn_ra, classCol = "study_condition"),
        "must have taxonomy in its rowData.+rowNames2RowData"
    )
    noTax <- z14_input
    SummarizedExperiment::rowData(noTax) <-
        SummarizedExperiment::rowData(noTax)[, "species", drop = FALSE]
    expect_error(
        lefserClades(noTax, classCol = "study_condition"),
        "Found: species"
    )
})

test_that("lefserPlotClad checks its input (#70)", {
    expect_error(lefserPlotClad(df = res), "'lefser_df_clades' is needed")
    noTree <- resClades
    attr(noTree, "tree") <- NULL
    expect_error(lefserPlotClad(df = noTree), "no taxonomic tree")
    noMatch <- resClades
    noMatch$features <- paste0("x__", seq_len(nrow(noMatch)))
    expect_error(lefserPlotClad(df = noMatch), "None of the features")
})

test_that("lefserClades and lefserPlotClad support more than two classes (#115)", {
    z3 <- zeller14[get_terminal_nodes(rownames(zeller14)), ]
    z3_input <- rowNames2RowData(relativeAb(z3))
    classes <- levels(factor(z3$study_condition))
    resClades3 <- suppressMessages(
        lefserClades(z3_input, classCol = "study_condition")
    )
    expect_s3_class(resClades3, "lefser_df_clades")
    expect_gt(nrow(resClades3), 0L)
    expect_true(all(resClades3$scores > 0))
    expect_true(all(resClades3$class %in% classes))
    expect_identical(attr(resClades3, "classes"), classes)
    expect_identical(attr(resClades3, "multiclass"), "one-against-all")

    ggt <- expect_no_warning(lefserPlotClad(df = resClades3))
    expect_s3_class(ggt, "ggtree")
    expect_no_error(ggplot2::ggplot_build(ggt))
    ## points are filled by the enriched class
    expect_setequal(
        stats::na.omit(unique(ggt$data$sample)), unique(resClades3$class)
    )
    expect_error(
        lefserPlotClad(df = resClades3, colors = c("red", "blue")),
        "3 color names"
    )
    expect_s3_class(
        lefserPlotFeat(resClades3, resClades3$features[[1L]]), "ggplot"
    )
})

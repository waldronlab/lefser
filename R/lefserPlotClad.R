#' LEfSer plot cladogram
#'
#' \code{lefserPlotClad} plots a cladogram from the results of
#' \code{lefserClades}.
#'
#' @param df An object of class "lefesr_df_clades".
#' @param colors Colors corresponding to class 0 and 1.
#' Options: "c" (colorblind), "l" (lefse), "g" (greyscale).
#' Defaults to "c".
#' This argument also accepts a character(2) with two color names. For
#' results with more than two classes, supply one color name per class, in
#' the order of the class levels.
#' @param showTipLabels Logical. If TRUE, show tip labels. Default is FALSE.
#' @param showNodeLabels  Label's to be shown in the tree.
#' Options: "p" = phylum, "c" = class, "o" = order,
#' "f" = family, "g" = genus, "s" = species, "t" = strain.
#' It can accept several options, e.g., c("p", "c").
#'
#' @importFrom ggtree %<+%
#' @importFrom dplyr mutate case_when relocate
#'
#' @return A ggtree object.
#' @export
#'
#' @examples
#' data("zeller14")
#' z14 <- zeller14[, zeller14$study_condition != "adenoma"]
#' tn <- get_terminal_nodes(rownames(z14))
#' z14tn <- z14[tn, ]
#' z14tn_ra <- relativeAb(z14tn)
#' z14_input <- rowNames2RowData(z14tn_ra)
#'
#' resCl <- lefserClades(relab = z14_input, classCol = "study_condition")
#' ggt <- lefserPlotClad(df = resCl)
#'
#' ## More than two classes: keep the 'adenoma' condition
#' z14_input3 <- rowNames2RowData(relativeAb(zeller14[tn, ]))
#' resCl3 <- lefserClades(relab = z14_input3, classCol = "study_condition")
#' ggt3 <- lefserPlotClad(df = resCl3)
lefserPlotClad <- function(
    df,
    colors = c("c", "l", "g"),
    showTipLabels = FALSE,
    showNodeLabels = "p"
) {
    if (!inherits(df, "lefser_df_clades")) {
        stop(
            "An object of class 'lefser_df_clades' is needed.",
            " Please use the `lefserClades` function.",
            call. = FALSE
        )
    }
    tree <- attr(df, "tree")
    if (!inherits(tree, "phylo") || !length(tree$tip.label)) {
        stop(
            "'df' has no taxonomic tree; re-run `lefserClades()` on input ",
            "with taxonomy in the rowData (see `rowNames2RowData()`).",
            call. = FALSE
        )
    }
    if (!nrow(df)) {
        stop("'df' has no features to plot.", call. = FALSE)
    }

    df$features <- .extractTips(df$features)
    if (!any(df$features %in% c(tree$tip.label, tree$node.label))) {
        stop(
            "None of the features in 'df' match the taxonomic tree.",
            call. = FALSE
        )
    }

    classes <- .resultClasses(df)
    if (length(classes) > 2L) {
        ## More than two classes: scores are all positive, so the enriched
        ## class comes from the 'class' column
        colors <- .selectPalette(colors, n = length(classes))
        fillBreaks <- classes
        res <- mutate(df, sample = .data[["class"]])
    } else {
        colors <- .selectPalette(colors)
        controlVar <- attr(df, "lclassf")
        caseVar <- attr(df, "case")
        fillBreaks <- c(controlVar, caseVar)
        res <- df |>
            mutate(
                sample = case_when(
                    ## This assumes positive values always mean enriched in
                    ## the case condition.
                    .data[["scores"]] > 0 ~ .env[["caseVar"]],
                    TRUE ~ .env[["controlVar"]]
                )
            )
    }
    res <- res |>
        mutate(abs = abs(.data[["scores"]])) |>
        as.data.frame()

    labels <- c(tree$tip.label, tree$node.label)
    res$node <- match(res$features, labels)
    dat <- relocate(res, "node")

    internalNodes <- ape::Ntip(tree) + 1:ape::Nnode(tree)

    collapseThem <- purrr::map_int(
        internalNodes,
        ~ {
            chNods <- treeio::offspring(.data = tree, .node = .x, type = "tips")
            if (any(chNods %in% dat$node)) {
                return(NA)
            } else {
                return(.x)
            }
        }
    ) |>
        purrr::discard(is.na)

    nodLab <- match.arg(
        arg = showNodeLabels,
        choices = c("p", "c", "o", "f", "g", "s", "t"),
        several.ok = TRUE
    )
    nodLabRgx <- paste0("[", paste0(nodLab, collapse = ""), "]__")
    treeData <- dat |>
        mutate(abs = round(.data$abs, 1)) |>
        mutate(
            showNodeLabs = case_when(
                grepl(nodLabRgx, features) ~ features,
                TRUE ~ NA
            )
        )
    minval <- floor(min(treeData$abs, na.rm = TRUE))
    maxval <- floor(max(treeData$abs, na.rm = TRUE))

    gt <- ggtree::ggtree(
        tree,
        layout = "circular",
        branch.length = "none",
        linewidth = 0.2
    ) %<+%
        treeData

    gt <- gt +
        ggtree::geom_tippoint(
            mapping = ggtree::aes(fill = sample, size = abs),
            shape = 21,
            na.rm = TRUE
        ) +
        ggtree::geom_nodepoint(
            mapping = ggtree::aes(fill = sample, size = abs),
            shape = 21,
            na.rm = TRUE
        )

    if (showTipLabels) {
        gt <- gt +
            ggtree::geom_tiplab(
                mapping = ggtree::aes(label = features),
                size = 2,
                geom = "text",
                na.rm = TRUE
            )
    }

    gt2 <- gt +
        ggrepel::geom_label_repel(
            mapping = ggtree::aes(label = .data$showNodeLabs),
            na.rm = TRUE
        ) +
        ggtree::scale_fill_manual(
            values = colors,
            breaks = fillBreaks,
            name = "Sample",
            na.value = NA
        ) +
        ggplot2::scale_size(
            name = "Absolute\nLDA score",
            limits = c(minval, maxval),
            # range = range(seq_along(seq(minval, maxval, 1))),
            range = c(minval, maxval),
            breaks = seq(minval, maxval, 1)
        ) +
        ggtree::theme(legend.position = "right")

    for (i in collapseThem) {
        gt2 <- withCallingHandlers(
            ggtree::collapse(gt2, node = i),
            warning = function(w) {
                if (grepl("collapse", w$message)) {
                    invokeRestart("muffleWarning")
                }
            }
        )
    }
    return(gt2)
}

## This function extracts only the last element of the taxonomy
.extractTips <- function(pathStrs) {
    stringr::str_extract(pathStrs, "[^|]+$")
}

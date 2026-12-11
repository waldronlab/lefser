utils::globalVariables(c("features", "scores"))

#' Plots results from `lefser` function
#'
#' This function plots the biomarkers found by LEfSe, that are ranked according
#' to their effect sizes and linked to their abundance in each class.
#'
#' @import ggplot2
#' @importFrom dplyr arrange mutate row_number
#' @importFrom utils head tail
#'
#' @param df Data frame produced by `lefser`. This data frame contains the
#'   columns `c("features", "scores")`, and results with more than two classes
#'   also need the `class` column.
#'
#' @param colors Colors corresponding to class 0 and 1. Options: "c"
#'   (colorblind), "l" (lefse), "g" (greyscale). Defaults to "c". This argument
#'   also accepts a character(2) with two color names. For results with more
#'   than two classes, supply one color name per class, in the order of the
#'   class levels.
#'
#' @param trim.names Under the default (`TRUE`), this function extracts the most
#'   specific taxonomic rank of organism.
#'
#' @param title A character(1). The title of the plot.
#'
#' @param label.font.size A numeric(1). The font size of the feature labels. The
#'   default is `3`.
#'
#' @param label.font.color A character(1). The font color of the feature labels.
#'   The default is `"black"`.
#'
#' @param label.font.face A character(1). The font face of the feature labels.
#'   Options are "plain", "italic", "bold", or "bold.italic". The default is
#'   `"plain"`.
#'
#' @param ... Additional arguments passed to `geom_text()` (not used for
#'   results with more than two classes)
#'
#' @return
#' Function returns plot of effect size scores produced by `lefser`.
#' Positive scores represent the biomarker is more abundant in class '1'.
#' Negative scores represent the biomarker is more abundant in class '0'.
#' For results with more than two classes all scores are positive: the bars
#' are grouped and colored by the class in which the biomarker is most
#' abundant, and the feature labels are on the axis.
#'
#' @examples
#' example("lefser")
#' lefserPlot(res_class)
#'
#' # Plot with italicized feature labels
#' lefserPlot(res_class, label.font.face = "italic", label.font.color = "red")
#'
#' # More than two classes
#' lefserPlot(res_multiclass)
#'
#' @export
lefserPlot <- function(
    df,
    colors = c("c", "l", "g"),
    trim.names = TRUE,
    title = "",
    label.font.size = 3,
    label.font.color = "black",
    label.font.face = c("plain", "italic", "bold", "bold.italic"),
    ...
) {
    label.font.face <- match.arg(label.font.face)

    df <- .trunc(df, trim.names)
    classes <- attr(df, "classes")
    ## subsetting the results drops the attribute: use the 'class' column
    if (is.null(classes) && length(unique(stats::na.omit(df$class))) > 2L)
        classes <- sort(unique(stats::na.omit(df$class)))
    if (length(classes) > 2L) {
        return(.lefserPlotMulti(
            df, classes, colors, title,
            label.font.size, label.font.color, label.font.face
        ))
    }
    colors <- .selectPalette(colors)

    ## Create the `class` column
    if (!is.null(classes)) {
        class <- ifelse(df$scores > 0, tail(classes, 1), head(classes, 1))
        df$class <- factor(class, levels = classes)
    } else {
        class <- ifelse(df$scores > 0, 1, 0)
        df$class <- as.factor(class)
    }

    ## Add the `order` column based on the scores
    ## To make duplicated features behave independently
    df <- df |>
        arrange(scores) |>
        mutate(order = row_number())
        # mutate(order = seq_len(nrow(.)))

    plt <-
        ggplot(df, aes(factor(order), scores, width = 0.75)) + # Plot same x-axis values separately
        ylab("LDA SCORE (log 10)") +
        ggtitle(title) +
        theme_void() +
        theme(
            axis.title.y = element_blank(),
            axis.title.x = element_text(size = 11),
            axis.text.y = element_blank(),
            axis.text.x = element_text(vjust = 0.7, size = 9)
        ) +
        geom_bar(
            stat = "identity",
            aes(fill = class),
            color = "black",
            linewidth = 0.3
        ) +
        theme(
            # Legends
            legend.position = "top",
            legend.title = element_blank(),
            legend.key.height = unit(0.07, 'cm'),
            legend.key.width = unit(0.6, 'cm')
        ) +
        scale_fill_manual(values = colors) +
        geom_text(
            # Feature labeling
            aes(y = 0, label = features),
            hjust = ifelse(df$scores < 0, 0, 1),
            nudge_y = ifelse(df$scores < 0, 0.1, -0.1),
            color = label.font.color,
            size = label.font.size,
            fontface = label.font.face,
            ...
        ) +
        theme(
            # Guide lines
            panel.grid.major.x = element_line(
                color = "grey",
                linewidth = 0.5,
                linetype = "dotted"
            ),
            panel.grid.minor.x = element_line(
                color = "grey",
                linewidth = 0.5,
                linetype = "dotted"
            )
        ) +
        coord_flip()

    return(plt)
}

## Bar plot for results with more than two classes: scores are all positive,
## so the bars are grouped and colored by the enriched class
.lefserPlotMulti <- function(
    df, classes, colors, title,
    label.font.size, label.font.color, label.font.face
) {
    colors <- setNames(.selectPalette(colors, n = length(classes)), classes)
    df <- as.data.frame(df)
    df$class <- factor(df$class, levels = classes)
    ## Top to bottom: classes in level order, scores decreasing
    df <- df[order(df$class, -df$scores), , drop = FALSE]
    df$order <- factor(rev(seq_len(nrow(df))))

    ggplot(df, aes(.data$order, .data$scores, width = 0.75)) +
        geom_bar(
            stat = "identity",
            aes(fill = .data$class),
            color = "black",
            linewidth = 0.3
        ) +
        scale_x_discrete(breaks = df$order, labels = df$features) +
        scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
        scale_fill_manual(values = colors, drop = FALSE) +
        ylab("LDA SCORE (log 10)") +
        ggtitle(title) +
        theme_void() +
        theme(
            axis.title.x = element_text(size = 11),
            axis.text.x = element_text(vjust = 0.7, size = 9),
            axis.text.y = element_text(
                hjust = 1,
                size = label.font.size * ggplot2::.pt,
                color = label.font.color,
                face = label.font.face,
                margin = margin(r = 4)
            ),
            legend.position = "top",
            legend.title = element_blank(),
            legend.key.height = unit(0.07, "cm"),
            legend.key.width = unit(0.6, "cm"),
            panel.grid.major.x = element_line(
                color = "grey",
                linewidth = 0.5,
                linetype = "dotted"
            ),
            panel.grid.minor.x = element_line(
                color = "grey",
                linewidth = 0.5,
                linetype = "dotted"
            )
        ) +
        coord_flip()
}

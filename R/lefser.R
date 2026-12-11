wilcox_pstats <- function(datamat, class, index) {
    apply(datamat, 1L, function(values) {
        wx <- suppressWarnings({
            coin::wilcox_test(values ~ class, subset = index)
        })
        c(pvalue = coin::pvalue(wx), statistic = coin::statistic(wx))
    })
}

## Wilcoxon Rank-Sum Test for the sub-classes of two classes
fillPmatZmat <- function(class, subclass, relab_sub, p.threshold, method) {
    if (!nrow(relab_sub)) return(relab_sub)
    pass <- .wilcoxPass(class, subclass, relab_sub, p.threshold, method)
    relab_sub[pass, , drop = FALSE]
}

## Pairwise Wilcoxon Rank-Sum Tests between classes, as in LEfSe: every pair
## of classes is compared (subclass by subclass when subclasses are given) and
## the pairwise results are combined according to the 'multiclass' strategy
filterWilcoxon <- function(
    class, subclass, relab_sub, p.threshold, method, multiclass
) {
    if (!nrow(relab_sub)) return(relab_sub)
    lclass <- levels(class)
    if (is.null(subclass))
        subclass <- factor(rep("all", length(class)))
    pairs <- utils::combn(lclass, 2L, simplify = FALSE)
    ## features (rows) by class pairs (columns): do the two classes differ?
    differs <- vapply(pairs, function(pair) {
        index <- which(class %in% pair)
        .wilcoxPass(
            class = droplevels(class[index]),
            subclass = droplevels(subclass[index]),
            relab_sub = relab_sub[, index, drop = FALSE],
            p.threshold = p.threshold,
            method = method
        )
    }, logical(nrow(relab_sub)))
    differs <- matrix(differs, nrow = nrow(relab_sub))
    if (identical(multiclass, "one-against-one")) {
        ## every pair of classes differs
        keep <- rowSums(differs) == ncol(differs)
    } else {
        ## at least one class differs from all of the other classes
        keep <- Reduce(`|`, lapply(lclass, function(cl) {
            involved <- vapply(pairs, function(pair) cl %in% pair, logical(1L))
            rowSums(differs[, involved, drop = FALSE]) == sum(involved)
        }))
    }
    relab_sub[keep, , drop = FALSE]
}

## Which features (rows) differ between two classes in all of the
## subclass-by-subclass Wilcoxon Rank-Sum Tests, with a consistent direction.
## As in LEfSe (test_rep_wilcoxon_r in lefse.py), the direction of a
## comparison is that of the two medians. The first comparison sets the
## direction; every other comparison must have the same direction and medians
## that differ. LEfSe sorts the classes and subclasses by name (code point
## order), which is reproduced here because the first comparison is special.
.wilcoxPass <- function(class, subclass, relab_sub, p.threshold, method) {
    ## sample indices of each comparison: every subclass of the first class
    ## against every subclass of the second class
    lclass <- sort(levels(class), method = "radix")
    subclasses <- lapply(
        setNames(nm = lclass),
        function(cl) {
            sort(levels(droplevels(subclass[class == cl])), method = "radix")
        }
    )
    iters <- expand.grid(
        subclasses[[1L]], subclasses[[2L]], stringsAsFactors = FALSE
    )
    inds <- lapply(seq_len(nrow(iters)), function(i) {
        list(
            which(class == lclass[1L] & subclass == iters[i, 1L]),
            which(class == lclass[2L] & subclass == iters[i, 2L])
        )
    })
    ## nothing to compare, e.g., all subclasses of a class are missing
    if (!length(inds)) return(rep(FALSE, nrow(relab_sub)))

    ## uses Wilcoxon rank-sum test to test for significant differential abundances between
    ## subclasses of one class against subclasses of the other class; the
    ## p-values are saved in "pval_mat". "less_mat" and "tie_mat" record
    ## whether the median of the first class is lower than or equal to the
    ## median of the second class
    pval_mat <- matrix(
        NA,
        nrow = nrow(relab_sub),
        ncol = length(inds),
        dimnames = list(rownames(relab_sub), NULL)
    )
    less_mat <- tie_mat <- pval_mat
    rowMedians <- function(index) {
        apply(relab_sub[, index, drop = FALSE], 1L, stats::median)
    }
    for (i in seq_along(inds)) {
        results <- wilcox_pstats(
            relab_sub, class = class, index = unlist(inds[[i]])
        )
        pval_mat[, i] <- stats::p.adjust(results["pvalue", ], method = method)
        median1 <- rowMedians(inds[[i]][[1L]])
        median2 <- rowMedians(inds[[i]][[2L]])
        less_mat[, i] <- median1 < median2
        tie_mat[, i] <- median1 == median2
    }

    ## converts "pval_mat" into boolean matrix "logical_pval_mat" where
    ## p-values < 2 * wilcoxon.threshold, as in LEfSe
    logical_pval_mat <- !is.na(pval_mat) & pval_mat < p.threshold * 2.0

    ## determines which rows (features) have all significant p-values
    sub <- rowSums(logical_pval_mat) == ncol(logical_pval_mat)
    ## confirms that the medians of all comparisons after the first differ,
    ## in the direction of the first comparison
    others_less <- less_mat[, -1L, drop = FALSE]
    same_direction <- rowSums(others_less != less_mat[, 1L]) == 0L &
        rowSums(tie_mat[, -1L, drop = FALSE]) == 0L
    unname(sub & !is.na(same_direction) & same_direction)
}

## ensures that more than half of the values in each for each feature are unique
## if that is not the case then a count value is altered by adding it to a small value
## generated via normal distribution with mean=0 and sd=5% of the count value
createUniqueValues <- function(df, class) {
    orderedrows <- rownames(df)
    splitdf <- split(df, class)
    maxim <- vapply(table(class), function(x) max(x * 0.5, 4), numeric(1L))
    for (i in seq_along(splitdf)) {
        sdat <- splitdf[[i]]
        splitdf[[i]][] <- lapply(sdat, function(cols) {
            if (length(unique(cols)) > maxim[i]) cols else
                abs(
                    cols +
                        rnorm(
                            length(cols),
                            mean = 0,
                            sd = max(cols * 0.05, 0.01)
                        )
                )
        })
    }
    df <- do.call(rbind, unname(splitdf))
    df[match(orderedrows, rownames(df)), , drop = FALSE]
}


#' Perform LDA modeling
#'
#' @param data `data.frame()` of z-score values. Rows are samples and columns
#'   are features that pass the significance cutoff
#'
#' @param classes `character()` levels of the coerced "class" factor variable
#'   from `colData(relab)[[classCol]]`
#'
#' @return A named numeric vector of raw (not log-transformed) scores. With two
#'   classes the scores are signed (negative: first level, positive: second
#'   level). With more than two classes the scores are unsigned and are the
#'   maximum over all pairs of classes, as in LEfSe.
#'
#' @noRd
#' @keywords internal
ldaFunction <- function(data, classes) {
    ## Fitting LDA model
    lda.fit <- lda(class ~ ., data = data)
    w <- lda.fit$scaling[, 1] # extract LDA coefficients
    w.unit <- w / sqrt(sum(w^2)) # scaling LDA coefficient by their Euclidean norm to get unit-normalized coefficient

    ss <- data[, -match("class", colnames(data)), drop = FALSE]
    xy.matrix <- as.matrix(ss) # the original feature matrix

    ## Transform the original feature matrix
    LD <- xy.matrix %*% w.unit # discriminant scores

    ## Calculating Effect Size for each feature and each pair of classes
    ## Effect Size = the absolute difference between the mean discriminant
    ## scores of the two classes
    pairScores <- function(class1, class2) {
        ldc1 <- LD[data[, "class"] == class1]
        ldc2 <- LD[data[, "class"] == class2]
        effect_size <- abs(mean(ldc1) - mean(ldc2))

        ## Coefficient scaling
        ## Scale the unit-normalized LDA coefficients by the effect size
        scal <- w.unit * effect_size # scaled LDA coefficient
        coeff <- abs(scal) # absolute scaled LDA coefficient
        coeff[is.na(coeff)] <- 0

        ## Feature Importance
        ## difference between the class means for each feature
        lda.means.diff <- lda.fit$means[class2, ] - lda.fit$means[class1, ]
        ## Average the magnitudes as in LEfSe, then sign by the enriched class
        ## (negative: class1, positive: class2)
        sign(lda.means.diff) * (abs(lda.means.diff) + coeff) / 2
    }

    if (identical(length(classes), 2L)) {
        res <- pairScores(classes[1L], classes[2L])
    } else {
        ## More than two classes: the largest unsigned score of all pairs
        pairs <- utils::combn(classes, 2L, simplify = FALSE)
        res <- vapply(
            pairs,
            function(pair) abs(pairScores(pair[1L], pair[2L])),
            numeric(ncol(xy.matrix))
        )
        res <- matrix(res, nrow = ncol(xy.matrix))
        res <- apply(res, 1L, max)
    }
    ## Use the data column names rather than the deparsed formula terms in
    ## lda.fit$means, which backtick-quote and escape non-syntactic names
    names(res) <- setdiff(colnames(data), "class")

    return(res)
}


## Kruskal-Wallis Rank Sum Test p-values (adjusted by 'method') for each
## feature (row) of relab
kruskalPvalues <- function(relab, class, method) {
    kw.res <- apply(relab, 1L, function(x) {
        kruskal.test(x ~ class)[["p.value"]]
    })
    stats::p.adjust(kw.res, method = method)
}

## Kruskal-Wallis Rank Sum Test for the classes
filterKruskal <- function(relab, class, p.value, method = method,
    kw.res = kruskalPvalues(relab, class, method)) {
    # TRUE for p-values less than kw.threshold
    kw.sub <- kw.res < p.value

    # NAs are FALSE
    kw.sub[is.na(kw.sub)] <- FALSE

    # extracts features with statistically significant differential abundance
    # from "relab" matrix
    relab[kw.sub, , drop = FALSE]
}

#' R implementation of the LEfSe method
#'
#' Perform a LEfSe analysis: the function carries out differential analysis
#' between two or more sample classes for multiple features and uses linear discriminant analysis
#' to establish their effect sizes. Subclass information for each class can be incorporated
#' into the analysis (see examples). Features with large differences between sample classes
#' are identified as biomarkers.
#'
#' @details
#' The LEfSe method expects relative abundances in the `expr` input. A warning
#' will be emitted if the column sums do not result in 1. Use the \code{relativeAb}
#' helper function to convert the data in the
#' [`SummarizedExperiment`][SummarizedExperiment::SummarizedExperiment-class]
#' to relative abundances. The `checkAbundances` argument enables checking the
#' data for presence of relative abundances and can be turned off by setting
#' the argument to `FALSE`.
#'
#' @section Subclasses:
#' When `subclassCol` is given, every subclass of one class is compared with
#' every subclass of the other class with the Wilcoxon Rank-Sum Test. As in
#' LEfSe, a feature is kept when all of these tests are significant and the
#' medians of the two groups differ in the same direction in all of the
#' comparisons. Features that are absent from most samples can have
#' significant tests while the medians are all zero, and these are not kept.
#'
#' Two details are inherited from LEfSe. The first comparison sets the
#' direction and its medians may be equal; in that case the feature is kept
#' only when the class that sorts first is higher in all of the other
#' comparisons. Classes and subclasses are sorted by name in code point order
#' for this purpose (upper case before lower case, e.g., "CRC" before
#' "control"), whatever the order of the factor levels.
#'
#' One LEfSe rule is not implemented: LEfSe skips the Wilcoxon Rank-Sum Test
#' and uses only the medians when a subclass has fewer than 10 samples
#' (`--min_c`), so results can differ from LEfSe for small subclasses.
#'
#' @section More than two classes:
#' When `classCol` has more than two levels, the analysis follows the
#' multi-class LEfSe algorithm. The Kruskal-Wallis test compares all classes
#' at once. Each pair of classes is then compared with the Wilcoxon Rank-Sum
#' Test (subclass by subclass when `subclassCol` is given), and `multiclass`
#' sets how the pairwise results are combined. A single LDA model is fit to
#' all classes, and the score of a feature is the largest of its scores over
#' all pairs of classes. These scores are all positive, and the `class` column
#' gives the class with the highest mean abundance of the feature. Running
#' `lefser()` on each pair of classes separately is a different analysis and
#' gives different results.
#'
#' @param relab A [SummarizedExperiment-class][SummarizedExperiment::SummarizedExperiment-class]
#' with relative abundances in the assay
#' @param kruskal.threshold numeric(1) The p-value for the Kruskal-Wallis Rank
#' Sum Test (default 0.05). If multiple hypothesis testing is performed, this
#' threshold is applied to corrected p-values.
#' @param wilcox.threshold numeric(1) The p-value for the Wilcoxon Rank-Sum Test
#' when 'subclassCol' is present or 'classCol' has more than two levels
#' (default 0.05). If multiple hypothesis testing is
#' performed, this threshold is applied to corrected p-values.
#' @param lda.threshold numeric(1) The effect size threshold (default 2.0).
#' @param classCol character(1) Column name in `colData(relab)` indicating
#' class, usually a factor with two levels (e.g., `c("cases", "controls")`;
#' default "CLASS"). More than two levels are supported (see the 'More than
#' two classes' section). Unused factor levels are dropped.
#' @param subclassCol character(1) Optional column name in `colData(relab)`
#' indicating the subclasses, usually a factor with two levels (e.g.,
#' `c("adult", "senior")`; default NULL), but can be more than two levels.
#' @param assay The i-th assay matrix in the
#' [`SummarizedExperiment`][SummarizedExperiment::SummarizedExperiment-class]
#' ('relab'; #' default 1).
#' @param trim.names Default is `FALSE`. If `TRUE`, this function extracts
#' the most specific taxonomic rank of organism.
#' @param checkAbundances `logical(1)` Whether to check if the assay data in the
#'   `relab` input are relative abundances or counts. If counts are found, a
#'   warning will be emitted (default `TRUE`).
#' @param method Default is "none" as in the original LEfSe implementation.
#' Character string of length one, passed on to \link[stats]{p.adjust} to set
#' option for multiple testing. For multiple pairwise comparisons, each comparison
#' is adjusted separately. Options are "holm", "hochberg", "hommel",
#' "bonferroni", "BH", "BY", "fdr" (synonym for "BH"), and "none".
#' @param multiclass character(1) Only used when `classCol` has more than two
#' levels: how the pairwise Wilcoxon Rank-Sum Test results are combined.
#' With `"one-against-all"` (default, less strict), a feature is kept when at
#' least one class differs from all of the other classes. With
#' `"one-against-one"` (more strict), a feature is kept only when every pair
#' of classes differs. These correspond to `-y 0` and `-y 1` in the LEfSe
#' command line tool.
#' @param \ldots Additional inputs to lower level functions (not used).
#' @return
#' The function returns a `data.frame` with columns:
#' \describe{
#'   \item{features}{the feature names}
#'   \item{scores}{the LDA scores (log 10); negative scores indicate
#'   enrichment in the first (reference) level of `classCol`, and positive
#'   scores in the second level. With more than two classes, all scores are
#'   positive}
#'   \item{class}{the level of `classCol` in which the feature is enriched
#'   (`NA` for a score of exactly zero). With more than two classes, the
#'   class with the highest mean abundance of the feature}
#'   \item{pvalue}{the Kruskal-Wallis test p-value, adjusted according to
#'   `method`}
#' }
#'
#' @importFrom stats kruskal.test reorder rnorm
#' @importFrom coin pvalue statistic wilcox_test
#' @importFrom MASS lda
#' @importFrom methods as is
#' @importFrom stats setNames
#' @importFrom utils tail combn
#' @importFrom testthat capture_warnings
#' @import SummarizedExperiment
#'
#' @examples
#' data(zeller14)
#' zeller14 <- zeller14[, zeller14$study_condition != "adenoma"]
#' tn <- get_terminal_nodes(rownames(zeller14))
#' zeller14tn <- zeller14[tn,]
#' zeller14tn_ra <- relativeAb(zeller14tn)
#'
#' # (1) Using classes only
#' res_class <- lefser(relab = zeller14tn_ra, classCol = "study_condition")
#'
#' # (2) Using classes and sub-classes
#' res_subclass <- lefser(
#'     relab = zeller14tn_ra,
#'     classCol = "study_condition",
#'     subclassCol = "age_category"
#' )
#'
#' # (3) More than two classes
#' data(zeller14)
#' zeller14tn3 <- zeller14[get_terminal_nodes(rownames(zeller14)), ]
#' zeller14tn3_ra <- relativeAb(zeller14tn3)
#' res_multiclass <- lefser(
#'     relab = zeller14tn3_ra,
#'     classCol = "study_condition"
#' )
#' @export
lefser <- function(
    relab,
    kruskal.threshold = 0.05,
    wilcox.threshold = 0.05,
    lda.threshold = 2.0,
    classCol = "CLASS",
    subclassCol = NULL,
    assay = 1L,
    trim.names = FALSE,
    checkAbundances = TRUE,
    method = "none",
    multiclass = c("one-against-all", "one-against-one"),
    ...
) {
    multiclass <- match.arg(multiclass)
    relab_data <- assay(relab, i = assay)
    if ("class" %in% rownames(relab_data)) {
        stop(
            "A feature is named 'class', which is reserved; rename it with ",
            "`rownames()` before running lefser",
            call. = FALSE
        )
    }

    ## Check whether relative abundance is provided or not
    if (
        checkAbundances &&
            !identical(
                all.equal(
                    colSums(relab_data),
                    rep(1e6, ncol(relab_data)),
                    check.attributes = FALSE
                ),
                TRUE
            )
    ) {
        warning("Convert counts to relative abundances with 'relativeAb()'")
    }

    ## Extract the class/subclass information
    classf <- colData(relab)[[classCol]]
    classf <- droplevels(as.factor(classf))
    lclassf <- levels(classf)
    if (is.null(classf) || length(lclassf) < 2L) {
        msg <- "'classCol' must refer to a valid variable with two or more levels"
        stop(msg)
    }
    multi <- length(lclassf) > 2L
    if (multi && anyNA(classf)) {
        stop(
            "'classCol' has missing values; remove those samples first",
            call. = FALSE
        )
    }
    if (multi) {
        message(
            "The outcome variable is specified as '",
            classCol,
            "' with ", length(lclassf), " classes: ",
            paste0("'", lclassf, "'", collapse = ", "),
            ".\n Scores are positive for all classes; see the 'class' column",
            " for the class in which each feature is enriched."
        )
    } else {
        message(
            "The outcome variable is specified as '",
            classCol,
            "' and the reference category is '",
            lclassf[1],
            "'.\n See `?factor` or `?relevel` to change the reference category."
        )
    }

    ## Kruskal-Wallis Rank Sum Test for the classes
    kw_pvalues <- kruskalPvalues(
        relab = relab_data, class = classf, method = method
    )
    relab_sub <- filterKruskal(
        relab = relab_data,
        class = classf,
        p.value = kruskal.threshold,
        method = method,
        kw.res = kw_pvalues
    )

    ## Wilcoxon Rank-Sum Test for the sub-classes
    subclass <- NULL
    if (!is.null(subclassCol)) {
        subclass <- as.factor(colData(relab)[[subclassCol]])
        subclass <- droplevels(subclass)
    }
    if (multi) {
        ## pairwise tests between classes, also without sub-classes
        relab_sub <- filterWilcoxon(
            class = classf,
            subclass = subclass,
            relab_sub = relab_sub,
            p.threshold = wilcox.threshold,
            method = method,
            multiclass = multiclass
        )
    } else if (!is.null(subclass)) {
        ## z-statistics result of the features passing the significance cut-off
        relab_sub <- fillPmatZmat(
            class = classf,
            subclass = subclass,
            relab_sub = relab_sub,
            p.threshold = wilcox.threshold,
            method = method
        )
    }

    ## Return an empty data table if there is no significant features
    if (nrow(relab_sub) == 0L) {
        return(.return_no_results())
    }

    ## Transposed relative abundance matrix with the 'class' column
    relab_sub_t <- t(relab_sub)
    relab_sub_t_df <- as.data.frame(relab_sub_t)

    # relab_sub_t_df <- createUniqueValues(df = relab_sub_t_df, class = classf)
    relab_sub_t_df <- cbind(relab_sub_t_df, class = classf)

    ## LDA model
    warn <- testthat::capture_warnings(
        raw_lda_scores <- ldaFunction(relab_sub_t_df, lclassf)
    )

    ## Warning collinearity and recommend `get_terminal_nodes`
    if (length(warn) && nzchar(warn)) {
        msg <- "Variables in the input are collinear. Try only with the terminal nodes using `get_terminal_nodes` function"
        warning(msg)
    }
    ## Processing LDA scores
    processed_scores <-
        sign(raw_lda_scores) * log((1 + abs(raw_lda_scores)), 10)
    processed_sorted_scores <- sort(processed_scores) # sorting of scores
    sorted_features <- names(processed_sorted_scores)
    if (multi) {
        ## the class with the highest mean abundance
        class_means <- vapply(
            lclassf,
            function(cl) rowMeans(relab_sub[, classf == cl, drop = FALSE]),
            numeric(nrow(relab_sub))
        )
        class_means <- matrix(
            class_means, nrow = nrow(relab_sub),
            dimnames = list(rownames(relab_sub), lclassf)
        )
        enriched <- lclassf[
            apply(class_means[sorted_features, , drop = FALSE], 1L, which.max)
        ]
    } else {
        enriched <- c(lclassf[1L], NA_character_, lclassf[2L])[
            sign(processed_sorted_scores) + 2L
        ]
    }
    scores_df <- data.frame(
        features = sorted_features,
        scores = as.vector(processed_sorted_scores),
        class = enriched,
        pvalue = unname(kw_pvalues[sorted_features]),
        stringsAsFactors = FALSE
    )
    scores_df <- .trunc(scores_df, trim.names) # short-form of taxa name

    ## Filter with LDA threshold
    threshold_scores <- abs(scores_df$scores) >= lda.threshold
    res_scores <- scores_df[threshold_scores, , drop = FALSE]
    class(res_scores) <- c("lefser_df", class(res_scores))
    attr(res_scores, "classes") <- lclassf
    if (nrow(res_scores) == 0L) {
        return(.return_no_results())
    }

    ## Add attributes with argument values
    ## This is used for plottin functions
    attr(res_scores, "inputSE") <- relab
    attr(res_scores, "kth") <- kruskal.threshold
    attr(res_scores, "wth") <- wilcox.threshold
    attr(res_scores, "ldath") <- lda.threshold
    attr(res_scores, "class_arg") <- classCol
    attr(res_scores, "subclass_arg") <- subclassCol
    attr(res_scores, "method") <- method
    attr(res_scores, "multiclass") <- if (multi) multiclass
    # attr(res_scores, "lgroupf") <- lgroupf[1]
    # attr(res_scores, "case") <- lgroupf[2]

    ## Some more attributes to create the cladogram.
    # pathStrings <- .selectPathStrings(relab, res_scores)
    # # attr(res_scores, "pathStrings") <- pathStrings
    # attr(res_scores, "tree") <- .toTree(pathStrings)
    attr(res_scores, "lclassf") <- lclassf[1]
    attr(res_scores, "case") <- if (!multi) lclassf[2]

    res_scores
}

.return_no_results <- function() {
    message("No significant features found.")
    res_scores <- data.frame(
        features = character(), scores = numeric(), class = character(),
        pvalue = numeric()
    )
    class(res_scores) <- c("lefser_df", class(res_scores))
    return(res_scores)
}

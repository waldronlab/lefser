checkEnding <- function(resObj, index, column, value) {
    endsWith(resObj[index, column], value)
}

library(lefser)
zeller14 <- load_lefser_dataset("zeller14")
zeller142 <- zeller14[, zeller14$study_condition != "adenoma"]
tn <- get_terminal_nodes(rownames(zeller142))
zellersub <- zeller142[tn, ]
zellersubra <- relativeAb(zellersub)

## Set the level for class
colData(zellersubra)$study_condition <- factor(colData(zellersubra)$study_condition,
                                               levels = c("control", "CRC"))

test_that("lefser and lefserPlot work", {
    
    ## This is a fractional tolerance, i.e. 0.001 -> 0.1% fractional difference allowed
    tol <- 0.001 
    
    ## Subsetting a DataFrame with NULL
    set.seed(1234)
    expect_warning(expect_error(lefser(zellersub, classCol = NULL, subclassCol = NULL)))
    withr::with_seed(1,
      results <- lefser(zellersubra, classCol = "study_condition", subclassCol = NULL)
    )
    # TODO: compare results between LEfSe and lefser
    expect_equal(results[1, "scores"], -4.313678, tolerance = tol)
    expect_equal(results[nrow(results), "scores"], 4.099828, tolerance = tol)
    withr::with_seed(1, 
      results2 <- lefser(zellersubra, classCol = "study_condition", subclassCol = "age_category")
    )
    ## the same 11 features as LEfSe 1.1.2 (#116)
    expect_equal(nrow(results2), 11)
    expect_equal(results2$scores,
                 c(-3.795433, -3.700955, -3.521588, -3.157249, -3.130102,
                   -3.085788, -2.509644, -2.051811,  2.391415,  2.728276,
                   3.336650),
                 tolerance = tol)
    
    expect_equal(colnames(results), c("features", "scores", "class", "pvalue"))
    expect_equal(colnames(results2), c("features", "scores", "class", "pvalue"))
    ## class and Kruskal-Wallis p-value columns (#56)
    for (res in list(results, results2)) {
        expect_identical(
            res$class,
            ifelse(res$scores > 0, "CRC", "control")
        )
        expect_true(all(res$pvalue < 0.05))
    }
    kw <- apply(assay(zellersubra)[results2$features, ], 1L, function(x)
        kruskal.test(x ~ zellersubra$study_condition)$p.value)
    expect_equal(results2$pvalue, unname(kw))

    # Perform text-based checks only if system locale is en_US.UTF-8
    skip_if_not(identical(Sys.getlocale("LC_COLLATE"), "en_US.UTF-8"))
    expect_true(checkEnding(results, 1, "features", "t__GCF_000209875"))
    expect_true(
        checkEnding(results, nrow(results), "features", "s__Subdoligranulum_unclassified")
    )
    expect_true(checkEnding(results2, 1, "features", "t__GCF_000159975"))
    expect_true(checkEnding(
        results2, nrow(results2), "features", "s__Oscillibacter_unclassified"
    ))
    ## the features selected by LEfSe 1.1.2 (#116)
    expect_true(all(
        mapply(endsWith, results2$features, c(
            "t__GCF_000159975",
            "t__GCF_000173975",
            "t__Streptococcus_salivarius_unclassified",
            "t__GCF_000173455",
            "t__GCF_000153885",
            "t__GCF_000185525",
            "t__Streptococcus_infantis_unclassified",
            "t__Streptococcus_sanguinis_unclassified",
            "t__GCF_000242155",
            "t__Clostridium_symbiosum_unclassified",
            "s__Oscillibacter_unclassified"
        ))
    ))
    
    plt <- expect_no_warning(
        lefserPlot(results2)
    )
    expect_s3_class(plt, "ggplot")
    
    expect_error(
        lefserPlot(results2, label.font.face = "invalid"),
        "'arg' should be one of"
    )
})

test_that("no significant results behaviors are consistent", {
    expect_message(
        res1 <- lefser(zellersubra, classCol = "study_condition", subclassCol = "age_category", wilcox.threshold = 1e-10),
        "No significant features found."
    )
    expect_message(
        res2 <- lefser(zellersubra, classCol = "study_condition", subclassCol = "age_category", kruskal.threshold = 1e-10),
        "No significant features found."
    )
    expect_message(
        res3 <- lefser(zellersubra, classCol = "study_condition", subclassCol = "age_category", lda.threshold = 1e6),
        "No significant features found."
    )
    expect_equal(nrow(res1), 0L)
    expect_equal(nrow(res2), 0L)
    expect_equal(nrow(res3), 0L)
    expect_equal(colnames(res1), c("features", "scores", "class", "pvalue"))
    expect_equal(colnames(res2), c("features", "scores", "class", "pvalue"))
    expect_equal(colnames(res3), c("features", "scores", "class", "pvalue"))
})

test_that("Relative abundance", {
    expect_warning(lefser(zellersub, classCol = "study_condition"), regexp = "^Convert counts.+")
    expect_equal(assayNames(zellersubra), c("rel_abs", "exprs"))
    expect_equal(colSums(assay(zellersubra, "rel_abs")), rep(1e6, ncol(zellersubra)), check.attributes = FALSE)
    set.seed(1)
    expect_warning(x <- lefser(zeller142, classCol = "study_condition"),
                   "Variables in the input are collinear")
})

test_that("ldaFunction correctly identifies classes and calculates scores", {
    class_A_data <- data.frame(
        feature1 = c(10, 11, 12),
        feature2 = c(2, 0, 4),
        class = "A"
    )

    class_B_data <- data.frame(
        feature1 = c(2, 0, 4),
        feature2 = c(10, 11, 12),
        class = "B"
    )

    test_data <- rbind(class_A_data, class_B_data)
    test_data$class <- factor(test_data$class, levels = c("A", "B"))

    classes_levels <- levels(test_data$class)

    lda_scores <- lefser:::ldaFunction(
        data = test_data, classes = classes_levels
    )

    expect_type(lda_scores, "double")
    expect_named(lda_scores, c("feature1", "feature2"))
    ## feature1 is enriched in the first level (A) and feature2 in the second
    ## (B); the two are mirror images, so scores have equal magnitude
    expect_equal(
        lda_scores,
        c(feature1 = -9, feature2 = 9),
        tolerance = 1e-8
    )

    ## Reversing the factor levels flips the sign only (#104)
    rev_data <- test_data
    rev_data$class <- factor(rev_data$class, levels = c("B", "A"))
    rev_scores <- lefser:::ldaFunction(
        data = rev_data, classes = levels(rev_data$class)
    )
    expect_equal(rev_scores, -lda_scores, tolerance = 1e-8)
})

test_that("class and pvalue are correct for non-syntactic feature names (#56)", {
    set.seed(42)
    n <- 20
    grp <- factor(rep(c("ctrl", "case"), each = n), levels = c("ctrl", "case"))
    m <- rbind(
        c(rpois(n, 2000), rpois(n, 9000)),
        c(rpois(n, 9000), rpois(n, 2000)),
        rpois(2 * n, 5000)
    )
    rownames(m) <- c("k__A|s__B C", "x\\y", "q`z")
    se <- SummarizedExperiment(
        assays = list(counts = m), colData = DataFrame(grp = grp)
    )
    res <- suppressWarnings(
        lefser(se, classCol = "grp", lda.threshold = 0, checkAbundances = FALSE)
    )
    expect_setequal(res$features, c("k__A|s__B C", "x\\y"))
    expect_false(anyNA(res$pvalue))
    expect_identical(
        res$class[match(c("k__A|s__B C", "x\\y"), res$features)],
        c("case", "ctrl")
    )
})

test_that("a feature named 'class' gives an informative error", {
    se <- zellersubra[1:3, ]
    rownames(se)[1] <- "class"
    expect_error(
        lefser(se, classCol = "study_condition"), "named 'class'"
    )
})

test_that("pvalue is reported with trim.names = TRUE (#56)", {
    res <- withr::with_seed(1, lefser(
        zellersubra, classCol = "study_condition", trim.names = TRUE,
        method = "BH"
    ))
    expect_true(nrow(res) > 0L)
    expect_false(anyNA(res$pvalue))
    expect_true(all(res$pvalue < 0.05))
})

test_that("lefser supports more than two classes (#17)", {
    z3 <- zeller14[get_terminal_nodes(rownames(zeller14)), ]
    z3 <- relativeAb(z3)
    classes <- levels(factor(z3$study_condition))
    expect_length(classes, 3L)

    expect_message(
        res <- lefser(z3, classCol = "study_condition"),
        "with 3 classes"
    )
    expect_s3_class(res, "lefser_df")
    expect_gt(nrow(res), 0L)
    expect_equal(colnames(res), c("features", "scores", "class", "pvalue"))
    ## unsigned scores, with the enriched class in the 'class' column
    expect_true(all(res$scores >= 2))
    expect_true(all(res$class %in% classes))
    expect_identical(attr(res, "classes"), classes)
    expect_identical(attr(res, "multiclass"), "one-against-all")
    ## class = the class with the highest mean abundance
    means <- vapply(classes, function(cl) {
        rowMeans(assay(z3)[res$features, z3$study_condition == cl, drop = FALSE])
    }, numeric(nrow(res)))
    expect_identical(res$class, classes[apply(means, 1L, which.max)])
    ## p-values are from the Kruskal-Wallis test of all classes
    kw <- apply(assay(z3)[res$features, ], 1L, function(x)
        kruskal.test(x ~ z3$study_condition)$p.value)
    expect_equal(res$pvalue, unname(kw))

    ## the strict strategy keeps a subset of the features
    res_strict <- suppressMessages(lefser(
        z3, classCol = "study_condition", multiclass = "one-against-one",
        lda.threshold = 0
    ))
    res_all <- suppressMessages(lefser(
        z3, classCol = "study_condition", lda.threshold = 0
    ))
    expect_lt(nrow(res_strict), nrow(res_all))
    expect_true(all(res_strict$features %in% res_all$features))

    ## with subclasses
    res_sub <- suppressMessages(lefser(
        z3, classCol = "study_condition", subclassCol = "age_category",
        lda.threshold = 0
    ))
    expect_true(all(res_sub$features %in% res_all$features))
    expect_lte(nrow(res_sub), nrow(res_all))

    ## plots
    expect_s3_class(lefserPlot(res), "ggplot")
    built <- ggplot2::ggplot_build(lefserPlot(res))
    expect_equal(nrow(built$data[[1L]]), nrow(res))
    ## subsetting drops the attributes; the 'class' column is used instead
    expect_equal(
        nrow(ggplot2::ggplot_build(lefserPlot(res[-1L, ]))$data[[1L]]),
        nrow(res) - 1L
    )
    ## a single feature passing the tests
    one <- suppressMessages(lefser(
        z3, classCol = "study_condition", multiclass = "one-against-one"
    ))
    expect_equal(nrow(one), 1L)
    z3na <- z3
    z3na$study_condition[1L] <- NA
    expect_error(
        suppressWarnings(lefser(z3na, classCol = "study_condition")),
        "missing values"
    )
    expect_s3_class(
        lefserPlot(res, colors = c("red", "blue", "orange")), "ggplot"
    )
    expect_error(lefserPlot(res, colors = c("red", "blue")), "3 color names")
    ## lefserPlotFeat: a label per class and a line between classes (#115)
    pf <- expect_no_warning(lefserPlotFeat(res, res$features[1L]))
    expect_s3_class(pf, "ggplot")
    built <- ggplot2::ggplot_build(pf)
    geoms <- vapply(pf$layers, function(l) class(l$geom)[1L], character(1L))
    expect_equal(sum(geoms == "GeomLabel"), 3L)
    expect_equal(nrow(built$data[[which(geoms == "GeomVline")]]), 2L)
    pf_sub <- lefserPlotFeat(res_sub, res_sub$features[1L])
    expect_no_error(ggplot2::ggplot_build(pf_sub))
})

test_that("filterWilcoxon combines the pairwise class comparisons", {
    class <- factor(rep(c("A", "B", "C"), each = 20))
    ## deterministic values: B and C interleave in 'onlyA'
    relab <- rbind(
        onlyA = c(101:120, seq(1, 39, by = 2), seq(2, 40, by = 2)),
        allDiffer = c(101:120, 51:70, 1:20),
        none = c(seq(1, 58, by = 3), seq(2, 59, by = 3), seq(3, 60, by = 3))
    )
    colnames(relab) <- paste0("s", seq_len(60))
    oaa <- lefser:::filterWilcoxon(
        class, NULL, relab, p.threshold = 0.05, method = "none",
        multiclass = "one-against-all"
    )
    expect_identical(rownames(oaa), c("onlyA", "allDiffer"))
    oao <- lefser:::filterWilcoxon(
        class, NULL, relab, p.threshold = 0.05, method = "none",
        multiclass = "one-against-one"
    )
    expect_identical(rownames(oao), "allDiffer")
})

test_that("ldaFunction gives the maximum pairwise score for 3 classes", {
    set.seed(17)
    dat <- data.frame(
        f1 = c(rnorm(20, 10), rnorm(20, 5), rnorm(20, 0)),
        f2 = c(rnorm(20, 0), rnorm(20, 0), rnorm(20, 3)),
        class = factor(rep(c("A", "B", "C"), each = 20))
    )
    scores <- lefser:::ldaFunction(dat, levels(dat$class))
    expect_named(scores, c("f1", "f2"))
    expect_true(all(scores > 0))
    ## the most distant pair of classes sets the score
    pair_scores <- vapply(
        list(c("A", "B"), c("A", "C"), c("B", "C")),
        function(pair) {
            fit <- MASS::lda(class ~ ., data = dat)
            w <- fit$scaling[, 1] / sqrt(sum(fit$scaling[, 1]^2))
            LD <- as.matrix(dat[, c("f1", "f2")]) %*% w
            es <- abs(
                mean(LD[dat$class == pair[1]]) - mean(LD[dat$class == pair[2]])
            )
            (abs(fit$means[pair[1], ] - fit$means[pair[2], ]) + abs(w * es)) / 2
        },
        numeric(2L)
    )
    expect_equal(unname(scores), unname(apply(pair_scores, 1L, max)))
})

test_that("subclass Wilcoxon tests work with equal cell sizes", {
    class <- factor(rep(c("A", "B"), each = 20))
    subclass <- factor(rep(rep(c("x", "y"), each = 10), 2))
    relab <- rbind(f1 = c(101:120, 1:20), f2 = rep(c(1:10, 10:1), 2))
    colnames(relab) <- paste0("s", seq_len(40))
    res <- lefser:::fillPmatZmat(class, subclass, relab, 0.05, "none")
    expect_identical(rownames(res), "f1")
})

test_that("subclass comparisons use the direction of the medians (#116)", {
    class <- factor(rep(c("A", "B"), each = 20))
    subclass <- factor(rep(rep(c("x", "y"), each = 10), 2))
    ## mostly zeros with a few large values in class A: the Wilcoxon tests are
    ## significant but the medians are zero in every class and subclass
    sparse <- c(rep(c(rep(0, 6), 5:8), 2), rep(0, 20))
    relab <- rbind(
        consistent = c(101:120, 1:20),
        ## A.x is above and A.y is below both subclasses of B
        opposite = c(101:110, 1:10, 51:60, 61:70),
        zeroMedians = sparse
    )
    colnames(relab) <- paste0("s", seq_len(40))
    ## all of the Wilcoxon tests are significant
    pvals <- vapply(
        list(c(1:10, 21:30), c(1:10, 31:40), c(11:20, 21:30), c(11:20, 31:40)),
        function(index) {
            lefser:::wilcox_pstats(relab, class = class, index = index)[
                "pvalue",
            ]
        },
        numeric(3L)
    )
    expect_true(all(pvals < 0.1))
    pass <- lefser:::.wilcoxPass(class, subclass, relab, 0.05, "none")
    expect_identical(pass, c(TRUE, FALSE, FALSE))
    ## the order of the class levels does not matter
    class_rev <- factor(class, levels = c("B", "A"))
    expect_identical(
        lefser:::.wilcoxPass(class_rev, subclass, relab, 0.05, "none"), pass
    )
    ## The first comparison (A.x against B.x) may have equal medians: the
    ## feature is then kept only when the class that sorts first is higher in
    ## the other comparisons
    tieA <- c(rep(10, 6), 50:53, 101:110, rep(10, 10), (1:10) / 10)
    tieB <- c(rep(10, 10), (1:10) / 10, rep(10, 6), 50:53, 101:110)
    tied <- rbind(firstHigher = tieA, firstLower = tieB)
    colnames(tied) <- colnames(relab)
    expect_identical(
        lefser:::.wilcoxPass(class, subclass, tied, 0.05, "none"),
        c(TRUE, FALSE)
    )
    ## the tie is not in the first comparison when the subclasses swap names
    swapped <- factor(ifelse(subclass == "x", "y", "x"))
    expect_identical(
        lefser:::.wilcoxPass(class, swapped, tied, 0.05, "none"),
        c(FALSE, FALSE)
    )
    ## classes are sorted in code point order ("CRC" before "control"),
    ## whatever the order of the factor levels
    for (lev in list(c("CRC", "control"), c("control", "CRC"))) {
        class2 <- factor(rep(c("CRC", "control"), each = 20), levels = lev)
        expect_identical(
            lefser:::.wilcoxPass(class2, subclass, tied, 0.05, "none"),
            c(TRUE, FALSE)
        )
    }
    ## a single comparison (no subclasses) only needs a significant test, so
    ## 'zeroMedians' passes; 'opposite' is not significant when pooled
    one <- factor(rep("all", 40))
    expect_identical(
        lefser:::.wilcoxPass(class, one, relab, 0.05, "none"),
        c(TRUE, FALSE, TRUE)
    )
})

# lefser 1.26.0

## Significant user-visible changes

* With `subclassCol`, `lefser()` now uses the medians of the subclasses to
check that all subclass comparisons have the same direction, and drops
features whose medians are equal, as LEfSe does. Previously the sign of the
Wilcoxon statistic was used, which kept sparse features with significant
tests and medians of zero. `lefser()` now selects fewer features in analyses
with subclasses. On the `zeller14` example at an LDA threshold of 0 it selects
11 features, the same as LEfSe 1.1.2, where it selected 18 before. LEfSe's
rule for subclasses with fewer than 10 samples is not implemented; see the
'Subclasses' section of `?lefser` (#116)

## New features

* `lefser()` results now include a `class` column (the class in which each
feature is enriched) and a `pvalue` column (the Kruskal-Wallis p-value,
adjusted according to `method`), as in the LEfSe command line output (#56)
* `lefser()` supports more than two classes, following the multi-class LEfSe
algorithm: pairwise Wilcoxon Rank-Sum Tests between classes, combined
according to the new `multiclass` argument (`"one-against-all"` or
`"one-against-one"`), and LDA scores that are the maximum over all pairs of
classes. Scores are all positive in this case and the `class` column gives the
enriched class. `lefserClades()`, `lefserPlot()`, `lefserPlotClad()` and
`lefserPlotFeat()` also support more than two classes (#17, #115)
* `lefser()` drops unused factor levels of `classCol`

## Minor improvements and bug fixes

* Fixed the subclass Wilcoxon Rank-Sum Tests in `lefser()` failing when all
class and subclass combinations had the same number of samples; subclasses
absent from a class are now skipped
* `lefserClades()` gives an informative error when the `rowData` lacks
taxonomy, and `lefserPlotClad()` checks that its input has a taxonomic tree
matching the features (#70)
* Updated `inst/scripts/zeller14.R` to regenerate the `zeller14` dataset from
the legacy ExperimentHub resource, since the curatedMetagenomicData < 3.0
interface it used no longer exists (#58)
* Fixed `ldaFunction()` adding the signed class-mean difference to the unsigned
LDA coefficient, which shrank or flipped the scores of features enriched in the
reference class; scores no longer depend on the factor level order
(@JamesYang1209, #104)
* Updated the vignette to use `mia::convertFromPhyloseq()` in place of the
deprecated `mia::makeTreeSummarizedExperimentFromPhyloseq()` (@0xMuluh, #105)

# lefser 1.24.0

## Minor improvements and bug fixes

* Added `CITATION.cff` file

# lefser 1.22.0

## Minor improvements and bug fixes

* Fixed issue identifying classes in the `ldaFunction` effect size calculation
(@nnmbr, #88)
* Fix default `colors` arguments in `lefserPlot()`, `lefserPlotFeat()`, and
`lefserPlotClad()`
* Added `label.font.color` and `...` (ellipses) parameters to `lefserPlot()`
function for increased flexibility in customizing feature labels.
* Added `label.font.face` parameter to `lefserPlot()` function to allow 
customization of font face for feature labels (e.g., "plain", "italic", 
"bold", "bold.italic")

# lefser 1.20.0

## Significant user-visible changes

* Removed `blockCol` and `groupCol` arguments in `lefser` function.

# lefser 1.18.0

## Significant user-visible changes

* Removed defunct `expr` argument in `lefser` function.
* Set `blockCol` and `groupCol` arguments to defunct in main `lefser` function.

## Minor improvements and bug fixes

* Added `CITATION` file and section in `README.md`

# lefser 1.15.10

* [Major] Name of the two arguments for `lefser` function is changed from 
`groupCol` and `blockCol` to `classCol` and `subclassCol`, respectively.
* [Major] Defunct `expr` argument in `lefser`
* [New function] `lefserPlotFeat` plots the histogram of relative abundance 
(in the (0,1) interval) of the selected features
* [New function] `lefserPlotClad` draws the cladogram of the significantly 
more abundant taxa and their LDA scores
* [New function] `lefserClades` runs the `lefser`, returning additional 
information (e.g., agglomerates the features abundance at different taxonomic
ranks) required for `lefserPlotClad`.
* [New feature] Visualization functions are using a color-blind friendly color
palette by default. 

# lefser 1.15.7 
* [Major algorithm update] We remove the step (`createUniqueValues`) in the 
`lefser` function, which used to add small random numbers to make all the 
values unique. Potential issues (e.g., LDA) due to excess 0s should be managed 
by filtering out low abundant features from the input. 

# lefser 1.15.3

* The column names of `lefser` output is changed to `c("features", "scores")`
from `c("Names", "scores")`
* [New feature] The `get_terminal_nodes` function to select only the terminal
nodes of the hierarchical features (e.g., taxonomic data).
* [Major algorithm update] Add an option for adjusting the first Kruskal-Wallis 
Rank Sum Test and Wilcoxon-Rank Sum test for multiple hypothesis testing 
through the new argument `method` in the `lefser` function.

# lefser 1.14.0

* [Error fix] The `lefserPlot` function merged the duplicated labels when the 
truncated name of the feature is used. Now those are plotted separately.
* [New feature] The `lefserPlot` function accepts the `title` argument that 
adds the barplot title.
* [Update] The feature names of the `lefserPlot` outputs are re-positioned 
for the improved readability.
* [Major algorithm update] Sub-sampling and bootstrap for LDA step in the 
`lefser` function is removed. Now the LDA score is calculated directly from
the whole samples.


# lefser 1.12.0

## Significant user-visible changes

* The `checkAbundances` argument in `lefser()` checks that data are as relative
abundances and warns if otherwise (@LiNk-NY @sdgamboa, #28)
* `relativeAb` helper function available to convert data (@LiNk-NY)
* Deprecate the `expr` argument and use `relab` (short for relative abundances)
* Add group labels to `lefserPlot` (@LiNk-NY #25, @asyakhl #31)
* 'Interoperating with `phyloseq`' section added to the vignette (#16)

# lefser 1.0.0

* `lefser` is an R/Bioconductor implementation of the `LEfSe` method for microbiome marker
discovery (https://doi.org/10.1186/gb-2011-12-6-r60)
* LEfSe uses the Kruskal-Wallis test, Wilcoxon-Rank Sum test, and Linear
Discriminant Analysis to find biomarkers in groups and sub-group blocks.
* `lefser` also implements the format of the LEfSe barplot of results

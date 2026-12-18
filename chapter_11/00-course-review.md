Class review : chapter 11
================
julien-hauchamps
2026-12-13

``` r
library(pRolocdata)
```

    ## Loading required package: MSnbase

    ## Loading required package: BiocGenerics

    ## Loading required package: generics

    ## 
    ## Attaching package: 'generics'

    ## The following objects are masked from 'package:base':
    ## 
    ##     as.difftime, as.factor, as.ordered, intersect, is.element, setdiff,
    ##     setequal, union

    ## 
    ## Attaching package: 'BiocGenerics'

    ## The following objects are masked from 'package:stats':
    ## 
    ##     IQR, mad, sd, var, xtabs

    ## The following objects are masked from 'package:base':
    ## 
    ##     anyDuplicated, aperm, append, as.data.frame, basename, cbind,
    ##     colnames, dirname, do.call, duplicated, eval, evalq, Filter, Find,
    ##     get, grep, grepl, is.unsorted, lapply, Map, mapply, match, mget,
    ##     order, paste, pmax, pmax.int, pmin, pmin.int, Position, rank,
    ##     rbind, Reduce, rownames, sapply, saveRDS, table, tapply, unique,
    ##     unsplit, which.max, which.min

    ## Loading required package: Biobase

    ## Welcome to Bioconductor
    ## 
    ##     Vignettes contain introductory material; view with
    ##     'browseVignettes()'. To cite Bioconductor, see
    ##     'citation("Biobase")', and for packages 'citation("pkgname")'.

    ## Loading required package: mzR

    ## Loading required package: Rcpp

    ## Loading required package: S4Vectors

    ## Loading required package: stats4

    ## 
    ## Attaching package: 'S4Vectors'

    ## The following object is masked from 'package:utils':
    ## 
    ##     findMatches

    ## The following objects are masked from 'package:base':
    ## 
    ##     expand.grid, I, unname

    ## Loading required package: ProtGenerics

    ## 
    ## Attaching package: 'ProtGenerics'

    ## The following object is masked from 'package:stats':
    ## 
    ##     smooth

    ## 
    ## This is MSnbase version 2.38.1 
    ##   Visit https://lgatto.github.io/MSnbase/ to get started.
    ##  Consider switching to the 'R for Mass Spectrometry'
    ##  packages - see https://RforMassSpectrometry.org for details.

    ## 
    ## Attaching package: 'MSnbase'

    ## The following object is masked from 'package:base':
    ## 
    ##     trimws

    ## 
    ## This is pRolocdata version 1.50.0.
    ## Use 'pRolocdata()' to list available data sets.

``` r
library(SummarizedExperiment)
```

    ## Loading required package: MatrixGenerics

    ## Loading required package: matrixStats

    ## 
    ## Attaching package: 'matrixStats'

    ## The following objects are masked from 'package:Biobase':
    ## 
    ##     anyMissing, rowMedians

    ## 
    ## Attaching package: 'MatrixGenerics'

    ## The following objects are masked from 'package:matrixStats':
    ## 
    ##     colAlls, colAnyNAs, colAnys, colAvgsPerRowSet, colCollapse,
    ##     colCounts, colCummaxs, colCummins, colCumprods, colCumsums,
    ##     colDiffs, colIQRDiffs, colIQRs, colLogSumExps, colMadDiffs,
    ##     colMads, colMaxs, colMeans2, colMedians, colMins, colOrderStats,
    ##     colProds, colQuantiles, colRanges, colRanks, colSdDiffs, colSds,
    ##     colSums2, colTabulates, colVarDiffs, colVars, colWeightedMads,
    ##     colWeightedMeans, colWeightedMedians, colWeightedSds,
    ##     colWeightedVars, rowAlls, rowAnyNAs, rowAnys, rowAvgsPerColSet,
    ##     rowCollapse, rowCounts, rowCummaxs, rowCummins, rowCumprods,
    ##     rowCumsums, rowDiffs, rowIQRDiffs, rowIQRs, rowLogSumExps,
    ##     rowMadDiffs, rowMads, rowMaxs, rowMeans2, rowMedians, rowMins,
    ##     rowOrderStats, rowProds, rowQuantiles, rowRanges, rowRanks,
    ##     rowSdDiffs, rowSds, rowSums2, rowTabulates, rowVarDiffs, rowVars,
    ##     rowWeightedMads, rowWeightedMeans, rowWeightedMedians,
    ##     rowWeightedSds, rowWeightedVars

    ## The following object is masked from 'package:Biobase':
    ## 
    ##     rowMedians

    ## Loading required package: GenomicRanges

    ## Loading required package: IRanges

    ## Loading required package: Seqinfo

``` r
library(bioDist)
```

    ## Loading required package: KernSmooth

    ## KernSmooth 2.23 loaded
    ## Copyright M. P. Wand 1997-2009

``` r
library(tidyverse)
```

    ## ── Attaching core tidyverse packages ──────────────────────── tidyverse 2.0.0 ──
    ## ✔ dplyr     1.2.1     ✔ readr     2.2.0
    ## ✔ forcats   1.0.1     ✔ stringr   1.6.0
    ## ✔ ggplot2   4.0.5     ✔ tibble    3.3.1
    ## ✔ lubridate 1.9.5     ✔ tidyr     1.3.2
    ## ✔ purrr     1.2.2

    ## ── Conflicts ────────────────────────────────────────── tidyverse_conflicts() ──
    ## ✖ lubridate::%within%() masks IRanges::%within%()
    ## ✖ dplyr::collapse()     masks IRanges::collapse()
    ## ✖ dplyr::combine()      masks MSnbase::combine(), Biobase::combine(), BiocGenerics::combine()
    ## ✖ dplyr::count()        masks matrixStats::count()
    ## ✖ dplyr::desc()         masks IRanges::desc()
    ## ✖ tidyr::expand()       masks S4Vectors::expand()
    ## ✖ dplyr::filter()       masks stats::filter()
    ## ✖ dplyr::first()        masks S4Vectors::first()
    ## ✖ dplyr::lag()          masks stats::lag()
    ## ✖ ggplot2::Position()   masks BiocGenerics::Position(), base::Position()
    ## ✖ purrr::reduce()       masks GenomicRanges::reduce(), IRanges::reduce(), MSnbase::reduce()
    ## ✖ dplyr::rename()       masks S4Vectors::rename()
    ## ✖ lubridate::second()   masks S4Vectors::second()
    ## ✖ lubridate::second<-() masks S4Vectors::second<-()
    ## ✖ dplyr::slice()        masks IRanges::slice()
    ## ℹ Use the conflicted package (<http://conflicted.r-lib.org/>) to force all conflicts to become errors

``` r
data("mulvey2015norm_se")

heatmap(assay(mulvey2015norm_se))
```

![](00-course-review_files/figure-gfm/unnamed-chunk-1-1.png)<!-- -->

``` r
heatmap(assay(mulvey2015norm_se), dist = cor.dist)
```

![](00-course-review_files/figure-gfm/unnamed-chunk-1-2.png)<!-- -->

Scaling

``` r
library(rWSBIM1322)
```

    ## 
    ## This is 'rWSBIM1322' version 0.3.2

``` r
data(g3)
g3
```

    ##        sample1   sample2 sample3  sample4   sample5
    ## gene1 1.000000  6.000000       2 4.000000  7.000000
    ## gene2 5.000000 10.000000       6 8.000000 11.000000
    ## gene3 1.666667  5.333333       2 6.666667  3.666667

``` r
g3 |> 
  as.data.frame() |> 
  rownames_to_column("gene") |> 
  pivot_longer(
    cols = -gene,
    names_to = "sample",
    values_to = "exp"
  ) |> 
  ggplot(aes(x = sample, y = exp, colour = gene, group = gene)) + 
  geom_line()
```

![](00-course-review_files/figure-gfm/unnamed-chunk-2-1.png)<!-- -->

Gene 2 is higher than gene 1 and 3, thus those two may be more similar.
But gene 2 follows the same correlation of gene 1 ! They may be more
similar in that sense.

``` r
heatmap(g3, scale = "none", main = "No scaling")    # g2 more different
```

![](00-course-review_files/figure-gfm/unnamed-chunk-3-1.png)<!-- -->

``` r
heatmap(g3, scale = "row", main = "Scaling along rows") # g3 is different now
```

![](00-course-review_files/figure-gfm/unnamed-chunk-3-2.png)<!-- -->

``` r
heatmap(g3, scale = "column", main = "Scaling along columns") # g2 is very different
```

![](00-course-review_files/figure-gfm/unnamed-chunk-3-3.png)<!-- -->

What it looks like to scale or not :

``` r
g3 |> boxplot()
```

![](00-course-review_files/figure-gfm/unnamed-chunk-4-1.png)<!-- -->

``` r
g3 |> scale() |> boxplot()                   # Scale the samples = scale along columns
```

![](00-course-review_files/figure-gfm/unnamed-chunk-4-2.png)<!-- -->

``` r
g3 |> 
  scale() |> 
  as.data.frame() |> 
  rownames_to_column("gene") |> 
  pivot_longer(
    cols = -gene,
    names_to = "sample",
    values_to = "exp"
  ) |> 
  ggplot(aes(x = sample, y = exp, colour = gene, group = gene)) + 
  geom_line()                                # With scale along columns, g2 is very different
```

![](00-course-review_files/figure-gfm/unnamed-chunk-4-3.png)<!-- -->

``` r
g3 |> t() |> scale() |> boxplot()           # Scale along columns
```

![](00-course-review_files/figure-gfm/unnamed-chunk-4-4.png)<!-- -->

``` r
g3 |> 
  t() |> 
  scale() |> 
  as.data.frame() |> 
  rownames_to_column("sample") |> 
  pivot_longer(
    cols = -sample,
    names_to = "gene",
    values_to = "exp"
  ) |> 
  ggplot(aes(x = sample, y = exp, colour = gene, group = gene)) + 
  geom_line(alpha = 0.2)                    # Scale along rows
```

![](00-course-review_files/figure-gfm/unnamed-chunk-4-5.png)<!-- -->

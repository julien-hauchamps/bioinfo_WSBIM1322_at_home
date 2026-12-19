Class review : chapter 11
================
julien-hauchamps
2026-12-13

``` r
library(pRolocdata)
library(SummarizedExperiment)
library(bioDist)
library(tidyverse)

data("mulvey2015norm_se")

heatmap(assay(mulvey2015norm_se))
```

![](00-course-review_files/figure-gfm/packages-1.png)<!-- -->

``` r
heatmap(assay(mulvey2015norm_se), dist = cor.dist)
```

![](00-course-review_files/figure-gfm/packages-2.png)<!-- -->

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

![](00-course-review_files/figure-gfm/unnamed-chunk-1-1.png)<!-- -->

Gene 2 is higher than gene 1 and 3, thus those two may be more similar.
But gene 2 follows the same correlation of gene 1 ! They may be more
similar in that sense.

``` r
heatmap(g3, scale = "none", main = "No scaling")    # g2 more different
```

![](00-course-review_files/figure-gfm/unnamed-chunk-2-1.png)<!-- -->

``` r
heatmap(g3, scale = "row", main = "Scaling along rows") # g3 is different now
```

![](00-course-review_files/figure-gfm/unnamed-chunk-2-2.png)<!-- -->

``` r
heatmap(g3, scale = "column", main = "Scaling along columns") # g2 is very different
```

![](00-course-review_files/figure-gfm/unnamed-chunk-2-3.png)<!-- -->

What it looks like to scale or not :

``` r
g3 |> boxplot()
```

![](00-course-review_files/figure-gfm/unnamed-chunk-3-1.png)<!-- -->

``` r
g3 |> scale() |> boxplot()                   # Scale the samples = scale along columns
```

![](00-course-review_files/figure-gfm/unnamed-chunk-3-2.png)<!-- -->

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

![](00-course-review_files/figure-gfm/unnamed-chunk-3-3.png)<!-- -->

``` r
g3 |> t() |> scale() |> boxplot()           # Scale along columns
```

![](00-course-review_files/figure-gfm/unnamed-chunk-3-4.png)<!-- -->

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

![](00-course-review_files/figure-gfm/unnamed-chunk-3-5.png)<!-- -->

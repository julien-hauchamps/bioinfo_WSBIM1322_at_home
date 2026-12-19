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

Intersections

``` r
library(Vennerable)
# BiocManager::install("js229/Vennerable")

set.seed(123)
feat_list <- replicate(
  n = 3, 
  expr = sample(
    x = rownames(mulvey2015norm_se),
    size = 555),
  simplify = FALSE                          # Makes a list instead of a vector
)

names(feat_list) <- letters[1:3]

v <- Venn(feat_list)
v
```

    ## A Venn object on 3 sets named
    ## a,b,c 
    ## 000 100 010 110 001 101 011 111 
    ##   0 336 317 105 340  82 101  32

``` r
v@IntersectionSets[2] |> class()
```

    ## [1] "list"

``` r
v@IntersectionSets[[2]] |> class()
```

    ## [1] "character"

``` r
v@IntersectionSets[[2]] |> length()         # It is the 100, only present in a
```

    ## [1] 336

``` r
v |> plot()
```

![](00-course-review_files/figure-gfm/unnamed-chunk-4-1.png)<!-- -->

UpsetR It takes input from a special table, that can be create from a
list with fromList

``` r
library(UpSetR)

fromList(feat_list) |> head()
```

    ##   a b c
    ## 1 1 0 1
    ## 2 1 0 0
    ## 3 1 1 1
    ## 4 1 1 0
    ## 5 1 0 0
    ## 6 1 1 0

1 appartient à a et b par exemple

``` r
upset(fromList(feat_list))
```

![](00-course-review_files/figure-gfm/upset-1.png)<!-- -->

``` r
upset(fromList(feat_list), order.by = "freq")   # Ne change rien à la représentation de base
```

![](00-course-review_files/figure-gfm/upset-2.png)<!-- -->

``` r
upset(fromList(feat_list), order.by = "degree")
```

![](00-course-review_files/figure-gfm/upset-3.png)<!-- -->

``` r
upset(fromList(feat_list), order.by = c("degree", "freq"))
```

![](00-course-review_files/figure-gfm/upset-4.png)<!-- -->

``` r
upset(fromList(feat_list), sets = c("a", "b"))
```

![](00-course-review_files/figure-gfm/upset-5.png)<!-- -->

``` r
upset(fromList(feat_list), group.by = "sets")
```

![](00-course-review_files/figure-gfm/upset-6.png)<!-- -->

Add an empty intersection

``` r
upset_d <- fromList(feat_list)
upset_d$d <- 0
upset_d[1, "d"] <- 1
upset_d |> head()
```

    ##   a b c d
    ## 1 1 0 1 1
    ## 2 1 0 0 0
    ## 3 1 1 1 0
    ## 4 1 1 0 0
    ## 5 1 0 0 0
    ## 6 1 1 0 0

``` r
upset(upset_d)
```

![](00-course-review_files/figure-gfm/unnamed-chunk-6-1.png)<!-- -->

``` r
upset(upset_d, empty.intersections = "on")
```

![](00-course-review_files/figure-gfm/unnamed-chunk-6-2.png)<!-- -->

Question Generate a bigger dataset containing 10 sets. Try to generate
Venn and upset diagrams as shown above. When the number of sets become
larger, the options above, as well as nsets, the number of sets (default
is 5) and nintersects, the number of intersections (default is 40)
become useful.

``` r
mulvey2015norm_se |> dim()
```

    ## [1] 2337   18

``` r
set_10 <- replicate(
  n = 10,
  expr = sample(
    x = rownames(mulvey2015norm_se),
    size = 200
  ),
  simplify = FALSE)
set_10 |> class()
```

    ## [1] "list"

``` r
names(set_10) <- letters[1:10]
```

``` r
v10 <- Venn(set_10)
v10 |> plot()
```

    ## Error in `compute.AWFE()`:
    ## ! No AWFE diagram of type battle and size 10 known (max 9)

``` r
upset(fromList(set_10))
```

![](00-course-review_files/figure-gfm/set10%20diagrams-1.png)<!-- -->

``` r
upset(fromList(set_10), nsets = 10)          # Il y a 40 intesections
```

![](00-course-review_files/figure-gfm/set10%20diagrams-2.png)<!-- -->

``` r
upset(fromList(set_10), nsets = 10, nintersects = 11)
```

![](00-course-review_files/figure-gfm/set10%20diagrams-3.png)<!-- -->

``` r
upset(fromList(set_10), nsets = 10, nintersects = 160)  # Et là encore plus
```

![](00-course-review_files/figure-gfm/set10%20diagrams-4.png)<!-- -->

``` r
upset(fromList(set_10), nsets = 10, nintersects = 5000, empty.intersections = "on")
```

![](00-course-review_files/figure-gfm/set10%20diagrams-5.png)<!-- -->

#'---
#'title: "Class review : chapter 11"
#'output: github_document
#'date: "2026-12-13"
#'---

#+ packages, message=FALSE
library(pRolocdata)
library(SummarizedExperiment)
library(bioDist)
library(tidyverse)

data("mulvey2015norm_se")

heatmap(assay(mulvey2015norm_se))

heatmap(assay(mulvey2015norm_se), dist = cor.dist)

#' Scaling

library(rWSBIM1322)
data(g3)
g3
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

#' Gene 2 is higher than gene 1 and 3, thus those two may be more similar.
#' But gene 2 follows the same correlation of gene 1 ! They may be more similar 
#' in that sense.

heatmap(g3, scale = "none", main = "No scaling")    # g2 more different

heatmap(g3, scale = "row", main = "Scaling along rows") # g3 is different now

heatmap(g3, scale = "column", main = "Scaling along columns") # g2 is very different

#' What it looks like to scale or not : 

g3 |> boxplot()

g3 |> scale() |> boxplot()                   # Scale the samples = scale along columns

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



g3 |> t() |> scale() |> boxplot()           # Scale along columns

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


#' Intersections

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

v@IntersectionSets[2] |> class()
v@IntersectionSets[[2]] |> class()

v@IntersectionSets[[2]] |> length()         # It is the 100, only present in a

v |> plot()

#' UpsetR
#' It takes input from a special table, that can be create from a list with fromList

library(UpSetR)

fromList(feat_list) |> head()

#' 1 appartient à a et b par exemple
#+ upset, warning=FALSE
upset(fromList(feat_list))

upset(fromList(feat_list), order.by = "freq")   # Ne change rien à la représentation de base

upset(fromList(feat_list), order.by = "degree")

upset(fromList(feat_list), order.by = c("degree", "freq"))

upset(fromList(feat_list), sets = c("a", "b"))

upset(fromList(feat_list), group.by = "sets")

#' Add an empty intersection

upset_d <- fromList(feat_list)
upset_d$d <- 0
upset_d[1, "d"] <- 1
upset_d |> head()

upset(upset_d)

upset(upset_d, empty.intersections = "on")


#' Question
#' Generate a bigger dataset containing 10 sets. Try to generate Venn and upset diagrams as shown above.

#' When the number of sets become larger, the options above, as well as nsets, 
#' the number of sets (default is 5) and nintersects, the number of intersections 
#' (default is 40) become useful.

mulvey2015norm_se |> dim()

set_10 <- replicate(
  n = 10,
  expr = sample(
    x = rownames(mulvey2015norm_se),
    size = 200
  ),
  simplify = FALSE)
set_10 |> class()

names(set_10) <- letters[1:10]

#+ set10 diagrams, error=TRUE
v10 <- Venn(set_10)
v10 |> plot()

upset(fromList(set_10))

upset(fromList(set_10), nsets = 10)          # Il y a 40 intesections

upset(fromList(set_10), nsets = 10, nintersects = 11)

upset(fromList(set_10), nsets = 10, nintersects = 160)  # Et là encore plus

upset(fromList(set_10), nsets = 10, nintersects = 5000, empty.intersections = "on")

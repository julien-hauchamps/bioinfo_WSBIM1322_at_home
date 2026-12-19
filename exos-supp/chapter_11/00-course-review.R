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

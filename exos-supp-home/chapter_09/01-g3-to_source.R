library(rWSBIM1322)
library(bioDist)
library(tidyverse)
library(limma)

data("g3")
g3 |> class()
g3

g3 |> boxplot()
g3 |> t() |> boxplot()
g3 |> t() |> plotDensities()

g3 |> 
  as.data.frame() |> 
  rownames_to_column("gene") |> 
  as_tibble() |> 
  pivot_longer(
    cols = -gene,
    names_to = "sample",
    values_to = "exp"
  ) |> 
  ggplot(
    aes(
      x = sample,
      y = exp,
      group = gene,
      colour = gene
    )
  ) + 
  geom_line() + 
  geom_point(alpha = 0.5)

euc(g3)
dist(g3)

cor.dist(g3)

g3_scale <- g3 |> t() |> scale()

g3_scale |> 
  t() |> 
  as.data.frame() |> 
  rownames_to_column("gene") |> 
  as_tibble() |> 
  pivot_longer(
    cols = -gene,
    names_to = "sample",
    values_to = "exp"
  ) |> 
  ggplot(
    aes(
      x = sample,
      y = exp,
      group = gene,
      colour = gene
    )
  ) + 
  geom_line(alpha = 0.3) + 
  geom_point(alpha = 0.5)

g3_scale |> plotDensities()
g3_scale |> t() |> euc()
g3_scale |> t() |> cor.dist()
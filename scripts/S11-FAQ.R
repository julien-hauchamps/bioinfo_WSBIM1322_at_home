library(rWSBIM1322)
giris

# plot

plot(giris$BRCA1)       # On plot le nombre d'apparition

plot(giris$BRCA1, giris$BRCA2)       # On plot la corrélation entre 2 variables

plot(giris$GRADE, giris$BRCA1)       # Cela nous fait des boxplot !

# boxplot

boxplot(giris[, -5])

# ggplot2

library(tidyverse)

giris |> 
  ggplot(aes(x = BRCA1,
             y = BRCA2)) + 
  geom_point()

giris |> 
  pivot_longer(names_to = "gene",
               values_to = "exp",
               cols = -GRADE) |> 
  ggplot(
    aes(x = gene,
        y = exp,
        fill = gene)
  ) + 
  geom_boxplot() + 
  geom_jitter() + 
  facet_wrap(~ GRADE)

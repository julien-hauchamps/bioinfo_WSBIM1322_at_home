library(tidyverse)
tyr <- read_csv2("data/TYR_exp.csv")
par(mfrow = c(2, 2))
boxplot(tyr$TYR)
boxplot(tyr$GAPDH)

## ATTENTION à l'échelle de l'axe des ordonnées !!
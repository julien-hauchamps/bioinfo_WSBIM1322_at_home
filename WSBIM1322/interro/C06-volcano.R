## Interrgation 6

# Charger données
library(SummarizedExperiment)
se <- readRDS("data/htestSE.rds")
se

head(assay(se))         
boxplot(assay(se))          #  pas besoin de transformer, ni de normaliser

# Familiariser avec le design expérimental
rowData(se)                 # Des protéines
colData(se)                 # 3 groupes

table(colData(se)$group)

# test t

ctrl <- colData(se)$group == "CTRL"

se$group == "CTRL"         # Marche aussi

drugA <- se$group == "DRUGA"

table(ctrl)                # OK
table(drugA)               # OK

my_t_test <- function(x) {
  res <- t.test(x[drugA], x[ctrl])$p.val
  return(res)
}

my_t_test <- function(x, g1 = drugA, g2 = ctrl) {   # Plus modulaire !!
  res <- t.test(x[g1], x[g2])$p.value
  return(res)
}

no_interest <- se$group == "NO_INTEREST"

my_t_test(assay(se)[1, ], g1 = no_interest)         # Si on veut utiliser cela par ex...

my_t_test(assay(se)[1, ])

pv <- apply(assay(se), 1, my_t_test)

pv |> hist()                   # Pas uniforme, donc pas totalement aléatoire : 
                               # enrichissement de petites p-val => encourageant
                               # pour trouver des gènes différentiellement exprimés

apv <- p.adjust(pv, method = "BH")

apv |> hist()
sort(apv) |> head()

# LFC

my_lfc <- function(x, g1 = drugA, g2 = ctrl) {               # LFc = le contrôle à la fin
  res <- mean(x[g1]) - mean(x[g2])
  return(res)
}

## En fait, si on a un groupe A (ctrl) et B (traité), pour comparer le traité par
## rapport au contrôle (B par rapport à A), il faut faire log(B) - log(A)

lfc <- apply(assay(se), 1, my_lfc)
lfc |> hist()                         # La plupart autour de 0, on s'y attendait

## Volcano plot
plot(
  x = lfc,
  y = -log10(apv))
grid()
abline(
  v = c(-1, 1),
  h = -log10(0.05)
)

text(
  x = lfc,
  y = -log10(apv),
  labels = names(lfc)
)

identify(x = lfc, y = -log10(apv), labels = names(lfc))  # Pour aller plus loin...

## Identification

library(tidyverse)

res <- tibble(
  prot = rownames(se),
  pv = pv,
  padj = apv,
  lfc = lfc
)

res |> ggplot(aes(x = pv,
      y = apv)) + 
    geom_point()                     # Bonus pour moi : relation entre pv et apv

res |> 
  arrange(padj)                      # On peut trouver le lfc


## Stocker dans le se

rowData(se)$lfc <- lfc
rowData(se)$padj <- apv

rowData(se)

se1 <- se[rowData(se)$padj < 0.05 & abs(rowData(se)$lfc) > 1]  # On subset les prot d'intérêt 
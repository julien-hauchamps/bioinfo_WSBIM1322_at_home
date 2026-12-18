# Normalisation

library(rWSBIM1322)
library(SummarizedExperiment)

data("cptac_se")

cptac_se               # Comprendre le design expérimental

                       # Sequençage peptide par peptide

cptac_se |> colData()    # 2 groupes (A et B), et triplicats par groupe
cptac_se |> rowData()

assay(cptac_se) |> head() # On observe de la variabilité technique entre chaque réplicat

# On a compris le design expérimental, maintenant on doit visualiser le plus vite possible

## Q/ Visualiser les distributions d'abondance des protéines (peptide)
## dans les 6 échantillons

assay(cptac_se) |> 
  boxplot()                   # Marche bien en format large

summary(assay(cptac_se))      # Grosse diff moyenne et médiane

# ==> Sans doute pas distribution normale, on va transformer

head(log(assay(cptac_se)))

boxplot(log(assay(cptac_se)))  # On voit enfin quelque chose !!

# Autre manière de regarder les distributions
library(limma)

plotDensities(assay(cptac_se)) # On voit rien
plotDensities(log(assay(cptac_se))) # On peut comparer

plotDensities(log2(assay(cptac_se))) # Seule l'échelle a changé...

# Note : on utilisera plus souvent le log en base 2 => aidera à comprendre les fc

# Je peux malgré tout utiliser tidyverse, mais plus lent, on a pas le prise rapide de décision
library(tidyverse)

#boxplot

assay(cptac_se) |> 
  as_tibble(rownames = "prot") |> 
  pivot_longer(
    names_to = "condition",
    values_to = "abd",                     # abd for abondance
    cols = -prot
  ) |> 
  ggplot(aes(x = condition,
             y = abd)) + 
  geom_boxplot()

assay(cptac_se) |> 
  as_tibble(rownames = "prot") |> 
  pivot_longer(
    names_to = "condition",
    values_to = "abd",                     # abd for abondance
    cols = -prot
  ) |> 
  ggplot(aes(x = condition,
             y = log(abd))) + 
  geom_boxplot()

# density : permet de voir une distribution bimodale (>< boxplot)
assay(cptac_se) |> 
  as_tibble(rownames = "prot") |> 
  pivot_longer(
    names_to = "condition",
    values_to = "abd",                     # abd for abondance
    cols = -prot
  ) |> 
  ggplot(aes(x = abd,
             colour = condition)) + 
  geom_density()

assay(cptac_se) |> 
  as_tibble(rownames = "prot") |> 
  pivot_longer(
    names_to = "condition",
    values_to = "abd",                     # abd for abondance
    cols = -prot
  ) |> 
  ggplot(aes(x = log(abd),
             colour = condition)) + 
  geom_density()


## Q/ Générez 3 échantillons de 1000 valeurs suivant
## les distributions N(6, 2), N(4, 2), N(4, 1) et N(7, 3)
## Puis visualisez et comparez leurs distributions ? Utilisez set.seed(123)

set.seed(123)

s1 <- rnorm(1000, 6, 2)
s2 <- rnorm(1000, 4, 2)
s3 <- rnorm(1000, 4, 1)
s4 <- rnorm(1000, 7, 3)

data <- data.frame(
  s1 = s1,
  s2 = s2,
  s3 = s3,
  s4 = s4
)

plotDensities(data)

data |> 
  pivot_longer(
    cols = everything(),
    names_to = "sample",
    values_to = "values") |> 
  ggplot(aes(x = values,
             colour = sample)) + 
  geom_density()

# Corr

set.seed(123)

n <- 1000

x <- data.frame(sample1 = rnorm(n, 6, 2),
                sample2 = rnorm(n, 4, 2),
                sample3 = rnorm(n, 4, 1), 
                sample4 = rnorm(n, 7, 3))

rownames(x) <- paste0("gene", 1:1000)

x
boxplot(x, col = c(2, 2, 3, 3))      # Col permet de mettre des couleurs
                                     # 2 est rouge, 3 est vert

# Ici, pas besoin de transformer MAIS il y a de la variabilité, typiquement technique
# Pour comparer, il faudra NORMALISER

# Normalisation

## centering

head(x)
cms <- colMeans(x)                # On calcule la moyenne de chaque échantillon (cms pour colMeans)

x[, 1] - cms[1]                   # 1ère colonne de x - moyenne de l'échantillon 1

x |> 
  as_tibble(rownames = "gene") |>  # Version longue pour faire un colMeans
  pivot_longer(
    cols = -gene,
    names_to = "sample",
    values_to = "abd"
  ) |> 
  group_by(sample) |> 
  summarise(m = mean(abd))

x[, 1] <- x[, 1] - cms[1]
x                                # On a centré la première colonne !!
x[, 2] <- x[, 2] - cms[2]
x

for (i in 1:ncol(data)) {
  x[, i] <- x[, i] - cms[i]
}                               # A ne faire qu'une seule fois !!

x                               # Tout est centré ! 

boxplot(x, col = c(2, 2, 3, 3))

summary(x)                      # Les moyennes sont à 0 !!

plotDensities(x)

## scaling

## appliquer sd sur les colonnes ? -> apply

csd <- apply(x, 2, sd)         # csd pour centered ? standard deviation

for (i in 1:ncol(data)) {
  x[, i] <- x[, i] / csd[i]
} 

plotDensities(x)
boxplot(x, col = c(2, 2, 3, 3))
summary(x)

# Les boucles for, c'est cool, mais y a des fonctions pour faire cela pour nous


x |> plotDensities()

x1 <- scale(x)
x1 |> 
  plotDensities()

?scale                          # Par défaut, centre et scale

scale(x, center = FALSE) |> plotDensities()

scale(x, scale = FALSE) |> plotDensities()

# Sur les se
a <- assay(cptac_se)
boxplot(a)
a1 <- log2(a)                   # On transforme
boxplot(a1)

a2 <- scale(a1)
boxplot(a2)                     # On normalise

## Problème : en faisant cela, on démembre le SE... (car prlève le assay)

library(QFeatures)              # Va régler notre problème

cptac_se |> assay() |> boxplot()

se2 <- logTransform(cptac_se)
se2 |> assay() |> boxplot()

se3 <- scaleTransform(se2)
se3 |> assay() |> boxplot()

colData(se3)

# Valeurs manquantes
## Bcp d'algorithmes ne fonctionnent pas avec les valeurs manquantes

cptac_se |> assay() |> anyNA()

data("cptac_na_se")
cptac_na_se |> assay() |> anyNA()

cptac_na_se |> assay() |> head()

is.na(assay(cptac_na_se))

na.omit(assay(cptac_na_se))

## MAIS Gardons plutôt le SE entier, et marquons le fait qu'il y ait des NA (qu'on peut décider de prendre ou pas)

is.na(assay(cptac_na_se))

rowSums(is.na(assay(cptac_na_se)))          # On calcule le nb de valeurs manquantes par peptide

table(rowSums(is.na(assay(cptac_na_se))))

rowData(cptac_na_se)

rowData(cptac_na_se)$nna <- rowSums(is.na(assay(cptac_na_se)))

rowData(cptac_na_se)

cptac_bis <- cptac_na_se[
  rowData(cptac_na_se)$"nna" == 0,
  ]

cptac_bis

cptac_bis |> assay() |> anyNA()            # On a enlevé toutes les valeurs manquantes

na.omit(assay(cptac_na_se))

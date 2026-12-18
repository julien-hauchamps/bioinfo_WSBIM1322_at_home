# BiocManager::install("pRolocdata")
library(pRolocdata)
library(SummarizedExperiment)

data("mulvey2015norm_se")

# J'explore
mulvey2015norm_se |> assay()
mulvey2015norm_se |> colData()
mulvey2015norm_se |> rowData()

colData(mulvey2015norm_se)["cond"]

heatmap(assay(mulvey2015norm_se))
?heatmap

## REgardons un plus petit jeu de odnnées

library(rWSBIM1322)

data(g3)

g3

matplot(t(g3), type = "b")      # On montre les 3 gènes, à travers les 5 échantillons
                                # Ici, on a plus ou moins les mêmes patterns,
                                # Mais gène 2 plus exprimé

heatmap(g3, scale = "none",
        main = "no scaling")    # Reflète les données quantitatives sans traitement

heatmap(g3, scale = "col",      # On voit que gène 1 et 3 se ressemblent
        main = "scale col")

heatmap(g3, scale = "row",      # On voit que gène 1 et 2 se ressemblent
        main = "scale row")

heatmap(assay(mulvey2015norm_se), scale = "none")  # Come au début, mais sans filtre !

heatmap(assay(mulvey2015norm_se, scale = "row"))   # Celui de base

heatmap(assay(mulvey2015norm_se, scale = "col"))

## Partie II : Intersection

# BiocManager::install("js229/Vennerable")
library(Vennerable)

?Venn

rownames(mulvey2015norm_se)              # 2337 noms de protéines
dim(mulvey2015norm_se)

set.seed(123)

# On a besoin d'une liste pour travailler avec Vennerable

feat_list <- replicate(
  3,
  sample(rownames(mulvey2015norm_se), 555),
  simplify = FALSE                      # Crée une list au lieu d'une matrix
)

feat_list
lengths(feat_list)

names(feat_list) <- LETTERS[1:3]

feat_list$C

v <- Venn(feat_list)
v

plot(v)

v@IntersectionSets[["111"]]            # Les identifiants communs aux 3 listes

v@IntersectionSets[["101"]]

## > 3

feat_list5 <- replicate(
  n = 5, 
  sample(rownames(mulvey2015norm_se), 555),
  simplify = FALSE
)

names(feat_list5) <- LETTERS[1:5]

v5 <- Venn(feat_list5)

plot(v5)

# Pas fou => Ven : 3 groupes max
## Visualiser plus de 3 ensembles ?

#BiocManager::install("UpSetR")
library(UpSetR)

feat_list5

upset5 <- fromList(feat_list5)

upset5
upset5 |> class()

upset(upset5)

upset3 <- fromList(feat_list)

upset3

upset(upset3)

upset(upset3, order.by = "freq")

upset(upset3, order.by = "degree")

upset(upset3, sets = c("A", "B"))

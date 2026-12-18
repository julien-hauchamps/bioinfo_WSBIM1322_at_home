## PCA

library(SummarizedExperiment)
library(tidyverse)
library(QFeatures)
library(plotly)

se <- readRDS("data/htestSE.rds")
se

assay(se)[1:2, ]          # Je prends des prot au hasard

t(assay(se)[1:2, ])       # J'utilise la transposée : j'échange lignes et colonnes

plot(t(assay(se)[1:2, ]),    # J'ai l'ensemble de mes 14 échantillons représentés 
                             # selon l'expression de 2 protéines
     col = factor(se$group),
     pch = 19)               # pour avoir des points pleins


plot(t(assay(se)[c(10, 11), ]),    # J'ai l'ensemble de mes 14 échantillons représentés 
                                   # selon l'expression de 2 (autres) protéines
     col = factor(se$group),
     pch = 19) 


## Au lieu d'utiliser n'importe quel gène, on sait qu'on a des gènes différentiellement exprimés

#res |> arrange(apv)                # Vient de interros/C06

plot(t(assay(se)[c("prot754", "prot186"), ]),
     col = factor(se$group),
     pch = 19)                     # On voit mieux les groupes !


library(rWSBIM1322)

data(xy)

xy |> plot()

grid()

pca_xy <- prcomp(xy)
?prcomp
prcomp

pca_xy
class(pca_xy)                 # prcomp !!
summary(pca_xy)               # on voit le % de vairance (= infos exprime)

pca_xy$x                      # Les nouvelles coordonnées selon les PCA

plot(pca_xy$x)                # On plot

screeplot(pca_xy)             # Montre la variance expliquée de PC1 et PC2

biplot(pca_xy)                # Montre ce qui explique gene x et y (voir papier)


data("cptac_se_prot")

cptac_se_prot |> dim()        # 114 gènes : 114 dimensions

# Q/ Question
# 1. Visualiser et normaliser
# 2. Appliquer PCA avec prcomp()
# 3. Visualiser les résultats

cptac_se_prot_norm <- cptac_se_prot |> scaleTransform()

assay(cptac_se_prot_norm) |> boxplot()


# 2. 

pca_cptac_se_prot_norm <- prcomp(t(assay(cptac_se_prot_norm)))

pca_cptac_se_prot_norm |> biplot()

plot(pca_cptac_se_prot_norm$x)                 # On voit les 6 échantillons, bien séparés

pca2_cptac_se_prot_norm <- prcomp(assay(cptac_se_prot_norm))

plot(pca2_cptac_se_prot_norm$x)

# Corr

View(assay(cptac_se_prot))
boxplot(assay(cptac_se_prot))             # Echantillons B un peu plus haut : on va normaliser

x <- scale(assay(cptac_se_prot))
boxplot(x)                                # Plus homogène

## 2. apply pca using prcomp()

pca_x <- prcomp(x)
pca_x


# 3. plot results

dim(cptac_se_prot)                        # 114 gènes, 6 échantillons

head(pca_x$x)

plot(pca_x)                               # screeplot : bcp d'infos dans PC1
summary(pca_x)                            # Variance expliquée de PC1 : 93%

plot(pca_x$x[, c(1, 2)])
plot(pca_x$x[, c(3, 4)])                  # Représente PCA 3 et 4

biplot(pca_x)                             # Le nom des protéines embrouille tout

## Q/ Refaire pareil mais pour voir les échantillons

View(assay(cptac_se_prot))                # je vais voir les prot (les lignes)
View(t(assay(cptac_se_prot)))             # Je vais voir les échantillons (les lignes)

dim(x)
dim(t(x))

pca_x2 <- prcomp(t(x))
summary(pca_x2)                           # PC1 : 45%, PC2 : 25% => 70%
plot(pca_x2)

plot(pca_x2$x)                            # On a nos 6 lignes, représentées ici

plot(pca_x2$x,
     col = factor(cptac_se_prot$group),
     pch = 19)

biplot(pca_x2)                            # On voit quelles protéines déterminent le plus PC 1 ET 2            

?prcomp                                   # Inclut par défaut un center, mais pas un scaling...

boxplot(t(x))                             # MAIS LES DONNEES TRANSPOSEES NE SONT PAS SCALED

pca_x2_scaled <- prcomp(t(x), scale = TRUE)
pca_x2_scaled |> summary()                # Résultats différents...

# Full PCA Workflow
# BiocManager::install("pRolocdata")
library(pRolocdata)

data("mulvey2015_se")

# 1. Comprendre design exp
mulvey2015_se                             # 2337 protéines, 18 échantillons

colData(mulvey2015_se)$times              # Triplicats de timing différents (XEN = temps final)
colData(mulvey2015_se)$rep
rowData(mulvey2015_se)

# 2. NOrmaliser / Transformer ?

boxplot(assay(mulvey2015_se))             # Transformé, mais de la variabilité

mulvey2015_se_normalized <- QFeatures::scaleTransform(mulvey2015_se)
mulvey2015_se_normalized |> assay() |> boxplot()

assay(mulvey2015_se_normalized)   # Moi, je veux voir le design expérimental...

# 3. PCA
pca_mulvey2015 <- t(assay(mulvey2015_se_normalized)) |> 
  prcomp(scale = TRUE)

# Note : 
t(assay(mulvey2015_se_normalized)) |> boxplot()   # Les distri de gènes ne sont 
                                                  # pas normalisés : d'où on doit le faire

pca_mulvey2015 |> summary()       # PC1 : 50% de variabilité; 20% pour PC2 => 70 en

pca_mulvey2015 |> plot()
plot(pca_mulvey2015$x)

# Meilleur package pour visualiser

library(factoextra)
fviz_screeplot(pca_mulvey2015)     # Donne le pourcentage de variance !

fviz_pca_ind(pca_mulvey2015)       # Très bon résumé !
fviz_pca_ind(pca_mulvey2015, 
             habillage = colData(mulvey2015_se)$times
           #  label = "none"
)

## Analyse : Entre 0, 16 et 24h : peu de différences, mais à partir de 48h, une 
## meilleure séparation => Encourageant pour pousuivre les analyses par t.test !

## Idée : faire moi même l'analyse volcanoplot entre les différents échantillons

## Exerice

library(pRolocdata)

data("hyperLOPIT2015_se")         # hyperlopit : fractionnement cellulaire + spectro de masse

# 1. Design expérimental
hyperLOPIT2015_se
colData(hyperLOPIT2015_se)$Gradient.Fraction |> table()
rowData(hyperLOPIT2015_se)$markers |> table()         # C'est cela qu'on veut retrouver

View(head(assay(hyperLOPIT2015_se)))

## But : faire des PCA pour voir des groupes entre protéines... => Pas besoin de transposer les données

assay(hyperLOPIT2015_se) |> boxplot()

pca_hyper <- assay(hyperLOPIT2015_se) |> prcomp()

fviz_screeplot(pca_hyper)

fviz_pca_ind(pca_hyper, 
             habillage = rowData(hyperLOPIT2015_se)$markers,
             alpha.ind = 0.05)   # Enlever les labels ?


fviz_pca_ind(pca_hyper, 
             habillage = rowData(hyperLOPIT2015_se)$markers,
             alpha.ind = 0.25,
             label = "none")

#hyperLOPIT2015_se[rowData(hyperLOPIT2015_se)[, "markers2015"] != "unknown", ]

## 1. Réalisez une PCA sur les données de hyperlopit2015_se

assay(hyperLOPIT2015_se) |> boxplot()
assay(hyperLOPIT2015_se) |> scale() |> boxplot()    # c'est mieux...

pca_l <- prcomp(assay(hyperLOPIT2015_se), scale = TRUE)    # ... Donc on scale

# m1 <- assay(hyperLOPIT2015_se) |> scale()           On peut scaler après...
# prcomp(m1)

## 2. Visualisez la variance expliquée à l'aide de la fonction fviz_screeplot()
## du package factoextra

summary(pca_l)

fviz_screeplot(pca_l)

## 3. Visualize la répartition des protéines sur les deux premières composantes
## principales avec fviz_pca_ind().
## Utilisez l'argument habillage avec la variable markers pour colorer

fviz_pca_ind(pca_l,
             geom = "point")          # ¨Permet de ne pas avoir les label

rowData(hyperLOPIT2015_se) |> View()

rowData(hyperLOPIT2015_se)$markers |> table()

fviz_pca_ind(
  X = pca_l,
  geom = "point",
  habillage = rowData(hyperLOPIT2015_se)$markers
)

cls <- c("#E41A1C", "#377EB8", "#238B45", "#FF7F00", "#FFD700",
         "#333333", "#00CED1", "#A65628", "#F781BF", "#984EA3",
         "#9ACD32", "#B0C4DE", "#00008A", "#8B795E", "#E0E0E060")  # Vient du cours

# Les couleurs permettent de rendre la catégorie "unknown" gris clair


fviz_pca_ind(
  X = pca_l,
  geom = "point",
  habillage = rowData(hyperLOPIT2015_se)$markers,
  palette = cls
)

### Exemple simple

meteo <- readRDS(file = "data/meteo.rds")

meteo

pca_meteo <- prcomp(meteo, scale = TRUE)

pca_meteo |> summary()
fviz_screeplot(pca_meteo)

fviz_pca_ind(pca_meteo)

fviz_pca_ind(
  X = pca_meteo,
  habillage = c(1, 1, 1, 2, 2, 2)
)

fviz_pca(pca_meteo)

meteo |> boxplot()

# Pas de scale ?

pca_meteo_unscaled <- prcomp(meteo, scale = FALSE)
fviz_pca(pca_meteo_unscaled)             # Tout est expliqué par les variables de poids élevé : ensoleillement, pluie moyenne

meteo |> boxplot()

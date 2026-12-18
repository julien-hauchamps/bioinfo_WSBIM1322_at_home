## Interrogation clustering

# Charger et explorer les données

library(SummarizedExperiment)
se <- readRDS("data/seClust.rds")

se

assay(se)
dim(se)

rowData(se)
colData(se)

se |> assay() |> boxplot()           # Satisfaisant

# PCA

prcomp()                             # A transposer ? Ce qu'on veut voir : les échantillons
                                     # Donc, oui, à transposer pour avoir les échantillons en ligne

pca <- prcomp(t(assay(se)), scale = TRUE)

pca |> summary()                     # Peu, dû au nombre de variations, et au jeu de données lui même

library(factoextra)

fviz_screeplot(pca)

fviz_pca_ind(pca, axes = c(1, 3))

# Parler de la variabilité expliquée : 2.9% t 2.6% => pas énorme, mais déjà cela
# Je vois trois clusters bien définis : 1 en bas à gauche, 1 en bas à droite, et un au milieu avec une certaine variablilité
# De la variabilité dans chaque grouope
# 4 grouopes ? Pour le moment, pas impossible, raisonnable

# Option 

k4 <- kmeans(t(assay(se)), centers = 4, nstart = 100)

k4$cluster

fviz_pca_ind(pca, habillage = k4$cluster)
fviz_pca_biplot(pca)

# Raisonnable d'avoir 4 groupes, surtout...

fviz_pca_ind(pca, habillage = k4$cluster, axes = c(1, 3))         # Soutien l'idée des 4 clusters

library(rgl)

plot3d(pca$x[, 1],
       pca$x[, 2],
       pca$x[, 3],
       col = k4$cluster)

# Option 2

d <- dist(t(assay(se)))
h <- hclust(d)
plot(h)

cl4 <- cutree(h, k = 4)

fviz_pca_ind(pca, habillage = cl4)

# Cluster en bas à gauche et à droite, dont un échantillon avec un peu de variabilité technique
# Mais cluster du milieu

plot3d(pca$x[, 1],
       pca$x[, 2],
       pca$x[, 3],
       col = cl4, 
       size = 10)

## Alors ? Quelle est la conclusion ? 4 groupes est bien plausible avec kmeans... mais peut-être avec 5 c'est mieux ?
# Ce qu'on peut faire, c'est calculer les distances ! 

ks <- 1:10

km <- function(k) {
  res <- kmeans(t(assay(se)), k, nstart = 100)
  res$tot.withinss
}

k4$tot.withinss                           # Donne l'efficacité du clustering
                                          # On va regarder la dégression des distances
                                          # Et puis on va voir s'il y a un point d'inflexion majeur

km(4)                                     # Même résultat que kmeans avec 4

tot_within_ss <- sapply(X = ks, FUN = km)

tot_within_ss                             # Au plus c'est bas, au plus cela montre un bon clustering 
                                          # (moins de distance entre les échantillons)

plot(ks, tot_within_ss, type = "o")
plot(ks, tot_within_ss, type = "b")       # A partir de 4, la réduction de la distance devient linéaire


## Interprétation, un k de 3 ou de 4 est plausible, mais 5 pas trop trop

## A dire au chercheur : cela vaut la peine de continuer l'expression

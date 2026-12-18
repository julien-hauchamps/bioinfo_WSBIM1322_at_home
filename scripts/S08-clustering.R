library(patchwork)

## Clustering

set.seed(111)

## Create a little dataframe with two genes X, Y

samples <- data.frame(
  x = rnorm(n = 5, mean = 5, sd = 1),
  y = rnorm(n = 5, mean = 5, sd = 1)
)

samples

# plot(
#   x = samples$x,
#   y = samples$y
# )

plot(samples, cex = 3)                  # Plus gros points
text(samples$x, samples$y, 1:5)         # Mets des numéros sur chacun des poins

## Calculer les distances entre les échantillons avec dist() ?

d <- dist(samples)            # Distance euclidienne entre les différents points

class(d)
d

## Calculer un échantillon moyen et positionner le sur la figure

moy <- c(mean(samples$x), mean(samples$y))

points(x = moy[1],
       y = moy[2])

## Plus simple
avg <- colMeans(samples)
points(avg["x"],
       avg["y"],
       col = "red",
       pch = 19,
       cex = 3)

## Qui est le plus proche / distant de l'échantillon moyen

rbind(samples, avg)                                # Jointure

d <- dist(rbind(samples, avg))
d

dists <- as.matrix(d)                                       # Diagonale de 0
dists[6, 1:5]
dists[6, -6]

which.min(dists[6, -6])                 # 3 est le plus proche du point moyen
which.max(dists[6, -6])                 # 4 est le plus loin du point moyen

## 1er algorithme = kmeans

# kmeans(x, centres, nstart = 100)

library(rWSBIM1322)
data("giris")

giris |> head()                         # Gène et grades
class(giris)

giris$GRADE |> table()

as.matrix(giris)                        # On ne veut pas la dernière colonne

pairs(giris[, -5], col = giris$GRADE)   # Ce qu'on voudra
pairs(giris[, -5])                      # Ce avec quoi kmeans devra créer des groupes

## Calculer le kmeans

my_k <- kmeans(giris[, -5], centers = 3, nstart = 10)
my_k

pairs(giris[, -5], col = my_k$cluster)

## Correction
cl <- kmeans(giris[, -5], center = 3, nstart = 100)
cl$cluster

table(cl$cluster)

## Faire la PCA et visualiser les grades que nous avons

giris_pca <- prcomp(giris[, -5], scale = TRUE)             # Ne marche aussi que avec des nb

# /!\/!\/!\/!\/!\/!\/!\/!\ PAS OUBLIER LE SCALE /!\/!\/!\/!\/!\/!\/!\/!\

fviz_screeplot(giris_pca)

ref_grade <- fviz_pca_ind(
  X = giris_pca, 
  geom = "point", 
  habillage = giris$GRADE,
  # palette = c("yellow", "pink", "black"),
  title = "GRADE"
)
ref_grade

fviz_pca(giris_pca)

## Interprétation pca ref (voir feuille)



k_grade <- fviz_pca_ind(
  X = giris_pca,
  geom = "point",
  habillage = factor(cl$cluster),
  palette = c("green", "red", "blue"),
  title = "kmeans"
)


factor(cl$cluster)

k_grade

ref_grade + k_grade                               # Grace à patchwork

## Correction

p1 <- fviz_pca_ind(giris_pca,
                   habillage = giris$GRADE,
                   title = "GRADE")

p2 <- fviz_pca_ind(giris_pca,
                   habillage = cl$cluster,
                   title = "CLUSTER")
p1 / p2               # Interprétation : sur feuille

table(giris$GRADE)
table(cl$cluster)

# Quantifier cela ?
table(giris$GRADE, cl$cluster)

sum(cl$withinss)
cl$tot.withinss

## Combien de clusters choisir ?

km <- function(k) {
  cl <- kmeans(giris[, -5], k, nstart = 100)
  return(cl$tot.withinss)
}

ks <- 1:5
ks

tot_within_ss <- sapply(
  X = ks,
  FUN = km
)

plot(tot_within_ss, type = "o")          # Peut être type b

## 2e type : clustering hiérarchique

d <- dist(giris[, -5])
as.matrix(d)[1:20, 1:20]
       
hcl <- hclust(d)
class(hcl)
hcl

plot(hcl)
?hclust

abline(h = 5, col = "red")               # Je coupe ici : 2 clusters
abline(h = 3.5, col = "blue")            # Je coupe ici : 3 clusters           

# Option 1
cutree(hcl, h = 3.5)

# Option 2
clust <- cutree(hcl, k = 3)

## Comparer les résultats kmeans() vs hclust()

clust_grade <- fviz_pca_ind(
  X = giris_pca,
  geom = "point",
  habillage = clust,
  palette = c("red", "blue", "green"),
  title = "Clustering hiérarchique")
clust_grade

ref_grade / k_grade / clust_grade

# clust
# v1 <- gsub(2, "a", cl$cluster)
# v2 <- gsub(1, "b", v1)
# v3 <- gsub(3, "c", v2)
# v4 <- gsub("a", 1, v3)
# v5 <- gsub("b", 2, v4)
# v6 <- as.numeric(gsub("c", 3, v5))
# 
# v6

# 
# 
# index_4th_cluster <- ((cl$cluster - clust) != 0) |> which()
# 
# clust[index_4th_cluster] <- 4
# clust
# 
# fviz_pca_ind(giris_pca,
#      geom = "point",
#      habillage = clust)

## Correction

p3 <- fviz_pca_ind(giris_pca,
                   habillage = clust,
                   title = "hclust")

p1/p2/p3

table(cl$cluster, giris$GRADE)
table(clust, giris$GRADE)

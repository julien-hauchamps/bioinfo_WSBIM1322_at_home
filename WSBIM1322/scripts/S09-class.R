## Classification

## Exemple 1/
## prédire le grade à partir de cas dont le grade est connu

## Q/: Chargez le jeu de données giris2
## Combien de patients sont annotés (grade connu) ?
## Combien de patients restent à classer (grade inconnu) ?

library(rWSBIM1322)
library(factoextra)
library(rgl)
library(tidyverse)

data("giris2")
giris2 |> head()

giris2$GRADE |> table()         # 150 annotés
giris2$GRADE |> unique()        # Mieux pour voir les différentes catégories? 
giris2[145:155, ]
giris2 |> dim()                 # Par soustraction : 100 non annotés

# Correction
summary(giris2)                 # Va plus vite...

is.na(giris2$GRADE) |> table()

## Q/: visualiser les données sur une PCA et interpréter

as.matrix(giris2[, 1:4]) |> boxplot()          # Besoin de scaler

pca_giris <- prcomp(as.matrix(giris2[, 1:4]), scale = TRUE)

pca_giris |> summary()

fviz_screeplot(pca_giris)

fviz_pca_ind(pca_giris, habillage = giris2$GRADE)
fviz_pca_biplot(pca_giris)

# Note : NA : que les numéros, pas de points (car c'est un NA)

cls <- giris2$GRADE |>  as.character()
cls

cls[is.na(cls)]                    # On prend que les NA's
cls[is.na(cls)] <- "unknown"       # On les change pas des "unknown"
cls

fviz_pca_ind(pca_giris, habillage = cls)  # On voit bien les "unknown"

## Interprétation : PC1 = 70.5%, PC2 = 23%, quasi 94% à 2
## Groupe A bien séparé du reste, selon PC1 surtout
## Le groupe B et C, il y a une structure, mais un peu plus difficile à séparer
## On a des unknown un peu partout (cluster A, B et C)

# Let's go with a new package

library(class)

## Q/: Créez un jeu de données annotées (labelled)
## Et un autre non annotées

labelled_giris2 <- giris2[!is.na(giris2$GRADE), ]
labelled_giris2 |> dim()

unlabelled_giris2 <- giris2[is.na(giris2$GRADE), ]
unlabelled_giris2 |> dim()

unlabelled_giris2

# Correction

giris[!is.na(giris2$GRADE), ]

giris2_lab <- giris2[!is.na(giris2$GRADE), ]
giris2_unlab <- giris2[is.na(giris2$GRADE), ]

dim(giris2_lab)
dim(giris2_unlab)

## Classifions !

#?knn

# train
# test
# class (du train)

knn_res <- knn(
  train = giris2_lab[, -5],
  test = giris2_unlab[, -5],
  cl = giris2_lab[, 5],
  k = 1
)

knn_res
class(knn_res)
length(knn_res)
table(knn_res)

# Représenter cela sur une PCA...

giris2_res <- giris2                       # On clone giris2, pour pas perdre l'original

giris2_res

giris2_res[is.na(giris2_res$GRADE), 5] <- knn_res

giris2_res |> View()

p1 <- fviz_pca_ind(pca_giris, habillage = cls)

p2 <- fviz_pca_ind(pca_giris, habillage = giris2_res$GRADE)

library(patchwork)

p1 / p2 

# Groupe A : il a bien travaillé, mais pour les 2 autres, la structure est cohérente,
# Mais c'est difficile d'être sûr à 100%

## Mot sur sample 167 : voir feuille

dd <- as.matrix(dist(giris2[, -5]))      # Plus facile de travailler avec un matrice

dd |> dim()

dd[167, ]                                # On calcule les distances par rapport à 167

giris2_res$dist_167 <- dd[167, ]         # Et on rajoute l'info dans giris2_res

head(giris2_res)

giris2_res |> 
  head(150) |>                           # On regarde que les échantillons labelés
  arrange(dist_167) |>                   # On classe par dist_167
  head(15)                               # Montrer les 15 premiers résultats


## Voir feuille : conclusion

## Q/: Reeter knn avec 11 voisins et comparer les résultats knn11 et knn1. Lequel est le bon ?
## Comparer avec un tableau !!

knn_11_res <- knn(
  train = giris2_lab[, -5],
  test = giris2_unlab[, -5], 
  cl = giris2_lab[, 5],
  k = 11
)

table(knn_11_res, knn_res)             # knn 11 a classé dans B 3 que knn 1 a classé dans C
                                       # knn 11 a classé dans C 4 que knn 1 a classé dans B

giris2_res_11 <- giris2

giris2_res_11[is.na(giris2_res_11$GRADE), 5] <- knn_11_res
giris2_res_11

p3 <- fviz_pca_ind(pca_giris, habillage = giris2_res_11$GRADE)
p2 / p3

# Correction

knn1 <- knn(
  train = giris2_lab[, -5],
  test = giris2_unlab[, -5], 
  cl = giris2_lab[, 5],
  k = 1
)

knn11 <- knn(
  train = giris2_lab[, -5],
  test = giris2_unlab[, -5], 
  cl = giris2_lab[, 5],
  k = 11
)

table(knn1, knn11)

# On va choisir des échantillons du labeled qui seront en train ou en test
set.seed(1)
i <- sample(150, 100)                     # On en prend 100 parmi les 150

giris2_train <- giris2_lab[i, ]
giris2_test <- giris[-i, ]

giris2_train |> dim()
giris2_test |> dim()

knn_res1 <- knn(
  train = giris2_train[, -5],
  test = giris2_test[, -5],
  cl = giris2_train[, 5],
  k = 1
)

length(knn_res1)

knn_res11 <- knn(
  train = giris2_train[, -5],
  test = giris2_test[, -5],
  cl = giris2_train[, 5],
  k = 11
)

table(knn_res1, giris2_test[, 5])
table(knn_res11, giris2_test[, 5])

giris2_test[, 5] |> table()

## Accuracy = exactitude
(knn_res1 == giris2_test[, 5]) |> table()

sum(knn_res1 == giris2_test[, 5]) / length(knn_res1)   # 96% d'exactitude pour k = 1

(knn_res11 == giris2_test[, 5]) |> table()

sum(knn_res11 == giris2_test[, 5]) / length(knn_res1)   # 98% d'exactitude pour k = 11

## Ici : 11 est un meilleur choix, car j'ai fait un peu moins d'erreurs

## Cross-validation
library(caret)
set.seed(1)

folds <- createFolds(giris2_lab[[5]], k = 10)    # k détermine le nombre de folds
folds
length(folds)
lengths(folds)                            # 10 folds de 15 échantillons chacun

unlist(folds) |> sort()

folds |> class()

giris2_lab[folds$Fold01, ]                # 5 de chaque dans le premier fold

fld <- folds$Fold05



calculate_knn_accuracy <- function(fld, k) {                     # fld pour fold
  tt <- giris2_lab[fld, ]              # On teste un fold donné (tt pour test)
  tr <- giris2_lab[-fld, ]             # Le train correspond à tout le reste (tr pour train)

  res <- knn(
    train = tr[, -5],
    test = tt[, -5],
    cl = tr[, 5],
    k = k
  )
  
  # Calculer accuracy
  sum(res == tt[, 5]) / length(res)
}

calculate_knn_accuracy(
  fld = folds$Fold02, 
  k = 1)     # Pareil que

calculate_knn_accuracy(
  fld = folds[[2]], 
  k = 1)

sapply(folds, calculate_knn_accuracy, k = 1) |> mean()

sapply(folds, calculate_knn_accuracy, k = 5) |> mean()

tibble(k = seq(1, 30, 2))

## Rowwise - bonus
tibble(x = c(2, 4, 6),
       y = c(1, 3, 5)) |> 
  mutate(m = sum(x, y))             # Met la somme de tous les x et les y

tibble(x = c(2, 4, 6),
       y = c(1, 3, 5)) |> 
  rowwise() |> 
  mutate(m = sum(x, y))             # Met la somme de chaque ligne

## REtour sur knn

acc <- tibble(k = seq(1, 30, 1)) |> 
  rowwise() |> 
  mutate(acc = mean(sapply(folds, calculate_knn_accuracy, k)))

acc |> 
  ggplot(aes(
    x = k,
    y = acc
  )) + geom_line() + 
  geom_point()

## Choix k = 15 ??  (En cours, c'est 13 qui marche mieux ?)

knn13 <- knn(
  train = giris2_lab[, -5],
  test = giris2_unlab[, -5], 
  cl = giris2_lab[, 5],
  k = 13,
  prob = TRUE
)

knn13                  # On a le prob en attribut supplémentaire, ne va pas nous déranger

knn_tib <- tibble(knn = knn13,
       prob = attr(knn13, "prob"))         # On accède au prob via "attr"

View(knn_tib)                              # Le 17e échantillon non labellé
                                           # est le 167e : C avec 61% de chance


  
# packages

#install.packages("BiocManager")        # A faire une seule fois. Vient de CRAN

library(BiocManager)                   # A chaque fois

#BiocManager::install("tidyverse")      # Fonction d'installation de BiocManager
library(tidyverse)

BiocManager::install("UCLouvain-CBIO/rWSBIM1322") # Ne marche pas car vient de 
                                                  # Github : nécessite remotes

#install.packages("remotes")


#BiocManager::install("UCLouvain-CBIO/rWSBIM1322")
library("rWSBIM1322")

#BiocManager::install("UCLouvain-CBIO/rWSBIM1207")
library("rWSBIM1207")

# Object, classe et vecteur

# Numeric
x <- c(1, 2, 12, 4)
x

class(x)

y <- rnorm(100)                         # Ecart-type = 1, mean = 0
?rnorm

y2 <- rnorm(n = 100,
           mean = 10,
           sd = 2
           )
y2

length(y)
length(y2)

# Character

z <- c("actb", "tp53", "gabra3")
z
class(z)
length(z)

letters
LETTERS

month.name
length(month.name)

# Logical

x > 10
length(x > 10)

length(x) == length(x > 10)
identical(length(x), length(x > 10))                  # Les 2 ont la même taille

table(x > 10)

z == "actb"

as.numeric(x > 10)

sum(as.numeric(x > 10))

# coercition
c(5, "actb")                    # char et logical

class(c(5, "actb"))

c(5, TRUE)                      # num et logical

class(c(5, TRUE))

c(5, "actb", TRUE)              # char, num et logical

class(c(5, "actb", TRUE))

sum(c(5, "55"))                # Pas possible car char l'emporte

# sous-ensemble

x[1]
x[c(1, 4)]

x[x > 10]

z[1:2]
z[z == "actb"]

x[c(1, 3)]                     # Bonus
x[c(TRUE, FALSE, TRUE)]        # Bonus
z["actb"]                      # Bonus

# sous-ensemble conditionnel
# Exercice : utiliser les crochets pour avoir à la fois plus grand que 10 et plus petit que 4
# Pareil mais plus grand que 10 ou plus petit que 4

x[x > 10 & x < 4]              # x > 10 ET x < 4
x[x > 10 | x < 4]              # x > 10 OU x < 4

"May" %in% month.name          # Permet de savoir SI il y a May dans month.name

month.name %in% "May"          # Permet de savoir OU il y a May dans month.name

month.name %in% c("May", "June")
month.name[month.name %in% c("May", "June")]

z <- c(1, 3, NA, 6)
class(z)

max(z)
?max

max(z, na.rm = TRUE)

anyNA(z)
is.na(z)

z[is.na(z)]                  # Que les NA
z[!is.na(z)]                 # Tout sauf les NA


max(z[!is.na(z)])            # Du coup, marche sans le na.rm
mean(z[!is.na(z)])
mean(na.omit(z))             # Pareil ?

# facteurs

f1 <- c("ctrl", "ctrl", "tum", "tum")
class(f1)
table(f1)                    # table marche, mais R ne considère pas les 2 modalités comme des "groupes"

cond <- factor(f1)
class(cond)

levels(cond)

# Exemple de visualisation selon le level
exp <- c(2, 6, 8, 9)

boxplot(exp ~ cond)         # ctrl est devant, car c'est le premier level

cond <- factor(x = f1,
               levels =c("tum", "ctrl")
               )

boxplot(exp ~ cond)         # Ici tum est devant car c'est le premier level

# DataFrame

df <- data.frame(
  gene = c("TP53", "BRCA1", "ACTB"),
  S1 = c(2, 50, 6),                 # Abondance du gène dans différents samples
  S2 = c(3, 62, 5), 
  S3 = c(6, 100, 13),
  chr = c("chr17", "chr17", "chr7") # Localisation chromosomique
  )

df

class(df)
colnames(df)
rownames(df)
paste0("ID", 111:113)

rownames(df) <- paste0("ID", 111:113)
df

dim(df)
str(df)
head(df)

as_tibble(df)                   # Fonction du tidyverse (perte rownames())

as_tibble(df, rownames = "geneID")

tb <- df |> 
  rownames_to_column("geneID") |> 
  as_tibble()

tb

class(tb)                      # cousin du df

library(SummarizedExperiment)
DataFrame(df)

class(DataFrame(df))

# subset df

df[1, ]
df[, 1]
df$S3

# matrix
m <- matrix(1:100, ncol = 10, nrow = 10)
m
class(m)

dim(m)
head(m)
m[1:2, 1:3]

# list
l <- list(
  list1 = x,                  # x défini en ligne 25
  list2 = letters,
  list3 = m
)

class(l)
length(l)

l[2]                          # Renvoie un objet de type list
class(l[2])

l[1]
sum(l[1])                     # Ne marche pas, car c'est un objet list

l[[1]]
class(l[[1]])                 # Là, on a un objet de type num
sum(l[[1]])                   # Et le sum fonctionne

# dplyr

df |> 
  as_tibble(rownames = "sample_ID") |> 
  filter(gene == "TP53") |> 
  select(sample_ID, S1) |> 
  mutate(exp_log_S1 = log(S1))

write_csv(df, "data/df.csv")
read_csv("data/df.csv")

saveRDS(df, "data/df.rds")
readRDS("data/df.rds")

## Fonctions

log(55)
x <- 5
y <- 6

(x + y)/y

my_fun <- function(x, y){
  my_res <- (x + y) / y
  return(my_res)
}

my_fun(2, 4)

# Exercice
x <- rnorm(
  n = 100,
  mean = 10,
  sd = 3
)
x

## Exercice : calculer le coefficient de variation
# CV = sd / mean

calculate_cv <- function(x){
  cv = sd(x) / mean(x)
  return(cv)
}

calculate_cv(x)

get_mood <- function(course){
  if (course == "Anatomie"){
    return("C'est trop nul")
  }
  if (course == "Microbiologie" | course == "Bioinfo"){
    return("C'est trop bien")
  }
  else {
    return("Je ne connais pas")
  }
}

get_mood("Anatomie")
get_mood("Biocell")
get_mood("Bioinfo")
get_mood("Microbiologie")

# Correction
cv <- function(y){
  res <- sd(y) / mean(y)
  return(res)
}

cv(x)

cv(x) == calculate_cv(x)            # Parfait !!

set.seed(123)
x <- rnorm(
  n = 100,
  mean = 10,
  sd = 2
)
x
cv(x)

x2 <- c(x, NA)
x2

cv(x2)

## Exercice : refaire la fonction pour qu'elle fonctionne sans les NA

cv2 <- function(x){
  resultat <- sd(x, na.rm = TRUE) / mean(x, na.rm = TRUE)
  return(resultat)
}

cv2(x)

cv2(x2)                    # Maintenant, cela marche !

## Exercice : laisser le choix à l'utilisateur de TRUE ou FALSE pour na.rm
# Interet de paramétrer depuis l'intérieur de la fonction
cv3 <- function(x, narm){
  resultat <- sd(x, na.rm = narm) / mean(x, na.rm = narm)
  return(resultat)
}

cv3(x2, TRUE)
cv3(x2, FALSE)

cv4 <- function(x, narm = FALSE){
  resultat <- sd(x, na.rm = narm) / mean(x, na.rm = narm)
  return(resultat)
}

cv4(x2)                            # FALSE par défaut
identical(cv4(x2), cv3(x2, FALSE))
cv4(x2, TRUE)                      # Je peux aussi être explicite
cv4(x2, narm = TRUE)               # Encore plus explicite

# apply

## sapply -> simple

log(55)

sapply(x, log)
log(x)                            # Ici, cela marche uniquement 
                                  # car la fonction est vectorisée
## lapply -> list
lapply(x, log)

# Exercice : créer une liste

l2 <- list(
  x = rnorm(
    n = 100,
    mean = 10, 
    sd = 3
  ),
  y = rnorm(
    n = 100,
    mean = 5, 
    sd = 2
  ),
  z =  rnorm(
    n = 100,
    mean = 8, 
    sd = 9
  )
  
)
l2

# Exercice : appliquer via apply pour calculer cv pour les 3 vecteurs et de 
# calculer la moyenne du cv des 3 vecteurs

cv(l2)                      # Ne marche pas, car pas vectorisé
sapply(l2, cv)              # Là, sapply a de l'intérêt

sapply(l2, cv) |> 
  mean()

# apply

# apply(df, 1, fun)           Sur les lignes
# apply(df, 2, fun)           Sur les colonnes

## Exercice : appliquer cv sur les lignes et les colonnes de m
m
apply(m, 1, cv)
m[1, ] |> cv()    # Preuve : première valeur

apply(m, 2, cv)
m[, 1] |> cv()    # Preuve : première valeur

apply(m, c(1, 2), mean) # A la fois sur les lignes et les colonnes

## Cours du 28/09/26

library(tidyverse)
library(rWSBIM1207)
library(rWSBIM1322)

# if / else

# if(condition) {
#   code1
# } else {
#   code2
# }

x <- rnorm(1)
x

if (x > 1)  {
  x + 10
} else {
  x + 10000
}

function(x) {
  if (x > 1) {
    x + 10
  } else {
    x + 10000
  }
}

# if_else (tidyverse)

if_else(
  condition = x > 1,
  true = x + 10,
  false = x + 10000
)

rnorm(10)                   # The homemade function doesn't work because it is
                            # not vectorised (but the tidyverse function works)

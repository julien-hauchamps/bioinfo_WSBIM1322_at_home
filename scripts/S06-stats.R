# Chapitre 7
library(tidyverse)
library(limma)

sample(
  x = c("P", "F"),
  size = 100,
  replace = TRUE,
  prob = c(0.5, 0.5)
) |> 
  table()

binom.test(
  x = 62,                         # 62 piles (voir feuille)
  n = 100,
  p = 0.5
)

binom.test(
  x = 62,                         
  n = 100,
  p = 0.5
)$p.value                        # Avec 100 lancer, 2% de chances d'avoir ce résultat

binom.test(
  x = 62,
  n = 100,
  p = 0.5,
  alternative = "g"              # Test unilatéral
)

s1 <- c(5.327429, 5.723787, 7.870450)
s2 <- c(11.10576, 11.19393, 13.57260)

mean(s1)
mean(s2)

t.test(s1, s2)
t.test(s1, s2)$p.val            # Plus petit que 0.05 : on rejette, gène différentiellement exprimé

t.test(s1, s2, var.equal = TRUE)   # test de student (two sample)

## Après le break

library(rWSBIM1322)

data("tdata1")

tdata1log <- tdata1 |> log2()

tdata1log

## Fonction gène

my_t_test <- function(x) {
  res <- t.test(x[1:3], x[4:6])$p.val
  return(res)
}

# INTERLUDE COMMENCE
gene_test <- function(gene) {      # Ne marche pas...
  res <- t.test(tdata1log[gene, 1:3], tdata1log[gene, 4:6])$p.val
  return(res)
}
gene_test(1)
pv2 <- apply(tdata1log, 1, gene_test)       # Pas pareil
(pv2 < 0.05) |> table()

t.test(tdata1log[tdata1log[1, ], 1:3], tdata1log[tdata1log[1, ], 4:6])$p.val    # FAUX

pv_col <- rep(NA, 100)
for (line in rownames(tdata1log)) {
  line_number <- number <- sub(
    pattern = "feature",
    replacement = "",
    line
  ) |> 
    as.integer()
  pv_col[line_number] <- gene_test(line_number)
}

pv_col

tdata1log |> as_tibble() |> 
  mutate(pv = pv_col)

## INTERLUDE FINI

pv <- apply(tdata1log, 1, my_t_test) 

length(pv)

# Combien de gènes significatifs ?
table(pv < 0.05)
pv[pv < 0.05]                       # 2 => 2% de FP, NORMAL, car on a un alpha de 5%...
# Les données ont été générées au hasard !!


hist(pv)

# Ajuster la p-valeur

p.adjust()

?p.adjust

apv <- p.adjust(pv, method = "BH")       # Méthode douce, la méthode par défaut !

table(apv < 0.05)                # Après ajustement, l'ensemble est non significatif

apv |> hist()

# Illustration en plus : faire tourner les lignes x et t test jusqu'à avoir par change une p-val < 0.05
set.seed(123)
x <- rnorm(6)
t.test(x[1:3], x[4:6])$p.val
hist(rnorm(100))
abline(v = x)

data(tdata4)

tdata4

head(tdata4)

tdata4 |> boxplot()             # Données déjà log transformées, on peut les normaliser si on veut

pv_tdata4 <- apply(
  X = tdata4,
  MARGIN = 1,
  FUN = my_t_test
)

pv_tdata4 |> hist()             # Enrichissement en petites pval, mais pas criant
pv_tdata4 |> density() |> plot()
pv_tdata4 |> plotDensities()

table(pv_tdata4 < 0.05)


apv_tdata4 <- pv_tdata4 |> p.adjust(
  method = "BH"
)

(apv_tdata4 < 0.05) |> 
  table()

apv_tdata4 |> hist()

# Detection du gène d'intérêt

apv_tdata4[apv_tdata4 < 0.05]

pv_tdata4[87]

tdata4[
  rownames(tdata4) == apv_tdata4[apv_tdata4 < 0.05] |> names(), 
] # Ou

tdata4[87, ]

# Calculez les log2 fold-changes des 100 gènes ? 
# 1. Ecrire une fonction my_fc() qui calcule le log2 fold-change pour un gène
# 2. Appliquer à tous les gènes

my_lfc <- function(x) {
  lfc <- mean(x[4:6]) - mean(x[1:3])     # - car déjà log transformé
  return(lfc)
}

my_lfc(tdata4[1, ])                      # Le gène 1 est 2^4 (16) fois moins 
                                         # exprimé dans B que dans A

lfc_tdata4 <- apply(
  X = tdata4,
  MARGIN = 1,
  FUN = my_lfc
)

lfc_tdata4["feature87"]                  # Le gène 87 est 2^5 (32) fois moins 
                                         # exprimé dans B que dans A

lfc_tdata4 |> hist()                     # Maj des gènes autour de 0 : pas différentiellement exprimés
                                         # La plupart 

# On peut calculer dans l'autre sens le lfc (B-A ou A-B)... Je préfère ce sens là


## On peut ensuite combiner p-val et lfc

plot(
  x = lfc_tdata4,                        # lfc en x
  y = - log10(apv_tdata4)                # pval (ajustées !!) en y, 
                                         # "-" pour avoir les petites pval au dessus
                                         # Et en log car les apval peuvent être toutes petites
)

grid()

abline(v = c(-1, 1))
abline(h = -log10(0.05))                 # Aussi en -log, car l'axe a été ajusté ainsi


head(sort(apv_tdata4))

lfc_tdata4["feature87"]                  # 2^5 (32) fois moins exprimé dans B que dans A

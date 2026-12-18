# 1/ Créez un objet de classe DNAStringSet contenant le génome de Drosophila melanogaster.

# BiocManager::install("BSgenome.Dmelanogaster.UCSC.dm2)
library(BSgenome.Dmelanogaster.UCSC.dm2)
library(Biostrings)                  # Pas nécessaire, car chargé avec le premier package

Dmelanogaster                        # Objet BSgenome
class(Dmelanogaster)                 # Objet BSgenome

seqnames(Dmelanogaster)

seqlengths(Dmelanogaster)

getSeq(Dmelanogaster)

## On peut extraire des séquences spécifiques, avec un objet GRanges

gr <- GRanges()                          

getSeq(Dmelanogaster, gr)                  # Même pas nécessaire, car le gr 
                                           # nécessaire est tout le génome, 
                                           # ce qui est fait automatiquement !

g <- getSeq(Dmelanogaster)
class(g)

# 2/ Calculez la proportion de chaque nucléotide (A,T,C G) dans chacun des 13 chromosomes. 
# Visualisez celles-ci dans chaque chromosome de telle manière à pouvoir les interpréter.

## 1ère question à se poser : on s'attend à voir quoi ?? Voir feuille

letterFrequency(g, c("A", "T", "C", "G"), as.prob = TRUE) |> 
  boxplot()

library(tidyverse)

letterFrequency(g, c("A", "T", "C", "G"), as.prob = TRUE) |> 
  as_tibble() |> 
  mutate(chr = names(g), .before = "A") |> 
  pivot_longer(
    names_to = "nucl",
    values_to = "freq",
    cols = -chr
  ) |> 
  ggplot(aes(x = nucl,
             y = freq))  +
  geom_col(aes(fill = nucl)) + 
  facet_wrap(~ chr)

letterFrequency(g, c("A", "T", "C", "G"), as.prob = TRUE) |> 
  as_tibble() |> 
  mutate(chr = names(g), .before = "A") |> 
  pivot_longer(
    names_to = "nucl",
    values_to = "freq",
    cols = -chr
  ) |> 
  ggplot(aes(x = chr,
             y = freq))  +
  geom_col(aes(fill = chr)) + 
  facet_wrap(~ nucl)

letterFrequency(g, c("A", "T", "C", "G"), as.prob = TRUE) |> 
  as_tibble() |> 
  mutate(chr = names(g), .before = "A") |> 
  pivot_longer(
    names_to = "nucl",
    values_to = "freq",
    cols = -chr
  ) |> 
  ggplot(aes(x = chr,
             y = freq,
             fill = nucl))  +
  geom_col()

# 3/ Obtenez-vous un total de 100% pour chaque chromosome? Si non, pourquoi? Vérifiez votre hypothèse avec du code R.

x <- letterFrequency(g, c("A", "T", "C", "G"), as.prob = TRUE) |> 
  as_tibble() |> 
  mutate(chr = names(g), .before = "A")

rowSums(x[, -1])                 # Somme des lignes, pour les 4 dernières colonnes

names(IUPAC_CODE_MAP)

letterFrequency(g, names(IUPAC_CODE_MAP), as.prob = TRUE) |> 
  boxplot()

letterFrequency(g, names(IUPAC_CODE_MAP), as.prob = TRUE) |> 
  as_tibble() |> 
  mutate(chr = names(g), .before = "A") |> 
  pivot_longer(
    names_to = "nucl",
    values_to = "freq",
    cols = -chr
  ) |> 
  ggplot(aes(x = nucl,
             y = freq))  +
  geom_col(aes(fill = nucl)) + 
  facet_wrap(~ chr)

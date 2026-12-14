# Chapitre 3

set.seed(1)
x <- rnorm(100)
y <- x + rnorm(100)

class(x)
class(y)

df <- data.frame(x, y)
class(df)

plot(y ~ x, data = df)

fit <- lm(y ~ x, data = df)            # forme une régression linéaire

fit |> class()                         # Nouvelle classe : régression linéaire

names(fit)                             # Je peux voir plein de choses !

fit$coefficients
fit$residuals                          # Différence entre valeur prédite et observée


summary(x)
summary(df)
summary(fit)                           # Infos données différentes, avec la même fonction !

par(mfrow = c(2, 2))
plot(fit)                              # La aussi, classe différente donc plot affiche d'autres choses...


## Summarized experiment

library(SummarizedExperiment)
library(airway) 

data("airway")

# Exploration perso
airway

airway |> assay()

rowData(airway) |> names()
colData(airway)

summary(airway |> assay())

# Correction

class(airway)
colData(airway)

rowData(airway)

dim(airway)                         # 63677 gènes et 8 échantillons

## Quels échantillons ont été traités avec la dexaméthasone

colData(airway)$dex == "trt"

colData(airway)[colData(airway)$dex == "trt", "SampleName"]

colData(airway) |> 
  filter(dex == "trt")             # Pas adapté, il faut d'abord le convertir en tibble

colData(airway) |> 
  as_tibble() |> 
  filter(dex == "trt") |> 
  pull(SampleName) |> 
  as.character()                   # Valable pour répondre, mais on préfère ma méthode

colData(airway)[
  colData(airway)$dex == "trt", 
  "SampleName"
] |> 
  as.character()                   # Ce qui me manquait...

## Ex : créer un sous-ensemble de airway contenant uniquement les échantillons
## traités à la dexaméthasone et les gènes "RP11-23E19.1", "AL162502.1", "LYG2" et "LINC00493"

rowData(airway)[rowData(airway)$gene_name %in% c("RP11-23E19.1", "AL162502.1", "LYG2", "LINC00493"), ]

colData(airway)[colData(airway)$dex == "trt", ]

airway[
  rowData(airway)$gene_name %in% c("RP11-23E19.1", "AL162502.1", "LYG2", "LINC00493"), 
  colData(airway)$dex == "trt"
] |> 
  assay()

# Correction

j <- colData(airway)$dex == "trt"
j <- airway$dex == "trt"                    # airway a accès à tout !! Pas besoin d'utiliser colData()

gn <- c("RP11-23E19.1", "AL162502.1", "LYG2", "LINC00493")
gn

rowData(airway)$gene_name %in% gn |> table() # Intéressant de faire la table

i <- rowData(airway)$gene_name %in% gn
i

se2 <- airway[i, j]

se2

colData(se2)
rowData(se2)

assay(se2, i = 1)                       # Parfois, il y a plusieurs assays !!
                                        # Il faudra parfois les lister
assay(se2, i = 2)                       # Ne marche pas ici car il y a qu'un seul assay
se2                                     # 1 seul assay

## Genomic Ranges

r <- data.frame(
  start = 1:10,                         # nucleotide de départ
  end = rep(110, 10),                   # nucléotide de fin
  seqnames = paste0("chr", 1:10),       # chromosome
  strand = rep("+", 10)                 # Un gène peut être lu dans un sens ou l'autre de l'ADN bicaténaire
)

# Ce df est cool, mais R ne sait pas qu'on parle de régions chromosomiques

class(r)

library(GenomicRanges)

gr <- GRanges(r)
gr                                      # R sait de quoi on parle !!

class(gr)                               # R nous comprend, on est soulagé

seqnames(gr)
ranges(gr)

start(gr)
end(gr)
width(gr)

strand(gr)

# Note : 

class(airway)                          # Sous-classe de airway : RangedSummarizedExperiment
                                       # Le SE a aussi de l'info sur la position des gènes ! La preuve : 

rowData(airway)
rowRanges(airway)                      # Infos RowRanges du SE !!

nrow(airway)
length(rowRanges(airway))              # La même chose

rowRanges(airway) |> class()           # Un "GRangesList"
gr |> class()                          # Juste un "GRanges"

rowRanges(airway)[1]                   # Le premier élément de la liste
rowRanges(airway)[1:5]


rowRanges(airway)[1] |> class()        # Un GRangesList de taille 1
rowRanges(airway)[[1]] |> class()      # Un GRanges (celui en première position)
                                       # On prend l'info à l'intérieur de la liste

rowRanges(airway)[[1]][1]              # Je prends le premier élément, et dans celui-ci, le premier exon

rR <- rowRanges(airway)[[10]]
rR
seqnames(rR)

rR$exon_id


## Exercice  : retrouvez le gène BRCA1 dans airway et
## explorez les régions génomiques qui lui sont associées

se_brca1 <- airway[
  rowData(airway)$gene_name == "BRCA1"
]

se_brca1_gr <- (se_brca1 |> rowRanges())[[1]]
se_brca1_gr |> 
  as_tibble() |> 
  pull(width) |> 
  sum() / 3

## Correction
(rowData(airway)$gene_name == "BRCA1")

(rowData(airway)$gene_name == "BRCA1") |> which()      # Le gène est en position 314

rowRanges(airway)[314]                           # ENSG00000012048

rowRanges(airway)[[314]]                         # Via la position de la variable

rowRanges(airway)["ENSG00000012048"]             # Via le nom de la variable

(airway["ENSG00000012048", ] |> 
    rowRanges())[[1]]                            # Autre manière, dans l'autre sens

## Fonctions

# Quels éléments de airway se trouvent sur le chromosome 1 entre les positions 100 000 et 1 100 000

# Combien de gènes ?

# Exemple de démarche

roi <- GRanges(
  seqnames = "X",
  ranges = 100000:200000                        # Gros vecteur : pas très élégant
)

roi2 <- GRanges(
  seqnames = "X",
  ranges = IRanges(
    start = 100000, 
    end = 200000
  )
)

all.equal(roi, roi2)

subsetByOverlaps(airway, roi2)

## Exercice

subset_gr <- GRanges(
  seqnames = "1",
  ranges = IRanges(
    start = 100000,
    end = 1100000
  )
)

subset_se <- subsetByOverlaps(airway, subset_gr)

subset_se |> nrow()                         # 74 gènes

assay(subset_se)

(subset_se |> rowData())$gene_name

seqnames(rowRanges(subset_se))

?subsetByOverlaps

## Construction d'un Summarized Experiment

## 0 Idée finale

SummarizedExperiment(
  assays = ,
  rowData = , 
  colData = , 
  rowRanges = ,
)

## 1 construire le assay

nrows <- 200
ncols <- 6

m <- matrix(
  data = rnorm(200 * 6),
  nrow = nrows, 
  ncol = ncols)                                  # 200 gènes et 6 samples

colnames(m) <- paste0("Sample", 1:6)
m
rownames(m) <- paste0("Gene", 1:200)
m

head(m)

## 2 construire le colData

data.frame()
tibble()
DataFrame()                                     # Celui qu'on utilise dans Bioconductor

cd <- DataFrame(
  group = c("A", "A", "A", "B", "B", "B"),
  batch = 1:6
)

## (3 rowData)

## 4 rowRanges

sn <- sample(23, 200, replace = TRUE)
st <- sample(c("+", "-"), 200, replace = TRUE)
r <- IRanges(
  start = 1:200,
  width = 100
)
gr <- GRanges(
  seqnames = sn,
  ranges = r,
  strand = st
)

gr

## Assemblage :  Faire le Summarized Experiment

rse <- SummarizedExperiment(
  assays = list(count = m,
                abs = abs(m)),
  colData = cd,
  rowRanges = gr
)

rse

colData(rse)
rowRanges(se)
assay(rse, 2)

assays(rse)

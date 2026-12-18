## Interrogation 3

library(airway)
data(airway)

# 1 sélectionner la région génomique d'intérêt

rowRanges(airway)                          # Liste de 63 000 gènes
rowRanges(airway)["ENSG00000000005"]
rowRanges(airway)[1]

gr <- GRanges(
  seqnames = 7,
  ranges = IRanges(
    start = 1000000,
    end = 2000000
  )
)
gr

se <- subsetByOverlaps(airway, gr)
se

assay(se)

# 2 sélectionner les échantillons d'intérêt

i <- colData(se)$cell %in% c("N61311", "N080611")
se1 <- se[, i]

# 3 sélectionner les 10 gènes dont la sommme des intensités est la plus élevée

rowSums(assay(se1))

#### Order

x <- c(2, 8, 5, 1)
order(x)           # L'élément le plus petit est le 4e, puis le 1er, puis le 3e puis le 2e
y <- order(x, decreasing = TRUE) # L'élément le plus grand est le 2e, puis le 3e, puis le 1er, puis le 4e
y

x[y]                             # On subset x avec l'ordre décroissant


sort(x, decreasing = TRUE)         # Pareil que cela


#### Retour à la question

j <- (rowSums(assay(se1)) |> 
  order(decreasing = TRUE))[1:10]  # Les positions des 10 gènes les plus exprimés

se2 <- se1[j, ]
se2

se2 |> assay()

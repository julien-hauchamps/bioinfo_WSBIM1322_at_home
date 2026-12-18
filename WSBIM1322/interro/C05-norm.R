# Interrogation 5 - Normalisation

library(SummarizedExperiment)

se <- readRDS("data/se_norm.rds")
se

x <- c(10, 5, 6, 7)
class(x)

saveRDS(                              # Note sur les objets RDS : 
  object = x,                         # peuvent être tout et n'importe quoi
  file = "mon_objet.rds"
)

y <- readRDS("mon_objet.rds")
y

# Q1: /!\ Si à l'examen on demande de "pas démembrer le se", il faut utiliser
# les fonctions de QFeatures

colData(se)                  # 8 échantillons divisés en 2 groupes
assay(se) |> 
  boxplot()

library(QFeatures)
library(limma)

plotDensities(assay(se))

# Log transform

se1 <- logTransform(se)
se1

assay(se1) |> 
  boxplot()

assay(se1) |> 
  plotDensities()

# Q2 : centrer les données

?scaleTransform

scaleTransform(
  object = se1,
  center = TRUE,
  scale = FALSE
) |> 
  assay() |> 
  boxplot()

scaleTransform(
  object = se1,
  center = TRUE,
  scale = FALSE
) |> 
  assay() |> 
  plotDensities()

# Pas besoin d'assigner, on observe juste...
# ... que le centrage a bien fonctionné : toutes mes moyennes sont autour de 0

# Q3 = scale

scaleTransform(
  object = se1,
  center = FALSE,
  scale = TRUE
) |> 
  assay() |> 
  boxplot()

scaleTransform(
  object = se1,
  center = FALSE,
  scale = TRUE
) |> 
  assay() |> 
  plotDensities()

# Q4 : center et scale

scaleTransform(
  object = se1,
  center = TRUE,
  scale = TRUE
) |> 
  assay() |> 
  boxplot()

scaleTransform(
  object = se1,
  center = TRUE,
  scale = TRUE
) |> 
  assay() |> 
  plotDensities()

se2 <- 
  scaleTransform(
    object = se1,
    center = TRUE,
    scale = TRUE
  )
se2

?normalize

normalize(
  object = se1,
  method = "quantiles"
) |> 
  assay() |> 
  boxplot()

normalize(
  object = se1,
  method = "quantiles"
) |> 
  assay() |> 
  plotDensities()            # Normalisation plus forte

# Q5

colData(se2)$Group           # OR
se2$Group

se2 |> 
  assay() |> 
  boxplot(
    col = se2$Group
  )

se2 |>                       # Q
  assay() |> 
  plotDensities(
    group = se2$Group,
    col = c("green", "red")
  )                 


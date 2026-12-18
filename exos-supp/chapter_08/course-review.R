library(rWSBIM1322)
library(SummarizedExperiment)
data("xy")

pca_xy <- prcomp(xy)
pca_xy

summary(pca_xy)
str(pca_xy)

(var <- pca_xy$sdev^2)
(pve <- var/sum(var))
cumsum(pve)

pca_xy$x

plot(pca_xy$x)

biplot(pca_xy)
plot(pca_xy)

## xy0 data
xy <- scale(xy0)

pca1 <- prcomp(xy)

summary(pca1)
str(pca1)

plot(pca1$x)
biplot(pca1)
plot(pca1)

pca1$scale

## cptac_se
data("cptac_se_prot")

pca_cptac <- prcomp(assay(cptac_se_prot), scale. = TRUE)

summary(pca_cptac)
plot(pca_cptac$x)
plot(pca_cptac)
biplot(pca_cptac)

pca_cptac$x[, c("PC2", "PC3")] |> head()

plot(pca_cptac$x[, c("PC2", "PC3")])

## On samples
x_t <- t(scale(assay(cptac_se_prot)))
pca_cptac_samples <- prcomp(x_t, scale. = FALSE)

summary(pca_cptac_samples)

screeplot(pca_cptac_samples)
biplot(pca_cptac_samples)

pca_cptac_samples$x |> plot()

# Scale and center

data("mtcars")
mtcars

mtcars_pca_unscaled <- prcomp(mtcars)

summary(mtcars_pca_unscaled)
plot(mtcars_pca_unscaled)
plot(mtcars_pca_unscaled$x)


mtcars_pca_scaled <- prcomp(mtcars, scale. = TRUE)

summary(mtcars_pca_scaled)
plot(mtcars_pca_scaled)
plot(mtcars_pca_scaled$x)

par(mfrow = c(1, 3))
biplot(mtcars_pca_unscaled)
biplot(mtcars_pca_scaled)
biplot(prcomp(mtcars, center = TRUE, scale. = TRUE))

## Workflow

library(pRolocdata)

data("mulvey2015_se")

colData(mulvey2015_se)


pca_mulvey <- prcomp(t(assay(mulvey2015_se)), scale. = TRUE)
pca_mulvey |> summary()

fviz_screeplot(pca_mulvey)

pca_mulvey |> fviz_pca()
pca_mulvey |> fviz_pca_ind()

p <- pca_mulvey |> fviz_pca_ind(
  habillage = colData(mulvey2015_se)$times
)
p

library(rgl)

plot3d(pca_mulvey$x[, 1:3], col = mulvey2015_se$times, size = 10)

### BONUS 3D
library(QFeatures)

data("hyperLOPIT2015_se")

hyperLOPIT2015_se |> assay() |> boxplot()

hyperlopit_norm <- scaleTransform(hyperLOPIT2015_se)
hyperlopit_norm |> assay() |> boxplot()

hyperlopit_norm_without_unknown <- hyperlopit_norm[
  rowData(hyperlopit_norm)$markers != "unknown", 
]

hyperlopit_norm_without_unknown |> assay() |> boxplot()

pca_hyperlopit <- prcomp(assay(hyperlopit_norm_without_unknown), scale. = TRUE)

pca_hyperlopit |> 
  fviz_pca_ind(
    geom = "point",
    habillage = rowData(hyperlopit_norm_without_unknown)$markers
  )

markers <- as.numeric(rowData(hyperlopit_norm_without_unknown)$markers)

unique_entries <- unique(rowData(hyperlopit_norm_without_unknown)$markers)
unique_entries

new_entries <- rowData(hyperlopit_norm_without_unknown)$markers

for (entry in seq_along(unique_entries)) {
  print(unique_entries[entry])
  print(entry)
  new_entries <- gsub(unique_entries[entry], entry, new_entries)
}

new_entries |> table()

change_letter_to_num(rowData(hyperlopit_norm_without_unknown)$markers)

plot3d(pca_hyperlopit$x[, 1:3],
       col = new_entries, 
       size = 10)
:

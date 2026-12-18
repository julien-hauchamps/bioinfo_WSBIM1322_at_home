library(SummarizedExperiment)
library(rWSBIM1322)
library(limma)
library(QFeatures)

data("cptac_se")

# Understand experimental design
cptac_se
cptac_se |> assay() |> summary()
cptac_se |> colData()                # 3 replicates, two groups

# Visualize distribution
cptac_se |> 
  assay() |>
  boxplot()

cptac_se |> 
  assay() |> 
  plotDensities()

# Log transform
cptac_se |> 
  assay() |> 
  log2() |> 
  plotDensities()    # OR

cptac_se_transformed <- cptac_se |> 
  logTransform()

cptac_se_transformed |> 
  assay() |> 
  plotDensities()

cptac_se_transformed |> 
  assay() |> 
  as_tibble(rownames = "Sequence") |> # The same as in rowData()
  pivot_longer(
    cols = -Sequence,
    names_to = "sample",
    values_to = "expression"
  ) |> 
  ggplot(aes(x = expression,
             colour = sample)) + 
  geom_density()

# Normalisation

rnorm(
  n = 1000,
  mean = 0,
  sd = 2
) |> 
  plotDensities()

set.seed(123)

sample1 <- rnorm(1000, 6, 2)
sample2 <- rnorm(1000, 4, 2)
sample3 <- rnorm(1000, 4, 1)
sample4 <- rnorm(1000, 7, 3)

dataset <- data.frame(
  sample1 = sample1,
  sample2 = sample2,
  sample3 = sample3,
  sample4 = sample4
)                         # For a matrix, I could use "cbind"

rownames(dataset) <- paste0("gene", 1:1000)

dataset
dataset |> 
  plotDensities()

dataset |> 
  boxplot()

colMeans(dataset)

center_col <- function(col) {
  new_col <- col - mean(col)
  return(new_col)
}

center_col(dataset$sample1)

dataset_centered <- apply(
  X = dataset,
  MARGIN = 2,
  FUN = center_col
) |> 
  as.data.frame()

dataset_centered |> 
  plotDensities()

dataset_centered |> 
  boxplot()

## OR
# for (i in 1:ncol(x)) {
#   x[, i] <- x[, i] - colMeans(x)[i]
# }

scale_col <- function(col) {
  new_col <- col / sd(col)
  return(new_col)
}

dataset_centered_scaled <- apply(
  X = dataset_centered,
  MARGIN = 2,
  FUN = scale_col
) |> as.data.frame()

dataset_centered_scaled |> 
  boxplot()

dataset_centered_scaled |> 
  plotDensities()

# Quantile normalisation
?cbind
x <- cbind(S1 = c(5, 2, 3, 4),
           S2 = c(4, 1, 4, 2),
           S3 = c(3, 4, 6, 8))
x |> class()                       # A matrix
x

rownames(x) <- LETTERS[1:4]
x

rnk <- apply(x, 2, rank, ties.method = "min")
rnk

sorted_x <- apply(x, 2, sort)
sorted_x

ranked_means <- rowMeans(sorted_x)
cbind(sorted_x, ranked_means)

xnorm <- matrix(ranked_means[rnk], ncol = 3)
xnorm
dimnames(xnorm) <- dimnames(x)
round(xnorm, 2) |> 
  plotDensities()

## on cptac_se
cptac_se |> 
  assay() |> 
  plotDensities()

cptac_se |> 
  logTransform() |> 
  assay() |> 
  plotDensities()

cptac_se |> 
  logTransform() |> 
  normalize(method = "quantiles") |>         # Also a QFeatures method
  assay() |> 
  plotDensities()

## NA handling
data("se_na2")
se_na2 |> assay() |> head()

count_na <- function(line) {
  return(sum(is.na(line)))
}

nna_row <- apply(assay(se_na2), 1, count_na)
rowData(se_na2)["nna_row"] <- nna_row
rowData(se_na2)

nna_col <- apply(assay(se_na2), 2, count_na)
colData(se_na2)["nna_col"] <- nna_col
colData(se_na2)

nna_row |> hist()
nna_col |> hist()

barplot(nna_col)

# OR nna_row <- rowSums(is.na(assay(se_na2)))

?impute_matrix
se_na2_imputed <- impute(se_na2, method = "zero")
se_na2_imputed |> assay()
anyNA(assay(se_na2_imputed))

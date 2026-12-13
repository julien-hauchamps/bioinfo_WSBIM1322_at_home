binom.test(x = 62, n = 100, p = 0.5)

s1 <- c(5.327429, 5.723787, 7.870450)
s2 <- c(11.10576, 11.19393, 13.57260)

t.test(s1, s2)

library(rWSBIM1322)
library(limma)

data("tdata1")
tdata1 |> head()

tdata1 |> boxplot()
tdata1_transformed <- tdata1 |> log2()

tdata1_transformed |> boxplot()

par(mfrow = c(1, 2))

plotDensities(tdata1)
plotDensities(tdata1_transformed)

x <- tdata1_transformed[73, ]
t.test(x[1:3], x[4:6])$p.val

tdata1_test <- function(line) {
  res <- t.test(line[1:3], line[4:6])$p.value
  return(res)
}


tdata1_test(tdata1_transformed[74,])

pval <- apply(
  tdata1_transformed,
  1,
  tdata1_test
)

par(mfrow = c(1, 1))
pval |> hist()
table(pval <  0.05)

apval <- p.adjust(pval, method = "BH")
apval |> min()

pval4 <- tdata4 |> apply(1, tdata1_test)
pval4 |> hist()
apval4 <- pval4 |> p.adjust(method = "BH")
apval4[apval4 < 0.05]
apval4 |> hist()

calculate_lfc <- function(line) {
  lfc <- mean(line[4:6]) - mean(line[1:3])
  return(lfc)
}

calculate_lfc(tdata4[87,])

lfc4 <- tdata4 |> apply(1, calculate_lfc)
lfc4 |> hist()

## Volcano plot
plot(
  x = lfc4,
  y = -log10(apval4)                     # log10 needed, otherwise log = ln
)
grid()

abline(
  v = c(-1, 1),
  h = -log10(0.05)
)



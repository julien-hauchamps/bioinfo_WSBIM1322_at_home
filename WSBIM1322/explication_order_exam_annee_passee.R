aleatoire <- c("cours5", "cours6", "cours2", "cours4")

aleatoire

bon_ordre <- sort(aleatoire)
bon_ordre

double <- c(4, 8, 10, 12)

data.frame(
  "cours" = aleatoire,
  "double" = double
)

indice <- order(aleatoire)
indice

bon_ordre[indice]
double[indice]

data.frame(
  "cours" = aleatoire,
  "double" = double[indice]
)

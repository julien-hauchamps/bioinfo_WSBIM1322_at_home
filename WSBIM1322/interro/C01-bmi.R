## Correction interro 1

90 / (1.86 ^ 2)


bmi1 <- function(weight, height) {
  res <- weight / height ^ 2
  return(res)    ## or print, would also "return" a numeric !!
}

bmi1(90, 1.86)

## On va peaufiner

bmi_res <- bmi1(90, 1.86)
round(bmi_res, digits = 1)

#res                                  # ne marche pas, car res n'est QUE défini
                                     # dans la fonction (stocké temporairement)

class(bmi_res)

bmi2 <- function(weight, height) {
  res <- bmi1(weight, height)
  if (res >= 30) {
    print("Obesity")
  } else {
    print("Non-obesity")
  }
}

bmi2(90, 1.86)

bmi2(90 + 15, 1.86)

res_bmi2 <- bmi2(90 + 15, 1.86)
res_bmi2                  # print a bien renvoyé qqch !!


# Améliorons bmi2 (en bmi3) !

bmi3 <- function(weight, height) {
  res <- bmi1(weight, height)
  if (res >= 30) {
    message("Obesity")
  } else {
    message("Non-obesity")
  }
  invisible(res)
}

res_bmi3 <- bmi3(90 + 15, 1.86)
res_bmi3                        # Seule la valeur numérique est enregistrée

# appliquons cela à un df !

df <- data.frame(weight = c(80, 90, 100),
                 height = c(1.7, 1.8, 1.9))
df

# Vérifions que la fonction fonctionne sur une seule ligne

df_l1 <- df[1, ]
df_l1[1] / (df_l1[2] ^ 2)

bmi5 <- function(x) {                 # x est un dataframe
  res <- x[1] / (x[2] ^ 2)

  if (res >= 30) {
    message("Obesity")
  } else {
    message("Non-obesity")
  }
  
  return(res)
}

bmi5(70, 1.7)

bmi5(df_l1)

res_bmi5 <- apply(df, 1, bmi5)     # Appliquer la fonction sur tout le dataframe

mean(res_bmi5)

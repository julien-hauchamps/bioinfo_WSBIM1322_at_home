# Visualisation

DNase
head(DNase)
str(DNase)

DNase$Run |> table()     ## 11 run, avec 8 concentrations * 2 (duplicats)

DNase$conc |> table()    ## 22 fois la même concentration => 2 fois la même par run

View(DNase)


## Exercice
## Relation entre la concentration en DNase et la densité optique mesurée avec
## la fonction plot
?plot

plot(
  x = DNase$conc,
  y = DNase$density
)

#OR

plot(DNase$conc, DNase$density)

plot(
  x = DNase$conc,
  y = DNase$density,
  main = "My plot",
  xlab = "Concentration",
  ylab = "Density",
  pch = 19,
  col = "steelblue"
)

## Colorer les différents run

plot(
  x = DNase$conc,
  y = DNase$density,
  col = DNase$Run
)

legend(
  x = "bottomright",
  legend = 1:11,
  pch = 1,
  col = levels(DNase$Run)          # Levels pour que cela corresponde au graphe !! (sinon au pif)
  )                                # Cela marche car Run est un facteur

grid()

abline(v = 10)
abline(h = 1)

## Ajouter des lignes verticales aux concentrations des mesures
abline(v = DNase$conc)              # OU

abline(v = unique(DNase$conc))

# Correction

abline(v = unique(DNase$conc),
       lty = "dotted")


## A vous avec ggplot2 !
## Ex post-it Reproduisez le graphique précédent avec ggplot2 ?

## gplot(data = "data",
##       mapping = aes <MAPPINGS>) + 
## GEOM_FUNCTION

library(tidyverse)

ggplot(
  data = DNase,
  mapping = aes(
    x = conc,
    y = density,
    colour = Run
  )
) + 
  geom_point()

## OR

DNase |> 
  ggplot(aes(
    x = conc,
    y = density,
    colour = Run
  )) + 
  geom_point()

class(DNase$Run)                 # C'est parce qu'on a des facteurs que cela
                                 # Fonctionne en classes discrètes. Sinon : 

DNase |> 
  ggplot(aes(
    x = conc,
    y = density,
    colour = as.numeric(Run)    # On a un gradient !!
    )) + 
  geom_point()

DNase |> 
  ggplot(aes(
    x = conc,
    y = density,
    colour = as.character(Run)    # On a des couleurs tout à fait différentes !!
  )) + 
  geom_point() + 
  geom_smooth(method = "loess")

DNase |> 
  ggplot(aes(
    x = conc,
    y = density
  )) + 
  geom_point(aes(colour = as.character(Run))) + 
  geom_smooth(method = "loess")

## Encore un peu de base R
hist()                             # Pour une distribution
hist(DNase$density)

boxplot(DNase$density)             # Aussi pour une distribution       

boxplot(density~Run, DNase)        # Density selon les run

library(rWSBIM1322)
hiiragi2013df1                     # Jeu de données venant d'un vrai papier

head(hiiragi2013df1)
hiiragi2013df1 |> str()

View(hiiragi2013df1)

## Exercice : 
## 1. Renommer les variables :
## Fgf4 = X1420085_at
## Gata4 = X1418863_at
## Gata6 = X1425463_at
## Sox2 = X1416967_at
##
## 2. Sélectionner ces gènes
##
## 3. Transformer en format long

hiiragi2013df1 |> 
  rename(
    Fgf4 = X1420085_at,
    Gata4 = X1418863_at,
    Gata6 = X1425463_at,
    Sox2 = X1416967_at
  ) |> 
  select(Fgf4, Gata4, Gata6, Sox2) |>
  pivot_longer(
    cols = everything(),
    names_to = "gene",
    values_to = "expression"
  )

# Correction

h2 <- hiiragi2013df1 |> 
  as_tibble() |> 
  rename(
    Fgf4 = X1420085_at,
    Gata4 = X1418863_at,
    Gata6 = X1425463_at,
    Sox2 = X1416967_at
  ) |> 
  select(Fgf4, Gata4, Gata6, Sox2) |> 
  pivot_longer(
    names_to = "gene", 
    values_to = "expr",
    cols = everything()
  )

h2

# Visualisation 1D

h2 |> 
  filter(gene == "Gata4") |> 
  ggplot(aes(
    x = expr
  )) + 
  geom_histogram()

## Exercice : histogramme des 4 gènes ?

h2 |> 
  ggplot(aes(
    x = expr
  )) + 
  geom_histogram() + 
  facet_wrap(~gene)

## Correction

h2 |> 
  ggplot(aes(
    x = expr,
    fill = gene
  )) + 
  geom_histogram() + 
  facet_wrap(~ gene)              # On voit des distributions très différentes !


## Boxplot avec ggplot

frame_distri <- h2 |> 
  ggplot(aes(
    x = gene,
    y = expr
  ))

p1 <- frame_distri + 
  geom_boxplot()                # Autre moyen de voir la distribution
p1

# Violin

p2 <- frame_distri + 
  geom_violin()                 # Autre
p2

# jitter

p3 <- frame_distri + 
  geom_jitter()                 # Autre : le plus brut
p3

library(patchwork)              # On peut les afficher à côté
p1 + p2 + p3

p1 + 
  geom_jitter()                 # On peut les afficher en superposition

h2 |> 
  ggplot(aes(
    x = expr,
    color = gene
  )) + 
  geom_density() + 
  scale_color_colorblind()

## Exercice : visualiser X1426642_at en fonction de X1418765_at et interpréter ?

hiiragi2013df1 |> 
  ggplot(aes(
    x = X1418765_at,
    y = X1426642_at
  )) + 
  geom_point()

## En plus
t1 <- frame_distri + 
  geom_point() + 
  labs(
    title = "Point"
  )

t2 <- frame_distri + 
  geom_jitter() + 
  labs(
    title = "Jitter"
  )

t1 + t2

## 3 dimensions
str(hiiragi2013df1)

hiiragi2013df1 |> 
  ggplot(aes(
    x = X1426642_at,
    y = X1418765_at,
    colour = lineage
  )) + 
  geom_point()             # Finalement, pas de corrélation entre les 2 gènes !!
                           # Il existe des motifs différentes selon le type de cellule

                           # Note : EPI et PE = différenciées ; "" = pas différenciées

hiiragi2013df1 |> 
  ggplot(aes(
    x = X1426642_at,
    y = X1418765_at,
    colour = lineage
  )) + 
  geom_point() + 
  facet_wrap(~ lineage)

# 4 dimensions

hiiragi2013df1 |> 
  ggplot(aes(
    x = X1426642_at,
    y = X1418765_at,
    colour = lineage,
  )) +
  geom_point() + 
  facet_wrap(~ genotype)

# 5 dimensions

hiiragi2013df1 |> 
  ggplot(aes(
    x = X1426642_at,
    y = X1418765_at,
    colour = lineage,
  )) +
  geom_point() + 
  facet_grid(Embryonic.day ~ genotype) # Explique beaucoup de choses


## En plus
scp <- ggplot(hiiragi2013df2[1:100, ],
              aes(x= `59 E4.5 (PE)`, y = `92 E4.5 (FGF4-KO)`))

scp2 <- scp + geom_point()

library("plotly")
ggplotly(scp2)

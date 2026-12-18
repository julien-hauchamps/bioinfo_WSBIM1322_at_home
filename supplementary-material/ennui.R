## Script de l'ennui
nstart <- 1
nend <- 100
base <- 30

fact <- factorial(nstart:nend)
exp <- base ^ (nstart:nend)
index <- nstart:nend

comparaison <- data.frame(
  "ID" = index,
  "fact" = fact,
  "exp" = exp
)

comparaison_long <- pivot_longer(
  data = comparaison,
  cols = -ID,
  values_to = "number",
  names_to = "type"
)

ggplot(
  data = comparaison_long,
  aes(
    x = ID,
    y = number,
    colour = type)
) + 
  geom_line() +
  scale_y_log10()


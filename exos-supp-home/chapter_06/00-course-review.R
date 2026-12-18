library(tidyverse)

set.seed(123)
x <- rnorm(60)
y <- rnorm(60)


cor(x, y)

lm(x ~ y)


plot(x = x,
     y = y)

abline(
  b = 0.11548,
  a = 0.06963
)


## fit <- lm(x ~ y)
## abline(fit)

ggplot(
  data = data.frame(x, y),
  mapping = aes(x = x, y = y)
) + 
  geom_point() + 
  geom_smooth(method = "lm")

corcoef <- rep(NA, 100)

for (i in 1:100) {
  x <- rnorm(10)
  y <- rnorm(10)
  corcoef[i] <- cor(x, y)
}

corcoef |> summary()

corcoef[corcoef > 0.75]

hist(corcoef)
rug(corcoef)
abline(v = corcoef[corcoef > 0.75], col = "red", lty = "dotted")

set.seed(111)
samples <- data.frame(x = rnorm(5, 5, 1),
                      y = rnorm(5, 5, 1))

samples
plot(samples, cex = 3)               # cex controls the width of the circles
text(samples$x, samples$y, 1:5)

dist(samples)
dist(samples, method = "manhattan")
dist(samples, method = "minkowski", p = 1) # Like manhattan
dist(samples, method = "minkowski", p = 2) # Like euclidian


## Average sample
average_point <- colMeans(samples)
average_point

points(average_point[1], average_point[2], col = "red", cex = 2, pch = 16)

rbind(samples, average_point) |> dist()

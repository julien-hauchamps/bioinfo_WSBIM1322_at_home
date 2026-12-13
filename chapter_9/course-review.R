set.seed(111)
samples <- data.frame(x = rnorm(5, 5, 1),
                      y = rnorm(5, 5, 1))

plot(samples, cex = 3)
text(samples$x, samples$y, 1:5)

d <- dist(samples)
d
d |> class()

samples <- samples |> rbind(colMeans(samples))

points(samples[6, ], col = "red", pch = 19)

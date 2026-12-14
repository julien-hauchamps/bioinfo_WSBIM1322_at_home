sequences <- c("AAATCGA", "ATACAACAT", "TTGCCA")
sequences

sample(sequences)

library(Biostrings)

dna <- DNAStringSet(sequences)

dna

sample(dna)

reverse(dna)

reverseComplement(dna)

DNAString(c("I love R"))

class(dna)

methods(class = "DNAStringSet")

fa_file <- system.file(package = "Biostrings", "extdata", "dm3_upstream2000.fa.gz")


readLines(fa_file, n = 5)

readLines(fa_file, n = 44) |> tail(n = 5)

dna2 <- readDNAStringSet(fa_file)

dna2

length(dna2)

(nchar(dna2) != width(dna2)) |> which()

nchar(dna2) |> table()

(dna2 |> 
  letterFrequency("GC"))[, 1] |> 
  class()

dna2 |> 
  letterFrequency("GC", as.prob = TRUE) |> 
  head()

gc_freq <- dna2 |> 
  letterFrequency("GC", as.prob = TRUE)

gc_freq |> mean()

gc_freq |> sd()

order(gc_freq, decreasing = TRUE)

dna2[order(gc_freq, decreasing = TRUE)] |> 
  letterFrequency("GC", as.prob = TRUE) |> 
  head()

dna2[gc_freq == max(gc_freq)]

which(gc_freq == max(gc_freq))

?which

hist(gc_freq)

plot(density(gc_freq))

density(gc_freq)

library(tidyverse)

gc_freq |> 
  ggplot(aes(
    x = gc_freq
  )) + 
  geom_boxplot()

gc_freq |> 
  as_tibble() |> 
  print(n = 5)

dna2[c(1, 100)]

dna2 |> 
  subseq(start = 100, end = 200)

dna2 |> 
  subseq(start = 100, width = 200)

subseq(
  x = dna2[[2]],
  end = seq(1, 10))

dna2[c(rep(1, 10))] |> 
  subseq(
    start = 1,
    end = 1:10
  )

library(BSgenome.Dmelanogaster.UCSC.dm2)
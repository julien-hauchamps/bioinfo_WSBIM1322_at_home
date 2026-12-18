library(Biostrings)
library(tidyverse)
library(limma)
library(BSgenome.Dmelanogaster.UCSC.dm2)  # Loads Genomic Ranges
library(GenomicRanges)

sequences <- c(
  "ACCGTGA",
  "GCGTTGCGAT",
  "GCAACATAAC"
)

sequences |> length()
sequences |> nchar()
sequences[c(1, 3)]
sequences |> sample()

dna_sequences <- DNAStringSet(sequences)
dna_sequences

dna_sequences |> length()
dna_sequences |> nchar()
dna_sequences[c(1, 3)]
dna_sequences |> sample()

complement(dna_sequences)
reverse(dna_sequences)
reverseComplement(dna_sequences)

?DNAStringSet

methods(class = DNAStringSet)
?IUPAC_CODE_MAP
browseVignettes(package = "Biostrings")

readDNAStringSet("bd_1292.fa")   # an amino acid file, so not good

fa_file <- system.file(package = "Biostrings", "extdata", "dm3_upstream2000.fa.gz")

fa_file |> readLines()

fa_file |> readLines(44) |> tail(5)

dna <- readDNAStringSet(fa_file)
dna

length(dna)
nchar(dna) |> table()

dna |> letterFrequency("A")

dna |> letterFrequency("A", as.prob = TRUE)

dna |> letterFrequency(c("G", "C"), as.prob = TRUE)
dna |> letterFrequency("GC", as.prob = TRUE) |> head()

gc_content <- dna |> letterFrequency("GC", as.prob = TRUE)
gc_content |> mean()
gc_content |> sd()

gc_content |> max()
gc_content[gc_content == max(gc_content)]

highest_gc <- dna[gc_content == max(gc_content)] 
highest_gc
highest_gc |> letterFrequency("GC", as.prob = TRUE)

?which

which(gc_content == max(gc_content))   # Gives the index of the TRUE

dna[which(gc_content == max(gc_content))] # The same as me, but uses the index 
                                          # instead of the TRUE values of a logical vector


gc_content |> boxplot()
gc_content |> hist()
gc_content |> 
  density() |> 
  plot()

gc_content |> plotDensities()            # With the limma package : I like it !

p <- gc_content |>
  as_tibble() |> 
  rename("G_C" = "G|C") |> 
  ggplot(aes(x = G_C))

p + geom_histogram()

p + geom_density()

# Subset

dna[1:3]

subseq(dna, start = 2)

subseq(dna, end = 2)

subseq(dna, start = 2, width = 100)

dna[1]
dna[[1]]

dna[[1]] |> 
  subseq(start = 2, end = 3)

rep(dna[1], 10) |> 
  subseq(
    start = 1,
    end = 1:10
  )

dna[[c(1, 2)]]             # We can extract only one element

dna[rep(1, 10)] |> 
  subseq(
    start = 1,
    end = 1:10
  )

dna |> subseq(start = c(1, 1), end = c(4, 5))

# Genomes

Dmelanogaster

Dmelanogaster |> seqnames()   # All the chromosomes

Dmelanogaster |> seqinfo()    # Gives insightful informations

Dmelanogaster |> seqlengths()

Dmelanogaster$chr2L           # We can access one sequence...

getSeq(Dmelanogaster)         # ... Or all of them at once !

getSeq(Dmelanogaster)["chr2L"] # Other method to have one sequence

chr2L <- GRanges(
  seqnames = "chr2L",
  ranges = IRanges(
    start = 1,
    end = seqlengths(Dmelanogaster)["chr2L"]
  )
)

getSeq(Dmelanogaster, chr2L) # Maybe the cleanest : always use getSeq, but use a
                             # GRanges object to guide which part of it we keep

# The last method allows us to have a different part of the chromosome : 

chr2L_first_100 <- GRanges(
  seqnames = "chr2L",
  ranges = IRanges(
    start = 1,
    end = 100
  )
)

chr2L_first_100

method1 <- getSeq(Dmelanogaster, chr2L_first_100)
method1
# OR
method2 <- getSeq(Dmelanogaster)["chr2L"] |> 
  subseq(
    start = 1,
    end = 100
  )
method2

all.equal(method1, method2)

# The advantage of method 2 is that it keeps the name
method1 |> names()
method2 |> names()

chr2L_dna <- getSeq(Dmelanogaster, chr2L)

chr2L_dna

chr2L_dna |> 
  letterFrequency("GC", as.prob = TRUE)

freq_2L <- chr2L_dna |> 
  letterFrequency(c("A", "T", "C", "G"), as.prob = TRUE) 

freq_2L |> 
  barplot()

freq_2L |> 
  as_tibble() |> 
  pivot_longer(
    cols = everything(),
    names_to = "letter",
    values_to = "freq"
  ) |> 
  ggplot(aes(
    x = letter,
    y = freq)) + 
  geom_col()                  # This is used for the bar plot

chr2L_10_11millions <- chr2L_dna[[1]] |> 
  subseq(
    start = 10*10^6,
    end = 11*10^6
  )

freq_5000_GC <- letterFrequencyInSlidingView(
  chr2L_10_11millions, 
  view.width = 5000,
  letter = "GC", as.prob = TRUE) 


names(freq_5000_GC) <- seq(1, (1*10^6 - 4998))
names(freq_5000_GC)

plot(
  x = names(freq_5000_GC),
  y = freq_5000_GC,
  type = "l",
  xlab = "Index",
  ylab = "gc_content")

abline(
  b = 0,                              # slope
  a = mean(freq_5000_GC)              # intercept
)

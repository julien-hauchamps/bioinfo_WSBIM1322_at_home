## Chapitre 4

s <- c("GATCGT", "GACTTGA", "TACTACG")

s                        # Class = character
class(s)                 # Mais pour nous, c'est une séquence d'ADN !!

length(s)                # 3 séquences

nchar(s)                 # Nombre de char (= de nucléotides) dans chaque seq

s[c(1, 3)]               # Subset

s[c(1, 3)] |> class()


reverse(s)               # Il a compris que c'était de l'ADN ?

?reverse

not_dna_seq <- "I love R"

length(not_dna_seq)
nchar(not_dna_seq)
reverse(not_dna_seq)

reverse(c(s, not_dna_seq))       # R ne comprend pas que c'est de l'ADN, il inverse
                                 # tout de manière stupide

library(Biostrings)

dna <- DNAStringSet(s)
dna                              # WAW
dna |> class()                   # Nouvelles classes, avec plein de nouvelles fonctions

DNAStringSet(not_dna_seq)        # N'arrive pas à convertir en ADN...

browseVignettes("Biostrings")

length(dna)                      # Marche tjrs
nchar(dna)                       # Idem
width(dna)                       # Alternative à nchar
dna[c(1, 3)]
reverse(dna)


## Ex : obtenez le complément inverse (reverse complement) de chaque seq

?reverseComplement

dna
reverseComplement(dna)

complement(dna)

reverseComplement(not_dna_seq)  # Fonctionne pas, car n'est pas un DNAString
reverse(not_dna_seq)            # Fonctionne, car est polymorphique, et vient pas de BioString

a <- reverse(not_dna_seq)
b <- reverse(dna)

class(a)                        # Classe de a...
class(b)                        # Différente de celle de b ! D'où le polymorphisme

## Q : Pourquoi DNAStringSet("ACGTMRW") ne génère-t-il pas d'erreur

DNAStringSet("ACGTMRW")

?DNAStringSet
?IUPAC_CODE_MAP  # (voir la référence)

IUPAC_CODE_MAP
AA_ALPHABET

DNAStringSet("ATCGAAW")

DNAStringSet("ATCG--W")      # - représente unen délétion

DNAStringSet(c("ATCGAAW", "ATCG--W"))

## DNAstring et DNAStringSet ?
dna                          # Contient plusieurs séquences, un "SET" de séq

dna[2]                       # Un set qui contient le 2e élément
length(dna[2])

dna[[2]]                     # Objet DNAString
length(dna[[2]])



l <- list(1:10, letters)
l

l[1]
l[, 1]

DNAString(c("ATCG", "TTCA")) # Ne fonctionne PAS, DNAString représente seulement UNE séquence

DNAStringSet(c("ATCG", "TTCA"))

dna[c(1, 3, 1, 1, 1, 2, 2, 3, 3)]     # Le subsetting permet aussi de répéter des seq

?reverseComplement                    # Soit un DNAString, soit un DNAStringSet

reverseComplement(dna)
reverseComplement(dna[[1]])

## FASTA 

fa_file <-
  system.file(package="Biostrings", "extdata", "dm3_upstream2000.fa.gz") # Code dans le cours


## Q : Observez la structure d'un fichier FASTA en affichant ses 45 premières lignes 
## Utilisez la fonction readLines()
first45 <- readLines(fa_file, n = 45)
first45

class(first45)
length(first45)
length(readLines(fa_file))         # J'ai 1 million de lignes...

## lire réellement de FASTA n ADN

dna1 <- readDNAStringSet(fa_file)
dna1

class(dna1)

## Ex : combien de seq ? Longueurs

length(dna1)                         # Nb de seq
width(dna1) |> table()               # Taille des seq


## Bonus = Quels sont les noms des seq dont la longueur est diff de 2000

width_mask <- width(dna1) != 2000
width_mask |>
  table()
width_mask |>
  sum()

dna1[width_mask]           # dna1 N'a qu'une seule dim
dna1[width_mask] |> 
  names()

dna1[width_mask] |> 
  width()

## Calculer le contenu en GC

letterFrequency(dna1, "GC") |> head()

letterFrequency(dna1, "ATGC") |> head()

letterFrequency(dna1, c("G", "C")) |> head() # On compte séparément G et C

letterFrequency(dna1, c("GC"), as.prob = TRUE) |> head()  # Proportion

## Q : calculez la moyenne et l'écart type de la teneur en GC des 26454 seq

## Q : quelle seq a la valeur la plus riche en GC

gc <- letterFrequency(dna1, "GC", as.prob = TRUE)
gc |> mean()
gc |> sd()

max_to_min_dna1 <- dna1[order(gc, decreasing = TRUE)]

letterFrequency(max_to_min_dna1, "GC", as.prob = TRUE) |> head()

range(gc)  # Donne le min et le max d'un vecteur

(max_to_min_dna1 |> names())[1]

## Corr
table(gc == max(range(gc)))
dna1[gc == max(range(gc))]

#  Contenu en AGCT de ces seq ?

letterFrequency(dna1, c("A", "C", "G", "T"))
letterFrequency(dna1, c("A", "C", "G", "T"), as.prob = TRUE) |> 
  head()

# Visualiser le contenu en gc

lf <- letterFrequency(dna1, letters = "CG")

hist(lf)
hist(gc)
plot(density(gc))                    # Une distribution somme toute normale !


## subsetting sequences

dna1[1:5]

subseq(dna1, start = 1, end = 10)    # Les 10 premiers nucléotides de chaque élément

subseq(dna1, start = 10, end = 100)  # Les 100 premiers

subseq(dna1[[1]], start = 1, end = 10) # Marche aussi pour un DNAString

## Travailler avec un génome
library(BSgenome.Dmelanogaster.UCSC.dm2)

Dmelanogaster

class(Dmelanogaster)

seqnames(Dmelanogaster)

seqlengths(Dmelanogaster)   # Bcp de nucléotides... Très lourd, si on avait pas un objet spécialisé

## Extraire la seq du chr2L

GRanges(
  seqnames = "chr2L",
  ranges = 1:22407834                          # Long, on crée un gros vecteur
)

gr <- GRanges(
  seqnames = "chr2L",
  ranges = IRanges(
    start = 1,
    end = seqlengths(Dmelanogaster)[["chr2L"]]  # 1 au lieu de chr2L aurait marché
  )
)

gr

Dmelanogaster[[1]] |> class()

chr2L_seq <- getSeq(Dmelanogaster, gr)
chr2L_seq
chr2L_seq |> class()

getSeq(Dmelanogaster)

## exercice : contenu en A, c, T, G (proportion) du chr4

gr2 <- GRanges(
  seqnames = "chr4",
  ranges = IRanges(
    start = 1,
    end = seqlengths(Dmelanogaster)[["chr4"]]
  )
)

gr2

chr4_seq <- getSeq(Dmelanogaster, gr2)
chr4_seq

letterFrequency(chr4_seq, letters = c("A", "C", "T", "G"))
letterFrequency(chr4_seq, letters = c("A", "C", "T", "G"), as.prob = TRUE)

all.equal(chr4_seq[[1]], Dmelanogaster[["chr4"]])   # Note

seqlengths(Dmelanogaster)[1]

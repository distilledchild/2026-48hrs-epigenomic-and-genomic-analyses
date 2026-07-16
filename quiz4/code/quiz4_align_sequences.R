library("tidyverse")
library("Biostrings")
library("pwalign")

getwd()
setwd("~/Desktop/playground/2026-48hrs-epigenomic-and-genomic-analyses/quiz4")
getwd()

options(width = 150)

##############################################################
# 1. Input files
##############################################################

reference_file <- "input/reference.fasta"
test_file <- "input/test.fasta"
output_dir <- "output"

readLines(reference_file, n = 3)
readLines(test_file, n = 3)

##############################################################
# 2. Import shared FASTA functions
##############################################################

source("code/quiz4_fasta_utils.R")

##############################################################
# 3. Read the reference and test sequences
##############################################################

reference.fasta <- func1_read_fasta(reference_file)
test.fasta <- func1_read_fasta(test_file)

reference.fasta
test.fasta

nchar(reference.fasta$sequence) # 808
nchar(test.fasta$sequence) # 808

##############################################################
# 4. Global sequence alignment using pwalign
##############################################################

# 4.1. Build a 4x4 nucleotide substitution scoring matrix
substitution.matrix <- nucleotideSubstitutionMatrix(
  match = 2, # +2 when bases match
  mismatch = -1, # -1 for a mismatch
  baseOnly = TRUE # include only A/T/G/C; exclude ambiguous IUPAC codes (N, R, Y, …)
)

# a. Align a read in “test.fasta” to a reference read in “reference.fasta”
# 4.2. Align test to reference using Needleman-Wunsch global alignment
alignment.result <- pairwiseAlignment(
  pattern = DNAString(test.fasta$sequence), # query sequence (test); wrapped as a Biostrings DNAString
  subject = DNAString(reference.fasta$sequence), # reference sequence; DNAString enables fast C-level alignment
  type = "global", # global = full-length Needleman-Wunsch; appropriate because both seqs are 808 bp
  substitutionMatrix = substitution.matrix, # use the scoring matrix defined above
  gapOpening = 0, # no extra penalty for opening a gap; use a linear gap model
  gapExtension = 2 # -2 per gap base under a linear gap model
)

alignment.result

aligned.reference.sequence <- alignedSubject(alignment.result) %>%
  as.character()

aligned.test.sequence <- alignedPattern(alignment.result) %>%
  as.character()

alignment.score <- score(alignment.result) %>%
  as.numeric()

alignment.score # 1598
nchar(aligned.reference.sequence) # 810
nchar(aligned.test.sequence) # 810

##############################################################
# 5. Calculate the number of mutations
##############################################################

aligned.reference.bases <- str_split(
  aligned.reference.sequence,
  "",
  simplify = TRUE
) %>% as.character()

aligned.reference.bases %>% head()

aligned.test.bases <- str_split(
  aligned.test.sequence,
  "",
  simplify = TRUE
) %>% as.character()

aligned.test.bases %>% head()

# b. Calculate the number of mutations between the read in “test.fasta” and the read in “reference.fasta”.
mutation.count <- sum(
  aligned.reference.bases != aligned.test.bases &
    aligned.reference.bases != "-" &
    aligned.test.bases != "-"
)
mutation.count # 2

##############################################################
# 6. Save the aligned FASTA files
##############################################################

# c. Save the aligned test read as al-test.fasta and the aligned reference read as al-reference.fasta
func2_write_fasta(
  file = file.path(output_dir, "al-reference.fasta"),
  name = str_c("aligned_", reference.fasta$name),
  sequence = aligned.reference.sequence
)

func2_write_fasta(
  file = file.path(output_dir, "al-test.fasta"),
  name = str_c("aligned_", test.fasta$name),
  sequence = aligned.test.sequence
)

readLines(file.path(output_dir, "al-test.fasta"), n = 3)
readLines(file.path(output_dir, "al-reference.fasta"), n = 3)

##############################################################
# 7. Final alignment summary
##############################################################

df.alignment.summary <- tibble(
  metric = c(
    "reference_length",
    "test_length",
    "aligned_length",
    "alignment_score",
    "mutation_count"
  ),
  value = c(
    nchar(reference.fasta$sequence),
    nchar(test.fasta$sequence),
    nchar(aligned.reference.sequence),
    alignment.score,
    mutation.count
  )
)

df.alignment.summary

library("tidyverse")

getwd()
setwd("~/Desktop/playground/2026-48hrs-epigenomic-and-genomic-analyses/quiz4")
getwd()

options(width = 150)

##############################################################
# 1. Input files
##############################################################

aligned_reference_file <- "output/al-reference.fasta"
aligned_test_file <- "output/al-test.fasta"
output_dir <- "output"

readLines(aligned_reference_file, n = 3)
readLines(aligned_test_file, n = 3)

##############################################################
# 2. Import shared FASTA functions
##############################################################

source("code/quiz4_fasta_utils.R")

##############################################################
# 3. Read the aligned reference and test sequences
##############################################################

aligned.reference.fasta <- func1_read_fasta(aligned_reference_file)
aligned.test.fasta <- func1_read_fasta(aligned_test_file)

aligned.reference.fasta
aligned.test.fasta

nchar(aligned.reference.fasta$sequence) # 810
nchar(aligned.test.fasta$sequence) # 810

# check: both aligned sequences must be the same length before column-wise comparison can proceed.
if (nchar(aligned.reference.fasta$sequence) != nchar(aligned.test.fasta$sequence)) {
    stop("Aligned reference and test sequences have different lengths")
}

##############################################################
# 4. Build an alignment table
##############################################################

aligned.reference.bases <- str_split(
    aligned.reference.fasta$sequence,
    "",
    simplify = TRUE
) %>% as.character()

aligned.test.bases <- str_split(
    aligned.test.fasta$sequence,
    "",
    simplify = TRUE
) %>% as.character()

df.alignment <- tibble(
    alignment_pos = seq_along(aligned.reference.bases),
    reference_base = aligned.reference.bases,
    test_base = aligned.test.bases
) %>%
    mutate(
        reference_position_count = cumsum(reference_base != "-"),
        test_position_count = cumsum(test_base != "-")
    )

df.alignment %>% head()
df.alignment %>% tail()

##############################################################
# 5. Classify mutations, deletions, and insertions
##############################################################

# Alteration types are defined relative to the reference sequence.
df.alignment.classified <- df.alignment %>%
    mutate(
        type = case_when(
            reference_base == test_base ~ "match",
            reference_base == "-" & test_base != "-" ~ "insertion",
            reference_base != "-" & test_base == "-" ~ "deletion",
            TRUE ~ "mutation"
        ),
        reference_pos = case_when(
            reference_base == "-" ~ str_c("after_", reference_position_count),
            TRUE ~ as.character(reference_position_count)
        ),
        test_pos = case_when(
            test_base == "-" ~ "-",
            TRUE ~ as.character(test_position_count)
        )
    )

df.alignment.classified %>% head()

# check: a valid pairwise alignment never has gaps in both sequences at the same position.
if (any(df.alignment.classified$reference_base == "-" &
    df.alignment.classified$test_base == "-")) {
    stop("An alignment column contains gaps in both sequences")
}

##############################################################
# 6. Print and save all genetic alterations
##############################################################

# d. Print all mutations, deletions, and insertions between the aligned reads.
df.genetic.alterations <- df.alignment.classified %>%
    filter(type != "match") %>%
    dplyr::select(
        type,
        alignment_pos,
        reference_pos,
        test_pos,
        reference_base,
        test_base
    )

df.genetic.alterations

write_tsv(
    df.genetic.alterations,
    file.path(output_dir, "genetic_alterations.txt")
)

##############################################################
# 7. Count and save each alteration type
##############################################################

mutation.count <- sum(df.genetic.alterations$type == "mutation")
deletion.count <- sum(df.genetic.alterations$type == "deletion")
insertion.count <- sum(df.genetic.alterations$type == "insertion")

df.genetic.alterations.summary <- tibble(
    alteration_type = c(
        "mutation",
        "deletion",
        "insertion",
        "total_alterations"
    ),
    count = c(
        mutation.count,
        deletion.count,
        insertion.count,
        mutation.count + deletion.count + insertion.count
    )
)

df.genetic.alterations.summary

write_tsv(
    df.genetic.alterations.summary,
    file.path(output_dir, "genetic_alterations_summary.txt")
)

# Final results: 2 mutated bases, 2 deleted bases, and 2 inserted bases.

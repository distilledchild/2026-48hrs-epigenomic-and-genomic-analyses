library("tidyverse")

getwd()
setwd("~/Desktop/playground/2026-48hrs-epigenomic-and-genomic-analyses/quiz3")
getwd()

options(width = 150)

##############################################################
# 1. Read the GTF file
##############################################################

gtf_column_names <- c(
  "seqname", "source", "feature", "start", "end",
  "score", "strand", "frame", "attribute"
)

input_gtf <- "input/test.anno.gtf.gz"

df.gtf <- readr::read_tsv(
  input_gtf,
  comment = "#",
  col_names = gtf_column_names,
  col_types = readr::cols(
    seqname = readr::col_character(),
    source = readr::col_character(),
    feature = readr::col_character(),
    start = readr::col_double(),
    end = readr::col_double(),
    score = readr::col_character(),
    strand = readr::col_character(),
    frame = readr::col_character(),
    attribute = readr::col_character()
  ),
  quote = "",
  show_col_types = FALSE,
  progress = FALSE
)

df.gtf %>% head(3)

# A tibble: 3 × 9
#   seqname source feature    start   end score strand frame attribute
#   <chr>   <chr>  <chr>      <dbl> <dbl> <chr> <chr>  <chr> <chr>
# 1 chr1    HAVANA gene       11869 14409 .     +      .     "gene_id \"ENSG00000223972.5\"; gene_type \"transcribed_unprocessed_pseudogene\"; gene_nam…
# 2 chr1    HAVANA transcript 11869 14409 .     +      .     "gene_id \"ENSG00000223972.5\"; transcript_id \"ENST00000456328.2\"; gene_type \"transcrib…
# 3 chr1    HAVANA exon       11869 12227 .     +      .     "gene_id \"ENSG00000223972.5\"; transcript_id \"ENST00000456328.2\"; gene_type \"transcrib…

df.gtf %>%
  select(attribute) %>%
  head(3)

##############################################################
# 2. Parse GTF attributes
##############################################################

# func1
func1_extract_gtf_attribute <- function(attribute, key) {
  pattern <- str_c("(?:^|;[[:space:]]*)", key, "[[:space:]]+\"([^\"]+)\"")
  str_match(attribute, pattern)[, 2]
}

df.gtf.attribute <- df.gtf %>%
  mutate(
    gene_id = func1_extract_gtf_attribute(attribute, "gene_id"),
    transcript_id = func1_extract_gtf_attribute(attribute, "transcript_id"),
    gene_type = func1_extract_gtf_attribute(attribute, "gene_type"),
    transcript_type = func1_extract_gtf_attribute(attribute, "transcript_type"),
    gene_name = func1_extract_gtf_attribute(attribute, "gene_name")
  )

df.gtf.attribute %>% head(3)

# A tibble: 3 × 14
#   seqname source feature    start   end score strand frame attribute                         gene_id transcript_id gene_type transcript_type gene_name
#   <chr>   <chr>  <chr>      <dbl> <dbl> <chr> <chr>  <chr> <chr>                             <chr>   <chr>         <chr>     <chr>           <chr>
# 1 chr1    HAVANA gene       11869 14409 .     +      .     "gene_id \"ENSG00000223972.5\"; … ENSG00… NA            transcri… NA              DDX11L1
# 2 chr1    HAVANA transcript 11869 14409 .     +      .     "gene_id \"ENSG00000223972.5\"; … ENSG00… ENST00000456… transcri… lncRNA          DDX11L1
# 3 chr1    HAVANA exon       11869 12227 .     +      .     "gene_id \"ENSG00000223972.5\"; … ENSG00… ENST00000456… transcri… lncRNA          DDX11L1

##############################################################
# 3. Generate requested tables
##############################################################

output_dir <- "output"

# a) unique gene_ids starting with ENSG
df.gene.ids <- df.gtf.attribute %>%
  filter(str_starts(gene_id, "ENSG")) %>%
  distinct(gene_id) %>%
  arrange(gene_id)

# d) save unique gene_ids as output1.txt
write_tsv(df.gene.ids, file.path(output_dir, "output1.txt"))

# b) count unique transcript_ids starting with ENST
df.transcript.ids <- df.gtf.attribute %>%
  filter(str_starts(transcript_id, "ENST")) %>%
  distinct(transcript_id) %>%
  arrange(transcript_id)

# c) count unique transcript_types
df.transcript.types <- df.gtf.attribute %>%
  filter(!is.na(transcript_type)) %>%
  distinct(transcript_type) %>%
  arrange(transcript_type)

df.gene.types <- df.gtf.attribute %>%
  filter(!is.na(gene_type)) %>%
  distinct(gene_type) %>%
  arrange(gene_type, .locale = "en")

# e) save unique gene_types as output2.txt
write_tsv(df.gene.types, file.path(output_dir, "output2.txt"))

# f) count unique genes for each gene_type and save as output3.txt
df.gene.type.counts <- df.gtf.attribute %>%
  filter(!is.na(gene_id), !is.na(gene_type)) %>%
  distinct(gene_id, gene_type) %>%
  count(gene_type, name = "n_genes") %>%
  arrange(gene_type, .locale = "en")

write_tsv(df.gene.type.counts, file.path(output_dir, "output3.txt"))

# g) save unique miRNA gene_names as output4.txt
df.mirna.gene.names <- df.gtf.attribute %>%
  filter(gene_type == "miRNA", !is.na(gene_name)) %>%
  distinct(gene_name) %>%
  arrange(gene_name)

write_tsv(df.mirna.gene.names, file.path(output_dir, "output4.txt"))

# final numbers
df.final.numbers <- tibble(
  metric = c(
    "unique_gene_id_starting_with_ENSG",
    "unique_transcript_id_starting_with_ENST",
    "unique_transcript_type"
  ),
  value = c(
    nrow(df.gene.ids),
    nrow(df.transcript.ids),
    nrow(df.transcript.types)
  )
)

df.final.numbers
# A tibble: 3 × 2
#   metric                                   value
#   <chr>                                    <int>
# 1 unique_gene_id_starting_with_ENSG        60609
# 2 unique_transcript_id_starting_with_ENST 108610
# 3 unique_transcript_type                      42

write_tsv(df.final.numbers, file.path(output_dir, "final_numbers.txt"))

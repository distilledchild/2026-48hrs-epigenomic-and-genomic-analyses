library("tidyverse")
library("Rsamtools")
library("GenomicRanges")

getwd()
setwd("~/Desktop/playground/2026-48hrs-epigenomic-and-genomic-analyses/quiz6")
getwd()

options(width = 150)

##############################################################
# 1. Input and output files
##############################################################

bam_file <- "output/hg002_all.haplotagged.bam"
calls_file <- "work/nanome_read_cpg.tsv"
regions_file <- "config/target_regions.tsv"
output_dir <- "output"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

file.exists(bam_file)
file.exists(str_c(bam_file, ".bai"))
file.exists(calls_file)
file.exists(regions_file)

readLines(calls_file, n = 3)
readLines(regions_file, n = 6)

##############################################################
# 2. Functions for reading BAM metadata and summarizing groups
##############################################################

# func1: read primary BAM alignments and their HP/PS tags
func1_read_bam_metadata <- function(bam_file, region = NULL) {
  bam.flag <- scanBamFlag(
    isUnmappedQuery = FALSE,
    isSecondaryAlignment = FALSE,
    isSupplementaryAlignment = FALSE
  )

  if (is.null(region)) {
    bam.param <- ScanBamParam(
      what = c("qname", "flag"),
      tag = c("HP", "PS"),
      flag = bam.flag
    )
  } else {
    bam.region <- GRanges(
      seqnames = region$chrom,
      ranges = IRanges(
        start = region$start_1based,
        end = region$end_1based
      )
    )

    bam.param <- ScanBamParam(
      which = bam.region,
      what = c("qname", "flag"),
      tag = c("HP", "PS"),
      flag = bam.flag
    )
  }

  bam.record <- scanBam(bam_file, param = bam.param)[[1]]
  read.count <- length(bam.record$qname)

  if (read.count == 0L) {
    return(tibble(
      read_id = character(),
      haplotype = character(),
      phase_set = character()
    ))
  }

  hp.tags <- bam.record$tag$HP
  ps.tags <- bam.record$tag$PS

  if (is.null(hp.tags)) {
    hp.tags <- rep(NA_integer_, read.count)
  }

  if (is.null(ps.tags)) {
    ps.tags <- rep(NA_integer_, read.count)
  }

  tibble(
    read_id = bam.record$qname,
    haplotype = if_else(
      is.na(hp.tags),
      "untagged",
      str_c("HP", hp.tags)
    ),
    phase_set = if_else(
      is.na(ps.tags),
      NA_character_,
      as.character(ps.tags)
    )
  )
}

# func2: return NA when a methylation denominator is zero
func2_safe_ratio <- function(numerator, denominator) {
  if (denominator == 0L) {
    return(NA_real_)
  }

  numerator / denominator
}

# func3: summarize one region and one haplotype
func3_summarize_group <- function(
    region,
    haplotype,
    df.regional.calls,
    df.overlapping.reads) {
  group.calls <- df.regional.calls %>%
    filter(
      region_id == region$region_id[[1]],
      haplotype == .env$haplotype
    )

  group.reads <- df.overlapping.reads %>%
    filter(
      region_id == region$region_id[[1]],
      haplotype == .env$haplotype
    )

  methylated.count <- sum(group.calls$Prediction == 1L)
  unmethylated.count <- sum(group.calls$Prediction == 0L)
  total.call.count <- methylated.count + unmethylated.count

  df.per.read.rates <- group.calls %>%
    group_by(ID) %>%
    summarize(methylation = mean(Prediction), .groups = "drop")

  df.per.site.rates <- group.calls %>%
    group_by(cpg_pos_1based) %>%
    summarize(methylation = mean(Prediction), .groups = "drop")

  phase.sets <- group.reads$phase_set %>%
    discard(is.na) %>%
    unique() %>%
    sort()

  tibble(
    region_id = region$region_id[[1]],
    chrom = region$chrom[[1]],
    start_1based_inclusive = region$start_1based[[1]],
    end_1based_inclusive = region$end_1based[[1]],
    haplotype = haplotype,
    phase_sets = if_else(
      length(phase.sets) == 0L,
      "NA",
      str_c(phase.sets, collapse = ",")
    ),
    overlapping_read_count = n_distinct(group.reads$read_id),
    informative_read_count = n_distinct(group.calls$ID),
    unique_cpg_count = n_distinct(group.calls$cpg_pos_1based),
    methylated_call_count = methylated.count,
    unmethylated_call_count = unmethylated.count,
    informative_call_count = total.call.count,
    read_call_weighted_methylation = func2_safe_ratio(
      methylated.count,
      total.call.count
    ),
    mean_per_read_methylation = if_else(
      nrow(df.per.read.rates) == 0L,
      NA_real_,
      mean(df.per.read.rates$methylation)
    ),
    cpg_site_weighted_methylation = if_else(
      nrow(df.per.site.rates) == 0L,
      NA_real_,
      mean(df.per.site.rates$methylation)
    )
  )
}

##############################################################
# 3. Read the target regions
##############################################################

df.regions <- read_tsv(
  regions_file,
  show_col_types = FALSE
)

df.regions

if (nrow(df.regions) != 5L) {
  stop("Expected five target regions")
}

##############################################################
# 4. Read HP and PS tags from all primary BAM alignments
##############################################################

df.all.read.metadata <- func1_read_bam_metadata(bam_file)

# Keep one metadata record per read, matching the previous implementation.
df.all.read.metadata <- df.all.read.metadata[
  !duplicated(df.all.read.metadata$read_id, fromLast = TRUE),
]

df.all.read.metadata %>% head()
nrow(df.all.read.metadata)
table(df.all.read.metadata$haplotype, useNA = "ifany")

##############################################################
# 5. Identify reads overlapping each target region
##############################################################

list.overlap.rows <- vector("list", nrow(df.regions))

for (i in seq_len(nrow(df.regions))) {
  region.info <- list(
    chrom = df.regions$chrom[[i]],
    start_1based = df.regions$start_1based[[i]],
    end_1based = df.regions$end_1based[[i]]
  )

  df.region.reads <- func1_read_bam_metadata(
    bam_file,
    region = region.info
  ) %>%
    distinct(read_id, .keep_all = TRUE) %>%
    mutate(region_id = df.regions$region_id[[i]])

  list.overlap.rows[[i]] <- df.region.reads
}

df.overlapping.reads <- bind_rows(list.overlap.rows)

df.overlapping.reads %>% head()
table(
  df.overlapping.reads$region_id,
  df.overlapping.reads$haplotype,
  useNA = "ifany"
)

##############################################################
# 6. Read NANOME CpG calls and attach haplotype metadata
##############################################################

df.calls <- read_tsv(
  calls_file,
  show_col_types = FALSE
)

df.calls <- df.calls %>%
  mutate(
    cpg_pos_1based = if_else(
      Strand == "+",
      as.integer(Pos),
      as.integer(Pos) - 1L
    )
  ) %>%
  left_join(
    df.all.read.metadata,
    by = c("ID" = "read_id")
  ) %>%
  mutate(
    haplotype = replace_na(haplotype, "untagged"),
    phase_set = replace_na(phase_set, "NA"),
    region_id = NA_character_
  )

df.calls %>% head()
table(df.calls$haplotype, useNA = "ifany")

##############################################################
# 7. Assign CpG calls to the five target regions
##############################################################

for (i in seq_len(nrow(df.regions))) {
  in.region <- df.calls$Chr == df.regions$chrom[[i]] &
    df.calls$cpg_pos_1based >= df.regions$start_1based[[i]] &
    df.calls$cpg_pos_1based <= df.regions$end_1based[[i]]

  df.calls$region_id[in.region] <- df.regions$region_id[[i]]
}

df.regional.calls <- df.calls %>%
  filter(!is.na(region_id)) %>%
  mutate(Prediction = as.integer(Prediction))

nrow(df.regional.calls) # 4868
table(df.regional.calls$region_id, df.regional.calls$haplotype)

if (nrow(df.regional.calls) != 4868L) {
  stop("Expected 4,868 regional read-level CpG calls")
}

##############################################################
# 8. Save regional read-level CpG calls
##############################################################

df.regional.output <- df.regional.calls %>%
  transmute(
    region_id = region_id,
    chrom = Chr,
    cpg_pos_1based = cpg_pos_1based,
    reported_mod_pos_1based = Pos,
    strand = Strand,
    read_id = ID,
    haplotype = haplotype,
    phase_set = phase_set,
    prediction = Prediction,
    prob_methylation = Prob_methylation
  )

df.regional.output %>% head()

write_tsv(
  df.regional.output,
  file.path(output_dir, "regional_read_level_cpg_calls.tsv.gz"),
  na = "NA"
)

##############################################################
# 9. Build the long haplotype summary
##############################################################

list.long.rows <- list()
row.index <- 1L

for (i in seq_len(nrow(df.regions))) {
  for (haplotype.name in c("HP1", "HP2", "untagged")) {
    list.long.rows[[row.index]] <- func3_summarize_group(
      region = df.regions[i, ],
      haplotype = haplotype.name,
      df.regional.calls = df.regional.calls,
      df.overlapping.reads = df.overlapping.reads
    )

    row.index <- row.index + 1L
  }
}

df.long.summary <- bind_rows(list.long.rows)

df.long.summary

write_tsv(
  df.long.summary,
  file.path(output_dir, "region_haplotype_methylation_long.tsv"),
  na = "NA"
)

##############################################################
# 10. Calculate HP1, HP2, and the absolute difference
##############################################################

list.wide.rows <- vector("list", nrow(df.regions))

for (i in seq_len(nrow(df.regions))) {
  region.id <- df.regions$region_id[[i]]

  df.hp1 <- df.long.summary %>%
    filter(region_id == region.id, haplotype == "HP1")

  df.hp2 <- df.long.summary %>%
    filter(region_id == region.id, haplotype == "HP2")

  df.untagged <- df.long.summary %>%
    filter(region_id == region.id, haplotype == "untagged")

  list.wide.rows[[i]] <- tibble(
    region_id = region.id,
    chrom = df.regions$chrom[[i]],
    start_1based_inclusive = df.regions$start_1based[[i]],
    end_1based_inclusive = df.regions$end_1based[[i]],
    HP1 = df.hp1$read_call_weighted_methylation,
    HP2 = df.hp2$read_call_weighted_methylation,
    absolute_difference = abs(
      df.hp1$read_call_weighted_methylation -
        df.hp2$read_call_weighted_methylation
    ),
    HP1_overlapping_reads = df.hp1$overlapping_read_count,
    HP2_overlapping_reads = df.hp2$overlapping_read_count,
    untagged_overlapping_reads = df.untagged$overlapping_read_count,
    HP1_informative_reads = df.hp1$informative_read_count,
    HP2_informative_reads = df.hp2$informative_read_count,
    HP1_informative_calls = df.hp1$informative_call_count,
    HP2_informative_calls = df.hp2$informative_call_count
  )
}

df.wide.summary <- bind_rows(list.wide.rows)

df.wide.summary

write_tsv(
  df.wide.summary,
  file.path(output_dir, "region_haplotype_methylation_difference.tsv"),
  na = "NA"
)

##############################################################
# 11. Final output summary
##############################################################

message("Wrote ", nrow(df.regional.output), " regional read-level CpG calls")
message("Wrote ", file.path(output_dir, "region_haplotype_methylation_long.tsv"))
message("Wrote ", file.path(output_dir, "region_haplotype_methylation_difference.tsv"))

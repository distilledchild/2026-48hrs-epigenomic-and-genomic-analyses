library("tidyverse")
library("Rsamtools")
library("GenomicRanges")

getwd()
setwd("~/Desktop/playground/2026-48hrs-epigenomic-and-genomic-analyses/quiz6")
getwd()

options(width = 150)

##############################################################
# The script uses `Rsamtools::filterBam()` to extract all
# overlapping reads and reads carrying `HP:1` or `HP:2`, creates a BAM index for
# each output, and saves the regional read counts.
##############################################################

##############################################################
# 1. Input and output files
##############################################################

bam_file <- "output/hg002_all.haplotagged.bam"
regions_file <- "config/target_regions.tsv"
output_dir <- "output/regions"
counts_file <- "output/regional_bam_read_counts.tsv"

dir.create(output_dir, recursive = TRUE, showWarnings = TRUE)

file.exists(bam_file)
file.exists(str_c(bam_file, ".bai"))
file.exists(regions_file)

readLines(regions_file, n = 6)

##############################################################
# 2. Read the target regions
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
# 3. Functions for regional BAM extraction and counting
##############################################################

# func1: build a one-region GRanges object using 1-based inclusive coordinates
func1_build_region <- function(chrom, start_1based, end_1based) {
  GRanges(
    seqnames = chrom,
    ranges = IRanges(
      start = start_1based,
      end = end_1based
    )
  )
}

# func2: extract all reads or reads carrying one HP tag
func2_extract_bam <- function(
  input_bam,
  output_bam,
  region,
  hp_value = NULL
) {
  # Remove only the generated destination and its index before rerunning.
  unlink(c(output_bam, str_c(output_bam, ".bai")))

  bam.param <- ScanBamParam(
    which = region,
    what = c("qname", "flag"),
    tag = "HP"
  )

  if (is.null(hp_value)) {
    filterBam(
      file = input_bam,
      destination = output_bam,
      param = bam.param,
      indexDestination = TRUE
    )
  } else {
    hp.rule <- FilterRules(list(
      hp_tag = function(df.bam) {
        !is.na(df.bam$HP) & df.bam$HP == hp_value
      }
    ))

    filterBam(
      file = input_bam,
      destination = output_bam,
      param = bam.param,
      filter = hp.rule,
      indexDestination = TRUE
    )
  }

  if (!file.exists(output_bam) || !file.exists(str_c(output_bam, ".bai"))) {
    stop(str_c("Failed to create BAM or index: ", output_bam))
  }
}

# func3: count alignment records in one BAM file
func3_count_bam <- function(bam_file) {
  as.integer(countBam(bam_file)$records[[1]])
}

##############################################################
# 4. Extract all-read, HP1, and HP2 BAMs for each region
##############################################################

list.read.counts <- vector("list", nrow(df.regions))

for (i in seq_len(nrow(df.regions))) {
  region.id <- df.regions$region_id[[i]]
  chrom <- df.regions$chrom[[i]]
  start.1based <- df.regions$start_1based[[i]]
  end.1based <- df.regions$end_1based[[i]]

  region.granges <- func1_build_region(
    chrom = chrom,
    start_1based = start.1based,
    end_1based = end.1based
  )

  output.prefix <- file.path(
    output_dir,
    str_c(
      region.id,
      ".",
      chrom,
      "_",
      start.1based,
      "_",
      end.1based
    )
  )

  all.bam.file <- str_c(output.prefix, ".all.bam")
  hp1.bam.file <- str_c(output.prefix, ".HP1.bam")
  hp2.bam.file <- str_c(output.prefix, ".HP2.bam")

  func2_extract_bam(
    input_bam = bam_file,
    output_bam = all.bam.file,
    region = region.granges
  )

  func2_extract_bam(
    input_bam = bam_file,
    output_bam = hp1.bam.file,
    region = region.granges,
    hp_value = 1L
  )

  func2_extract_bam(
    input_bam = bam_file,
    output_bam = hp2.bam.file,
    region = region.granges,
    hp_value = 2L
  )

  all.read.count <- func3_count_bam(all.bam.file)
  hp1.read.count <- func3_count_bam(hp1.bam.file)
  hp2.read.count <- func3_count_bam(hp2.bam.file)
  untagged.read.count <- all.read.count - hp1.read.count - hp2.read.count

  if (untagged.read.count < 0L) {
    stop(str_c("Negative untagged read count in ", region.id))
  }

  list.read.counts[[i]] <- tibble(
    region_id = region.id,
    chrom = chrom,
    start_1based_inclusive = start.1based,
    end_1based_inclusive = end.1based,
    all_reads = all.read.count,
    HP1_reads = hp1.read.count,
    HP2_reads = hp2.read.count,
    untagged_reads = untagged.read.count
  )

  print(list.read.counts[[i]])
}

##############################################################
# 5. Combine and validate regional read counts
##############################################################

df.regional.read.counts <- bind_rows(list.read.counts)

df.regional.read.counts

if (sum(df.regional.read.counts$all_reads) != 176L) {
  stop("Expected 176 total regional read records")
}

if (
  sum(df.regional.read.counts$HP1_reads) +
    sum(df.regional.read.counts$HP2_reads) != 171L) {
  stop("Expected 171 HP1- or HP2-tagged regional read records")
}

if (sum(df.regional.read.counts$untagged_reads) != 5L) {
  stop("Expected five untagged regional read records")
}

##############################################################
# 6. Save the regional read-count table
##############################################################

write_tsv(
  df.regional.read.counts,
  counts_file
)

read_tsv(
  counts_file,
  show_col_types = FALSE
)

##############################################################
# 7. Final output summary
##############################################################

regional.bam.files <- list.files(
  output_dir,
  pattern = "\\.(all|HP1|HP2)\\.bam$",
  full.names = TRUE
)

regional.bai.files <- list.files(
  output_dir,
  pattern = "\\.(all|HP1|HP2)\\.bam\\.bai$",
  full.names = TRUE
)

length(regional.bam.files) # 15
length(regional.bai.files) # 15

message("Wrote 15 regional BAM files and 15 BAM indexes")
message("Wrote ", counts_file)

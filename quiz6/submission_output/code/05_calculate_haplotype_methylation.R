library("tidyverse")

getwd()
setwd("~/Desktop/playground/2026-48hrs-epigenomic-and-genomic-analyses/quiz6")
getwd()

options(width = 150)

##############################################################
# 1. Input and output files
##############################################################

calls_file <- "work/nanome_read_cpg.tsv"
haplotags_file <- "output/hg002_all.haplotags.tsv.gz"
regions_file <- "config/target_regions.tsv"
output_dir <- "output"
figures_dir <- "figures"

dir.create(output_dir, recursive = TRUE, showWarnings = TRUE)
dir.create(figures_dir, recursive = TRUE, showWarnings = TRUE)

file.exists(calls_file)
file.exists(haplotags_file)
file.exists(regions_file)

readLines(calls_file, n = 3)
readLines(gzfile(haplotags_file), n = 3)
readLines(regions_file, n = 6)

##############################################################
# 2. Read the target regions, CpG calls, and haplotags
##############################################################

df.regions <- read_tsv(
  regions_file,
  show_col_types = FALSE
)

df.calls <- read_tsv(
  calls_file,
  show_col_types = FALSE
)

df.haplotags <- read_tsv(
  haplotags_file,
  comment = "",
  show_col_types = FALSE
)

if (ncol(df.haplotags) != 4L) {
  stop("Expected four columns in the WhatsHap haplotag list")
}

names(df.haplotags) <- c(
  "ID",
  "haplotype",
  "phase_set",
  "chromosome"
)

df.haplotags <- df.haplotags %>%
  distinct(ID, .keep_all = TRUE)

df.regions
df.calls %>% head()
df.haplotags %>% head()

nrow(df.calls) # 258598
nrow(df.haplotags) # 1414
table(df.haplotags$haplotype, useNA = "ifany")

#   H1   H2 none
#  101   70 1243

##############################################################
# 3. Attach haplotypes and assign CpG calls to target regions
##############################################################

# NANOME reports the reference G position for reverse-strand CpG calls.
# Convert each call to the 1-based reference C coordinate of the CpG site.
df.calls <- df.calls %>%
  mutate(
    cpg_pos_1based = if_else(
      Strand == "+",
      as.integer(Pos),
      as.integer(Pos) - 1L
    )
  ) %>%
  left_join(
    df.haplotags,
    by = "ID"
  ) %>%
  mutate(
    haplotype = replace_na(haplotype, "none"),
    phase_set = replace_na(as.character(phase_set), "none"),
    region_id = NA_character_
  )

for (i in seq_len(nrow(df.regions))) {
  in.region <- df.calls$Chr == df.regions$chrom[[i]] &
    df.calls$cpg_pos_1based >= df.regions$start_1based[[i]] &
    df.calls$cpg_pos_1based <= df.regions$end_1based[[i]]

  df.calls$region_id[in.region] <- df.regions$region_id[[i]]
}

df.regional.calls <- df.calls %>%
  filter(!is.na(region_id)) %>%
  mutate(
    haplotype = str_replace(haplotype, "^H", "HP"),
    Prediction = as.integer(Prediction)
  )

df.regional.calls %>% head()
nrow(df.regional.calls) # 4868
table(df.regional.calls$region_id, df.regional.calls$haplotype)

#          HP1  HP2 none
# region_1  933  434  130
# region_2   35   27    0
# region_3   18   22    4
# region_4 1063  602    0
# region_5  802  798    0

if (nrow(df.regional.calls) != 4868L) {
  stop("Expected 4,868 regional read-level CpG calls")
}

##############################################################
# 4. Save regional read-level CpG calls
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

# # A tibble: 6 × 10
#   region_id chrom cpg_pos_1based reported_mod_pos_1based strand read_id                           haplotype phase_set prediction prob_methylation
#   <chr>     <chr>          <int>                   <dbl> <chr>  <chr>                             <chr>     <chr>          <int>            <dbl>
# 1 region_4  chr1        36450239                36450239 +      m64011_190901_095311/98568398/ccs HP2       36436090           0            0.024
# 2 region_4  chr1        36450244                36450244 +      m64011_190901_095311/98568398/ccs HP2       36436090           0            0.024
# 3 region_4  chr1        36450277                36450277 +      m64011_190901_095311/98568398/ccs HP2       36436090           1            0.969
# 4 region_4  chr1        36450293                36450293 +      m64011_190901_095311/98568398/ccs HP2       36436090           0            0.204
# 5 region_4  chr1        36450299                36450299 +      m64011_190901_095311/98568398/ccs HP2       36436090           1            0.914
# 6 region_4  chr1        36450306                36450306 +      m64011_190901_095311/98568398/ccs HP2       36436090           0            0.004

write_tsv(
  df.regional.output,
  file.path(output_dir, "regional_read_level_cpg_calls_R.tsv.gz"),
  na = "NA"
)

##############################################################
# 5. Function for one region-haplotype subset
##############################################################

# func1: summarize informative CpG calls in one subset
func1_summarize_subset <- function(df.subset) {
  if (nrow(df.subset) == 0L) {
    return(tibble(
      informative_read_count = 0L,
      unique_cpg_count = 0L,
      methylated_call_count = 0L,
      unmethylated_call_count = 0L,
      informative_call_count = 0L,
      methylation = NA_real_
    ))
  }

  methylated.count <- sum(df.subset$Prediction == 1L)
  unmethylated.count <- sum(df.subset$Prediction == 0L)
  total.call.count <- methylated.count + unmethylated.count

  tibble(
    informative_read_count = n_distinct(df.subset$ID),
    unique_cpg_count = n_distinct(df.subset$cpg_pos_1based),
    methylated_call_count = methylated.count,
    unmethylated_call_count = unmethylated.count,
    informative_call_count = total.call.count,
    methylation = if_else(
      total.call.count > 0L,
      methylated.count / total.call.count,
      NA_real_
    )
  )
}

##############################################################
# 6. Build the long HP1/HP2 summary
##############################################################

df.phased.calls <- df.regional.calls %>%
  filter(haplotype %in% c("HP1", "HP2"))

table(df.phased.calls$region_id, df.phased.calls$haplotype)

#            HP1  HP2
#   region_1  933  434
#   region_2   35   27
#   region_3   18   22
#   region_4 1063  602
#   region_5  802  798

list.long.rows <- list()
row.index <- 1L

for (region.id in df.regions$region_id) {
  for (haplotype.name in c("HP1", "HP2")) {
    df.subset <- df.phased.calls %>%
      filter(
        region_id == region.id,
        haplotype == haplotype.name
      )

    df.statistics <- func1_summarize_subset(df.subset)

    list.long.rows[[row.index]] <- bind_cols(
      tibble(
        region_id = region.id,
        haplotype = haplotype.name
      ),
      df.statistics
    )

    row.index <- row.index + 1L
  }
}

df.long.summary <- bind_rows(list.long.rows)

df.long.summary

write_tsv(
  df.long.summary,
  file.path(output_dir, "region_haplotype_methylation_R_long.tsv"),
  na = "NA"
)

##############################################################
# 7. Calculate HP1, HP2, and the absolute difference
##############################################################

list.result.rows <- vector("list", nrow(df.regions))

for (i in seq_len(nrow(df.regions))) {
  region.id <- df.regions$region_id[[i]]

  df.hp1 <- df.long.summary %>%
    filter(region_id == region.id, haplotype == "HP1")

  df.hp2 <- df.long.summary %>%
    filter(region_id == region.id, haplotype == "HP2")

  list.result.rows[[i]] <- tibble(
    region_id = region.id,
    chrom = df.regions$chrom[[i]],
    start_1based_inclusive = df.regions$start_1based[[i]],
    end_1based_inclusive = df.regions$end_1based[[i]],
    HP1 = df.hp1$methylation,
    HP2 = df.hp2$methylation,
    absolute_difference = abs(df.hp1$methylation - df.hp2$methylation),
    HP1_informative_reads = df.hp1$informative_read_count,
    HP2_informative_reads = df.hp2$informative_read_count,
    HP1_informative_calls = df.hp1$informative_call_count,
    HP2_informative_calls = df.hp2$informative_call_count
  )
}

df.results <- bind_rows(list.result.rows)

df.results
# A tibble: 5 × 11
#   region_id chrom start_1based_inclusive end_1based_inclusive   HP1   HP2 absolute_difference HP1_informative_reads HP2_informative_reads
#   <chr>     <chr>                  <dbl>                <dbl> <dbl> <dbl>               <dbl>                 <int>                 <int>
# 1 region_1  chr8                37747474             37748570 0.333 0.841              0.508                     31                    14
# 2 region_2  chr8               142670377            142670384 0.686 0.852              0.166                     19                    14
# 3 region_3  chr15               23039853             23039919 0.333 0.409              0.0758                     5                     7
# 4 region_4  chr1                36450238             36451005 0.119 0.131              0.0127                    24                    14
# 5 region_5  chr1               240492916            240493438 0.903 0.875              0.0281                    20                    19

write_tsv(
  df.results,
  file.path(output_dir, "region_haplotype_methylation_results.tsv"),
  na = "NA"
)

##############################################################
# 8. Summarize each phase set separately
##############################################################

# HP labels are only guaranteed to be consistent within a phase set.
df.phase.combinations <- df.phased.calls %>%
  distinct(region_id, phase_set, haplotype) %>%
  arrange(region_id, phase_set, haplotype)

list.phase.rows <- vector("list", nrow(df.phase.combinations))

for (i in seq_len(nrow(df.phase.combinations))) {
  combination <- df.phase.combinations[i, ]

  df.subset <- df.phased.calls %>%
    filter(
      region_id == combination$region_id[[1]],
      phase_set == combination$phase_set[[1]],
      haplotype == combination$haplotype[[1]]
    )

  list.phase.rows[[i]] <- bind_cols(
    combination,
    func1_summarize_subset(df.subset)
  )
}

df.phase.summary <- bind_rows(list.phase.rows)

df.phase.summary

write_tsv(
  df.phase.summary,
  file.path(output_dir, "region_phase_set_haplotype_methylation.tsv"),
  na = "NA"
)

##############################################################
# 9. Calculate per-read methylation fractions
##############################################################

# Each read-region pair is one observation in the boxplot.
df.per.read <- df.phased.calls %>%
  group_by(region_id, haplotype, ID) %>%
  summarize(
    methylation = mean(Prediction),
    informative_cpg_calls = n(),
    .groups = "drop"
  )

df.per.read %>% head()

#   region_id haplotype ID                                 methylation informative_cpg_calls
#   <chr>     <chr>     <chr>                                    <dbl>                 <int>
# 1 region_1  HP1       m64011_190830_220126/109840857/ccs       0.912                    34
# 2 region_1  HP1       m64011_190830_220126/159186973/ccs       0.25                     28
# 3 region_1  HP1       m64011_190830_220126/167184910/ccs       0.167                    30
# 4 region_1  HP1       m64011_190830_220126/174524852/ccs       0.321                    28
# 5 region_1  HP1       m64011_190901_095311/103350815/ccs       0.233                    30
# 6 region_1  HP1       m64011_190901_095311/117178460/ccs       0.118                    34

write_tsv(
  df.per.read,
  file.path(output_dir, "per_read_region_methylation.tsv"),
  na = "NA"
)

##############################################################
# 10. Calculate boxplot statistics
##############################################################

list.box.summary <- vector("list", 2L)
haplotype.names <- c("HP1", "HP2")

for (i in seq_along(haplotype.names)) {
  haplotype.name <- haplotype.names[[i]]
  methylation.values <- df.per.read$methylation[
    df.per.read$haplotype == haplotype.name
  ]

  quartile.values <- quantile(
    methylation.values,
    probs = c(0.25, 0.5, 0.75),
    names = FALSE
  )

  boxplot.values <- boxplot.stats(methylation.values)

  list.box.summary[[i]] <- tibble(
    haplotype = haplotype.name,
    n_read_region_observations = length(methylation.values),
    Q1 = quartile.values[[1]],
    median = quartile.values[[2]],
    Q3 = quartile.values[[3]],
    IQR = quartile.values[[3]] - quartile.values[[1]],
    minimum = min(methylation.values),
    maximum = max(methylation.values),
    outlier_count = length(boxplot.values$out)
  )
}

df.box.summary <- bind_rows(list.box.summary)

df.box.summary
# # A tibble: 2 × 9
#   haplotype n_read_region_observations    Q1 median    Q3   IQR minimum maximum outlier_count
#   <chr>                          <int> <dbl>  <dbl> <dbl> <dbl>   <dbl>   <dbl>         <int>
# 1 HP1                               99 0.119  0.273 0.929 0.810       0       1             0
# 2 HP2                               68 0.327  0.867 0.963 0.636       0       1             0

write_tsv(
  df.box.summary,
  file.path(output_dir, "haplotype_boxplot_summary.tsv"),
  na = "NA"
)

##############################################################
# 11. Draw the HP1 and HP2 methylation boxplots
##############################################################

png(
  file.path(figures_dir, "HP1_vs_HP2_methylation_boxplot.png"),
  width = 2400,
  height = 1300,
  res = 200
)

par(
  mfrow = c(1, 2),
  mar = c(7, 5, 3, 1),
  las = 1
)

boxplot(
  methylation ~ haplotype,
  data = df.per.read,
  col = c("#F8766D", "#00BFC4"),
  ylab = "Per-read methylation fraction",
  xlab = "",
  ylim = c(0, 1),
  main = "All five regions"
)
mtext("Haplotype", side = 1, line = 4)

stripchart(
  methylation ~ haplotype,
  data = df.per.read,
  method = "jitter",
  vertical = TRUE,
  pch = 16,
  cex = 0.45,
  col = grDevices::adjustcolor("black", alpha.f = 0.30),
  add = TRUE
)

df.per.read <- df.per.read %>%
  mutate(
    region_haplotype = interaction(
      region_id,
      haplotype,
      sep = "\n",
      lex.order = TRUE
    )
  )

boxplot(
  methylation ~ region_haplotype,
  data = df.per.read,
  col = rep(c("#F8766D", "#00BFC4"), times = nrow(df.regions)),
  ylab = "Per-read methylation fraction",
  xlab = "",
  ylim = c(0, 1),
  xaxt = "n",
  main = "Region-stratified"
)

axis(1, at = seq_len(nlevels(df.per.read$region_haplotype)), labels = FALSE)

plot.range <- par("usr")
text(
  x = seq_len(nlevels(df.per.read$region_haplotype)),
  y = plot.range[[3]] - 0.025 * diff(plot.range[3:4]),
  labels = str_replace_all(levels(df.per.read$region_haplotype), "\\n", " "),
  srt = 45,
  adj = 1,
  xpd = TRUE,
  cex = 0.70
)

mtext("Region and haplotype", side = 1, line = 4)

dev.off()

##############################################################
# 12. Final output summary
##############################################################

message("Wrote R results to: ", output_dir)
message("Wrote boxplot to: ", figures_dir)

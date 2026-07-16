# Quiz 6 Workflow

## Original question

```text
Using the supplied `hg002_all.bam`, run the NANOME pipeline for methylation
detection and phasing in hg38. Extract data for five requested regions,
calculate HP1, HP2, and `|HP1 - HP2|` in R, create an HP1-versus-HP2
methylation boxplot, and use IGV to visualize HP1 and HP2 methylation in at
least two regions. Record the exact commands and provide scripts and outputs.

Requested coordinates:

chr8   37747474    37748570
chr8   142670377   142670384
chr15  23039853    23039919
chr1   36450238    36451005
chr1   240492916   240493438

a) Extract the data corresponding to the above 5 regions.

b) Calculate the following values for each region:
- HP1
- HP2
- Absolute difference: |HP1 – HP2|

c) Provide your analysis in two parts:
- Scripts: Submit the code you used in R to perform the calculations.
- Results: Present your output in a clear table that includes:
- Region ID
- HP1
- HP2
- |HP1 – HP2|

d) Create a boxplot to compare the methylation levels of two groups (HP1 vs. HP2). Describe any differences you observe between the groups based on the visualization (e.g., median, spread, and potential outliers).

e) Use IGV to visualize HP1 and HP2 methylation patterns in your assigned regions (at least two different regions). Include screenshots.
```

## Requirement-to-deliverable map

All paths below are relative to `quiz6/submission_output/`. Every file listed
here is part of the submission manifest in Section 13 and will be copied into
the submission package while preserving the `code/`, `config/`, `output/`, and
`figures/` subdirectory structure.

### Overall NANOME workflow, exact commands, and reproducibility

- `workflow-quiz6.md`: exact commands, recorded outputs, interpretation, and limitations
- `code/01_run_clair3_hifi.sh`: PacBio HiFi variant calling and phasing with Clair3
- `code/02_haplotag_bam.sh`: read haplotagging with WhatsHap and BAM indexing
- `code/03_extract_nanome_cpg.sh`: NANOME read-level CpG extraction
- `code/Dockerfile.nanome-extract`: reproducible NANOME extraction environment
- `config/variant_calling_windows.bed`: hg38 calling windows used for local variant discovery and phasing

### a) Extract data corresponding to the five requested regions

- `config/target_regions.tsv`: five requested 1-based inclusive intervals
- `config/target_regions.bed`: equivalent 0-based half-open intervals
- `code/06_extract_regional_bams.R`: extraction of all-read, HP1, and HP2 regional BAMs and read counts
- `output/regional_read_level_cpg_calls_R.tsv.gz`: 4,868 read-level CpG calls restricted to the exact five intervals
- `output/regional_bam_read_counts.tsv`: all-read, HP1, HP2, and untagged read counts for each interval

### b) Calculate HP1, HP2, and the absolute difference for each region

- `code/05_calculate_haplotype_methylation.R`: primary R calculation
- `output/region_haplotype_methylation_results.tsv`: HP1, HP2, and `|HP1 - HP2|` for all five regions
- `output/region_haplotype_methylation_R_long.tsv`: long-format regional HP summaries
- `output/region_phase_set_haplotype_methylation.tsv`: phase-set-specific supporting summaries

### c) Provide the R script and the requested result table

- Script: `code/05_calculate_haplotype_methylation.R`
- Results: `output/region_haplotype_methylation_results.tsv`

### d) Create and interpret the HP1-versus-HP2 methylation boxplot

- `figures/HP1_vs_HP2_methylation_boxplot.png`: pooled and region-stratified boxplots
- `output/per_read_region_methylation.tsv`: per-read values used as boxplot observations
- `output/haplotype_boxplot_summary.tsv`: sample size, quartiles, median, IQR, and outlier counts
- `workflow-quiz6.md`, Section 9: written comparison of median, spread, regional heterogeneity, and outliers

### e) Visualize HP1 and HP2 methylation patterns in IGV

Interactively generated IGV screenshots:

- `figures/igv/region_1.chr8_37747474_37748570.HP1_vs_HP2.IGV.screenshot.png`
- `figures/igv/region_2.chr8_142670377_142670384.HP1_vs_HP2.IGV.screenshot.png`
- `figures/igv/region_3.chr15_23039853_23039919.HP1_vs_HP2.IGV.screenshot.png`
- `figures/igv/region_4.chr1_36450238_36451005.HP1_vs_HP2.IGV.screenshot.png`
- `figures/igv/region_5.chr1_240492916_240493438.HP1_vs_HP2.IGV.screenshot.png`

# Workflow summary

## 1. Set the working directory

```bash
cd /Users/pete/Desktop/playground/2026-48hrs-epigenomic-and-genomic-analyses

export REPO_DIR="${PWD}"
export QUIZ6_DIR="${REPO_DIR}/quiz6"

# creating workspace directories
mkdir -p \
  "${QUIZ6_DIR}/code" \
  "${QUIZ6_DIR}/config" \
  "${QUIZ6_DIR}/figures/igv" \
  "${QUIZ6_DIR}/logs" \
  "${QUIZ6_DIR}/output/regions"

# The local `input`, `software`, and `work` paths are symbolic links to the external drive.
test -e "${QUIZ6_DIR}/input" || test -L "${QUIZ6_DIR}/input" || \
  ln -s "/Volumes/external_1000GB_all/playground/2026-48hrs-epigenomic-and-genomic-analyses/quiz6/input" "${QUIZ6_DIR}/input"
test -e "${QUIZ6_DIR}/software" || test -L "${QUIZ6_DIR}/software" || \
  ln -s "/Volumes/external_1000GB_all/playground/2026-48hrs-epigenomic-and-genomic-analyses/quiz6/software" "${QUIZ6_DIR}/software"
test -e "${QUIZ6_DIR}/work" || test -L "${QUIZ6_DIR}/work" || \
  ln -s "/Volumes/external_1000GB_all/playground/2026-48hrs-epigenomic-and-genomic-analyses/quiz6/work" "${QUIZ6_DIR}/work"

# Confirm the soft links
for directory in input software work; do
  test -e "${QUIZ6_DIR}/${directory}" && \
    printf 'OK\t%s\t%s\n' \
      "${directory}" "$(readlink "${QUIZ6_DIR}/${directory}")"
done
```

## 2. Inspect the supplied BAM

```bash
# Download the input, hg002_all.bam
curl -L --fail --retry 3 -o "${QUIZ6_DIR}/input/hg002_all.bam" 'https://www.dropbox.com/scl/fi/0lalky5a2zqfh5s4syvq0/hg002_all.bam?rlkey=auu9qrbb1vlhkawuyamksrbe7&dl=0'

shasum -a 256 "${QUIZ6_DIR}/input/hg002_all.bam"
# 3e8f1d5a8ad2a51cc9ef301c553eada7970b5c2b0a6c8645f9ac2b1177280546

# Use the fixed samtools container for BAM QC and indexing:
export SAMTOOLS_IMAGE="quay.io/biocontainers/samtools:1.21--h50ea8bc_0"

# -v /Volumes:/Volumes : Mount `/Volumes` because the local `input` path is an external-drive symlink.

# Check BAM integrity and detect truncation.
docker run --rm --platform linux/amd64 \
  -v "${REPO_DIR}:/work" \
  -v /Volumes:/Volumes \
  -w /work \
  "${SAMTOOLS_IMAGE}" \
  samtools quickcheck -v quiz6/input/hg002_all.bam
# no output

# Create the BAM index for coordinate-based access.
docker run --rm --platform linux/amd64 \
  -v "${REPO_DIR}:/work" \
  -v /Volumes:/Volumes \
  -w /work \
  "${SAMTOOLS_IMAGE}" \
  samtools index -@ 4 quiz6/input/hg002_all.bam

# Count alignment records in the input BAM.
docker run --rm --platform linux/amd64 \
  -v "${REPO_DIR}:/work" \
  -v /Volumes:/Volumes \
  -w /work \
  "${SAMTOOLS_IMAGE}" \
  samtools view -c quiz6/input/hg002_all.bam
# 3297

# Save the BAM header for sequencing-platform inspection.
docker run --rm --platform linux/amd64 \
  -v "${REPO_DIR}:/work" \
  -v /Volumes:/Volumes \
  -w /work \
  "${SAMTOOLS_IMAGE}" \
  samtools view -H quiz6/input/hg002_all.bam \
  > "${QUIZ6_DIR}/logs/bam_header.sam"

# Count HP, PS, MM, and ML tags across all alignment records.
docker run --rm --platform linux/amd64 \
  -v "${REPO_DIR}:/work" \
  -v /Volumes:/Volumes \
  -w /work \
  "${SAMTOOLS_IMAGE}" \
  samtools view quiz6/input/hg002_all.bam \
  | awk 'BEGIN {reads=hp=ps=mm=ml=0}
         {
           reads++;
           if ($0 ~ /\tHP:i:/) hp++;
           if ($0 ~ /\tPS:i:/) ps++;
           if ($0 ~ /\t(MM|Mm):Z:/) mm++;
           if ($0 ~ /\t(ML|Ml):B:/) ml++;
         }
         END {
           printf "Reads: %d\nHP: %d\nPS: %d\nMM: %d\nML: %d\n",
                  reads, hp, ps, mm, ml
         }'

# Reads: 3297
# HP: 0
# PS: 0
# MM: 3297
# ML: 3297
```

## 3. Prepare the five target regions

```bash
cat "${QUIZ6_DIR}/config/target_regions.tsv"

# 1-based inclusive intervals

# region_id       chrom   start_1based    end_1based
# region_1        chr8    37747474        37748570
# region_2        chr8    142670377       142670384
# region_3        chr15   23039853        23039919
# region_4        chr1    36450238        36451005
# region_5        chr1    240492916       240493438
```

```bash
# 0-based half-open coordinates
cat "${QUIZ6_DIR}/config/target_regions.bed"

# chr8    37747473        37748570        region_1
# chr8    142670376       142670384       region_2
# chr15   23039852        23039919        region_3
# chr1    36450237        36451005        region_4
# chr1    240492915       240493438       region_5

cat "${QUIZ6_DIR}/config/variant_calling_windows.bed"

# chr8    37697473        37798570        region_1_plus_minus_50kb
# chr8    142620376       142720384       region_2_plus_minus_50kb
# chr15   22989852        23089919        region_3_plus_minus_50kb
# chr1    36400237        36501005        region_4_plus_minus_50kb
# chr1    240442915       240543438       region_5_plus_minus_50kb

# `variant_calling_windows.bed` adds 50-kb flanks for local heterozygous variant
# discovery and phasing. Methylation calculations are later restricted to the
# exact five requested intervals.

```

## 4. Obtain NANOME and prepare the hg38 reference

### 4.1. Clone NANOME only if the checkout is absent, then use the recorded commit:

```bash
if [[ ! -d "${QUIZ6_DIR}/software/nanome/.git" ]]; then
  git clone https://github.com/LabShengLi/nanome.git \
    "${QUIZ6_DIR}/software/nanome"
fi

# 3975ad6b2cec95d654bed24ccf470dbe0a6a714e for reproducibility
git -C "${QUIZ6_DIR}/software/nanome" \
  checkout 3975ad6b2cec95d654bed24ccf470dbe0a6a714e

# check the version(HEAD) HASH
git -C "${QUIZ6_DIR}/software/nanome" rev-parse HEAD
# 3975ad6b2cec95d654bed24ccf470dbe0a6a714e

```

### 4.2.Download only the chromosomes required by the five regions:

```bash
# downloading three chromosomes: chr1, chr8, chr15
for chrom in chr1 chr8 chr15; do
  test -s "${QUIZ6_DIR}/input/${chrom}.fa.gz" || \
    curl -L --fail --retry 3 \
      -o "${QUIZ6_DIR}/input/${chrom}.fa.gz" \
      "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/${chrom}.fa.gz"
done

# merging into one fa
gzip -cd \
  "${QUIZ6_DIR}/input/chr1.fa.gz" \
  "${QUIZ6_DIR}/input/chr8.fa.gz" \
  "${QUIZ6_DIR}/input/chr15.fa.gz" \
  > "${QUIZ6_DIR}/input/hg38_chr1_chr8_chr15.fa"

# indexing fa using samtools
# Mount `/Volumes` because the local `input` path is an external-drive symlink.
docker run --rm --platform linux/amd64 \
  -v "${REPO_DIR}:/work" \
  -v /Volumes:/Volumes \
  -w /work \
  "${SAMTOOLS_IMAGE}" \
  samtools faidx quiz6/input/hg38_chr1_chr8_chr15.fa


shasum -a 256 "${QUIZ6_DIR}/input/hg38_chr1_chr8_chr15.fa" \
  | tee "${QUIZ6_DIR}/logs/reference_sha256.txt"
# 0e345385f5b0b490d679f7139b9b5c4df60ac7d41715f01e6dec0df411f163f0

# List reference contig names and lengths from the FASTA index.
cut -f 1,2 "${QUIZ6_DIR}/input/hg38_chr1_chr8_chr15.fa.fai" \
  | tee "${QUIZ6_DIR}/logs/reference_contigs.tsv"

# chr1    248956422
# chr8    145138636
# chr15   101991189
```

## 5. Pull containers (Clair3 and samtools) and build the NANOME extraction image

```bash
# Pull the required public Docker images
docker pull --platform linux/amd64 hkubal/clair3:v2.0.1
docker pull --platform linux/amd64 "${SAMTOOLS_IMAGE}"

# Build the custom NANOME extraction image
docker build --platform linux/amd64 \
  -t quiz6-nanome-extract:0.1 \
  -f "${QUIZ6_DIR}/code/Dockerfile.nanome-extract" \
  "${REPO_DIR}"

# Verify Python package versions in the built image
docker run --rm --platform linux/amd64 \
  quiz6-nanome-extract:0.1 \
  python -c 'from importlib.metadata import version; import Bio, modbampy, pysam; print("Biopython", version("biopython")); print("modbampy", version("modbampy")); print("pysam", version("pysam"))'

# Biopython 1.83
# modbampy 0.10.0
# pysam 0.23.3

# Verify the R version bundled in the NANOME extraction image.
# This container R is not used for the host-side R analyses in steps 9-10.
docker run --rm --platform linux/amd64 \
  quiz6-nanome-extract:0.1 \
  Rscript --version

# Rscript (R) version 4.2.2 Patched (2022-11-10 r83330)

# Verify samtools version in the built image
docker run --rm --platform linux/amd64 \
  quiz6-nanome-extract:0.1 \
  samtools --version

#   samtools 1.16.1
# Using htslib 1.16
```

## 6. Call and phase variants with the PacBio HiFi model

The public NANOME BAM workflow uses an ONT Clair3 model. Because this BAM
contains PacBio Sequel II HiFi/CCS reads, the platform-appropriate settings are:

```text
--platform=hifi
--model_path=/opt/models/hifi_sequel2
--enable_phasing
```

The complete command is saved in `code/01_run_clair3_hifi.sh`.

### 6.1. Run Clair3:

```bash
bash "${QUIZ6_DIR}/code/01_run_clair3_hifi.sh" \
  2>&1 | tee "${QUIZ6_DIR}/logs/clair3_hifi.log"

test -s "${QUIZ6_DIR}/work/clair3_hifi/phased_merge_output.vcf.gz"; echo $?
test -s "${QUIZ6_DIR}/work/clair3_hifi/phased_merge_output.vcf.gz.tbi"; echo $?
```

### 6.2. validate the phased VCF

```bash
gzip -cd "${QUIZ6_DIR}/work/clair3_hifi/phased_merge_output.vcf.gz" \
  | awk 'BEGIN {FS="\t"; variants=het=phased_het=0}
         !/^#/ {
           variants++;
           split($10, sample, ":");
           if (sample[1] ~ /^(0[\/|]1|1[\/|]0)$/) {
             het++;
             if (sample[1] ~ /\|/) phased_het++;
           }
         }
         END {
           print "variants", variants;
           print "heterozygous", het;
           print "phased_heterozygous", phased_het;
         }'

# variants 406
# heterozygous 327
# phased_heterozygous 325

```

## 7. Haplotag the BAM with WhatsHap

### `code/02_haplotag_bam.sh` uses the phased Clair3 VCF to add `HP` and `PS` tags to reads on chr1, chr8, and chr15.

```bash
bash "${QUIZ6_DIR}/code/02_haplotag_bam.sh"

# == SUMMARY ==
# Total alignments processed:                      1419
# Alignments that could be tagged:                  171
# Alignments spanning multiple phase sets:            0
# Finished in 2.1 s

# Check BAM integrity and detect truncation for hg002_all.haplotagged.bam
docker run --rm --platform linux/amd64 \
  -v "${REPO_DIR}:/work" -w /work \
  "${SAMTOOLS_IMAGE}" \
  samtools quickcheck -v quiz6/output/hg002_all.haplotagged.bam
# no output

test -s "${QUIZ6_DIR}/output/hg002_all.haplotagged.bam.bai"; echo $?
test -s "${QUIZ6_DIR}/output/hg002_all.haplotags.tsv.gz"; echo $?
```

## 8. Extract NANOME read-level CpG calls: The extraction uses NANOME's official `utils/modbam2bed_extract_read_cpg.py` utility

```bash
bash "${QUIZ6_DIR}/code/03_extract_nanome_cpg.sh"

test -s "${QUIZ6_DIR}/work/nanome_read_cpg.tsv"; echo $?
head -n 3 "${QUIZ6_DIR}/work/nanome_read_cpg.tsv"
# ID      Chr     Pos     Strand  Prediction      Prob_methylation
# m64011_190830_220126/93979890/ccs       chr1    32453693        -       1       0.984
# m64011_190830_220126/93979890/ccs       chr1    32453699        -       1       1.0

wc -l "${QUIZ6_DIR}/work/nanome_read_cpg.tsv" # 258599 (header + reads)

# methylation probability
# unmethylated: Calls below `0.33`
# methylated: Calls at or above `0.66`
```

## 9. Calculate HP1, HP2, and the absolute difference in R (`code/05_calculate_haplotype_methylation.R`)

- Regional methylation was calculated using read-CpG calls as observations:
  - HP1 = methylated HP1 read-CpG calls / informative HP1 read-CpG calls
  - HP2 = methylated HP2 read-CpG calls / informative HP2 read-CpG calls
  - Absolute difference = |HP1 - HP2|
- Calls with methylation probability < 0.33 or >= 0.66 were considered
  informative; intermediate-probability calls were excluded.

- Recorded result:

| Region | HP1 | HP2 | Absolute difference |
|---|---:|---:|---:|
| region_1 | 0.3333 | 0.8410 | 0.5077 |
| region_2 | 0.6857 | 0.8519 | 0.1661 |
| region_3 | 0.3333 | 0.4091 | 0.0758 |
| region_4 | 0.1185 | 0.1312 | 0.0127 |
| region_5 | 0.9027 | 0.8747 | 0.0281 |

- The pooled per-read boxplot summary is:

```text
HP1: n=99, median=0.2727, IQR=0.8100
HP2: n=68, median=0.8665, IQR=0.6359
```

HP2 has the higher pooled median, while HP1 has the wider IQR. The
region-stratified panel is more informative because the pooled result combines
five biologically different intervals. Neither pooled HP1 nor pooled HP2 had
values outside the 1.5 x IQR fences, whereas the region-stratified panel shows
several region-specific outliers that reflect within-region heterogeneity and
small or unequal group sizes.

## 10. Extract regional all-read, HP1, and HP2 BAMs in R (`code/06_extract_regional_bams.R`)

Run Sections 1–7 of `code/06_extract_regional_bams.R`. For each of the five regions, the script generated all-read, HP1, and HP2 BAM files and their indexes, together with `output/regional_bam_read_counts.tsv`.

| Region | All reads | HP1 | HP2 | Untagged |
|---|---:|---:|---:|---:|
| region_1 | 50 | 31 | 15 | 4 |
| region_2 | 33 | 19 | 14 | 0 |
| region_3 | 13 | 5 | 7 | 1 |
| region_4 | 40 | 26 | 14 | 0 |
| region_5 | 40 | 20 | 20 | 0 |

Across the exact intervals, 171 of 176 overlapping reads had HP1 or HP2 tags, while five reads were untagged. These are BAM-overlap read counts; the informative read counts used in Section 9 can be lower when an overlapping read has no threshold-passing CpG call within the exact interval.

## 11. Create IGV screenshots

Load the HP1 and HP2 regional BAMs into IGV with the custom hg38 reference,
display alignments using `BASE_MODIFICATION_2COLOR`, and capture all five
requested regions. Images created interactively in IGV are saved as `.IGV.screenshot.png`.

## 12. Interpretation and limitations

1. The supplied BAM already contained `MM/ML` methylation probabilities generated upstream by Jasmine. This workflow extracted and thresholded those calls rather than repeating raw-signal methylation basecalling.
2. HP1 and HP2 are phase-set-specific computational labels, not maternal and paternal assignments. Because `region_1` contains two independent phase sets, its aggregate result should be interpreted together with `region_phase_set_haplotype_methylation.tsv`.
3. `region_2` and `region_3` contain few informative CpG calls, and the pooled boxplot combines heterogeneous regions with unequal HP group sizes. Therefore, the region-specific results should guide interpretation.

## 13. Primary files to submit

```text
workflow-quiz6.md
code/01_run_clair3_hifi.sh
code/02_haplotag_bam.sh
code/03_extract_nanome_cpg.sh
code/05_calculate_haplotype_methylation.R
code/06_extract_regional_bams.R
code/Dockerfile.nanome-extract
config/target_regions.tsv
config/target_regions.bed
config/variant_calling_windows.bed
output/region_haplotype_methylation_results.tsv
output/region_haplotype_methylation_R_long.tsv
output/region_phase_set_haplotype_methylation.tsv
output/per_read_region_methylation.tsv
output/haplotype_boxplot_summary.tsv
output/regional_read_level_cpg_calls_R.tsv.gz
output/regional_bam_read_counts.tsv
figures/HP1_vs_HP2_methylation_boxplot.png
figures/igv/*screenshot*.png
```

# Quiz 3 Hands-on Reproduction Record

## Original question

> **Quiz 3:** From the file, `test.anno.gtf.gz` (https://www.dropbox.com/s/d2a2qd1di3dw7ub/test.anno.gtf.gz?dl=0), using R, find out:
>
> a) how many unique `gene_id` values start with ENSG, b) how many unique `transcript_id` values start with ENST, and c) how many unique `transcript_type` values are in the file.
>
> d) Save the list of unique `gene_id` values as `output1.txt`.
>
> e) Save the list of unique `gene_type` values as `output2.txt`.
>
> f) Save a two-column table of unique `gene_type` values and the number of genes belonging to each type as `output3.txt`.
>
> g) Save the list of unique `gene_name` values belonging to `gene_type == "miRNA"` as `output4.txt`.
>
> Provide the code, final numbers, and output files.

## 1. Downloading the input file

```bash
mkdir -p input output

curl -L --fail "https://www.dropbox.com/s/d2a2qd1di3dw7ub/test.anno.gtf.gz?dl=1" -o input/test.anno.gtf.gz

# check download and gzip integrity
test -s input/test.anno.gtf.gz && echo "Download complete"
gzip -t input/test.anno.gtf.gz && echo "gzip file is valid"

# check file size and checksum
ls -lh input/test.anno.gtf.gz
shasum -a 256 input/test.anno.gtf.gz

# inspect the first three non-comment GTF rows
gunzip -c input/test.anno.gtf.gz | head 
zgrep -v '^#' input/test.anno.gtf.gz | head -3

```

## 2. Run the R analysis

The R script reads the compressed GTF file, parses the requested attributes,
calculates the three final counts, and writes the four requested output files.

```bash
Rscript code/quiz3_parse_gtf.R
```

## 3. Final numbers

```bash
cat output/final_numbers.txt
```

```text
metric                                      value
unique_gene_id_starting_with_ENSG           60609
unique_transcript_id_starting_with_ENST     108610
unique_transcript_type                      42
```

## 4. Primary files to submit

The following files are included in the `quiz3/submission_output/` folder.

- `workflow-quiz3.md`: complete execution record and final numbers.
- `code/quiz3_parse_gtf.R`: R code used to parse the GTF and generate the requested results.
- `output/final_numbers.txt`: the three requested final counts.
- `output/output1.txt`: unique `gene_id` values beginning with `ENSG`.
- `output/output2.txt`: unique `gene_type` values.
- `output/output3.txt`: unique `gene_type` values and the number of genes in each type.
- `output/output4.txt`: unique miRNA `gene_name` values.

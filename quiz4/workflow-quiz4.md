# Quiz 4 Hands-on Reproduction Record

## Original question

> **Quiz 4:** Please download `test.fasta` (https://www.dropbox.com/s/vnyj6do2vvynj3l/test.fasta?dl=0) and `reference.fasta` (https://www.dropbox.com/s/ykdiy7d4s0g6iwh/reference.fasta?dl=0), and:
>
> a) Align a read in `test.fasta` to a reference read in `reference.fasta` using R or Python.
>
> b) Calculate the number of mutations between the test read and reference read.
>
> c) Save the aligned test read as `al-test.fasta` and the aligned reference read as `al-reference.fasta`.
>
> d) Write an R or Python script that prints all mutations, deletions, and insertions between `al-test.fasta` and `al-reference.fasta`. Save the script as `count-genetic.alterations.R` or `count-genetic.alterations.py`, and report the numbers of mutated, deleted, and inserted bases.

## 1. Downloading the input files

```bash
mkdir -p input output code logs

curl -L --fail "https://www.dropbox.com/s/vnyj6do2vvynj3l/test.fasta?dl=1" -o input/test.fasta

curl -L --fail "https://www.dropbox.com/s/ykdiy7d4s0g6iwh/reference.fasta?dl=1" -o input/reference.fasta

# check downloads
test -s input/test.fasta && echo "test.fasta download complete"
test -s input/reference.fasta && echo "reference.fasta download complete"

# check file sizes and checksums
ls -lh input/test.fasta input/reference.fasta
shasum -a 256 input/test.fasta input/reference.fasta

# 80959acb1c9dcd0de73f511a2c4f11f75f995ea131455cc065ac4af352f3cdbe  input/test.fasta
# 01169a86fd05a6bf96edfd93363d0eafd797b54315710c01b76bba92365328d6  input/reference.fasta

# inspect FASTA files
head input/test.fasta
head input/reference.fasta

# count sequence lengths without FASTA headers or line breaks
awk '!/^>/ {n += length($0)} END {print "test length:", n}' input/test.fasta # 808
awk '!/^>/ {n += length($0)} END {print "reference length:", n}' input/reference.fasta # 808
```

## 2. Running the analysis scripts

Three R source files are used. `quiz4_fasta_utils.R` is a shared utility module that is not run directly — it is loaded via `source()` by the other two scripts.

| File | Role |
|---|---|
| `code/quiz4_fasta_utils.R` | Shared FASTA read/write functions (`func1_read_fasta`, `func2_write_fasta`); loaded by the two scripts below via `source()` |
| `code/quiz4_align_sequences.R` | Step 1 — aligns `test.fasta` to `reference.fasta`; writes `output/al-reference.fasta` and `output/al-test.fasta` |
| `code/count-genetic.alterations.R` | Step 2 — reads the aligned FASTA files; counts and saves mutations, deletions, and insertions |

The two scripts must be run in order:

```bash
# Step 1: align test.fasta to reference.fasta → writes output/al-reference.fasta and output/al-test.fasta
Rscript code/quiz4_align_sequences.R

# Step 2: count mutations, deletions, and insertions from the aligned files
Rscript code/count-genetic.alterations.R
```

## 3. Final alteration counts

```bash
cat output/genetic_alterations_summary.txt
```

```text
alteration_type     count
mutation            2
deletion            2
insertion           2
total_alterations   6
```

The full alteration table, including alignment positions and bases, is saved in
`output/genetic_alterations.txt`.

## 4. Primary files to submit

The following files are included in the `quiz4/submission_output/` folder.

### Documentation and code

- `workflow-quiz4.md`: complete execution record and final counts.
- `code/quiz4_fasta_utils.R`: shared FASTA reading and writing functions.
- `code/quiz4_align_sequences.R`: pairwise sequence alignment code.
- `code/count-genetic.alterations.R`: code that reports mutations, deletions, and insertions.

### Input and output files

- `input/test.fasta`: test sequence supplied for the quiz.
- `input/reference.fasta`: reference sequence supplied for the quiz.
- `output/al-test.fasta`: aligned test sequence.
- `output/al-reference.fasta`: aligned reference sequence.
- `output/genetic_alterations.txt`: complete table of all detected alterations.
- `output/genetic_alterations_summary.txt`: final alteration counts.

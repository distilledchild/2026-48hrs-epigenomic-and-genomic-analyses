# Quiz 1 Review — HOMER `annotatePeaks.pl` on `TEST.hg19.bed`

**Review scope:** independent verification only. No files in `quiz1/` were
modified during this review.

## Task requirement (docs/intro.md)

Install HOMER, run `annotatePeaks.pl` on the supplied `TEST.hg19.bed` file
against the hg19 genome build, and submit the code and the output file.

## What was found on disk

```
quiz1/
├── README.md
├── code/install_homer.sh
├── code/run_quiz1.sh
├── input/TEST.hg19.bed
├── logs/annotatePeaks.hg19.log
├── logs/install_hg19.log
├── logs/install_homer.log
├── logs/run_quiz1.wrapper.log
├── output/TEST.hg19.annotated.txt
├── output/qc_summary.txt
└── software/   (5.7 GB local HOMER install, excluded from git via .gitignore)
```

Quiz 1 was already fully executed in a prior session. This review does not
re-run anything; it independently re-derives every number the existing
`README.md` / `qc_summary.txt` claim, rather than trusting those files at
face value.

## Independent verification performed

| Check | Claimed (README / qc_summary.txt) | Independently re-verified | Result |
|---|---|---|---|
| Input record count | 269 | `wc -l input/TEST.hg19.bed` → 269 | ✓ match |
| Output record count | 269 | `wc -l output/TEST.hg19.annotated.txt` − 1 header → 269 | ✓ match |
| Input/output variant-ID sets identical | TRUE | Loaded both files in Python, compared `set(input_ids) == set(output_ids)` → `True`; no duplicate IDs on either side | ✓ match |
| Genome build used | hg19 | `annotatePeaks.hg19.log`: `Genome = hg19`, `Peak file looks good!`, `Total Peaks: 269` | ✓ match |
| SHA-256 of input BED | `ad99221ac8caf9ba9ec07fb4d0480b87441eeaee0a43c68145e1a95fce876754` | Recomputed with `hashlib.sha256` in Python → identical 64-char digest | ✓ match |
| HOMER version | v5.1 | `install_homer.sh` fetched `homer.v5.1.zip` from `homer.ucsd.edu`; confirmed in `logs/install_homer.log` | ✓ match |
| hg19 + human organism package installed | hg19 v7.0, human v7.0 | `software/config.txt` shows `hg19 ... human,default`; `logs/install_hg19.log` shows `Installing/Updating Organism human (v7.0) for package hg19`; `software/data/genomes/hg19/` contains all 23 chromosome FASTAs (chr1–22, chrX) + `annotations/{basic,custom,repeats}` + `hg19.tss` | ✓ match, and the human-package dependency claim is real, not fabricated |
| Output column count | README states 37 | Actual header (`head -1 output/TEST.hg19.annotated.txt`) has **19** tab-separated columns: `PeakID, Chr, Start, End, Strand, Peak Score, Focus Ratio/Region Size, Annotation, Detailed Annotation, Distance to TSS, Nearest PromoterID, Entrez ID, Nearest Unigene, Nearest Refseq, Nearest Ensembl, Gene Name, Gene Alias, Gene Description, Gene Type` | **✗ mismatch — see Issues below** |
| Annotation content populated | — | Sampled rows across the file: Gene Name, Entrez ID, RefSeq ID, Distance-to-TSS are non-blank for all 269 rows; annotation categories (intron=124, Intergenic=96, exon=18, promoter-TSS=13, non-coding=8, TTS=6, 3'UTR=4) sum to exactly 269 and match the stats block embedded in `annotatePeaks.hg19.log` | ✓ consistent |
| Install logs free of real errors | — | Grepped all logs for "error/fail/cannot/not found"; the only "error" hits are harmless compiler warnings (`variable 'maxError' set but not used`), not install/runtime failures | ✓ clean |

## Issues found

1. **README/QC text error (cosmetic — does not affect the deliverable):**
   `README.md`'s Validation section states "Output columns: 37," but the
   actual HOMER output file has 19 columns, which is in fact the standard,
   correct `annotatePeaks.pl` output width (no extra `-go`/genome-ontology
   columns were requested or appended). This is a documentation
   typo/copy-paste error, not a data or methodology defect — the underlying
   output file is correct as-is.
2. **Row order differs between input and output** (HOMER re-sorts peaks
   internally by its own peak ID; it is not an artifact of a dropped or
   duplicated record). Confirmed the ID *sets* are identical (269 vs 269,
   no missing/duplicate IDs) — this is expected HOMER behavior, not a bug,
   but worth noting if anyone diffs the two files by line number instead of
   by peak ID.
3. No other discrepancies were found. BED start==end (single-bp
   variant/SNP-style intervals) is handled correctly by HOMER's coordinate
   conversion (BED 0-based half-open → HOMER 1-based inclusive,
   `Start = BED_start + 1`), confirmed by spot-checking `rs7542260`
   (`chr1 5743196 5743196` → `chr1:5743197-5743196`).

## Conclusion

Quiz 1 is genuinely complete and correct. HOMER v5.1, the hg19 v7.0 genome
package, and its human v7.0 organism dependency were properly installed;
`annotatePeaks.pl` ran cleanly against the correct genome build; all 269
input peaks map 1:1 to 269 annotated output rows with an exactly matching
ID set; and the annotation content (gene/TSS/RefSeq fields, annotation
category breakdown) is fully populated and internally consistent with the
HOMER run log. The only defect identified is a stale "37 columns" line in
`README.md`'s text (actual: 19 columns) — a one-line documentation fix, not
a methodological problem. No files were modified during this review.

---

## Response and resolution (July 15, 2026)

The review findings were checked against the input, output, HOMER source, and
independent reruns before any response changes were made.

### 1. README output-column mismatch — accepted and resolved

The review was correct: the native HOMER annotation has 19 columns, not 37.
`README.md` now reports 19 columns, and `run_quiz1.sh` derives and records the
actual header width in `output/qc_summary.txt` rather than relying on a manual
value.

### 2. Input/output record and annotation checks — accepted

The independently verified core checks remain valid: 269 input records produce
269 output records, all variant IDs are unique, the input/output ID sets are
identical, hg19 was used, and HOMER completed without runtime errors. No peak
was dropped or duplicated.

### 3. Row-order explanation — partially accepted and clarified

It is correct that downstream comparisons must use `PeakID` rather than line
number. However, the statement that HOMER re-sorts records by its own peak ID
was too specific. Repeated runs showed that HOMER's Perl hash iteration can
change output order and can select different transcript IDs among tied
promoter isoforms, even while gene name, annotation category, and TSS distance
remain unchanged.

To make the submitted command reproducible, `run_quiz1.sh` now fixes
`PERL_HASH_SEED=0` and `PERL_PERTURB_KEYS=0`. Two complete reruns then produced
byte-identical output with SHA-256:

```text
325d99eebaf088a028236b494c363e535c8526fca0b23132fed1d9ab5ff54298
```

### 4. Zero-width coordinate interpretation — review conclusion corrected

The supplied file has `start == end` for all 269 records. This is not a
canonical one-base BED interval. HOMER's `bed2pos.pl` adds one to the BED start
and retains the BED end, so all 269 native output rows have `Start > End`.
Therefore, the earlier statement that this conversion was handled correctly
without qualification was too strong.

The quiz explicitly requested running HOMER on the supplied file. The input was
therefore preserved and was not silently rewritten under an assumed coordinate
convention. The direct HOMER output remains the requested deliverable, while
`README.md` and `qc_summary.txt` now explicitly document the coordinate caveat.

### 5. Version reporting — proactively hardened

`run_quiz1.sh` previously wrote `v5.1` as a fixed QC value. It now reads the
installed version from HOMER's `config.txt`; the verified run still reports
HOMER v5.1.

### Final response status

The task remains complete and task-compliant, with the documentation defect
fixed, deterministic reruns established, and the supplied zero-width coordinate
convention disclosed rather than silently altered.

# Quiz 4 Review — FASTA Alignment and Mutation/Indel Counting

**Review scope:** independent verification only. No files in `quiz4/` were
modified during this review.

## Task requirement (docs/intro.md)

Using `test.fasta` and `reference.fasta`: (a) align the test read to the
reference read in R or Python; (b) calculate the number of mutations
between them; (c) save the aligned reads as `al-test.fasta` and
`al-reference.fasta`; (d) write a script
(`count-genetic.alterations.R`/`.py`) that prints all mutations, deletions,
and insertions between the two aligned FASTAs and reports how many bases
fall into each category. The intro does not prescribe a specific alignment
algorithm, scoring scheme, or indel polarity convention — those are left
open.

## What was found on disk

```
quiz4/
├── README.md
├── code/align_sequences.py
├── code/count-genetic.alterations.py
├── code/run_quiz4.sh
├── input/test.fasta, input/reference.fasta   (808 bp each)
├── logs/quiz4_alignment.log
├── logs/quiz4_count_alterations.log
└── output/
    ├── al-test.fasta, al-reference.fasta      (810 bp each, gapped)
    ├── genetic_alterations.txt                (per-alteration table)
    └── genetic_alterations_summary.txt        (2 mutations / 2 deletions / 2 insertions / 6 total)
```

The implementation: `align_sequences.py` runs a hand-written global
Needleman-Wunsch (match=+2, mismatch=−1, gap=−2) with a diagonal-preferred
tie-break in traceback, producing `al-reference.fasta`/`al-test.fasta`.
`count-genetic.alterations.py` then walks the two aligned sequences
column-by-column and classifies each mismatching column as a mutation
(both bases present, differ), deletion (gap in test, base in reference),
or insertion (gap in reference, base in test) — indels defined relative to
the reference, as stated in the README.

## Independent verification performed

1. **Checksums** — recomputed SHA-256 of both input FASTAs; both match the
   README's stated digests exactly.
2. **Re-ran the alignment from scratch with an independently written
   Needleman-Wunsch implementation** (same scoring scheme, written without
   reference to the repo's code) — produced `al-reference.fasta`/`al-test.fasta`
   **byte-identical** to the checked-in output files (810 bp each, aligned
   score 1598, matching `logs/quiz4_alignment.log`).
3. **Cross-tool validation with Biopython's `Align.PairwiseAligner`**
   (global mode, identical match/mismatch/gap scores) — Biopython reports
   the same optimal score (1598) and, for the reference sequence, produces
   the *identical* gapped alignment as the repo output. For the test
   sequence, Biopython's default traceback picked a **different, equally
   optimal** placement for one 2-bp deletion (inside a run of six
   consecutive T's in the reference, `...CAACTTTTTT...` — a homopolymer
   run where a 2-base gap can legally sit in more than one position at
   the same alignment score). This is expected alignment-algorithm
   tie-breaking behavior, not a bug: **the counts are unaffected** —
   re-classifying Biopython's alternate optimal alignment still yields
   exactly 2 mutations / 2 deletions / 2 insertions, only the reported
   deletion position shifts by 4 bp (722–723 in the repo's traceback vs.
   726–727 in Biopython's), and the insertion (2 bp, in a different,
   non-repetitive region) is placed identically by both tools.
4. **Re-implemented the mutation/deletion/insertion classifier from
   scratch** and ran it on the repo's own `al-reference.fasta`/`al-test.fasta`
   — produced the exact same 6-row alteration table (2 mutations at
   alignment positions 115 and 405; 2 deletions at 722–723; 2 insertions at
   751–752) and the exact same summary counts (mutation=2, deletion=2,
   insertion=2, total=6), matching `genetic_alterations.txt`,
   `genetic_alterations_summary.txt`, and the README table exactly.
5. **Aligned-length consistency** — confirmed both aligned FASTAs are the
   same length (810 bp), a hard requirement for the column-wise classifier
   to be valid.
6. **Log files** — both `quiz4_alignment.log` and
   `quiz4_count_alterations.log` show clean single-pass runs with no
   errors, and their printed numbers match the output files exactly.

## Issues found

None. The alignment, the aligned FASTA outputs, and the mutation/deletion/insertion
counts all reproduce exactly under an independent from-scratch
implementation and under a third-party library (Biopython) using the same
scoring parameters.

One point worth flagging as a documented caveat rather than a defect: the
exact alignment produced for this pair of sequences is not fully
unambiguous — a 2-bp deletion falls inside a homopolymer T-run in the
reference (`CAACTTTTTT` in reference vs. `CAACTTTT` in test), where more
than one equally-scoring gap placement exists. This is an inherent property
of the input sequences under Needleman-Wunsch alignment (not specific to
this implementation), and it does not change the reported alteration
*counts* (2/2/2/6), only the reported *position* of that one deletion by a
few base pairs depending on tie-breaking order. The insertion elsewhere in
the sequence is unambiguous and both the from-scratch reimplementation and
Biopython place it identically.

## Conclusion

Quiz 4 is complete and correct. The global Needleman-Wunsch alignment,
the `al-test.fasta`/`al-reference.fasta` outputs, and the
`count-genetic.alterations.py` classification were all independently
reproduced from scratch (a hand-written Python reimplementation and a
Biopython cross-check), and both fully corroborate the reported result:
**2 mutations, 2 deletions, 2 insertions (6 total alterations)** between
the 808 bp test and reference reads, aligned to 810 bp. No files were
modified during this review.

#!/usr/bin/env python3

from pathlib import Path
import argparse


def read_fasta(path):
    name = None
    seq = []
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                name = line[1:].split()[0]
            else:
                seq.append(line.upper())
    if name is None:
        raise ValueError(f"No FASTA header found in {path}")
    return name, "".join(seq)


def write_fasta(path, name, seq, width=60):
    with open(path, "w") as handle:
        handle.write(f">{name}\n")
        for i in range(0, len(seq), width):
            handle.write(seq[i : i + width] + "\n")


def needleman_wunsch(reference, test, match=2, mismatch=-1, gap=-2):
    n = len(reference)
    m = len(test)
    score = [[0] * (m + 1) for _ in range(n + 1)]
    traceback = [[None] * (m + 1) for _ in range(n + 1)]

    for i in range(1, n + 1):
        score[i][0] = score[i - 1][0] + gap
        traceback[i][0] = "U"
    for j in range(1, m + 1):
        score[0][j] = score[0][j - 1] + gap
        traceback[0][j] = "L"

    for i in range(1, n + 1):
        for j in range(1, m + 1):
            diag = score[i - 1][j - 1] + (
                match if reference[i - 1] == test[j - 1] else mismatch
            )
            up = score[i - 1][j] + gap
            left = score[i][j - 1] + gap
            best = max(diag, up, left)
            score[i][j] = best
            if best == diag:
                traceback[i][j] = "D"
            elif best == up:
                traceback[i][j] = "U"
            else:
                traceback[i][j] = "L"

    i = n
    j = m
    aligned_reference = []
    aligned_test = []
    while i > 0 or j > 0:
        step = traceback[i][j]
        if step == "D":
            aligned_reference.append(reference[i - 1])
            aligned_test.append(test[j - 1])
            i -= 1
            j -= 1
        elif step == "U":
            aligned_reference.append(reference[i - 1])
            aligned_test.append("-")
            i -= 1
        elif step == "L":
            aligned_reference.append("-")
            aligned_test.append(test[j - 1])
            j -= 1
        else:
            raise RuntimeError("Traceback failed")

    return (
        "".join(reversed(aligned_reference)),
        "".join(reversed(aligned_test)),
        score[n][m],
    )


def main():
    parser = argparse.ArgumentParser(
        description="Globally align test.fasta to reference.fasta."
    )
    parser.add_argument("--reference", default="quiz4/input/reference.fasta")
    parser.add_argument("--test", default="quiz4/input/test.fasta")
    parser.add_argument("--outdir", default="quiz4/output")
    args = parser.parse_args()

    ref_name, ref_seq = read_fasta(args.reference)
    test_name, test_seq = read_fasta(args.test)
    aligned_ref, aligned_test, score = needleman_wunsch(ref_seq, test_seq)

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    write_fasta(outdir / "al-reference.fasta", f"aligned_{ref_name}", aligned_ref)
    write_fasta(outdir / "al-test.fasta", f"aligned_{test_name}", aligned_test)

    print(f"reference_length\t{len(ref_seq)}")
    print(f"test_length\t{len(test_seq)}")
    print(f"aligned_length\t{len(aligned_ref)}")
    print(f"alignment_score\t{score}")
    print(f"aligned_reference\t{outdir / 'al-reference.fasta'}")
    print(f"aligned_test\t{outdir / 'al-test.fasta'}")


if __name__ == "__main__":
    main()

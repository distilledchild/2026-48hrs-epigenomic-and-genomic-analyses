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


def classify_alterations(aligned_reference, aligned_test):
    if len(aligned_reference) != len(aligned_test):
        raise ValueError("Aligned reference and test sequences have different lengths")

    alterations = []
    ref_pos = 0
    test_pos = 0

    for aln_pos, (ref_base, test_base) in enumerate(
        zip(aligned_reference, aligned_test), start=1
    ):
        if ref_base != "-":
            ref_pos += 1
        if test_base != "-":
            test_pos += 1

        if ref_base == test_base:
            continue

        if ref_base == "-":
            alterations.append(
                {
                    "type": "insertion",
                    "alignment_pos": aln_pos,
                    "reference_pos": f"after_{ref_pos}",
                    "test_pos": test_pos,
                    "reference_base": "-",
                    "test_base": test_base,
                }
            )
        elif test_base == "-":
            alterations.append(
                {
                    "type": "deletion",
                    "alignment_pos": aln_pos,
                    "reference_pos": ref_pos,
                    "test_pos": "-",
                    "reference_base": ref_base,
                    "test_base": "-",
                }
            )
        else:
            alterations.append(
                {
                    "type": "mutation",
                    "alignment_pos": aln_pos,
                    "reference_pos": ref_pos,
                    "test_pos": test_pos,
                    "reference_base": ref_base,
                    "test_base": test_base,
                }
            )

    return alterations


def write_table(path, rows):
    fields = [
        "type",
        "alignment_pos",
        "reference_pos",
        "test_pos",
        "reference_base",
        "test_base",
    ]
    with open(path, "w") as handle:
        handle.write("\t".join(fields) + "\n")
        for row in rows:
            handle.write("\t".join(str(row[field]) for field in fields) + "\n")


def main():
    parser = argparse.ArgumentParser(
        description="Print mutations, deletions, and insertions from aligned FASTA files."
    )
    parser.add_argument("--reference", default="quiz4/output/al-reference.fasta")
    parser.add_argument("--test", default="quiz4/output/al-test.fasta")
    parser.add_argument("--outdir", default="quiz4/output")
    args = parser.parse_args()

    _, aligned_reference = read_fasta(args.reference)
    _, aligned_test = read_fasta(args.test)
    alterations = classify_alterations(aligned_reference, aligned_test)

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    alterations_path = outdir / "genetic_alterations.txt"
    summary_path = outdir / "genetic_alterations_summary.txt"
    write_table(alterations_path, alterations)

    counts = {
        "mutation": sum(row["type"] == "mutation" for row in alterations),
        "deletion": sum(row["type"] == "deletion" for row in alterations),
        "insertion": sum(row["type"] == "insertion" for row in alterations),
    }
    counts["total_alterations"] = sum(counts.values())

    with open(summary_path, "w") as handle:
        handle.write("alteration_type\tcount\n")
        for key in ["mutation", "deletion", "insertion", "total_alterations"]:
            handle.write(f"{key}\t{counts[key]}\n")

    print("alteration_type\tcount")
    for key in ["mutation", "deletion", "insertion", "total_alterations"]:
        print(f"{key}\t{counts[key]}")
    print(f"alterations_table\t{alterations_path}")
    print(f"summary_table\t{summary_path}")


if __name__ == "__main__":
    main()

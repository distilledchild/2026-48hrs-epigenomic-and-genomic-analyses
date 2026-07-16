#!/usr/bin/env python3
"""Validate Quiz 6 tables, regional extracts, and figures."""

import csv
import gzip
import math
import os
import struct
import sys


REPO_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
QUIZ_DIR = os.path.join(REPO_DIR, "quiz6")


def read_tsv(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def png_dimensions(path):
    with open(path, "rb") as handle:
        signature = handle.read(8)
        if signature != b"\x89PNG\r\n\x1a\n":
            raise ValueError(f"Not a PNG: {path}")
        length = struct.unpack(">I", handle.read(4))[0]
        chunk = handle.read(4)
        if chunk != b"IHDR" or length < 8:
            raise ValueError(f"Missing PNG IHDR: {path}")
        width, height = struct.unpack(">II", handle.read(8))
        return width, height


def fail(message):
    raise AssertionError(message)


def main():
    messages = []
    r_results = read_tsv(
        os.path.join(QUIZ_DIR, "output", "region_haplotype_methylation_results.tsv")
    )
    independent_results = read_tsv(
        os.path.join(QUIZ_DIR, "output", "region_haplotype_methylation_difference.tsv")
    )
    if len(r_results) != 5 or len(independent_results) != 5:
        fail("Expected five regions in both primary and independent R result tables")

    independent_by_region = {row["region_id"]: row for row in independent_results}
    for row in r_results:
        region_id = row["region_id"]
        other = independent_by_region[region_id]
        for field in ("HP1", "HP2", "absolute_difference"):
            r_value = float(row[field])
            independent_value = float(other[field])
            if not (0.0 <= r_value <= 1.0):
                fail(f"{region_id} {field} outside [0,1]")
            if not math.isclose(
                r_value, independent_value, rel_tol=0, abs_tol=1e-6
            ):
                fail(
                    f"Primary/independent R mismatch for {region_id} {field}: "
                    f"{r_value} vs {independent_value}"
                )
    messages.append(
        "PASS: primary and independent R HP summaries agree within 1e-6 for all five regions"
    )

    read_counts = read_tsv(os.path.join(QUIZ_DIR, "output", "regional_bam_read_counts.tsv"))
    if len(read_counts) != 5:
        fail("Expected five rows in regional BAM read counts")
    for row in read_counts:
        total = int(row["all_reads"])
        partitioned = (
            int(row["HP1_reads"]) + int(row["HP2_reads"]) + int(row["untagged_reads"])
        )
        if total != partitioned:
            fail(f"Read partition mismatch in {row['region_id']}")
    messages.append("PASS: all regional reads partition exactly into HP1, HP2, and untagged")

    regions = {
        row["region_id"]: row
        for row in read_tsv(os.path.join(QUIZ_DIR, "config", "target_regions.tsv"))
    }
    calls_path = os.path.join(QUIZ_DIR, "output", "regional_read_level_cpg_calls_R.tsv.gz")
    call_count = 0
    with gzip.open(calls_path, "rt", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            region = regions[row["region_id"]]
            position = int(row["cpg_pos_1based"])
            if row["chrom"] != region["chrom"]:
                fail(f"Chromosome mismatch in regional calls for {row['region_id']}")
            if not (int(region["start_1based"]) <= position <= int(region["end_1based"])):
                fail(f"Out-of-range CpG call in {row['region_id']}: {position}")
            probability = float(row["prob_methylation"])
            prediction = int(row["prediction"])
            if prediction == 1 and probability < 0.66:
                fail(f"Methylated call below 0.66 threshold in {row['region_id']}")
            if prediction == 0 and probability >= 0.33:
                fail(f"Unmethylated call at or above 0.33 threshold in {row['region_id']}")
            call_count += 1
    if call_count != 4868:
        fail(f"Expected 4868 regional CpG calls, found {call_count}")
    messages.append(
        "PASS: all 4,868 regional CpG calls lie inside the requested intervals and pass NANOME thresholds"
    )

    for row in read_counts:
        prefix = (
            f"{row['region_id']}.{row['chrom']}_"
            f"{row['start_1based_inclusive']}_{row['end_1based_inclusive']}"
        )
        for group in ("all", "HP1", "HP2"):
            bam = os.path.join(QUIZ_DIR, "output", "regions", f"{prefix}.{group}.bam")
            bai = bam + ".bai"
            if not (os.path.getsize(bam) > 0 and os.path.getsize(bai) > 0):
                fail(f"Missing or empty regional BAM/index: {prefix}.{group}")
    messages.append("PASS: all 15 regional BAMs and indexes are present and nonempty")

    igv_dir = os.path.join(QUIZ_DIR, "figures", "igv")
    automated_pngs = sorted(
        os.path.join(igv_dir, name)
        for name in os.listdir(igv_dir)
        if name.endswith(".IGV.png")
    )
    manual_pngs = sorted(
        os.path.join(igv_dir, name)
        for name in os.listdir(igv_dir)
        if name.endswith(".IGV.screenshot.png")
    )
    if len(automated_pngs) != 5:
        fail(f"Expected five automated IGV screenshots, found {len(automated_pngs)}")
    if len(manual_pngs) != 5:
        fail(f"Expected five manual IGV screenshots, found {len(manual_pngs)}")
    dimensions = []
    for path in automated_pngs + manual_pngs:
        width, height = png_dimensions(path)
        if width < 800 or height < 500 or os.path.getsize(path) < 10_000:
            fail(f"IGV screenshot appears invalid: {path} ({width}x{height})")
        dimensions.append(f"{os.path.basename(path)}={width}x{height}")
    messages.append(
        "PASS: five automated and five manual IGV screenshots validated: "
        + ", ".join(dimensions)
    )

    phase_rows = read_tsv(
        os.path.join(QUIZ_DIR, "output", "region_phase_set_haplotype_methylation.tsv")
    )
    phase_sets_by_region = {}
    for row in phase_rows:
        phase_sets_by_region.setdefault(row["region_id"], set()).add(row["phase_set"])
    if len(phase_sets_by_region.get("region_1", set())) != 2:
        fail("Expected two phase sets in region_1 QC")
    messages.append(
        "WARN: region_1 contains two phase sets; aggregate HP labels require cautious interpretation"
    )

    output = "\n".join(messages) + "\n"
    log_path = os.path.join(QUIZ_DIR, "logs", "validation_summary.txt")
    os.makedirs(os.path.dirname(log_path), exist_ok=True)
    with open(log_path, "w") as handle:
        handle.write(output)
    sys.stdout.write(output)


if __name__ == "__main__":
    main()

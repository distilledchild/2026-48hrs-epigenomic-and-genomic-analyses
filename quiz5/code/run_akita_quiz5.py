#!/usr/bin/env python
"""Generate the requested Akita HFF prediction and target PNGs.

Run from the quiz5 directory: python code/run_akita_quiz5.py
"""

import json
import os
import sys
from pathlib import Path

os.environ["CUDA_VISIBLE_DEVICES"] = "-1"

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

QUIZ5_DIR = Path(__file__).resolve().parent.parent
BASENJI_DIR = QUIZ5_DIR / "software" / "basenji"
AKITA_DIR = BASENJI_DIR / "manuscripts" / "akita"
DATA_DIR = AKITA_DIR / "data"
OUT_DIR = QUIZ5_DIR / "output"

# code/seqnn.py is copied into this pinned Basenji checkout before execution.
sys.path.insert(0, str(BASENJI_DIR))
from basenji import dataset, seqnn  # noqa: E402

# targets.txt defines output channel 0 as HFF; use it for both prediction and target.
HFF_TARGET_INDEX = 0
REQUESTED_REGIONS = {
    "chr16_74950000_76000000": ("chr16", 74_950_000, 76_000_000),
    "chr11_33752474_34276762": ("chr11", 33_752_474, 34_276_762),
}


# Loading the released Akita metadata, official windows, and trained model.
def load_akita():
    with open(AKITA_DIR / "params.json", encoding="utf-8") as handle:
        params = json.load(handle)
    with open(DATA_DIR / "statistics.json", encoding="utf-8") as handle:
        statistics = json.load(handle)

    sequences = pd.read_csv(
        DATA_DIR / "sequences.bed",
        sep="\t",
        names=["chrom", "start", "end", "split"],
    )
    # The row order within each split maps sequences.bed windows to TFRecord records.
    sequences["split_index"] = sequences.groupby("split").cumcount()

    model_params = dict(params["model"])
    model_params["verbose"] = False
    model = seqnn.SeqNN(model_params)
    model.restore(str(AKITA_DIR / "model_best.h5"))
    return statistics, sequences, model


# Selecting and loading the official example that best overlaps one request.
def load_region_example(sequences, chrom, req_start, req_end):
    candidates = sequences.loc[sequences["chrom"] == chrom].copy()
    candidates["overlap_bp"] = (
        np.minimum(candidates["end"], req_end)
        - np.maximum(candidates["start"], req_start)
    ).clip(lower=0)
    candidates = candidates.loc[candidates["overlap_bp"] > 0].copy()
    if candidates.empty:
        raise ValueError(
            f"No official Akita window overlaps {chrom}:{req_start}-{req_end}"
        )

    req_center = (req_start + req_end) / 2
    candidates["center_distance_bp"] = (
        (candidates["start"] + candidates["end"]) / 2 - req_center
    ).abs()
    # Official HFF targets use predefined windows; maximize overlap and use center distance to break ties.
    selected = candidates.sort_values(
        ["overlap_bp", "center_distance_bp"], ascending=[False, True]
    ).iloc[0]
    window = {
        "chrom": str(selected["chrom"]),
        "start": int(selected["start"]),
        "end": int(selected["end"]),
        "split": str(selected["split"]),
        "split_index": int(selected["split_index"]),
    }

    split_dataset = dataset.SeqDataset(
        str(DATA_DIR), window["split"], batch_size=1, mode="eval"
    )
    # Load the sequence and HFF target paired within the selected official TFRecord.
    selected_example = split_dataset.dataset.skip(window["split_index"]).take(1)
    sequence_batch, tgt_batch = next(iter(selected_example))
    return window, sequence_batch.numpy(), tgt_batch.numpy()


# Reconstructing the symmetric contact matrix used in the official notebook.
def reconstruct_contact_matrix(vector, statistics):
    # Akita predicts the central 917,504 bp: (1,048,576 - 2 x 65,536) / 2,048 = 448 bins.
    bin_size = statistics["pool_width"]
    mat_len = (
        statistics["seq_length"] - 2 * statistics["crop_bp"]
    ) // bin_size
    diag_off = statistics["diagonal_offset"]
    # TFRecords store contacts above diagonal_offset as a flat upper triangle; rebuild the symmetric map.
    upper_idx = np.triu_indices(mat_len, diag_off)
    vector = np.asarray(vector).reshape(-1)

    if vector.size != upper_idx[0].size:
        raise ValueError(
            f"Expected {upper_idx[0].size} contact values; got {vector.size}"
        )

    upper_mat = np.zeros((mat_len, mat_len), dtype=np.float32)
    upper_mat[upper_idx] = vector
    matrix = upper_mat + upper_mat.T

    # Keep omitted short-range diagonals as NaN so they are not interpreted as zero contact.
    for offset in range(-diag_off + 1, diag_off):
        if offset >= 0:
            rows = np.arange(mat_len - offset)
            columns = rows + offset
        else:
            columns = np.arange(mat_len + offset)
            rows = columns - offset
        matrix[rows, columns] = np.nan
    return matrix


# Saving one prediction or target matrix in the requested PNG format.
def save_matrix_png(matrix, label, req_label, plot_label, output_file):
    figure, axis = plt.subplots(figsize=(5.1, 4.7), layout="constrained")
    # Use one fixed log(O/E) scale so prediction and target are visually comparable.
    image = axis.matshow(matrix, cmap="RdBu_r", vmin=-2, vmax=2)
    axis.set_xticks([])
    axis.set_yticks([])
    axis.set_title(
        f"{label}\nrequested: {req_label}\nplotted: {plot_label}",
        fontsize=8,
    )
    colorbar = figure.colorbar(
        image, ax=axis, fraction=0.046, pad=0.04, ticks=[-2, -1, 0, 1, 2]
    )
    colorbar.set_label("log(observed/expected)", fontsize=7)
    figure.savefig(output_file, dpi=300, bbox_inches="tight")
    plt.close(figure)


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    statistics, sequences, model = load_akita()

    for name, (chrom, req_start, req_end) in REQUESTED_REGIONS.items():
        print(f"Processing requested region {chrom}:{req_start}-{req_end}")
        window, sequence_batch, tgt_batch = load_region_example(
            sequences, chrom, req_start, req_end
        )
        # Predict HFF contacts from the same official sequence paired with the target.
        pred_batch = model.model.predict(sequence_batch, verbose=0)
        pred_full = reconstruct_contact_matrix(
            pred_batch[0, :, HFF_TARGET_INDEX], statistics
        )
        tgt_full = reconstruct_contact_matrix(
            tgt_batch[0, :, HFF_TARGET_INDEX], statistics
        )

        # Requested boundaries may miss Akita's 2,048-bp grid; use nearest valid bins for both maps.
        bin_size = statistics["pool_width"]
        output_start = window["start"] + statistics["crop_bp"]
        s_idx = int(
            np.floor(((req_start - output_start) / bin_size) + 0.5)
        )
        e_idx = int(
            np.floor(((req_end - output_start) / bin_size) + 0.5)
        )
        s_idx = int(np.clip(s_idx, 0, pred_full.shape[0]))
        e_idx = int(np.clip(e_idx, 0, pred_full.shape[0]))
        if e_idx <= s_idx:
            raise ValueError("Requested interval does not overlap the Akita output grid")

        prediction = pred_full[s_idx:e_idx, s_idx:e_idx]
        target = tgt_full[s_idx:e_idx, s_idx:e_idx]
        plot_start = output_start + s_idx * bin_size
        plot_end = output_start + e_idx * bin_size
        req_label = f"{chrom}:{req_start:,}-{req_end:,}"
        plot_label = f"{chrom}:{plot_start:,}-{plot_end:,}"

        save_matrix_png(
            prediction,
            "pred-HFF",
            req_label,
            plot_label,
            OUT_DIR / f"pred-HFF_{name}.png",
        )
        save_matrix_png(
            target,
            "target-HFF",
            req_label,
            plot_label,
            OUT_DIR / f"target-HFF_{name}.png",
        )
        print(
            f"{name}: selected {window['split']}[{window['split_index']}], "
            f"model window {chrom}:{window['start']}-{window['end']}, "
            f"plotted {chrom}:{plot_start}-{plot_end}, "
            f"matrix {prediction.shape}"
        )

    print(f"Outputs written to {OUT_DIR}")


if __name__ == "__main__":
    main()

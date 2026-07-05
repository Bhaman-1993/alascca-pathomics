"""PyTorch dataset over pre-extracted feature bags.

Reads:
  features_dir/<slide_id>.npy        (n_tiles, feature_dim) tile features
  features_dir/<slide_id>_coords.npy (n_tiles, 2) tile coords (optional)

where <slide_id> is the full TCGA slide identifier with UUID, e.g.
`TCGA-3L-AA1B-01Z-00-DX1.8923A151-A690-40B7-9E5A-FCBEDFC2394F`.

Maps each patient_id (e.g. TCGA-3L-AA1B) to the slide files belonging to
that patient. Some patients have multiple diagnostic slides (DX1, DX2, DX3);
we concatenate all of them into a single bag so the patient is the unit of
analysis and no slide-level data leakage is possible.

Pairs each patient with the multi-task label table from
labels.label_cohort_from_maf().
"""

from __future__ import annotations

import os
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from torch.utils.data import Dataset

from .model import BINARY_HEADS


GROUP_TO_INDEX: dict[str, int] = {"WT": 0, "A": 1, "B": 2}
INDEX_TO_GROUP: dict[int, str] = {v: k for k, v in GROUP_TO_INDEX.items()}


def _resolve_patient_slides(features_dir: Path, patient_id: str) -> list[Path]:
    """Find all slide-level feature files belonging to a patient.

    TCGA feature filenames look like:
      TCGA-3L-AA1B-01Z-00-DX1.8923A151-A690-40B7-9E5A-FCBEDFC2394F.npy

    Patient barcode = first three hyphenated segments. We return all .npy
    files that start with `{patient_id}-` (the trailing hyphen prevents
    TCGA-AA-3488 from matching TCGA-AA-3488A or similar), excluding _coords
    files. Sorted alphabetically (DX1 before DX2 before DX3) for determinism.
    """
    prefix = f"{patient_id}-"
    candidates = sorted(
        f for f in features_dir.glob(f"{prefix}*.npy")
        if not f.name.endswith("_coords.npy")
    )
    return candidates


def _total_tiles(paths: list[Path]) -> int:
    """Sum n_tiles across slide-level feature files without loading the data
    arrays — uses np.load(mmap_mode='r') which just reads the header."""
    total = 0
    for p in paths:
        try:
            arr = np.load(p, mmap_mode="r")
            total += int(arr.shape[0])
        except Exception:
            continue
    return total


class BagDataset(Dataset):
    """One item per patient: a feature bag + multi-task labels.

    If a patient contributes multiple diagnostic slides (DX1, DX2, ...), the
    per-slide feature arrays are concatenated row-wise into a single bag.
    """

    def __init__(self,
                 labels_df: pd.DataFrame,
                 features_dir: str | os.PathLike,
                 max_bag_size: int | None = None,
                 *,
                 require_existing: bool = True):
        super().__init__()
        self.features_dir = Path(features_dir)
        self.max_bag_size = max_bag_size

        # Resolve each patient_id to its slide-level feature files.
        df = labels_df.copy()
        df["feat_paths"] = df["patient_id"].map(
            lambda pid: _resolve_patient_slides(self.features_dir, pid)
        )
        df["n_slides"] = df["feat_paths"].map(len)
        if require_existing:
            no_files = df["n_slides"] == 0
            if no_files.any():
                print(f"[BagDataset] dropping {no_files.sum()} patients with no features file")
                df = df[~no_files].reset_index(drop=True)

            # Also drop patients whose slide files are all zero-tile (tiling failed).
            # Read just the .npy headers via mmap; fast even for ~600 files.
            df["n_tiles"] = df["feat_paths"].map(_total_tiles)
            zero_tile = df["n_tiles"] == 0
            if zero_tile.any():
                dropped = df.loc[zero_tile, "patient_id"].tolist()
                print(f"[BagDataset] dropping {zero_tile.sum()} patients with zero "
                      f"tiles (tiling failed): {dropped}")
                df = df[~zero_tile].reset_index(drop=True)
        self.df = df

    def __len__(self) -> int:
        return len(self.df)

    def __getitem__(self, idx: int) -> dict:
        row = self.df.iloc[idx]
        # Concatenate all slide-level feature arrays for this patient.
        feats_per_slide = []
        for fp in row["feat_paths"]:
            arr = np.load(fp).astype(np.float32)
            if arr.ndim != 2:
                raise ValueError(
                    f"Bad features for {row['patient_id']} ({fp.name}): shape {arr.shape}")
            if arr.shape[0] == 0:
                continue  # skip empty (zero-tile) slides
            feats_per_slide.append(arr)
        if not feats_per_slide:
            raise RuntimeError(
                f"Patient {row['patient_id']} has slide files but all are zero-tile")
        feats = np.concatenate(feats_per_slide, axis=0)

        if self.max_bag_size is not None and feats.shape[0] > self.max_bag_size:
            choice = np.random.choice(feats.shape[0], self.max_bag_size, replace=False)
            feats = feats[choice]

        item = {
            "patient_id": str(row["patient_id"]),
            "feats": torch.from_numpy(feats),
            "group": torch.tensor(GROUP_TO_INDEX[row["alascca_group"]], dtype=torch.long),
        }
        # Column name mapping from BINARY_HEADS to label-table columns.
        # The label table uses {gene}_any suffixed names for most heads,
        # with two exceptions (braf_v600e is a specific variant, msi_h is
        # a clinical annotation).
        head_to_col = {
            "pik3ca":      "pik3ca_any",
            "pik3r1":      "pik3r1_any",
            "pten":        "pten_any",
            "kras":        "kras_any",
            "braf_v600e":  "braf_v600e",
            "msi_h":       "msi_h",
        }
        for name in BINARY_HEADS:
            col = head_to_col.get(name, f"{name}_any")
            if col not in row.index:
                raise KeyError(
                    f"BagDataset: head {name!r} expects column {col!r} in labels_df "
                    f"but the column is missing. For msi_h specifically, ensure you "
                    f"called attach_msi_status() before constructing the dataset."
                )
            item[name] = torch.tensor(int(row[col]), dtype=torch.float32)
        return item


def bag_collate(batch: list[dict]) -> dict:
    """Batch variable-length bags. Bags are kept as a list of (N_i, D) tensors."""
    out = {
        "patient_id": [b["patient_id"] for b in batch],
        "feats":      [b["feats"] for b in batch],          # list of tensors
        "group":      torch.stack([b["group"] for b in batch], dim=0),
    }
    for name in BINARY_HEADS:
        out[name] = torch.stack([b[name] for b in batch], dim=0)
    return out

#!/usr/bin/env python3
"""H7 sensitivity analysis: BRAF V600E AUROC stratified by MSI status.

Pre-registered hypothesis (OSF):
    BRAF V600E in CRC co-occurs with MSI-H in ~75-80% of cases (the serrated
    pathway). A model predicting BRAF V600E from H&E might be picking up MSI
    morphology rather than BRAF-specific features. We test whether BRAF AUROC
    remains above chance within MSI-H-only and MSS-only strata.

Method:
    1. Load each saved fold checkpoint from runs/cv5/fold_X/best.pt
    2. Reconstruct the same StratifiedKFold split (matched random_state)
    3. Generate out-of-fold BRAF + PIK3CA + MSI predictions for every patient
    4. Compute overall AUROC (sanity check vs runs/cv5/cv_summary.json)
    5. Stratify by true MSI status, compute per-stratum AUROC
    6. Report:
        - BRAF AUROC overall
        - BRAF AUROC | MSI-H only
        - BRAF AUROC | MSS only
        - PIK3CA AUROC same stratification (auxiliary check)

Interpretation:
    - If BRAF AUROC drops to ~0.5 in both strata → no intrinsic BRAF signal
    - If BRAF AUROC stays >0.6 in one or both strata → real BRAF signal
      independent of MSI confounding

Usage:
    python scripts/05_h7_sensitivity.py \\
        --cv-dir runs/cv5 \\
        --features data/features \\
        --labels-csv data/labels.csv \\
        --out runs/cv5/h7_sensitivity.json
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold
from torch.utils.data import DataLoader

from pathomics.dataset import BagDataset, bag_collate
from pathomics.model import MultiTaskMILHead, BINARY_HEADS


def _device() -> str:
    if torch.cuda.is_available():
        return "cuda"
    if torch.backends.mps.is_available():
        return "mps"
    return "cpu"


def _stratum_auroc(y_true: np.ndarray, y_score: np.ndarray, mask: np.ndarray,
                   name: str) -> dict:
    """Compute AUROC on a stratum mask. Return summary dict (or NaN if undef)."""
    y_t, y_s = y_true[mask], y_score[mask]
    n = int(mask.sum())
    n_pos = int(y_t.sum())
    n_neg = n - n_pos
    if n_pos == 0 or n_neg == 0:
        return {"stratum": name, "n": n, "n_pos": n_pos, "n_neg": n_neg,
                "auroc": float("nan"), "note": "AUROC undefined (single class)"}
    return {"stratum": name, "n": n, "n_pos": n_pos, "n_neg": n_neg,
            "auroc": float(roc_auc_score(y_t, y_s))}


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--cv-dir",     required=True, help="runs/cv5 — must contain fold_1..fold_K/best.pt")
    p.add_argument("--features",   required=True, help="dir with feature .npy bags")
    p.add_argument("--labels-csv", required=True, help="curated labels.csv")
    p.add_argument("--out",        required=True, help="output JSON path")
    p.add_argument("--folds",      type=int, default=5)
    p.add_argument("--base-seed",  type=int, default=0, help="must match 04b CV seed")
    args = p.parse_args(argv)

    cv_dir = Path(args.cv_dir)
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    device = _device()
    print(f"Device: {device}", file=sys.stderr)

    labels = pd.read_csv(args.labels_csv)
    print(f"Loaded {len(labels):,} patients from {args.labels_csv}", file=sys.stderr)

    # Reproduce the CV splits deterministically.
    skf = StratifiedKFold(n_splits=args.folds, shuffle=True, random_state=args.base_seed)
    y = labels["alascca_group"].to_numpy()

    # Collect out-of-fold predictions for every patient who ends up in some val fold.
    oof_records: list[dict] = []

    for fold_idx, (train_idx, val_idx) in enumerate(skf.split(np.arange(len(labels)), y)):
        ckpt_path = cv_dir / f"fold_{fold_idx + 1}" / "best.pt"
        if not ckpt_path.exists():
            sys.exit(f"Missing checkpoint: {ckpt_path}. Did 04b_cross_validate.py finish?")
        ckpt = torch.load(ckpt_path, map_location=device, weights_only=False)
        cfg = ckpt["config"]

        # Build model with same architecture as training.
        model = MultiTaskMILHead(
            feature_dim=cfg["feature_dim"],
            hidden_dim=cfg["hidden_dim"],
            dropout=cfg.get("dropout", 0.25),
        ).to(device)
        model.load_state_dict(ckpt["state_dict"])
        model.eval()

        # Reconstruct val fold dataset (no max_bag_size — full bags at inference).
        val_pts = labels.iloc[val_idx].reset_index(drop=True)
        val_set = BagDataset(val_pts, args.features, max_bag_size=None)
        val_loader = DataLoader(val_set, batch_size=4, shuffle=False, collate_fn=bag_collate)

        # Inference loop
        with torch.no_grad():
            for batch in val_loader:
                feats = [f.to(device) for f in batch["feats"]]
                out = model.forward_batch(feats)
                for i, pid in enumerate(batch["patient_id"]):
                    rec = {
                        "patient_id": pid,
                        "fold": fold_idx + 1,
                    }
                    for name in BINARY_HEADS:
                        rec[f"{name}_score"] = float(out[f"{name}_logit"][i].item())
                        rec[f"{name}_label"] = int(batch[name][i].item())
                    rec["group_label"] = int(batch["group"][i].item())
                    rec["group_scores"] = out["group_logits"][i].cpu().tolist()
                    oof_records.append(rec)
        print(f"  fold {fold_idx + 1}: scored {len(val_pts)} patients", file=sys.stderr)

    oof = pd.DataFrame(oof_records)
    print(f"\nOOF predictions: {len(oof)} patients", file=sys.stderr)

    # Sanity check: overall BRAF AUROC should match runs/cv5/cv_summary.json mean.
    overall_braf = _stratum_auroc(
        oof["braf_v600e_label"].to_numpy(),
        oof["braf_v600e_score"].to_numpy(),
        np.ones(len(oof), dtype=bool),
        "overall",
    )
    overall_pik3ca = _stratum_auroc(
        oof["pik3ca_label"].to_numpy(),
        oof["pik3ca_score"].to_numpy(),
        np.ones(len(oof), dtype=bool),
        "overall",
    )
    overall_msi = _stratum_auroc(
        oof["msi_h_label"].to_numpy(),
        oof["msi_h_score"].to_numpy(),
        np.ones(len(oof), dtype=bool),
        "overall",
    )

    # H7 stratification.
    msi_mask = oof["msi_h_label"].to_numpy() == 1
    mss_mask = ~msi_mask

    braf_in_msi  = _stratum_auroc(oof["braf_v600e_label"].to_numpy(),
                                  oof["braf_v600e_score"].to_numpy(),
                                  msi_mask, "MSI-H only")
    braf_in_mss  = _stratum_auroc(oof["braf_v600e_label"].to_numpy(),
                                  oof["braf_v600e_score"].to_numpy(),
                                  mss_mask, "MSS only")
    pik3ca_in_msi = _stratum_auroc(oof["pik3ca_label"].to_numpy(),
                                   oof["pik3ca_score"].to_numpy(),
                                   msi_mask, "MSI-H only")
    pik3ca_in_mss = _stratum_auroc(oof["pik3ca_label"].to_numpy(),
                                   oof["pik3ca_score"].to_numpy(),
                                   mss_mask, "MSS only")

    summary = {
        "n_patients_scored": len(oof),
        "BRAF V600E": {"overall": overall_braf, "MSI-H stratum": braf_in_msi,
                       "MSS stratum": braf_in_mss},
        "PIK3CA": {"overall": overall_pik3ca, "MSI-H stratum": pik3ca_in_msi,
                   "MSS stratum": pik3ca_in_mss},
        "MSI-H (sanity)": {"overall": overall_msi},
    }

    # Save the OOF predictions alongside the summary so reviewers can recompute.
    oof_path = out_path.parent / "oof_predictions.csv"
    oof.to_csv(oof_path, index=False)
    with open(out_path, "w") as f:
        json.dump(summary, f, indent=2)

    # Pretty print
    print()
    print("=" * 70)
    print("H7 SENSITIVITY ANALYSIS — BRAF V600E AUROC by MSI stratum")
    print("=" * 70)
    for head_name, results in summary.items():
        if head_name == "n_patients_scored":
            continue
        print(f"\n{head_name}")
        for stratum_name, r in results.items():
            auroc_str = f"{r['auroc']:.3f}" if not np.isnan(r['auroc']) else "  nan"
            extra = r.get("note", "")
            print(f"  {stratum_name:18s}  n={r['n']:4d}  "
                  f"pos={r['n_pos']:3d}/neg={r['n_neg']:3d}  "
                  f"AUROC={auroc_str}  {extra}")
    print()
    print(f"Saved summary -> {out_path}")
    print(f"Saved per-patient OOF predictions -> {oof_path}")
    print()
    print("Interpretation:")
    print("  - BRAF AUROC ≈ 0.5 in both strata → no intrinsic BRAF signal; the")
    print("    apparent 'BRAF prediction' was MSI prediction in disguise.")
    print("  - BRAF AUROC > 0.6 in either stratum → real BRAF-specific signal")
    print("    beyond MSI confounding.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

#!/usr/bin/env python3
"""Five-fold patient-level stratified cross-validation for the multi-task MIL.

This is the pre-registered analysis plan for the ALASCCA pathomics study:
patient-level 5-fold CV stratified on the 3-way ALASCCA group label, with
per-head AUROC reported as fold mean ± std. The output `cv_summary.json`
is the artifact that goes into the manuscript Table 2 and Figure 2.

Usage:
    python scripts/04b_cross_validate.py \\
        --features data/features \\
        --labels-csv data/labels.csv \\
        --out runs/cv5 \\
        [--epochs 30] [--batch-size 8] [--folds 5] [--base-seed 0]

Expected wall-clock: ~5 hours on a MacBook MPS for 5 folds x 30 epochs at
batch_size 8 on the 612-patient cohort.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from dataclasses import asdict

import numpy as np
import pandas as pd
from sklearn.model_selection import StratifiedKFold

from pathomics.train import TrainConfig, train
from pathomics.model import BINARY_HEADS


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--features", required=True, help="dir with feature .npy bags")
    p.add_argument("--labels-csv", required=True, help="curated labels.csv")
    p.add_argument("--out",      required=True, help="run directory")
    p.add_argument("--epochs",   type=int, default=30)
    p.add_argument("--batch-size", type=int, default=8)
    p.add_argument("--lr",       type=float, default=1e-4)
    p.add_argument("--weight-decay", type=float, default=1e-4)
    p.add_argument("--feature-dim", type=int, default=1536)
    p.add_argument("--hidden-dim",  type=int, default=384)
    p.add_argument("--dropout",  type=float, default=0.25)
    p.add_argument("--max-bag-size", type=int, default=1024)
    p.add_argument("--folds",    type=int, default=5)
    p.add_argument("--base-seed", type=int, default=0)
    args = p.parse_args(argv)

    out_root = Path(args.out); out_root.mkdir(parents=True, exist_ok=True)

    labels = pd.read_csv(args.labels_csv)
    print(f"Loaded {len(labels):,} patients from {args.labels_csv}", file=sys.stderr)

    # Stratify on the 3-way ALASCCA group (the primary outcome).
    skf = StratifiedKFold(n_splits=args.folds, shuffle=True, random_state=args.base_seed)
    y = labels["alascca_group"].to_numpy()

    fold_summaries: list[dict] = []
    for fold_idx, (train_idx, val_idx) in enumerate(skf.split(np.arange(len(labels)), y)):
        print(f"\n{'='*70}", file=sys.stderr)
        print(f"FOLD {fold_idx + 1} / {args.folds}", file=sys.stderr)
        print(f"  train n={len(train_idx)}, val n={len(val_idx)}", file=sys.stderr)
        print(f"{'='*70}", file=sys.stderr)

        # Deterministic CV: hand train() an explicit train/val partition.
        fold_train_pts = labels.iloc[train_idx].reset_index(drop=True)
        fold_val_pts   = labels.iloc[val_idx].reset_index(drop=True)

        cfg = TrainConfig(
            feature_dim=args.feature_dim,
            hidden_dim=args.hidden_dim,
            dropout=args.dropout,
            lr=args.lr,
            weight_decay=args.weight_decay,
            epochs=args.epochs,
            batch_size=args.batch_size,
            max_bag_size=args.max_bag_size,
            seed=args.base_seed + fold_idx,
        )
        fold_out = out_root / f"fold_{fold_idx + 1}"
        summary = train(fold_train_pts, args.features, fold_out, cfg,
                        val_df=fold_val_pts)
        fold_summaries.append({
            "fold": fold_idx + 1,
            "best": summary["best"],
            "out_dir": str(fold_out),
        })

        with open(fold_out / "fold_summary.json", "w") as f:
            json.dump(fold_summaries[-1], f, indent=2)

    # Aggregate across folds.
    print(f"\n{'='*70}", file=sys.stderr)
    print(f"AGGREGATE ACROSS {args.folds} FOLDS", file=sys.stderr)
    print(f"{'='*70}", file=sys.stderr)

    metric_keys = [f"auroc_{n}" for n in BINARY_HEADS] + ["auroc_group_macro", "combined_auroc"]
    agg = {}
    for k in metric_keys:
        vals = [fs["best"].get(k, float("nan")) for fs in fold_summaries]
        vals_clean = [v for v in vals if not np.isnan(v)]
        if vals_clean:
            agg[k] = {
                "mean": float(np.mean(vals_clean)),
                "std":  float(np.std(vals_clean, ddof=1)) if len(vals_clean) > 1 else 0.0,
                "n_folds": len(vals_clean),
                "per_fold": vals,
            }
        else:
            agg[k] = {"mean": float("nan"), "std": float("nan"),
                      "n_folds": 0, "per_fold": vals}

    cv_summary = {
        "n_folds": args.folds,
        "config": asdict(TrainConfig(
            feature_dim=args.feature_dim, hidden_dim=args.hidden_dim,
            dropout=args.dropout, lr=args.lr, weight_decay=args.weight_decay,
            epochs=args.epochs, batch_size=args.batch_size,
            max_bag_size=args.max_bag_size, seed=args.base_seed,
        )),
        "metrics": agg,
        "fold_summaries": fold_summaries,
    }
    with open(out_root / "cv_summary.json", "w") as f:
        json.dump(cv_summary, f, indent=2)

    # Pretty print
    print()
    print(f"{'Head':24s}  {'mean':>7s}  {'std':>6s}  {'per-fold':>30s}")
    for k in metric_keys:
        v = agg[k]
        per_fold_str = " ".join(
            f"{x:.3f}" if not np.isnan(x) else " nan" for x in v["per_fold"]
        )
        print(f"{k:24s}  {v['mean']:7.3f}  {v['std']:6.3f}  [{per_fold_str}]")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

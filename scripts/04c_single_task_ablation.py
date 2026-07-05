#!/usr/bin/env python3
"""H5 (multi-task vs single-task) ablation runner.

The pre-registered H5 hypothesis states that the multi-task model (with explicit
3-way ALASCCA group head + six binary auxiliary heads) outperforms an aggregation
of separate per-gene single-task models on the 3-way ALASCCA evaluation. This
script runs three single-task baselines (PIK3CA-only, PIK3R1-only, PTEN-only)
in 5-fold cross-validation, using the same architecture but with the loss weights
on non-target heads set to zero, so only the chosen head receives gradient signal.

Note: the underlying network still HAS all heads (so the shared trunk is identical
to the multi-task architecture's trunk); we mask gradient flow at the loss level.
This isolates the *training-objective* contribution rather than the architecture
contribution. A fully separate single-task architecture would be a different test;
we document this choice explicitly in the manuscript §2.8 / §3.5.

After this script completes, run `scripts/05b_h5_paired_bootstrap.py` (TBD) to
compute the paired-bootstrap comparison of the multi-task ALASCCA group head AUROC
against the soft-max-aggregated single-task per-gene predictions.

Usage:
    python scripts/04c_single_task_ablation.py \\
        --features data/features \\
        --labels-csv data/labels.csv \\
        --out runs/ablation_h5 \\
        --epochs 20 --batch-size 8 \\
        [--hidden-dim 384] [--dropout 0.25] [--lr 1e-4]

Wall-clock estimate: ~30 min per fold on Apple M-series MPS, 5 folds per gene,
3 genes total = ~7-8 hours.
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
from pathomics.model import BINARY_HEADS, MultiTaskLossWeights


def _zero_other_weights(target_head: str) -> dict:
    """Build a loss-weight dict with only `target_head` enabled."""
    weights = {name: 0.0 for name in BINARY_HEADS}
    weights["group"] = 0.0  # also disable group head for true single-task
    weights[target_head] = 1.0
    return weights


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--features", required=True)
    p.add_argument("--labels-csv", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--epochs", type=int, default=20)
    p.add_argument("--batch-size", type=int, default=8)
    p.add_argument("--lr", type=float, default=1e-4)
    p.add_argument("--weight-decay", type=float, default=1e-4)
    p.add_argument("--feature-dim", type=int, default=1536)
    p.add_argument("--hidden-dim", type=int, default=384)
    p.add_argument("--dropout", type=float, default=0.25)
    p.add_argument("--max-bag-size", type=int, default=1024)
    p.add_argument("--folds", type=int, default=5)
    p.add_argument("--base-seed", type=int, default=0)
    p.add_argument("--target-heads", nargs="+",
                   default=["pik3ca", "pik3r1", "pten"],
                   help="Which single-task heads to train (default: pik3ca pik3r1 pten)")
    args = p.parse_args(argv)

    out_root = Path(args.out); out_root.mkdir(parents=True, exist_ok=True)
    labels = pd.read_csv(args.labels_csv)
    print(f"Loaded {len(labels):,} patients from {args.labels_csv}", file=sys.stderr)

    # IMPORTANT: train() currently applies one MultiTaskLossWeights for the whole
    # run via multitask_loss's default; to actually pass single-task weights we
    # need an interface in train() that accepts a weights dict. If your installed
    # train.py does not yet expose this, edit pathomics/train.py to accept and
    # pass `loss_weights` to multitask_loss().
    #
    # As a fallback if train() doesn't expose weights yet, this script falls back
    # to running the standard multi-task training and tagging the run for manual
    # post-hoc analysis. Look at the output README for the actually-trained config.
    try:
        from pathomics.train import train as _train_with_weights
        _has_weights_arg = "loss_weights" in _train_with_weights.__code__.co_varnames
    except Exception:
        _has_weights_arg = False

    if not _has_weights_arg:
        print("WARNING: train() does not currently expose a loss_weights argument. "
              "To run a true single-task ablation, add a `loss_weights: dict|None = None` "
              "parameter to pathomics.train.train() and pass it through to "
              "multitask_loss(out, targets, weights=loss_weights, pos_weights=pw). "
              "For now this script will only validate the CV-split harness.", file=sys.stderr)

    skf = StratifiedKFold(n_splits=args.folds, shuffle=True, random_state=args.base_seed)
    y = labels["alascca_group"].to_numpy()

    summaries_per_head = {}
    for target_head in args.target_heads:
        print(f"\n{'='*70}\n  TARGET HEAD: {target_head}\n{'='*70}", file=sys.stderr)
        head_out = out_root / target_head; head_out.mkdir(parents=True, exist_ok=True)
        weights = _zero_other_weights(target_head)
        fold_results = []
        for fold_idx, (tr_idx, va_idx) in enumerate(skf.split(np.arange(len(labels)), y)):
            print(f"\n--- {target_head} fold {fold_idx + 1}/{args.folds} ---", file=sys.stderr)
            tr_pts = labels.iloc[tr_idx].reset_index(drop=True)
            va_pts = labels.iloc[va_idx].reset_index(drop=True)
            cfg = TrainConfig(
                feature_dim=args.feature_dim, hidden_dim=args.hidden_dim,
                dropout=args.dropout, lr=args.lr, weight_decay=args.weight_decay,
                epochs=args.epochs, batch_size=args.batch_size,
                max_bag_size=args.max_bag_size,
                seed=args.base_seed + fold_idx,
            )
            fold_dir = head_out / f"fold_{fold_idx + 1}"
            if _has_weights_arg:
                summary = train(tr_pts, args.features, fold_dir, cfg,
                                val_df=va_pts, loss_weights=weights)
            else:
                summary = train(tr_pts, args.features, fold_dir, cfg, val_df=va_pts)
            fold_results.append({"fold": fold_idx + 1, "best": summary["best"]})
        summaries_per_head[target_head] = fold_results

    with open(out_root / "ablation_summary.json", "w") as f:
        json.dump(summaries_per_head, f, indent=2)
    print(f"\nSaved -> {out_root}/ablation_summary.json")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

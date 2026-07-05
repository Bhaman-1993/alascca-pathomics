#!/usr/bin/env python3
"""Train the multi-task ALASCCA MIL model.

Usage:
    # Recommended — use the curated labels.csv directly (includes real MSI status):
    python scripts/04_train.py \\
        --features data/features \\
        --labels-csv data/labels.csv \\
        --out runs/exp1 \\
        [--epochs 30] [--batch-size 8] [--feature-dim 1536]

    # Legacy — regenerate labels from MAF (will NOT include MSI status):
    python scripts/04_train.py \\
        --features data/features \\
        --maf data/maf.tsv \\
        --out runs/exp1
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

from pathomics.labels import label_cohort_from_maf
from pathomics.train import TrainConfig, train


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--features", required=True, help="dir with feature .npy bags")
    p.add_argument("--labels-csv", default=None,
                   help="curated labels.csv (preferred; includes MSI status)")
    p.add_argument("--maf",      default=None,
                   help="legacy: MAF tsv to derive labels (loses MSI). Mutually "
                        "exclusive with --labels-csv.")
    p.add_argument("--slides-manifest", default=None,
                   help="optional manifest to ensure slide-only WT controls "
                        "are included when regenerating from MAF")
    p.add_argument("--out",      required=True, help="run directory (best.pt etc.)")
    p.add_argument("--epochs",   type=int, default=30)
    p.add_argument("--batch-size", type=int, default=8)
    p.add_argument("--lr",       type=float, default=1e-4)
    p.add_argument("--weight-decay", type=float, default=1e-4)
    p.add_argument("--feature-dim", type=int, default=1536)
    p.add_argument("--hidden-dim",  type=int, default=384)
    p.add_argument("--dropout",  type=float, default=0.25)
    p.add_argument("--max-bag-size", type=int, default=1024)
    p.add_argument("--seed",     type=int, default=0)
    args = p.parse_args(argv)

    if (args.labels_csv is None) == (args.maf is None):
        sys.exit("Provide exactly one of --labels-csv or --maf")

    if args.labels_csv:
        labels = pd.read_csv(args.labels_csv)
        print(f"Loaded curated labels from {args.labels_csv}", file=sys.stderr)
    else:
        maf = pd.read_csv(args.maf, sep="\t", low_memory=False)
        extra = None
        if args.slides_manifest and Path(args.slides_manifest).exists():
            sm = pd.read_csv(args.slides_manifest, sep="\t")
            if "patient_id" in sm.columns:
                extra = sm["patient_id"].dropna().unique().tolist()
        labels = label_cohort_from_maf(maf, extra_patients=extra)
        print(f"Regenerated labels from MAF (no MSI column populated)", file=sys.stderr)

    print(f"Cohort: {len(labels):,} patients; "
          f"groups = {dict(labels.alascca_group.value_counts())}")

    cfg = TrainConfig(
        feature_dim=args.feature_dim,
        hidden_dim=args.hidden_dim,
        dropout=args.dropout,
        lr=args.lr,
        weight_decay=args.weight_decay,
        epochs=args.epochs,
        batch_size=args.batch_size,
        max_bag_size=args.max_bag_size,
        seed=args.seed,
    )
    summary = train(labels, args.features, args.out, cfg)
    print(f"Best epoch: {summary['best']['epoch']} "
          f"combined_auroc={summary['best']['combined_auroc']:.3f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

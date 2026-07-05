#!/usr/bin/env python3
"""Run inference on one or more patients and emit ALASCCA reports.

Usage:
    # Single patient
    python scripts/05_predict.py --features data/features --patient TCGA-A6-2685 \\
        --ckpt runs/exp1/best.pt --out runs/exp1/predictions.json

    # All patients with features
    python scripts/05_predict.py --features data/features \\
        --ckpt runs/exp1/best.pt --out runs/exp1/predictions.json
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import torch

from pathomics.model import MultiTaskMILHead, BINARY_HEADS
from pathomics.alascca import build_alascca_report
from pathomics.dataset import INDEX_TO_GROUP


def load_checkpoint(path: str | Path):
    ckpt = torch.load(path, map_location="cpu")
    cfg = ckpt["config"]
    model = MultiTaskMILHead(
        feature_dim=cfg["feature_dim"],
        hidden_dim=cfg["hidden_dim"],
        dropout=cfg["dropout"],
    )
    model.load_state_dict(ckpt["state_dict"])
    model.eval()
    return model, cfg


def predict_one(model: MultiTaskMILHead, features_path: Path) -> dict:
    feats = np.load(features_path).astype(np.float32)
    if feats.shape[0] == 0:
        return {"head_probs": {n: 0.0 for n in BINARY_HEADS},
                "group_probs": {"WT": 1.0, "A": 0.0, "B": 0.0},
                "n_tiles": 0}
    with torch.no_grad():
        out = model(torch.from_numpy(feats))
    head_probs = {
        n: float(torch.sigmoid(out[f"{n}_logit"]).item())
        for n in BINARY_HEADS
    }
    g = torch.softmax(out["group_logits"], dim=-1).cpu().numpy()
    group_probs = {INDEX_TO_GROUP[i]: float(g[i]) for i in range(len(g))}
    return {"head_probs": head_probs, "group_probs": group_probs,
            "n_tiles": int(feats.shape[0])}


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--features", required=True,
                   help="directory of <patient>.npy files (or one .npy file)")
    p.add_argument("--patient",  default=None, help="single patient id")
    p.add_argument("--ckpt",     required=True, help="path to best.pt")
    p.add_argument("--out",      default=None,  help="json output path")
    args = p.parse_args(argv)

    model, cfg = load_checkpoint(args.ckpt)
    feat_root = Path(args.features)

    if feat_root.is_file():
        targets = [feat_root]
    elif args.patient:
        targets = [feat_root / f"{args.patient}.npy"]
    else:
        targets = sorted(feat_root.glob("*.npy"))
        targets = [t for t in targets if not t.name.endswith("_coords.npy")]

    out_records = []
    for t in targets:
        pid = t.stem
        pred = predict_one(model, t)
        report = build_alascca_report(
            patient_id=pid,
            head_probs=pred["head_probs"],
            group_probs=pred["group_probs"],
        )
        out_records.append(report.as_dict())
        print(report.as_text())
        print("-" * 60)

    if args.out:
        with open(args.out, "w") as f:
            json.dump(out_records, f, indent=2)
        print(f"Wrote {len(out_records)} reports -> {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

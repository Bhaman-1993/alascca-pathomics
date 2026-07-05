#!/usr/bin/env python3
"""Run UNI2 feature extraction over a directory of tiled slides.

Usage:
    python scripts/03_extract_features.py --tiles data/tiles --out data/features \\
        [--backbone uni2|resnet50] [--batch-size 64]
"""

from __future__ import annotations

import os
# Let any op MPS doesn't implement fall back to CPU automatically (must be set
# before torch initializes MPS).
os.environ.setdefault("PYTORCH_ENABLE_MPS_FALLBACK", "1")

import argparse
import sys
import traceback
from pathlib import Path

from pathomics.features import extract_features, build_uni2, build_resnet50_imagenet


def _auto_device(requested):
    """Pick the best available device: explicit > cuda > mps > cpu."""
    import torch
    if requested:
        return requested
    if torch.cuda.is_available():
        return "cuda"
    if getattr(torch.backends, "mps", None) is not None and torch.backends.mps.is_available():
        return "mps"
    return "cpu"


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--tiles", required=True, help="parent dir with one subdir per slide")
    p.add_argument("--out",   required=True, help="output dir for .npy embeddings")
    p.add_argument("--backbone", choices=["uni2", "resnet50"], default="uni2")
    p.add_argument("--batch-size", type=int, default=64)
    p.add_argument("--num-workers", type=int, default=4)
    p.add_argument("--device", default=None, help="cuda or cpu (auto if omitted)")
    p.add_argument("--image-size", type=int, default=224)
    args = p.parse_args(argv)

    backbone_fn = {"uni2": build_uni2, "resnet50": build_resnet50_imagenet}[args.backbone]

    tiles_root = Path(args.tiles)
    out_dir = Path(args.out); out_dir.mkdir(parents=True, exist_ok=True)

    slide_dirs = sorted([d for d in tiles_root.iterdir()
                         if d.is_dir() and (d / "manifest.json").exists()])
    if not slide_dirs:
        print(f"No tiled slides found in {tiles_root}", file=sys.stderr)
        return 1

    # Build backbone once and reuse.
    import torch
    device = _auto_device(args.device)
    print(f"Building {args.backbone} on {device} ...", file=sys.stderr)
    model, dim = backbone_fn(device)

    def _prebuilt(_dev):  # used by extract_features
        return model, dim

    n_ok = n_err = 0
    for sd in slide_dirs:
        slide_id = sd.name
        if (out_dir / f"{slide_id}.npy").exists():
            print(f"  skip {slide_id} (features exist)", file=sys.stderr); continue
        try:
            info = extract_features(
                sd, out_dir,
                backbone=_prebuilt, device=device,
                batch_size=args.batch_size,
                num_workers=args.num_workers,
                image_size=args.image_size,
            )
            print(f"  {slide_id}: {info['n_tiles']} tiles -> {dim}d features",
                  file=sys.stderr)
            n_ok += 1
        except Exception as e:
            n_err += 1
            print(f"  ERROR {slide_id}: {e}", file=sys.stderr)
            traceback.print_exc()
    print(f"Done. ok={n_ok}, err={n_err}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

#!/usr/bin/env python3
"""Tile a directory of TCGA SVS slides at 20x with tissue masking + Macenko.

Usage:
    python scripts/02_tile_slides.py --slides data/slides --out data/tiles \\
        [--target-mpp 0.5] [--tile-size 256] [--no-stain-norm] [--max-tiles 4096]
"""

from __future__ import annotations

import argparse
import sys
import traceback
from pathlib import Path

from pathomics.tiling import TilingConfig, tile_slide


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--slides", required=True, help="directory containing .svs slides")
    p.add_argument("--out",    required=True, help="output directory for tiles")
    p.add_argument("--target-mpp", type=float, default=0.5)
    p.add_argument("--tile-size",  type=int,   default=256)
    p.add_argument("--max-tiles",  type=int,   default=4096)
    p.add_argument("--tissue-threshold", type=float, default=0.5)
    p.add_argument("--no-stain-norm", action="store_true")
    p.add_argument("--ext", nargs="+", default=[".svs", ".tiff", ".ndpi"],
                   help="slide file extensions")
    args = p.parse_args(argv)

    cfg = TilingConfig(
        target_mpp=args.target_mpp,
        tile_size=args.tile_size,
        max_tiles_per_slide=args.max_tiles,
        tissue_threshold=args.tissue_threshold,
        macenko_normalize=not args.no_stain_norm,
    )

    slides_dir = Path(args.slides)
    out_dir = Path(args.out); out_dir.mkdir(parents=True, exist_ok=True)
    slides = sorted([p for p in slides_dir.rglob("*") if p.suffix.lower() in args.ext])

    if not slides:
        print(f"No slides matching {args.ext} found under {slides_dir}", file=sys.stderr)
        return 1

    print(f"Found {len(slides)} slides. Tiling...", file=sys.stderr)
    n_ok = n_err = 0
    for s in slides:
        slide_id = s.stem
        target = out_dir / slide_id / "manifest.json"
        if target.exists():
            print(f"  skip {slide_id} (already tiled)", file=sys.stderr); continue
        try:
            recs = tile_slide(s, out_dir, cfg, slide_id=slide_id)
            print(f"  {slide_id}: {len(recs):,} tiles", file=sys.stderr)
            n_ok += 1
        except Exception as e:
            n_err += 1
            print(f"  ERROR {slide_id}: {e}", file=sys.stderr)
            traceback.print_exc()
    print(f"Done. ok={n_ok}, err={n_err}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

"""WSI tiling: tissue masking + tile extraction at a fixed magnification +
optional Macenko stain normalization.

Heavy dependencies (openslide, torchstain, opencv) are imported lazily so the
rest of the package can be used on machines that don't have OpenSlide
system libs installed.
"""

from __future__ import annotations

import json
import os
import warnings
from dataclasses import dataclass, asdict
from pathlib import Path
from typing import Iterator

import numpy as np
from PIL import Image


# ---------------------------------------------------------------------------
# Config
# ---------------------------------------------------------------------------

@dataclass
class TilingConfig:
    """Tiling parameters. Defaults match common pathomics conventions."""

    target_mpp: float = 0.5            # microns per pixel (~20x objective)
    tile_size: int = 256               # pixels per side at target_mpp
    overlap: int = 0                   # pixel overlap between adjacent tiles
    tissue_threshold: float = 0.5      # min fraction of tile that must be tissue
    sat_threshold: int = 20            # HSV saturation threshold for tissue
    val_max: int = 220                 # HSV value max (drops near-white background)
    max_tiles_per_slide: int | None = 4096  # cap to control disk/time, None = unlimited
    macenko_normalize: bool = True
    save_format: str = "png"           # "png" or "jpg"


# ---------------------------------------------------------------------------
# Lazy heavy imports
# ---------------------------------------------------------------------------

def _require_openslide():
    try:
        import openslide  # noqa: F401
    except ImportError as e:
        raise ImportError(
            "openslide is required for tiling. Install the system library "
            "(e.g. `apt install openslide-tools` or `brew install openslide`) "
            "and `pip install openslide-python`."
        ) from e
    import openslide
    return openslide


def _require_cv2():
    try:
        import cv2  # noqa: F401
    except ImportError as e:
        raise ImportError(
            "opencv-python-headless is required. `pip install opencv-python-headless`."
        ) from e
    import cv2
    return cv2


def _require_torchstain():
    try:
        import torchstain  # noqa: F401
        import torch       # noqa: F401
    except ImportError as e:
        raise ImportError(
            "torchstain + torch are required for stain normalization. "
            "`pip install torchstain torch`."
        ) from e
    import torch, torchstain
    return torch, torchstain


# ---------------------------------------------------------------------------
# Magnification handling
# ---------------------------------------------------------------------------

def _slide_mpp(slide) -> float:
    """Microns per pixel of the slide's level-0 image."""
    for key in ("openslide.mpp-x", "aperio.MPP"):
        if key in slide.properties:
            try:
                return float(slide.properties[key])
            except ValueError:
                continue
    warnings.warn(
        "Slide has no MPP metadata; assuming 0.25 (typical 40x). "
        "Pass an explicit mpp via TilingConfig if you have it."
    )
    return 0.25


def _pick_level(slide, target_mpp: float) -> tuple[int, float]:
    """Return (level_index, downsample) for the level closest to target_mpp."""
    base_mpp = _slide_mpp(slide)
    best_lvl, best_diff = 0, float("inf")
    for lvl, ds in enumerate(slide.level_downsamples):
        lvl_mpp = base_mpp * ds
        diff = abs(lvl_mpp - target_mpp)
        if diff < best_diff:
            best_lvl, best_diff = lvl, diff
    return best_lvl, slide.level_downsamples[best_lvl]


# ---------------------------------------------------------------------------
# Tissue mask
# ---------------------------------------------------------------------------

def hsv_otsu_tissue_mask(thumbnail_rgb: np.ndarray,
                         sat_threshold: int = 20,
                         val_max: int = 220) -> np.ndarray:
    """Boolean tissue mask from a thumbnail RGB array.

    Pure NumPy fallback if cv2 is missing — produces an HSV-saturation mask.
    """
    img = thumbnail_rgb.astype(np.float32)
    r, g, b = img[..., 0], img[..., 1], img[..., 2]
    maxc = np.maximum.reduce([r, g, b])
    minc = np.minimum.reduce([r, g, b])
    v = maxc
    s = np.where(maxc > 0, (maxc - minc) / np.maximum(maxc, 1), 0) * 255.0
    return (s > sat_threshold) & (v < val_max) & (v > 20)


# ---------------------------------------------------------------------------
# Macenko stain normalizer (lazy)
# ---------------------------------------------------------------------------

class _MacenkoNormalizer:
    """Thin wrapper around torchstain's Macenko normalizer.

    We deliberately do NOT call .fit() on a custom target image. Fitting
    requires a stain-dense reference tile; calibrating against a synthetic or
    near-blank image makes Macenko's background filter discard every pixel and
    raise an empty-tensor error. Instead we rely on torchstain's built-in
    standard H&E reference (Macenko et al. 2009, the community-standard stain
    matrix), which `normalize()` uses by default. Per-tile failures (e.g. on
    near-blank tiles that slipped past the tissue mask) are caught and the
    tile is passed through unchanged.
    """

    def __init__(self):
        torch, torchstain = _require_torchstain()
        self._torch = torch
        self.normalizer = torchstain.normalizers.MacenkoNormalizer(backend="torch")
        # No .fit(): use the built-in standard HERef / maxCRef reference.

    def __call__(self, tile_rgb: np.ndarray) -> np.ndarray:
        torch = self._torch
        t = torch.from_numpy(tile_rgb).permute(2, 0, 1).float()
        try:
            normed, _, _ = self.normalizer.normalize(I=t, stains=False)
        except Exception:
            # Macenko can fail on near-blank / low-contrast tiles — pass through.
            return tile_rgb
        out = normed.numpy().astype(np.uint8)
        # torchstain returns (H, W, C) in recent versions, (C, H, W) in older.
        if out.ndim == 3 and out.shape[0] == 3 and out.shape[-1] != 3:
            out = np.transpose(out, (1, 2, 0))
        return out


# ---------------------------------------------------------------------------
# Main entry point
# ---------------------------------------------------------------------------

@dataclass
class TileRecord:
    slide_id: str
    tile_id: str
    x: int          # level-0 coords
    y: int
    level: int
    size: int
    path: str       # relative to out_dir


def tile_slide(
    slide_path: str | os.PathLike,
    out_dir: str | os.PathLike,
    config: TilingConfig | None = None,
    *,
    slide_id: str | None = None,
) -> list[TileRecord]:
    """Tile one whole-slide image and write the tiles to disk.

    Returns a list of TileRecords describing what was written, plus a
    `manifest.json` at out_dir/{slide_id}/manifest.json.
    """
    config = config or TilingConfig()
    openslide = _require_openslide()
    slide_path = Path(slide_path)
    slide_id = slide_id or slide_path.stem

    slide = openslide.OpenSlide(str(slide_path))
    base_mpp = _slide_mpp(slide)
    level, ds = _pick_level(slide, config.target_mpp)
    level_mpp = base_mpp * ds

    # Tile size in *level-0* pixels:
    tile_at_level0 = int(round(config.tile_size * (config.target_mpp / base_mpp)))
    step = tile_at_level0 - int(round(config.overlap * (config.target_mpp / base_mpp)))

    # Build a thumbnail tissue mask. The thumbnail downsample factor scales
    # level-0 coords into thumbnail coords.
    thumb_max = 2048
    w0, h0 = slide.level_dimensions[0]
    thumb_ds = max(w0, h0) / thumb_max
    thumb_w, thumb_h = int(w0 / thumb_ds), int(h0 / thumb_ds)
    thumb = np.array(slide.get_thumbnail((thumb_w, thumb_h)).convert("RGB"))
    tissue_mask = hsv_otsu_tissue_mask(thumb, config.sat_threshold, config.val_max)

    # Output tree
    slide_out = Path(out_dir) / slide_id
    slide_out.mkdir(parents=True, exist_ok=True)

    normalizer = _MacenkoNormalizer() if config.macenko_normalize else None

    records: list[TileRecord] = []
    for y0 in range(0, h0 - tile_at_level0 + 1, step):
        for x0 in range(0, w0 - tile_at_level0 + 1, step):
            # Check tissue mask coverage of this tile region.
            ty0 = int(y0 / thumb_ds); tx0 = int(x0 / thumb_ds)
            ty1 = int((y0 + tile_at_level0) / thumb_ds)
            tx1 = int((x0 + tile_at_level0) / thumb_ds)
            patch_mask = tissue_mask[ty0:ty1, tx0:tx1]
            if patch_mask.size == 0 or patch_mask.mean() < config.tissue_threshold:
                continue

            tile = slide.read_region(
                (x0, y0), level,
                (int(tile_at_level0 / ds), int(tile_at_level0 / ds))
            ).convert("RGB").resize((config.tile_size, config.tile_size), Image.BILINEAR)
            tile_arr = np.array(tile)

            if normalizer is not None:
                tile_arr = normalizer(tile_arr)

            tile_id = f"{x0}_{y0}"
            ext = "png" if config.save_format == "png" else "jpg"
            rel = f"{tile_id}.{ext}"
            Image.fromarray(tile_arr).save(slide_out / rel,
                                           quality=92 if ext == "jpg" else None)
            records.append(TileRecord(
                slide_id=slide_id, tile_id=tile_id,
                x=x0, y=y0, level=level, size=config.tile_size, path=rel,
            ))
            if (config.max_tiles_per_slide is not None
                    and len(records) >= config.max_tiles_per_slide):
                break
        if (config.max_tiles_per_slide is not None
                and len(records) >= config.max_tiles_per_slide):
            break

    manifest = {
        "slide_id": slide_id,
        "slide_path": str(slide_path),
        "base_mpp": base_mpp,
        "level": level,
        "level_mpp": level_mpp,
        "config": asdict(config),
        "n_tiles": len(records),
        "tiles": [asdict(r) for r in records],
    }
    with open(slide_out / "manifest.json", "w") as f:
        json.dump(manifest, f, indent=2)

    slide.close()
    return records


def iter_slide_tiles(slide_dir: str | os.PathLike) -> Iterator[tuple[TileRecord, np.ndarray]]:
    """Iterate (record, image_array) pairs for tiles already on disk."""
    slide_dir = Path(slide_dir)
    manifest_path = slide_dir / "manifest.json"
    if not manifest_path.exists():
        raise FileNotFoundError(f"No manifest at {manifest_path}")
    with open(manifest_path) as f:
        manifest = json.load(f)
    for rec in manifest["tiles"]:
        record = TileRecord(**rec)
        img = np.array(Image.open(slide_dir / record.path).convert("RGB"))
        yield record, img

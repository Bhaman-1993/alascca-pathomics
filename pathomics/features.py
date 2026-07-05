"""UNI2 feature extraction.

Loads the frozen MahmoodLab/UNI2-h ViT-H/14 (1.3B-image pre-trained pathology
foundation model) and runs it batch-wise over tile directories, producing
one (n_tiles, 1536) embedding tensor per slide.

The model is gated on HuggingFace; you'll need to be logged in
(`huggingface-cli login`) and have requested access to MahmoodLab/UNI2-h.

If UNI2 isn't available you can swap to ResNet50 / UNI v1 / Phikon by
passing a different `model_name` — extract_features() takes a generic
backbone-builder callable.
"""

from __future__ import annotations

import json
import os
from pathlib import Path
from typing import Callable, Iterable

import numpy as np
from PIL import Image


# ---------------------------------------------------------------------------
# Lazy heavy imports
# ---------------------------------------------------------------------------

def _require_torch():
    try:
        import torch
        from torch.utils.data import Dataset, DataLoader
    except ImportError as e:
        raise ImportError("torch required for feature extraction") from e
    return torch


def _require_timm():
    try:
        import timm
    except ImportError as e:
        raise ImportError("`pip install timm>=1.0.7` for UNI2") from e
    return timm


# ---------------------------------------------------------------------------
# Backbones
# ---------------------------------------------------------------------------

UNI2_HF_NAME = "MahmoodLab/UNI2-h"
UNI2_FEATURE_DIM = 1536


def build_uni2(device: str = "cuda") -> tuple[object, int]:
    """Load UNI2 from HuggingFace, set eval, freeze, return (model, dim).

    UNI2-h is a custom ViT-giant/14 variant: it must be instantiated with the
    exact architecture kwargs from the MahmoodLab model card (embed_dim 1536,
    depth 24, 24 heads, SwiGLU MLP, SiLU activation, 8 register tokens,
    no_embed_class). Omitting these makes timm build a default ViT-giant whose
    position-embedding grid mismatches the checkpoint.
    """
    torch = _require_torch()
    timm = _require_timm()
    import timm.layers

    timm_kwargs = {
        "img_size": 224,
        "patch_size": 14,
        "depth": 24,
        "num_heads": 24,
        "init_values": 1e-5,
        "embed_dim": 1536,
        "mlp_ratio": 2.66667 * 2,
        "num_classes": 0,
        "no_embed_class": True,
        "mlp_layer": timm.layers.SwiGLUPacked,
        "act_layer": torch.nn.SiLU,
        "reg_tokens": 8,
        "dynamic_img_size": True,
    }
    model = timm.create_model(f"hf-hub:{UNI2_HF_NAME}", pretrained=True, **timm_kwargs)
    model = model.to(device).eval()
    for p in model.parameters():
        p.requires_grad = False
    return model, UNI2_FEATURE_DIM


def build_resnet50_imagenet(device: str = "cuda") -> tuple[object, int]:
    """Fallback baseline: ImageNet ResNet50 truncated to global-pool."""
    torch = _require_torch()
    import torchvision.models as tvm
    base = tvm.resnet50(weights=tvm.ResNet50_Weights.DEFAULT)
    base.fc = torch.nn.Identity()
    base = base.to(device).eval()
    for p in base.parameters():
        p.requires_grad = False
    return base, 2048


# ---------------------------------------------------------------------------
# Tile dataset
# ---------------------------------------------------------------------------

class _TileDataset:
    """Map-style dataset over tile image paths.

    Defined at MODULE level (not nested in a function) so it is picklable for
    DataLoader worker processes under macOS 'spawn' multiprocessing. It does
    not subclass torch.utils.data.Dataset, which keeps this module importable
    without torch; DataLoader accepts any object implementing __len__ and
    __getitem__.
    """

    def __init__(self, paths, transform):
        self.paths = list(paths)
        self.transform = transform

    def __len__(self):
        return len(self.paths)

    def __getitem__(self, idx):
        img = Image.open(self.paths[idx]).convert("RGB")
        return self.transform(img), str(self.paths[idx])


def _build_tile_transform(image_size: int = 224):
    """ImageNet normalization at the UNI2 input size (224)."""
    from torchvision import transforms
    # UNI2 was trained at 224. Pre-tiled images may already be 224; we resize
    # defensively. Mean/std are ImageNet (UNI2 documentation).
    return transforms.Compose([
        transforms.Resize(image_size),
        transforms.CenterCrop(image_size),
        transforms.ToTensor(),
        transforms.Normalize(
            mean=[0.485, 0.456, 0.406],
            std=[0.229, 0.224, 0.225],
        ),
    ])


def _make_tile_dataset(tile_paths, image_size: int = 224):
    return _TileDataset(tile_paths, _build_tile_transform(image_size))


# ---------------------------------------------------------------------------
# Public extractor
# ---------------------------------------------------------------------------

def extract_features(
    slide_tile_dir: str | os.PathLike,
    out_dir: str | os.PathLike,
    *,
    backbone: Callable[[str], tuple[object, int]] = build_uni2,
    device: str | None = None,
    batch_size: int = 64,
    num_workers: int = 4,
    image_size: int = 224,
) -> dict:
    """Extract per-tile embeddings for ONE slide.

    Reads `manifest.json` from `slide_tile_dir`, loads each tile, runs the
    backbone, and writes:
        out_dir/{slide_id}.npy            features (n_tiles, dim) float32
        out_dir/{slide_id}_coords.npy     tile coords (n_tiles, 2) int32
        out_dir/{slide_id}.meta.json      metadata
    """
    torch = _require_torch()
    from torch.utils.data import DataLoader

    slide_tile_dir = Path(slide_tile_dir)
    out_dir = Path(out_dir); out_dir.mkdir(parents=True, exist_ok=True)
    manifest_path = slide_tile_dir / "manifest.json"
    if not manifest_path.exists():
        raise FileNotFoundError(f"missing {manifest_path}")
    with open(manifest_path) as f:
        manifest = json.load(f)

    slide_id = manifest["slide_id"]
    if device is None:
        device = "cuda" if torch.cuda.is_available() else "cpu"
    model, dim = backbone(device)

    tile_paths = [slide_tile_dir / r["path"] for r in manifest["tiles"]]
    coords = np.array([[r["x"], r["y"]] for r in manifest["tiles"]], dtype=np.int32)
    if not tile_paths:
        # Save empty arrays so downstream code doesn't crash.
        np.save(out_dir / f"{slide_id}.npy", np.zeros((0, dim), dtype=np.float32))
        np.save(out_dir / f"{slide_id}_coords.npy", coords)
        with open(out_dir / f"{slide_id}.meta.json", "w") as f:
            json.dump({"slide_id": slide_id, "n_tiles": 0, "feature_dim": dim}, f)
        return {"slide_id": slide_id, "n_tiles": 0}

    ds = _make_tile_dataset(tile_paths, image_size=image_size)
    loader = DataLoader(ds, batch_size=batch_size, shuffle=False,
                        num_workers=num_workers, pin_memory=(device == "cuda"))

    feats = np.empty((len(tile_paths), dim), dtype=np.float32)
    idx = 0
    with torch.no_grad():
        for batch, _paths in loader:
            batch = batch.to(device, non_blocking=True)
            out = model(batch)
            if isinstance(out, tuple):
                out = out[0]
            out_np = out.detach().cpu().numpy().astype(np.float32)
            feats[idx:idx + out_np.shape[0]] = out_np
            idx += out_np.shape[0]

    np.save(out_dir / f"{slide_id}.npy", feats)
    np.save(out_dir / f"{slide_id}_coords.npy", coords)
    with open(out_dir / f"{slide_id}.meta.json", "w") as f:
        json.dump({
            "slide_id": slide_id,
            "n_tiles": int(feats.shape[0]),
            "feature_dim": int(feats.shape[1]),
            "backbone": getattr(backbone, "__name__", str(backbone)),
            "device": device,
        }, f, indent=2)
    return {"slide_id": slide_id, "n_tiles": int(feats.shape[0])}


def extract_features_batch(
    tile_dirs: Iterable[str | os.PathLike],
    out_dir: str | os.PathLike,
    **kwargs,
) -> list[dict]:
    """Convenience wrapper: extract for many slides in one go, building the
    backbone exactly once."""
    torch = _require_torch()
    backbone = kwargs.pop("backbone", build_uni2)
    device = kwargs.pop("device", None) or ("cuda" if torch.cuda.is_available() else "cpu")
    model, dim = backbone(device)

    # Re-bind backbone so it returns the prebuilt model.
    def _prebuilt(_dev):
        return model, dim

    out = []
    for d in tile_dirs:
        out.append(extract_features(d, out_dir, backbone=_prebuilt,
                                     device=device, **kwargs))
    return out

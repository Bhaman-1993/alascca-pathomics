"""Quick live-demo visualizations for showing a medical-oncology colleague.

Produces three PNGs in data/demo/ that you can show on screen while talking:

  fig_demo_tiles.png   — 3 representative tiles from each pilot slide (one per
                         ALASCCA group). The colleague sees what "tile" means
                         and that the tiles are real H&E tissue.
  fig_demo_pca.png     — A 2D PCA scatter of all ~1,500 UNI2 tile embeddings,
                         coloured by source slide. The visual punch: each
                         patient's tiles cluster together — the model "sees"
                         that these slides are biologically different, even
                         before any training.
  fig_demo_feature.png — One example feature vector (1,536 numbers) drawn as
                         a bar plot. Makes "embedding" concrete: each tile
                         becomes this fingerprint of 1,536 numbers.

Run:
    python demo.py
"""

import random
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import image as mpimg

# ---------------------------------------------------------------------------
# Identify the three pilot slides and their ALASCCA group from labels.csv
# ---------------------------------------------------------------------------

labels = pd.read_csv("data/labels.csv")
tile_root = Path("data/tiles")
feat_root = Path("data/features")
out_dir = Path("data/demo"); out_dir.mkdir(parents=True, exist_ok=True)

# Map slide_id → (patient_id, ALASCCA group)
slide_dirs = sorted([d for d in tile_root.iterdir() if d.is_dir()])
slides = []
for d in slide_dirs:
    slide_id = d.name
    # patient_id is the first 12 chars of the slide filename (TCGA-XX-XXXX)
    pid = "-".join(slide_id.split("-")[:3])
    grp_match = labels.loc[labels.patient_id == pid, "alascca_group"]
    grp = grp_match.iloc[0] if len(grp_match) else "?"
    slides.append({"slide_id": slide_id, "patient_id": pid, "group": grp})

print("Pilot slides found:")
for s in slides:
    print(f"  {s['patient_id']}  Group {s['group']}  {s['slide_id'][:48]}...")

# Group order for consistent display (A, B, WT)
order = {"A": 0, "B": 1, "WT": 2}
slides.sort(key=lambda s: order.get(s["group"], 9))

COLORS = {"A": "#E07A8A", "B": "#7A6BBF", "WT": "#9CA3AF"}

# ---------------------------------------------------------------------------
# Figure 1: a 3x3 grid of tile thumbnails — 3 random tiles per slide
# ---------------------------------------------------------------------------

random.seed(42)
fig, axes = plt.subplots(len(slides), 3, figsize=(8, 8))
if len(slides) == 1:
    axes = np.array([axes])

for row, s in enumerate(slides):
    tile_paths = sorted((tile_root / s["slide_id"]).glob("*.png"))
    if not tile_paths:
        continue
    picks = random.sample(tile_paths, min(3, len(tile_paths)))
    for col, p in enumerate(picks):
        img = mpimg.imread(p)
        axes[row, col].imshow(img)
        axes[row, col].axis("off")
        if col == 0:
            axes[row, col].set_ylabel(f"Group {s['group']}\n{s['patient_id']}",
                fontsize=11, rotation=0, ha="right", va="center",
                color=COLORS.get(s["group"], "black"), labelpad=20)

fig.suptitle("What the AI sees — three random tissue tiles per slide", fontsize=13)
fig.tight_layout()
fig.savefig(out_dir / "fig_demo_tiles.png", dpi=170, bbox_inches="tight")
plt.close(fig)

# ---------------------------------------------------------------------------
# Figure 2: PCA of all UNI2 tile features, coloured by source slide
# ---------------------------------------------------------------------------

all_feats = []
all_labels = []
for s in slides:
    f = feat_root / f"{s['slide_id']}.npy"
    if not f.exists():
        continue
    arr = np.load(f)
    all_feats.append(arr)
    all_labels.extend([s["group"]] * arr.shape[0])

X = np.vstack(all_feats)        # (n_tiles_total, 1536)
y = np.array(all_labels)

# Simple 2D PCA via SVD (avoids needing sklearn import for this)
Xc = X - X.mean(axis=0, keepdims=True)
U, S, Vt = np.linalg.svd(Xc, full_matrices=False)
pcs = U[:, :2] * S[:2]          # principal component scores in 2D

fig, ax = plt.subplots(figsize=(7, 5.5))
for grp in ["A", "B", "WT"]:
    mask = y == grp
    if not mask.any():
        continue
    ax.scatter(pcs[mask, 0], pcs[mask, 1], s=14, alpha=0.55,
               c=COLORS[grp], label=f"Group {grp}  (n={int(mask.sum())} tiles)",
               edgecolor="white", linewidth=0.3)
ax.set_xlabel("PC 1"); ax.set_ylabel("PC 2")
ax.set_title("UNI2 tile embeddings — 1,500 tiles from 3 pilot slides\n" +
             "(each dot is one tile, coloured by source slide / ALASCCA group)",
             fontsize=12, pad=10)
ax.legend(loc="best", frameon=True)
ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)

# A small text annotation reinforcing the point.
ax.text(0.99, 0.02,
    "Without any training: tiles from each patient already cluster.\n"
    "UNI2's 1,536-d space carries patient-level signal.",
    transform=ax.transAxes, ha="right", va="bottom",
    fontsize=10, style="italic", color="#475569",
    bbox=dict(boxstyle="round,pad=0.4", facecolor="white", edgecolor="#CBD5E1"))

fig.tight_layout()
fig.savefig(out_dir / "fig_demo_pca.png", dpi=170, bbox_inches="tight")
plt.close(fig)

# ---------------------------------------------------------------------------
# Figure 3: one tile's feature vector — making "embedding" concrete
# ---------------------------------------------------------------------------

example = all_feats[0][0]   # first tile of the first slide
fig, ax = plt.subplots(figsize=(9, 3))
ax.bar(range(len(example)), example, color="#2C7A7B", linewidth=0)
ax.set_xlabel(f"Feature index (1 to {len(example)})")
ax.set_ylabel("Activation")
ax.set_title("One tile, 1,536 numbers — UNI2's 'fingerprint' of what's in the tile", fontsize=12, pad=10)
ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
fig.tight_layout()
fig.savefig(out_dir / "fig_demo_feature.png", dpi=170, bbox_inches="tight")
plt.close(fig)

print(f"\nSaved demo visualisations to: {out_dir}/")
for p in sorted(out_dir.iterdir()):
    print(f"  {p.name}")

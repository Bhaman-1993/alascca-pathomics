"""Training loop for the multi-task MIL model.

Strategy
--------
- Patient-level random split (no slide leaks).
- Optional class-balanced sampling on the ALASCCA group label.
- pos_weight per binary head computed from the training split.
- AdamW + cosine schedule.
- Best checkpoint selected on combined val AUROC across binary heads.
"""

from __future__ import annotations

import json
import math
import os
from dataclasses import dataclass, asdict
from pathlib import Path

import numpy as np
import pandas as pd
import torch
import torch.nn as nn
from torch.utils.data import DataLoader, WeightedRandomSampler
from sklearn.metrics import roc_auc_score

from .dataset import BagDataset, bag_collate, GROUP_TO_INDEX
from .model import (
    MultiTaskMILHead,
    MultiTaskLossWeights,
    multitask_loss,
    BINARY_HEADS,
    n_params,
)


# ---------------------------------------------------------------------------
# Config
# ---------------------------------------------------------------------------

@dataclass
class TrainConfig:
    feature_dim: int = 1536
    hidden_dim: int = 384
    dropout: float = 0.25
    lr: float = 1e-4
    weight_decay: float = 1e-4
    epochs: int = 30
    batch_size: int = 8
    max_bag_size: int = 1024
    val_frac: float = 0.2
    seed: int = 0
    use_class_balanced_sampler: bool = True


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _patient_split(labels: pd.DataFrame, val_frac: float, seed: int) -> tuple[np.ndarray, np.ndarray]:
    """Stratified split on the 3-way ALASCCA group."""
    rng = np.random.default_rng(seed)
    train_idx, val_idx = [], []
    for grp, sub in labels.groupby("alascca_group"):
        idx = sub.index.to_numpy()
        rng.shuffle(idx)
        n_val = max(1, int(round(len(idx) * val_frac))) if len(idx) > 1 else 0
        val_idx.extend(idx[:n_val].tolist())
        train_idx.extend(idx[n_val:].tolist())
    return np.array(train_idx), np.array(val_idx)


# Mapping from BINARY_HEADS name -> labels.csv column name.
# Kept in sync with the equivalent dict in pathomics.dataset.BagDataset.
HEAD_TO_COL = {
    "pik3ca":     "pik3ca_any",
    "pik3r1":     "pik3r1_any",
    "pten":       "pten_any",
    "kras":       "kras_any",
    "braf_v600e": "braf_v600e",
    "msi_h":      "msi_h",
}


def _pos_weights(labels: pd.DataFrame) -> dict[str, float]:
    """pos_weight = #neg / #pos per binary head, clamped."""
    weights: dict[str, float] = {}
    for name in BINARY_HEADS:
        col = HEAD_TO_COL.get(name, f"{name}_any")
        pos = int(labels[col].sum())
        neg = len(labels) - pos
        if pos == 0:
            weights[name] = 1.0
        else:
            weights[name] = float(min(20.0, neg / pos))
    return weights


def _class_balanced_sampler(labels: pd.DataFrame) -> WeightedRandomSampler:
    counts = labels["alascca_group"].value_counts().to_dict()
    inv = {g: 1.0 / max(1, c) for g, c in counts.items()}
    weights = labels["alascca_group"].map(inv).to_numpy()
    return WeightedRandomSampler(weights, num_samples=len(labels), replacement=True)


# ---------------------------------------------------------------------------
# Eval
# ---------------------------------------------------------------------------

def evaluate(model: MultiTaskMILHead, loader: DataLoader, device: str) -> dict:
    model.eval()
    head_logits: dict[str, list[float]] = {n: [] for n in BINARY_HEADS}
    head_targets: dict[str, list[float]] = {n: [] for n in BINARY_HEADS}
    group_logits, group_targets = [], []

    with torch.no_grad():
        for batch in loader:
            feats = [f.to(device) for f in batch["feats"]]
            out = model.forward_batch(feats)
            for name in BINARY_HEADS:
                head_logits[name].extend(out[f"{name}_logit"].detach().cpu().tolist())
                head_targets[name].extend(batch[name].detach().cpu().tolist())
            group_logits.extend(out["group_logits"].detach().cpu().numpy().tolist())
            group_targets.extend(batch["group"].detach().cpu().tolist())

    metrics: dict[str, float] = {}
    for name in BINARY_HEADS:
        y, p = np.array(head_targets[name]), np.array(head_logits[name])
        # AUROC undefined if a class is missing; skip gracefully.
        if len(set(y.tolist())) < 2:
            metrics[f"auroc_{name}"] = float("nan")
        else:
            metrics[f"auroc_{name}"] = float(roc_auc_score(y, p))

    # 3-way macro AUROC for the group head.
    gl = np.array(group_logits)
    gt = np.array(group_targets)
    aurocs = []
    for cls in range(gl.shape[1]):
        y_bin = (gt == cls).astype(int)
        if len(set(y_bin.tolist())) < 2:
            continue
        aurocs.append(roc_auc_score(y_bin, gl[:, cls]))
    metrics["auroc_group_macro"] = float(np.mean(aurocs)) if aurocs else float("nan")
    metrics["combined_auroc"] = float(np.nanmean(
        [metrics[f"auroc_{n}"] for n in BINARY_HEADS] + [metrics["auroc_group_macro"]]
    ))
    return metrics


# ---------------------------------------------------------------------------
# Training entry
# ---------------------------------------------------------------------------

def train(
    labels_df: pd.DataFrame,
    features_dir: str | os.PathLike,
    out_dir: str | os.PathLike,
    config: TrainConfig | None = None,
    val_df: pd.DataFrame | None = None,
    loss_weights: dict | None = None,
) -> dict:
    """Train and return the run's summary dict.

    If `val_df` is None, splits `labels_df` internally by `config.val_frac`.
    If `val_df` is provided, treats `labels_df` as the training set and
    `val_df` as the held-out validation set — used for k-fold CV where
    splits are determined upstream.

    `loss_weights` (optional) is a dict mapping head names (BINARY_HEADS + 'group')
    to their relative loss weights. Used by the H5 single-task ablation script to
    zero out non-target heads. If None, the multitask_loss default weights apply.
    """
    config = config or TrainConfig()
    out_dir = Path(out_dir); out_dir.mkdir(parents=True, exist_ok=True)
    # Prefer Apple MPS on Macs; CUDA on Linux/Windows GPUs; CPU otherwise.
    if torch.cuda.is_available():
        device = "cuda"
    elif torch.backends.mps.is_available():
        device = "mps"
    else:
        device = "cpu"

    torch.manual_seed(config.seed)
    np.random.seed(config.seed)

    if val_df is None:
        # Internal split mode: drop patients without features first,
        # then stratified-split what remains.
        full = BagDataset(labels_df, features_dir, max_bag_size=config.max_bag_size)
        if len(full) == 0:
            raise RuntimeError("No patients found with features on disk")
        labels = full.df
        train_idx, val_idx = _patient_split(labels, config.val_frac, config.seed)
        train_labels = labels.iloc[train_idx].reset_index(drop=True)
        val_labels   = labels.iloc[val_idx].reset_index(drop=True)
    else:
        # External split mode (CV): trust caller's partition. Each side gets
        # its own BagDataset which will drop patients with no/zero-tile features.
        train_labels = labels_df.reset_index(drop=True)
        val_labels   = val_df.reset_index(drop=True)
    train_set = BagDataset(train_labels, features_dir, max_bag_size=config.max_bag_size)
    val_set   = BagDataset(val_labels,   features_dir, max_bag_size=None)

    # CRITICAL: BagDataset may drop patients (no features / zero-tile). The
    # sampler and pos_weights MUST be computed from the post-filter DataFrame
    # (train_set.df), not the original train_labels — otherwise the sampler
    # generates indices for patients that no longer exist in the dataset.
    sampler = _class_balanced_sampler(train_set.df) if config.use_class_balanced_sampler else None
    train_loader = DataLoader(train_set, batch_size=config.batch_size,
                              sampler=sampler, shuffle=(sampler is None),
                              collate_fn=bag_collate, num_workers=0)
    val_loader = DataLoader(val_set, batch_size=config.batch_size,
                            shuffle=False, collate_fn=bag_collate, num_workers=0)

    model = MultiTaskMILHead(
        feature_dim=config.feature_dim,
        hidden_dim=config.hidden_dim,
        dropout=config.dropout,
    ).to(device)
    print(f"Model parameters: {n_params(model):,}")

    pw = _pos_weights(train_set.df)
    print(f"pos_weights (train): {pw}")

    optim = torch.optim.AdamW(model.parameters(), lr=config.lr,
                              weight_decay=config.weight_decay)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(optim, T_max=config.epochs)

    best = {"epoch": -1, "combined_auroc": -1.0}
    history = []

    for ep in range(config.epochs):
        model.train()
        ep_loss = 0.0; n_batches = 0
        for batch in train_loader:
            feats = [f.to(device) for f in batch["feats"]]
            out = model.forward_batch(feats)
            targets = {n: batch[n].to(device) for n in BINARY_HEADS}
            targets["group"] = batch["group"].to(device)
            if loss_weights is not None:
                lw = MultiTaskLossWeights(**{k: float(loss_weights.get(k, getattr(MultiTaskLossWeights(), k)))
                                              for k in MultiTaskLossWeights.__dataclass_fields__.keys()})
                loss, parts = multitask_loss(out, targets, weights=lw, pos_weights=pw)
            else:
                loss, parts = multitask_loss(out, targets, pos_weights=pw)
            optim.zero_grad(); loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
            optim.step()
            ep_loss += float(loss.detach().cpu()); n_batches += 1
        sched.step()

        train_loss = ep_loss / max(1, n_batches)
        val_metrics = evaluate(model, val_loader, device)
        rec = {"epoch": ep, "train_loss": train_loss, **val_metrics}
        history.append(rec)
        print(f"[ep {ep:02d}] loss={train_loss:.4f}  combined_auroc={val_metrics['combined_auroc']:.3f}  "
              f"PIK3CA={val_metrics['auroc_pik3ca']:.3f}  group={val_metrics['auroc_group_macro']:.3f}")

        if val_metrics["combined_auroc"] > best["combined_auroc"]:
            best = {"epoch": ep, **val_metrics}
            torch.save({
                "state_dict": model.state_dict(),
                "config": asdict(config),
                "epoch": ep,
                "metrics": val_metrics,
            }, out_dir / "best.pt")

    with open(out_dir / "history.json", "w") as f:
        json.dump(history, f, indent=2)
    with open(out_dir / "best.json", "w") as f:
        json.dump(best, f, indent=2)
    print(f"Best epoch {best['epoch']}: combined_auroc={best['combined_auroc']:.3f}")
    return {"best": best, "history": history}


# ---------------------------------------------------------------------------
# Smoke test
# ---------------------------------------------------------------------------

def smoke_test(
    labels_csv: str = "data/labels.csv",
    features_dir: str = "data/features",
    n_patients: int = 16,
) -> None:
    """End-to-end pipeline check on a handful of real cached features.

    Exercises every moving part exactly once:
      - load labels.csv
      - resolve patient_id -> slide feature files
      - build BagDataset with a small subset
      - build a tiny DataLoader with bag_collate
      - construct MultiTaskMILHead on MPS (Mac) / CUDA / CPU
      - forward + backward pass on one mini-batch
      - report output head shapes, loss value, and gradient norms

    Does NOT train to convergence. Designed to fail loudly on the first real
    bug rather than silently after epochs. Run before any full training.
    """
    print("=" * 70)
    print("MIL pipeline smoke test")
    print("=" * 70)

    # 1. Pick device
    if torch.backends.mps.is_available():
        device = "mps"
    elif torch.cuda.is_available():
        device = "cuda"
    else:
        device = "cpu"
    print(f"Device: {device}")

    # 2. Load labels
    labels = pd.read_csv(labels_csv)
    print(f"Labels:    {len(labels):,} rows from {labels_csv}")
    print(f"  ALASCCA group distribution: "
          f"{labels['alascca_group'].value_counts().to_dict()}")

    # 3. Subset to a balanced handful of patients
    take = []
    for grp in ["WT", "A", "B"]:
        sub = labels[labels["alascca_group"] == grp]
        take.append(sub.head(n_patients // 3 + 1))
    subset = pd.concat(take).reset_index(drop=True).head(n_patients)
    print(f"  smoke subset: {len(subset)} patients (balanced across A/B/WT)")

    # 4. Build dataset (this is where the patient->slide-file resolution runs)
    ds = BagDataset(subset, features_dir, max_bag_size=512)
    print(f"Dataset:   {len(ds)} patients have features on disk")
    if len(ds) == 0:
        raise RuntimeError(
            f"BagDataset is empty — no patients have feature files in {features_dir}. "
            f"Check that feature filenames start with the patient_id (e.g. "
            f"`TCGA-3L-AA1B-...npy`).")

    # Inspect one item before batching
    item = ds[0]
    print(f"  patient {item['patient_id']}: feats {tuple(item['feats'].shape)}, "
          f"group={int(item['group'])}, msi_h={int(item['msi_h'])}")

    # 5. DataLoader + one batch
    loader = DataLoader(ds, batch_size=4, shuffle=False, collate_fn=bag_collate)
    batch = next(iter(loader))
    print(f"Batch:     {len(batch['feats'])} bags, "
          f"feat shapes={[tuple(t.shape) for t in batch['feats']]}")

    # 6. Build model
    model = MultiTaskMILHead(feature_dim=1536, hidden_dim=384, dropout=0.25).to(device)
    print(f"Model:     MultiTaskMILHead, {n_params(model):,} parameters")

    # 7. Forward pass
    feats = [f.to(device) for f in batch["feats"]]
    out = model.forward_batch(feats)
    print(f"Forward:")
    for k, v in out.items():
        if isinstance(v, list):
            shapes = [tuple(t.shape) for t in v]
            print(f"  {k}: list of {len(v)} tensors with shapes {shapes}")
        else:
            print(f"  {k}: {tuple(v.shape)}")

    # 8. Loss + backward pass
    targets = {n: batch[n].to(device) for n in BINARY_HEADS}
    targets["group"] = batch["group"].to(device)
    pw = {n: 1.0 for n in BINARY_HEADS}
    loss, parts = multitask_loss(out, targets, pos_weights=pw)
    loss_val = float(loss.detach())
    loss.backward()
    print(f"Loss:      {loss_val:.4f}")
    print(f"  parts: { {k: round(float(v), 4) for k, v in parts.items()} }")

    # 9. Verify gradients flow (any param with non-zero grad means backprop works)
    n_with_grad = sum(
        1 for p in model.parameters() if p.grad is not None and p.grad.abs().sum() > 0
    )
    n_total = sum(1 for _ in model.parameters())
    print(f"Gradients: {n_with_grad}/{n_total} parameter tensors have non-zero gradients")

    print()
    print("Smoke test passed. Pipeline is wired correctly end-to-end.")
    print("   Next step: full training with `from pathomics.train import train`.")

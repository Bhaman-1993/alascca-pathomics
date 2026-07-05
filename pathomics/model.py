"""Attention-based Multiple Instance Learning with multi-task heads.

Architecture
------------
    bag_of_tile_features (N, D)
        │
        ├─► gated attention (Ilse 2018)  ──► attention weights a (N,)
        │
        ├─► slide embedding s = Σ aᵢ · feat_proj(featᵢ)  (D')
        │
        └─► heads:
              binary heads: PIK3CA, PIK3R1, PTEN, KRAS, BRAF V600E
              3-way head:   ALASCCA group {WT, A, B}

The composite loss is a weighted sum of per-head BCE losses plus the
3-way cross-entropy. Weights default to compensate for label imbalance.

Reference: Ilse, Tomczak & Welling (2018) — "Attention-based Deep MIL".
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable

import torch
import torch.nn as nn
import torch.nn.functional as F


# ---------------------------------------------------------------------------
# Multi-task config
# ---------------------------------------------------------------------------

# Binary head names. Ordering is fixed — downstream code (alascca.py) relies
# on it. Add more here if you train more aux heads.
#
# msi_h is included as a confounding-control auxiliary head per study protocol
# v0.2 §8.7. The Kather Lancet Digital Health 2025 paper showed that CRC
# mutation prediction AUCs collapse within MSS once MSI morphology is
# controlled for. Including MSI-H as an explicit head lets the model use it
# up directly rather than smuggle it through the PI3K-pathway heads, and
# enables MSI-stratified evaluation.
BINARY_HEADS: tuple[str, ...] = (
    "pik3ca", "pik3r1", "pten", "kras", "braf_v600e", "msi_h",
)
N_GROUP_CLASSES: int = 3   # {WT, A, B}


# ---------------------------------------------------------------------------
# Gated attention
# ---------------------------------------------------------------------------

class GatedAttention(nn.Module):
    """Gated-attention scorer from Ilse et al. (2018), eq. 9."""

    def __init__(self, in_dim: int, hidden_dim: int = 384, dropout: float = 0.25):
        super().__init__()
        self.U = nn.Linear(in_dim, hidden_dim)
        self.V = nn.Linear(in_dim, hidden_dim)
        self.w = nn.Linear(hidden_dim, 1)
        self.dropout = nn.Dropout(dropout)

    def forward(self, h: torch.Tensor) -> torch.Tensor:
        """h: (N, D) tile features → α: (N,) attention weights summing to 1."""
        u = torch.tanh(self.U(h))
        v = torch.sigmoid(self.V(h))
        scores = self.w(self.dropout(u * v)).squeeze(-1)   # (N,)
        return F.softmax(scores, dim=0)


# ---------------------------------------------------------------------------
# MIL trunk
# ---------------------------------------------------------------------------

class GatedAttentionMIL(nn.Module):
    """Project tile features, score with gated attention, return slide embedding.

    Parameters
    ----------
    feature_dim
        Dimensionality of the input tile features. Default 1536 = UNI2 ViT-H/14.
    hidden_dim
        Dimensionality of the attention hidden space and projected feats.
    dropout
        Dropout in the attention scorer.
    """

    def __init__(self,
                 feature_dim: int = 1536,
                 hidden_dim: int = 384,
                 dropout: float = 0.25):
        super().__init__()
        self.feature_dim = feature_dim
        self.hidden_dim = hidden_dim
        self.feat_proj = nn.Sequential(
            nn.Linear(feature_dim, hidden_dim),
            nn.GELU(),
            nn.Dropout(dropout),
        )
        self.attn = GatedAttention(feature_dim, hidden_dim, dropout)

    def forward(self, h: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
        """h: (N, D) → (slide_emb (hidden_dim,), attn (N,))."""
        alpha = self.attn(h)                      # (N,)
        z = self.feat_proj(h)                     # (N, hidden_dim)
        slide_emb = (alpha.unsqueeze(-1) * z).sum(dim=0)   # (hidden_dim,)
        return slide_emb, alpha


# ---------------------------------------------------------------------------
# Multi-task head
# ---------------------------------------------------------------------------

class MultiTaskMILHead(nn.Module):
    """Wraps GatedAttentionMIL with binary heads + ALASCCA group head."""

    def __init__(self,
                 feature_dim: int = 1536,
                 hidden_dim: int = 384,
                 dropout: float = 0.25,
                 binary_heads: Iterable[str] = BINARY_HEADS,
                 n_group_classes: int = N_GROUP_CLASSES):
        super().__init__()
        self.trunk = GatedAttentionMIL(feature_dim, hidden_dim, dropout)
        self.binary_heads = tuple(binary_heads)
        self.heads = nn.ModuleDict({
            name: nn.Linear(hidden_dim, 1) for name in self.binary_heads
        })
        self.group_head = nn.Linear(hidden_dim, n_group_classes)

    def forward(self, h: torch.Tensor) -> dict:
        """Process a single bag.

        Returns dict with keys:
          slide_emb, attn,
          {head}_logit  (scalar tensor) for each binary head,
          group_logits  (n_group_classes,)
        """
        slide_emb, alpha = self.trunk(h)
        out: dict[str, torch.Tensor] = {"slide_emb": slide_emb, "attn": alpha}
        for name, head in self.heads.items():
            out[f"{name}_logit"] = head(slide_emb).squeeze(-1)
        out["group_logits"] = self.group_head(slide_emb)
        return out

    def forward_batch(self, bags: list[torch.Tensor]) -> dict:
        """Process a list of variable-length bags and stack the head outputs."""
        slide_embs, attns = [], []
        for h in bags:
            emb, alpha = self.trunk(h)
            slide_embs.append(emb); attns.append(alpha)
        slide_embs_t = torch.stack(slide_embs, dim=0)        # (B, hidden)
        out = {"slide_emb": slide_embs_t, "attn": attns}
        for name, head in self.heads.items():
            out[f"{name}_logit"] = head(slide_embs_t).squeeze(-1)  # (B,)
        out["group_logits"] = self.group_head(slide_embs_t)        # (B, 3)
        return out


# ---------------------------------------------------------------------------
# Composite loss
# ---------------------------------------------------------------------------

@dataclass
class MultiTaskLossWeights:
    """Defaults are gentle — tune on validation. Higher weight on the group
    head reflects its clinical importance for ALASCCA. MSI weight matches
    the other auxiliary heads; it is included primarily as a confounding
    control (see model.py BINARY_HEADS comment and protocol §8.7)."""

    pik3ca: float = 1.0
    pik3r1: float = 0.5
    pten: float = 0.5
    kras: float = 0.5
    braf_v600e: float = 0.5
    msi_h: float = 0.5
    group: float = 1.5


def multitask_loss(
    out: dict,
    targets: dict,
    *,
    weights: MultiTaskLossWeights | None = None,
    pos_weights: dict[str, float] | None = None,
) -> tuple[torch.Tensor, dict[str, float]]:
    """Composite multi-task loss.

    Parameters
    ----------
    out
        forward_batch() output.
    targets
        dict with keys: pik3ca, pik3r1, pten, kras, braf_v600e, msi_h
        each (B,) float tensor in {0, 1}; plus group  (B,) long tensor in {0,1,2}.
    weights
        Per-head weighting. See MultiTaskLossWeights.
    pos_weights
        Optional pos_weight (for class imbalance) per binary head.

    Returns
    -------
    total_loss, per_head_losses dict
    """
    weights = weights or MultiTaskLossWeights()
    pos_weights = pos_weights or {}

    parts: dict[str, torch.Tensor] = {}
    for name in BINARY_HEADS:
        logits = out[f"{name}_logit"]
        target = targets[name].float().to(logits.device)
        pw = pos_weights.get(name)
        pw_t = torch.tensor(pw, device=logits.device) if pw is not None else None
        parts[name] = F.binary_cross_entropy_with_logits(
            logits, target, pos_weight=pw_t,
        )

    group_logits = out["group_logits"]
    group_target = targets["group"].long().to(group_logits.device)
    parts["group"] = F.cross_entropy(group_logits, group_target)

    total = (
        weights.pik3ca     * parts["pik3ca"]
        + weights.pik3r1   * parts["pik3r1"]
        + weights.pten     * parts["pten"]
        + weights.kras     * parts["kras"]
        + weights.braf_v600e * parts["braf_v600e"]
        + weights.msi_h    * parts["msi_h"]
        + weights.group    * parts["group"]
    )
    return total, {k: float(v.detach().cpu().item()) for k, v in parts.items()}


# ---------------------------------------------------------------------------
# Convenience
# ---------------------------------------------------------------------------

def n_params(module: nn.Module, trainable_only: bool = True) -> int:
    return sum(p.numel() for p in module.parameters() if (not trainable_only or p.requires_grad))

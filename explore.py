"""Exploratory data analysis + Table 1 from data/labels.csv.

Run after make_labels.py:

    python explore.py

Produces in data/eda/:
  - table1.csv                  cohort description (ALASCCA group × gene)
  - fig_group_breakdown.png     ALASCCA group counts
  - fig_gene_prevalence.png     per-gene mutation prevalence
  - fig_gene_overlap.png        co-occurrence heatmap (binary genes)
  - fig_hotspot_codons.png      PIK3CA hotspot codon distribution (from data/maf.tsv)
  - eda_summary.txt             plain-text headlines for the manuscript / meeting

Reusable for the Table 1 of the manuscript, and useful to walk through in
the AI-team meeting if they ask "show me what the cohort actually looks like".
"""

import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ---------------------------------------------------------------------------
# Load
# ---------------------------------------------------------------------------

labels = pd.read_csv("data/labels.csv")
maf = pd.read_csv("data/maf.tsv", sep="\t") if Path("data/maf.tsv").exists() else None

out_dir = Path("data/eda"); out_dir.mkdir(parents=True, exist_ok=True)

GENE_COLS = ["pik3ca_any", "pik3r1_any", "pten_any", "kras_any", "braf_v600e"]
GENE_LABEL = {
    "pik3ca_any":  "PIK3CA",
    "pik3r1_any":  "PIK3R1",
    "pten_any":    "PTEN",
    "kras_any":    "KRAS",
    "braf_v600e":  "BRAF V600E",
}

# Consistent colour scheme — Group A pink, Group B purple, WT grey.
COL = {"A": "#E07A8A", "B": "#7A6BBF", "WT": "#9CA3AF"}

n = len(labels)

# ---------------------------------------------------------------------------
# Table 1: cohort description
# ---------------------------------------------------------------------------

rows = []
rows.append({"row": "Total patients (slides + MAF cohort)",
             "A": (labels.alascca_group == "A").sum(),
             "B": (labels.alascca_group == "B").sum(),
             "WT": (labels.alascca_group == "WT").sum(),
             "total": n})

for col in GENE_COLS:
    rows.append({
        "row": f"{GENE_LABEL[col]} positive",
        "A":  int(labels.loc[labels.alascca_group == "A", col].sum()),
        "B":  int(labels.loc[labels.alascca_group == "B", col].sum()),
        "WT": int(labels.loc[labels.alascca_group == "WT", col].sum()),
        "total": int(labels[col].sum()),
    })

# ALASCCA-eligibility row
eligible = labels.alascca_group.isin(["A", "B"])
rows.append({"row": "ALASCCA-eligible (A + B)",
             "A": int((labels.alascca_group == "A").sum()),
             "B": int((labels.alascca_group == "B").sum()),
             "WT": 0,
             "total": int(eligible.sum())})

t1 = pd.DataFrame(rows)
t1["A (%)"]  = (100 * t1["A"]  / n).round(1)
t1["B (%)"]  = (100 * t1["B"]  / n).round(1)
t1["WT (%)"] = (100 * t1["WT"] / n).round(1)
t1["total (%)"] = (100 * t1["total"] / n).round(1)
t1.to_csv(out_dir / "table1.csv", index=False)

print("=== Table 1 ===")
print(t1.to_string(index=False))
print()

# ---------------------------------------------------------------------------
# Figure 1: ALASCCA group breakdown
# ---------------------------------------------------------------------------

groups = ["A", "B", "WT"]
counts = [int((labels.alascca_group == g).sum()) for g in groups]

fig, ax = plt.subplots(figsize=(6, 4))
bars = ax.bar(groups, counts, color=[COL[g] for g in groups], edgecolor="white", linewidth=1.5)
for b, c in zip(bars, counts):
    ax.text(b.get_x() + b.get_width()/2, c + n*0.01, f"{c}\n({100*c/n:.1f}%)",
            ha="center", va="bottom", fontsize=11)
ax.set_ylabel("Patients")
ax.set_xlabel("ALASCCA group")
ax.set_title(f"ALASCCA group distribution, TCGA-COAD/READ (n = {n})", pad=15)
ax.set_ylim(0, max(counts) * 1.15)
ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
fig.tight_layout(); fig.savefig(out_dir / "fig_group_breakdown.png", dpi=180); plt.close(fig)

# ---------------------------------------------------------------------------
# Figure 2: per-gene prevalence
# ---------------------------------------------------------------------------

prev = pd.Series({GENE_LABEL[c]: 100 * labels[c].mean() for c in GENE_COLS}).sort_values(ascending=True)

fig, ax = plt.subplots(figsize=(7, 4))
ax.barh(prev.index, prev.values, color="#2C5F6F", edgecolor="white")
for i, (gene, v) in enumerate(prev.items()):
    n_pos = int(labels[[c for c, lbl in GENE_LABEL.items() if lbl == gene][0]].sum())
    ax.text(v + 0.5, i, f"{v:.1f}%  (n = {n_pos})", va="center", fontsize=10)
ax.set_xlabel("Prevalence (%)")
ax.set_title(f"Per-gene mutation prevalence, TCGA-COAD/READ (n = {n})", pad=15)
ax.set_xlim(0, prev.max() * 1.30)
ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
fig.tight_layout(); fig.savefig(out_dir / "fig_gene_prevalence.png", dpi=180); plt.close(fig)

# ---------------------------------------------------------------------------
# Figure 3: gene co-occurrence heatmap
# ---------------------------------------------------------------------------

genes_pretty = [GENE_LABEL[c] for c in GENE_COLS]
M = np.zeros((len(GENE_COLS), len(GENE_COLS)), dtype=int)
for i, ci in enumerate(GENE_COLS):
    for j, cj in enumerate(GENE_COLS):
        M[i, j] = int(((labels[ci] == 1) & (labels[cj] == 1)).sum())

fig, ax = plt.subplots(figsize=(6.5, 5.2))
im = ax.imshow(M, cmap="Blues")
ax.set_xticks(range(len(GENE_COLS))); ax.set_xticklabels(genes_pretty, rotation=30, ha="right")
ax.set_yticks(range(len(GENE_COLS))); ax.set_yticklabels(genes_pretty)
vmax = M.max()
for i in range(len(GENE_COLS)):
    for j in range(len(GENE_COLS)):
        col = "white" if M[i, j] > vmax * 0.55 else "#1E293B"
        ax.text(j, i, str(M[i, j]), ha="center", va="center", color=col, fontsize=11)
ax.set_title("Gene co-occurrence (patient counts)", pad=15)
fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label="patients")
fig.tight_layout(); fig.savefig(out_dir / "fig_gene_overlap.png", dpi=180); plt.close(fig)

# ---------------------------------------------------------------------------
# Figure 4: PIK3CA hotspot codon distribution (from the MAF)
# ---------------------------------------------------------------------------

if maf is not None and "Hugo_Symbol" in maf.columns and "HGVSp_Short" in maf.columns:
    import re
    pik3ca = maf[maf["Hugo_Symbol"] == "PIK3CA"].copy()
    def codon_of(s):
        if not isinstance(s, str): return None
        m = re.match(r"^p\.[A-Z\*](\d+)", s.strip())
        return int(m.group(1)) if m else None
    pik3ca["codon"] = pik3ca["HGVSp_Short"].map(codon_of)
    hotspot_codons = [542, 545, 546, 1043, 1047, 1049]
    counts_h = {c: int((pik3ca["codon"] == c).sum()) for c in hotspot_codons}
    other = int(pik3ca["codon"].notna().sum() - sum(counts_h.values()))

    labels_h = [f"E542 (helical)", "E545 (helical)", "Q546 (helical)",
                "M1043 (kinase)", "H1047 (kinase)", "G1049 (kinase)", "non-hotspot"]
    vals_h = [counts_h[c] for c in hotspot_codons] + [other]
    colors_h = ["#E07A8A"] * 3 + ["#A85A6E"] * 3 + ["#9CA3AF"]

    fig, ax = plt.subplots(figsize=(8, 4.5))
    bars = ax.bar(labels_h, vals_h, color=colors_h, edgecolor="white")
    for b, v in zip(bars, vals_h):
        ax.text(b.get_x() + b.get_width()/2, v + max(vals_h)*0.02, str(v),
                ha="center", va="bottom", fontsize=10)
    ax.set_ylabel("PIK3CA-mutated patients")
    ax.set_title("PIK3CA codon distribution: helical (exon 9), kinase (exon 20), and non-hotspot", pad=12)
    plt.setp(ax.get_xticklabels(), rotation=20, ha="right")
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    fig.tight_layout(); fig.savefig(out_dir / "fig_hotspot_codons.png", dpi=180); plt.close(fig)
    print(f"PIK3CA hotspot breakdown: {dict(zip(labels_h, vals_h))}\n")

# ---------------------------------------------------------------------------
# Plain-text headlines for the manuscript / meeting
# ---------------------------------------------------------------------------

a = int((labels.alascca_group == "A").sum())
b = int((labels.alascca_group == "B").sum())
wt = int((labels.alascca_group == "WT").sum())
elig = a + b
pa = labels.pik3ca_any.sum()
pr = labels.pik3r1_any.sum()
pt = labels.pten_any.sum()
kr = labels.kras_any.sum()
br = labels.braf_v600e.sum()

summary = f"""COHORT — TCGA-COAD/READ pooled
  Patients:              {n}
  Group A (hotspot):     {a}  ({100*a/n:.1f}%)
  Group B (PI3K-other):  {b}  ({100*b/n:.1f}%)
  Wild-type:             {wt} ({100*wt/n:.1f}%)
  ALASCCA-eligible:      {elig} ({100*elig/n:.1f}%)  <-- vs trial reported ~30%

PER-GENE POSITIVITY
  PIK3CA (any):          {pa}  ({100*pa/n:.1f}%)
  PIK3R1:                {pr}  ({100*pr/n:.1f}%)   [sparse - feasibility H3]
  PTEN:                  {pt}  ({100*pt/n:.1f}%)   [sparse - feasibility H4]
  KRAS:                  {kr}  ({100*kr/n:.1f}%)
  BRAF V600E:            {br}  ({100*br/n:.1f}%)

PER-FOLD (5-fold CV on training cohort, ~80% of total)
  Train per fold:        ~{int(0.8*n)}
  Group A positives:     ~{int(0.8*a)}
  Group B positives:     ~{int(0.8*b)}
  PIK3R1 positives:      ~{int(0.8*pr)}   <-- at lower bound of AUC feasibility
  PTEN positives:        ~{int(0.8*pt)}   <-- at lower bound of AUC feasibility
"""
print(summary)
(out_dir / "eda_summary.txt").write_text(summary)

print(f"All outputs saved to: data/eda/")
for p in sorted(out_dir.iterdir()):
    print(f"  {p.name}")

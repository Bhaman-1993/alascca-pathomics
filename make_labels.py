"""Generate ALASCCA cohort labels from the fetched TCGA data.

Run this AFTER scripts/01_fetch_tcga.py has written data/maf.tsv and
data/slides_manifest.tsv:

    python make_labels.py

Writes data/labels.csv and prints the ALASCCA group breakdown.
"""

import pandas as pd
from pathomics.labels import label_cohort_from_maf

maf = pd.read_csv("data/maf.tsv", sep="\t")
slides = pd.read_csv("data/slides_manifest.tsv", sep="\t")
slide_patients = slides["patient_id"].dropna().unique().tolist()

labels = label_cohort_from_maf(maf, extra_patients=slide_patients)
labels.to_csv("data/labels.csv", index=False)

print("Total patients:", len(labels))
print()
print("ALASCCA groups:")
print(labels["alascca_group"].value_counts())
print()
print("Per-gene positivity:")
print(labels[["pik3ca_any", "pik3r1_any", "pten_any", "kras_any", "braf_v600e"]].sum())
print()
print("ALASCCA-eligible (A + B):",
      int((labels["alascca_group"] != "WT").sum()),
      f"({100 * (labels['alascca_group'] != 'WT').mean():.1f}% of cohort)")
print()
print("Saved -> data/labels.csv")

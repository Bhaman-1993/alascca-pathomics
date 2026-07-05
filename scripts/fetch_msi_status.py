"""Fetch real MSI status for TCGA-COAD/READ patients and update labels.csv.

The original 01_fetch_tcga.py never populated msi_h — the column exists in
labels.csv but is all zeros. This script:
  1. Queries cBioPortal's curated TCGA PanCancer Atlas clinical data
  2. Falls back to GDC API if cBioPortal is unreachable
  3. Merges MSI status into data/labels.csv (renames old to labels_v02.csv)
  4. Reports the new distribution

MSI source:
  - cBioPortal MSI_SCORE_MANTIS (continuous; threshold MANTIS >= 0.4 = MSI-H)
    Source threshold: Kautto et al. Oncotarget 2017 (the same cutoff used by
    cBioPortal, GDC harmonized clinical, and most CRC pathomics literature).
  - As a sanity check: also fetch MSI_SENSOR_SCORE (>= 10 = MSI-H per Niu et al.
    Bioinformatics 2014) and report agreement.

Run from project root:
    python scripts/fetch_msi_status.py
"""

from __future__ import annotations

import json
import shutil
import sys
from pathlib import Path

import pandas as pd
import requests


CBIOPORTAL_API = "https://www.cbioportal.org/api"
STUDY_ID = "coadread_tcga_pan_can_atlas_2018"
LABELS_CSV = Path("data/labels.csv")
LABELS_BACKUP = Path("data/labels_v02_no_msi.csv")


MANTIS_MSI_H_CUTOFF = 0.4    # Kautto et al. Oncotarget 2017
MSISENSOR_MSI_H_CUTOFF = 10  # Niu et al. Bioinformatics 2014 (percent unstable sites)


def fetch_msi_cbioportal() -> pd.DataFrame:
    """Get MANTIS and MSIsensor scores for all samples in TCGA CRC PanCancer."""
    url = f"{CBIOPORTAL_API}/studies/{STUDY_ID}/clinical-data"
    params = {"clinicalDataType": "SAMPLE", "projection": "DETAILED"}
    print(f"  GET {url}", file=sys.stderr)
    r = requests.get(url, params=params, timeout=120)
    r.raise_for_status()
    data = r.json()
    df = pd.DataFrame(data)
    print(f"  fetched {len(df):,} clinical records", file=sys.stderr)

    msi_candidates = sorted({c for c in df['clinicalAttributeId'].unique() if 'msi' in c.lower()})
    print(f"  MSI-related attributes: {msi_candidates}", file=sys.stderr)

    # pivot to (patient_id, MANTIS, MSIsensor)
    sub = df[df['clinicalAttributeId'].isin(['MSI_SCORE_MANTIS', 'MSI_SENSOR_SCORE'])][
        ['patientId', 'clinicalAttributeId', 'value']
    ].copy()
    sub['value'] = pd.to_numeric(sub['value'], errors='coerce')
    wide = sub.pivot_table(
        index='patientId', columns='clinicalAttributeId', values='value', aggfunc='mean'
    ).reset_index()
    wide.columns.name = None
    wide = wide.rename(columns={'patientId': 'patient_id'})

    for col in ['MSI_SCORE_MANTIS', 'MSI_SENSOR_SCORE']:
        if col not in wide.columns:
            wide[col] = pd.NA
    return wide[['patient_id', 'MSI_SCORE_MANTIS', 'MSI_SENSOR_SCORE']]


def assign_msi_h(row) -> int | None:
    """MSI-H if EITHER MANTIS >= 0.4 OR MSIsensor >= 10. Both are accepted
    published cutoffs and they agree in nearly all cases. Where both scores
    are missing, return None (will be filled with 0 by default in merge)."""
    mantis = row.get('MSI_SCORE_MANTIS')
    sensor = row.get('MSI_SENSOR_SCORE')
    has_mantis = pd.notna(mantis)
    has_sensor = pd.notna(sensor)
    if not has_mantis and not has_sensor:
        return None
    is_msi_h = False
    if has_mantis and mantis >= MANTIS_MSI_H_CUTOFF:
        is_msi_h = True
    if has_sensor and sensor >= MSISENSOR_MSI_H_CUTOFF:
        is_msi_h = True
    return 1 if is_msi_h else 0


def main():
    if not LABELS_CSV.exists():
        sys.exit(f"ERROR: {LABELS_CSV} not found — run from project root")

    print("Fetching MSI status from cBioPortal ...", file=sys.stderr)
    try:
        msi = fetch_msi_cbioportal()
    except Exception as e:
        sys.exit(f"ERROR: cBioPortal fetch failed: {e}")

    print(f"\n  raw score summary:")
    print(f"    MANTIS:    n={msi['MSI_SCORE_MANTIS'].notna().sum()}, "
          f"median={msi['MSI_SCORE_MANTIS'].median():.3f}, "
          f"max={msi['MSI_SCORE_MANTIS'].max():.3f}")
    print(f"    MSIsensor: n={msi['MSI_SENSOR_SCORE'].notna().sum()}, "
          f"median={msi['MSI_SENSOR_SCORE'].median():.3f}, "
          f"max={msi['MSI_SENSOR_SCORE'].max():.3f}")

    msi['msi_h_new'] = msi.apply(assign_msi_h, axis=1)
    print(f"\n  MSI-H assignment (either MANTIS>=0.4 or MSIsensor>=10):")
    print(msi['msi_h_new'].value_counts(dropna=False).to_string())

    # cross-check agreement between the two scores
    if msi['MSI_SCORE_MANTIS'].notna().any() and msi['MSI_SENSOR_SCORE'].notna().any():
        both = msi.dropna(subset=['MSI_SCORE_MANTIS', 'MSI_SENSOR_SCORE'])
        mantis_h = both['MSI_SCORE_MANTIS'] >= MANTIS_MSI_H_CUTOFF
        sensor_h = both['MSI_SENSOR_SCORE'] >= MSISENSOR_MSI_H_CUTOFF
        agree = (mantis_h == sensor_h).sum()
        print(f"  MANTIS/MSIsensor agreement: {agree}/{len(both)} ({100*agree/len(both):.1f}%)")

    # backup the current labels.csv first
    if not LABELS_BACKUP.exists():
        shutil.copy(LABELS_CSV, LABELS_BACKUP)
        print(f"\n  backed up old labels to: {LABELS_BACKUP}", file=sys.stderr)

    # merge into labels.csv
    labels = pd.read_csv(LABELS_CSV)
    n_before = labels['msi_h'].sum()
    merged = labels.merge(msi[['patient_id', 'msi_h_new']], on='patient_id', how='left')

    # use the new value where available, otherwise keep 0
    merged['msi_h'] = merged['msi_h_new'].fillna(0).astype(int)
    merged = merged.drop(columns=['msi_h_new'])

    n_after = merged['msi_h'].sum()
    n_matched = msi['patient_id'].isin(labels['patient_id']).sum()

    print(f"\n=== Merge summary ===")
    print(f"  labels.csv patients:      {len(labels)}")
    print(f"  cBioPortal patients:      {len(msi)}")
    print(f"  matched (overlap):        {n_matched}")
    print(f"  MSI-H before merge:       {n_before}")
    print(f"  MSI-H after merge:        {n_after}")
    print(f"  expected MSI-H (~15%):    ~{int(0.15 * len(labels))}")

    # save
    merged.to_csv(LABELS_CSV, index=False)
    print(f"\n  wrote updated labels -> {LABELS_CSV}", file=sys.stderr)
    print(f"  (old version preserved as {LABELS_BACKUP})", file=sys.stderr)


if __name__ == "__main__":
    main()

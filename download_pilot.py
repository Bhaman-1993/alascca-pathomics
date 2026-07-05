"""Download a small PILOT set of TCGA slides for pipeline validation.

Picks a representative mix of patients from data/labels.csv (one Group A,
one Group B, one wild-type by default), looks up their diagnostic slide
file_ids in data/slides_manifest.tsv, and downloads the SVS files from the
OPEN GDC data API to data/slides/. No authentication needed.

Usage:
    python download_pilot.py          # 3 slides (A, B, WT)
    python download_pilot.py 5        # 5 slides

These slides are large (~0.5-2 GB each); 3 slides is ~2-5 GB and takes a
few minutes. This is only to validate the tiling + feature pipeline before
scaling to the full cohort on a cloud GPU.
"""

import sys
from pathlib import Path

import pandas as pd
import requests

N = int(sys.argv[1]) if len(sys.argv) > 1 else 3

labels = pd.read_csv("data/labels.csv")
slides = pd.read_csv("data/slides_manifest.tsv", sep="\t")
group_of = dict(zip(labels["patient_id"], labels["alascca_group"]))

# Pick a representative mix: one from each group first, then fill to N.
picks = []
chosen = set()
for grp in ["A", "B", "WT"]:
    for pid in labels[labels["alascca_group"] == grp]["patient_id"]:
        m = slides[slides["patient_id"] == pid]
        if len(m) and pid not in chosen:
            picks.append(m.iloc[0]); chosen.add(pid)
            break
# Fill remaining slots from any patients not yet chosen.
for _, row in slides.iterrows():
    if len(picks) >= N:
        break
    if row["patient_id"] not in chosen:
        picks.append(row); chosen.add(row["patient_id"])
picks = picks[:N]

out = Path("data/slides"); out.mkdir(parents=True, exist_ok=True)

print(f"Downloading {len(picks)} pilot slides to data/slides/ ...\n")
for row in picks:
    pid = row["patient_id"]
    grp = group_of.get(pid, "?")
    fid = row["file_id"]
    fname = row["file_name"]
    dest = out / fname
    if dest.exists():
        print(f"  skip {pid} (Group {grp}) - already downloaded")
        continue
    url = f"https://api.gdc.cancer.gov/data/{fid}"
    print(f"  {pid} (Group {grp}) -> {fname}")
    with requests.get(url, stream=True, timeout=600) as r:
        r.raise_for_status()
        total = int(r.headers.get("content-length", 0))
        got = 0
        with open(dest, "wb") as f:
            for chunk in r.iter_content(chunk_size=1 << 20):
                f.write(chunk)
                got += len(chunk)
                if total:
                    print(f"\r    {got/1e6:6.0f} / {total/1e6:.0f} MB "
                          f"({100*got/total:3.0f}%)", end="", flush=True)
        print(f"\r    done: {dest.stat().st_size/1e6:.0f} MB" + " " * 10)

print(f"\nPilot set ready in data/slides/:")
for row in picks:
    pid = row["patient_id"]
    print(f"  {pid}  Group {group_of.get(pid,'?')}  {row['file_name']}")

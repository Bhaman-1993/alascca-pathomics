#!/usr/bin/env python3
"""Fetch TCGA-COAD/READ slide manifest + somatic mutation MAF from the GDC.

The GDC `/files` endpoint is open (no auth) for non-controlled metadata and
the open MC3 / Mutect2 MAF; controlled-access slide downloads need a GDC
token. This script writes:
    out/slides_manifest.tsv       (file_id, file_name, case_id, project, ...)
    out/maf.tsv                   (filtered to PIK3CA / PIK3R1 / PTEN / KRAS / BRAF)

To actually download the SVS slides, point gdc-client at the manifest:
    gdc-client download -m out/slides_manifest.tsv -d data/slides

Usage:
    python scripts/01_fetch_tcga.py --out data/

References:
    https://docs.gdc.cancer.gov/API/Users_Guide/Search_and_Retrieval/
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import requests
import pandas as pd


GDC_FILES_ENDPOINT = "https://api.gdc.cancer.gov/files"
PROJECTS = ["TCGA-COAD", "TCGA-READ"]
GENES_OF_INTEREST = ["PIK3CA", "PIK3R1", "PTEN", "KRAS", "BRAF"]


def _gdc_post(endpoint: str, body: dict) -> dict:
    r = requests.post(endpoint, json=body, timeout=120)
    r.raise_for_status()
    return r.json()


def fetch_slide_manifest(projects: list[str]) -> pd.DataFrame:
    """Diagnostic FFPE H&E slides only — those are the ones with H&E content."""
    filt = {
        "op": "and",
        "content": [
            {"op": "in", "content": {"field": "cases.project.project_id", "value": projects}},
            {"op": "in", "content": {"field": "data_type", "value": ["Slide Image"]}},
            {"op": "in", "content": {"field": "data_format", "value": ["SVS"]}},
            {"op": "in", "content": {"field": "experimental_strategy", "value": ["Diagnostic Slide"]}},
        ],
    }
    fields = [
        "file_id", "file_name", "file_size", "md5sum",
        "cases.case_id", "cases.submitter_id", "cases.project.project_id",
    ]
    body = {
        "filters": filt,
        "fields": ",".join(fields),
        "format": "JSON",
        "size": "20000",
    }
    data = _gdc_post(GDC_FILES_ENDPOINT, body)
    hits = data["data"]["hits"]
    rows = []
    for h in hits:
        case = h.get("cases", [{}])[0]
        rows.append({
            "file_id": h["file_id"],
            "file_name": h["file_name"],
            "file_size": h.get("file_size"),
            "md5": h.get("md5sum"),
            "patient_id": case.get("submitter_id"),
            "case_id": case.get("case_id"),
            "project": case.get("project", {}).get("project_id"),
        })
    return pd.DataFrame(rows)


GDC_SSM_OCCURRENCES_ENDPOINT = "https://api.gdc.cancer.gov/ssm_occurrences"

# SO/VEP consequence term -> MAF Variant_Classification.
# Only the coding-relevant terms matter for our labelling; anything not in
# this map passes through as its raw string and is filtered out downstream
# (it won't match DELETERIOUS_VARIANT_CLASSES in labels.py).
_CONSEQUENCE_TO_VARCLASS = {
    "missense_variant":          "Missense_Mutation",
    "stop_gained":               "Nonsense_Mutation",
    "stop_lost":                 "Nonstop_Mutation",
    "frameshift_variant":        "Frame_Shift_Del",   # del/ins indistinguishable from consequence alone
    "inframe_deletion":          "In_Frame_Del",
    "inframe_insertion":         "In_Frame_Ins",
    "splice_acceptor_variant":   "Splice_Site",
    "splice_donor_variant":      "Splice_Site",
    "splice_region_variant":     "Splice_Region",
    "start_lost":                "Translation_Start_Site",
    "synonymous_variant":        "Silent",
    "stop_retained_variant":     "Silent",
    "5_prime_UTR_variant":       "5'UTR",
    "3_prime_UTR_variant":       "3'UTR",
    "intron_variant":            "Intron",
}


def fetch_open_maf(projects: list[str]) -> pd.DataFrame:
    """Fetch every somatic mutation in the genes of interest via the GDC
    ssm_occurrences API — the canonical OPEN way to get cohort-wide mutation
    calls without controlled-access MAF downloads.

    Returns a MAF-like dataframe with exactly the columns labels.py needs:
        Tumor_Sample_Barcode, Hugo_Symbol, HGVSp_Short,
        Variant_Classification, Mutation_Status
    """
    filt = {
        "op": "and",
        "content": [
            {"op": "in", "content": {"field": "case.project.project_id", "value": projects}},
            {"op": "in", "content": {
                "field": "ssm.consequence.transcript.gene.symbol",
                "value": GENES_OF_INTEREST}},
        ],
    }
    fields = ",".join([
        "case.submitter_id",
        "ssm.consequence.transcript.gene.symbol",
        "ssm.consequence.transcript.aa_change",
        "ssm.consequence.transcript.consequence_type",
        "ssm.consequence.transcript.is_canonical",
    ])

    rows: list[dict] = []
    page_size = 5000
    frm = 0
    while True:
        body = {
            "filters": filt,
            "fields": fields,
            "format": "JSON",
            "size": str(page_size),
            "from": str(frm),
        }
        print(f"  fetching mutations via ssm_occurrences (from={frm}) ...", file=sys.stderr)
        data = _gdc_post(GDC_SSM_OCCURRENCES_ENDPOINT, body)
        hits = data["data"]["hits"]
        if not hits:
            break

        for h in hits:
            patient = h.get("case", {}).get("submitter_id")
            ssm = h.get("ssm", {}) or {}
            consequences = ssm.get("consequence", []) or []

            # Pick, per gene of interest, the canonical consequence (else first).
            best_by_gene: dict[str, dict] = {}
            for c in consequences:
                tx = (c or {}).get("transcript", {}) or {}
                gene = (tx.get("gene", {}) or {}).get("symbol")
                if gene not in GENES_OF_INTEREST:
                    continue
                prev = best_by_gene.get(gene)
                if prev is None or (tx.get("is_canonical") and not prev.get("is_canonical")):
                    best_by_gene[gene] = tx

            for gene, tx in best_by_gene.items():
                aa = tx.get("aa_change") or ""
                if aa and not aa.startswith("p."):
                    aa = "p." + aa
                ctype = tx.get("consequence_type") or ""
                vclass = _CONSEQUENCE_TO_VARCLASS.get(ctype, ctype)
                rows.append({
                    "Tumor_Sample_Barcode": patient,    # case-level barcode; labels.py derives patient_id
                    "Hugo_Symbol": gene,
                    "HGVSp_Short": aa,
                    "Variant_Classification": vclass,
                    "Mutation_Status": "Somatic",        # ssm are all somatic
                    "consequence_type": ctype,           # kept for debugging
                })

        frm += len(hits)
        if len(hits) < page_size:
            break

    if not rows:
        raise RuntimeError("ssm_occurrences returned no mutations — check connectivity")
    return pd.DataFrame(rows)


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--out", required=True, help="output directory")
    p.add_argument("--projects", nargs="+", default=PROJECTS,
                   help="GDC project IDs (default: TCGA-COAD TCGA-READ)")
    p.add_argument("--skip-maf", action="store_true",
                   help="skip MAF download (slide manifest only)")
    args = p.parse_args(argv)

    out = Path(args.out); out.mkdir(parents=True, exist_ok=True)

    print("Fetching slide manifest from GDC ...", file=sys.stderr)
    slides = fetch_slide_manifest(args.projects)
    slides_path = out / "slides_manifest.tsv"
    slides.to_csv(slides_path, sep="\t", index=False)
    print(f"  wrote {len(slides):,} rows -> {slides_path}", file=sys.stderr)

    if not args.skip_maf:
        print("Fetching mutations (GDC ssm_occurrences API) ...", file=sys.stderr)
        maf = fetch_open_maf(args.projects)
        maf_path = out / "maf.tsv"
        maf.to_csv(maf_path, sep="\t", index=False)
        n_samples = maf["Tumor_Sample_Barcode"].nunique()
        print(f"  wrote {len(maf):,} mutation rows from {n_samples:,} patients "
              f"-> {maf_path}", file=sys.stderr)
        print(f"  gene breakdown: {maf['Hugo_Symbol'].value_counts().to_dict()}",
              file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

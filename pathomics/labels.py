"""ALASCCA Group A / Group B classification from somatic mutation MAF files.

The ALASCCA trial defines two molecular eligibility groups:

  Group A — "PIK3CA hotspot" mutations. Six codons in two clusters:
      Helical domain (exon 9)  : E542, E545, Q546
      Kinase domain (exon 20)  : M1043, H1047, G1049

  Group B — Other PI3K-pathway alterations. We accept *any* deleterious
            non-hotspot variant (missense / nonsense / frameshift / splice)
            in PIK3CA, PIK3R1, or PTEN.

When a patient carries both A- and B-qualifying alterations, the protocol
assigns Group A (clinical precedence rule).

This module operates on standard GDC MAF files. The required columns are:
    Tumor_Sample_Barcode
    Hugo_Symbol
    HGVSp_Short          (e.g. "p.E545K")
    Variant_Classification
    Mutation_Status      (we keep only "Somatic")
    IMPACT               (VEP: LOW / MODERATE / HIGH / MODIFIER) — optional

All public functions are pure and unit-testable on synthetic dataframes.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from typing import Iterable

import pandas as pd


# ---------------------------------------------------------------------------
# Hotspot definition
# ---------------------------------------------------------------------------

# We accept *any* non-synonymous AA change at these codons. Being permissive
# here is appropriate: the goal is to flag patients for confirmatory NGS, not
# to make a final molecular call. The ALASCCA trial's exact substitution list
# is narrower; on real data we recommend following Table S2 of the protocol.
PIK3CA_HOTSPOT_CODONS: dict[str, str] = {
    "542": "helical",   # E542K is canonical
    "545": "helical",   # E545K most common
    "546": "helical",   # Q546K
    "1043": "kinase",   # M1043I/V
    "1047": "kinase",   # H1047R most common overall
    "1049": "kinase",   # G1049R
}

PIK3CA_HOTSPOTS: frozenset[str] = frozenset(PIK3CA_HOTSPOT_CODONS.keys())

# Wider, ALASCCA-literal hotspot definition: any non-synonymous missense in
# PIK3CA at any codon within the published exon 9 or exon 20 boundaries.
# The trial's NEJM 2025 wording is "PIK3CA hotspot mutations in exon 9 or 20",
# without enumerating substitutions. Used for the §8.5 sensitivity analysis.
#   Exon 9  ≈ residues 520–560  (helical domain hotspot region)
#   Exon 20 ≈ residues 1015–1068 (kinase domain, C-terminal lobe)
PIK3CA_EXON9_RANGE: tuple[int, int] = (520, 560)
PIK3CA_EXON20_RANGE: tuple[int, int] = (1015, 1068)

# Genes whose non-hotspot deleterious variants qualify a patient for Group B.
GROUP_B_GENES: frozenset[str] = frozenset({"PIK3CA", "PIK3R1", "PTEN"})

# Variant classifications we treat as deleterious (non-silent, protein-altering).
DELETERIOUS_VARIANT_CLASSES: frozenset[str] = frozenset({
    "Missense_Mutation",
    "Nonsense_Mutation",
    "Nonstop_Mutation",
    "Frame_Shift_Del",
    "Frame_Shift_Ins",
    "In_Frame_Del",
    "In_Frame_Ins",
    "Splice_Site",
    "Splice_Region",
    "Translation_Start_Site",
})

# Variant classifications we explicitly drop.
SILENT_OR_NONCODING: frozenset[str] = frozenset({
    "Silent",
    "3'UTR",
    "5'UTR",
    "3'Flank",
    "5'Flank",
    "Intron",
    "IGR",
    "RNA",
    "Targeted_Region",
})


# ---------------------------------------------------------------------------
# Dataclasses
# ---------------------------------------------------------------------------

@dataclass
class PatientLabel:
    """One row in the labelled cohort table."""

    patient_id: str
    alascca_group: str                  # "A", "B", or "WT"
    hotspot_alterations: list[str] = field(default_factory=list)   # e.g. ["PIK3CA p.E545K"]
    nonhotspot_alterations: list[str] = field(default_factory=list)
    pik3ca_any: int = 0
    pik3r1_any: int = 0
    pten_any: int = 0
    kras_any: int = 0
    braf_v600e: int = 0


# ---------------------------------------------------------------------------
# Hotspot test
# ---------------------------------------------------------------------------

# Matches "p.E545K", "p.H1047R", "p.E545*", "p.M1043I", "p.E545fs" etc.
_HGVSP_CODON_RE = re.compile(r"^p\.([A-Z\*])(\d+)([A-Z\*]|[a-z]+)?")


def _parse_hgvsp(hgvsp_short: str) -> tuple[str | None, str | None, str | None]:
    """Return (ref_aa, codon, alt_aa) from an HGVSp_Short string, or (None, None, None)."""
    if not isinstance(hgvsp_short, str):
        return None, None, None
    m = _HGVSP_CODON_RE.match(hgvsp_short.strip())
    if not m:
        return None, None, None
    return m.group(1), m.group(2), m.group(3)


def is_alascca_hotspot(gene: str, hgvsp_short: str, variant_class: str) -> bool:
    """Return True if this variant is a PIK3CA ALASCCA hotspot mutation
    under the *primary* codon-based definition.

    Conditions:
      • gene == PIK3CA
      • variant is a missense (synonymous mutations are excluded)
      • affected codon is in {542, 545, 546, 1043, 1047, 1049}

    For the ALASCCA-literal (wider) definition that accepts any missense
    in PIK3CA exon 9 or 20 codon ranges, see `is_alascca_hotspot_wide_exon`.
    """
    if gene != "PIK3CA":
        return False
    if variant_class != "Missense_Mutation":
        return False
    _ref, codon, _alt = _parse_hgvsp(hgvsp_short)
    if codon is None:
        return False
    return codon in PIK3CA_HOTSPOTS


def is_alascca_hotspot_wide_exon(gene: str, hgvsp_short: str, variant_class: str) -> bool:
    """ALASCCA-literal sensitivity-analysis hotspot definition (§8.5 of protocol).

    The NEJM 2025 wording is "PIK3CA hotspot mutations in exon 9 or 20",
    without enumerating specific codons. This function accepts any missense
    mutation in PIK3CA whose codon number falls within the published exon
    boundaries:
      Exon 9  : codons 520–560
      Exon 20 : codons 1015–1068
    """
    if gene != "PIK3CA":
        return False
    if variant_class != "Missense_Mutation":
        return False
    _ref, codon, _alt = _parse_hgvsp(hgvsp_short)
    if codon is None:
        return False
    try:
        c = int(codon)
    except (ValueError, TypeError):
        return False
    in_exon9  = PIK3CA_EXON9_RANGE[0]  <= c <= PIK3CA_EXON9_RANGE[1]
    in_exon20 = PIK3CA_EXON20_RANGE[0] <= c <= PIK3CA_EXON20_RANGE[1]
    return in_exon9 or in_exon20


# ---------------------------------------------------------------------------
# Per-patient classification
# ---------------------------------------------------------------------------

def classify_patient_alascca(
    patient_variants: pd.DataFrame,
    *,
    hotspot_fn=is_alascca_hotspot,
) -> PatientLabel:
    """Classify a single patient's variant table into ALASCCA Group A/B/WT.

    `patient_variants` must contain rows for ONE patient with columns:
      Hugo_Symbol, HGVSp_Short, Variant_Classification

    Patients with no qualifying variants are returned as Group "WT".
    The A-precedence-over-B rule is enforced.

    Parameters
    ----------
    hotspot_fn
        Callable (gene, hgvsp_short, variant_class) -> bool that decides whether
        a variant qualifies as a PIK3CA hotspot. Defaults to the codon-based
        primary definition. Pass `is_alascca_hotspot_wide_exon` for the
        ALASCCA-literal sensitivity analysis (§8.5 of the protocol).
    """
    pid = (
        patient_variants["patient_id"].iloc[0]
        if "patient_id" in patient_variants.columns and len(patient_variants)
        else "UNKNOWN"
    )

    label = PatientLabel(patient_id=pid, alascca_group="WT")
    has_hotspot = False
    has_groupb = False

    for _idx, row in patient_variants.iterrows():
        gene = row.get("Hugo_Symbol", "")
        vclass = row.get("Variant_Classification", "")
        hgvsp = row.get("HGVSp_Short", "")

        # Filter: silent / non-coding never count.
        if vclass in SILENT_OR_NONCODING or vclass not in DELETERIOUS_VARIANT_CLASSES:
            continue

        alteration = f"{gene} {hgvsp}" if isinstance(hgvsp, str) and hgvsp else f"{gene} {vclass}"

        # Per-gene flags (used as auxiliary multi-task heads).
        if gene == "PIK3CA":
            label.pik3ca_any = 1
        elif gene == "PIK3R1":
            label.pik3r1_any = 1
        elif gene == "PTEN":
            label.pten_any = 1
        elif gene == "KRAS":
            label.kras_any = 1
        elif gene == "BRAF":
            # BRAF V600E hotspot. NOTE: GDC's Ensembl-canonical BRAF transcript
            # numbers this mutation V640E (a +40-residue N-terminal isoform);
            # the classic / MANE Select transcript numbers it V600E. Accept
            # either so the label is robust across annotation sources.
            ref, codon, alt = _parse_hgvsp(hgvsp)
            if codon in ("600", "640") and ref == "V" and alt == "E":
                label.braf_v600e = 1

        # ALASCCA group assignment.
        if hotspot_fn(gene, hgvsp, vclass):
            has_hotspot = True
            label.hotspot_alterations.append(alteration)
        elif gene in GROUP_B_GENES:
            has_groupb = True
            label.nonhotspot_alterations.append(alteration)

    if has_hotspot:
        label.alascca_group = "A"           # A wins over B.
    elif has_groupb:
        label.alascca_group = "B"
    # else: stays "WT"

    return label


# ---------------------------------------------------------------------------
# Cohort labeller
# ---------------------------------------------------------------------------

def _patient_id_from_barcode(barcode: str) -> str:
    """TCGA barcode -> 12-char patient ID (TCGA-XX-XXXX)."""
    if not isinstance(barcode, str):
        return str(barcode)
    parts = barcode.split("-")
    return "-".join(parts[:3]) if len(parts) >= 3 else barcode


def label_cohort_from_maf(
    maf: pd.DataFrame,
    *,
    keep_germline: bool = False,
    extra_patients: Iterable[str] | None = None,
    hotspot_fn=is_alascca_hotspot,
) -> pd.DataFrame:
    """Run classify_patient_alascca over a whole MAF dataframe.

    Parameters
    ----------
    maf
        Standard GDC MAF columns (Tumor_Sample_Barcode, Hugo_Symbol, etc.).
    keep_germline
        If False (default), rows where Mutation_Status != "Somatic" are dropped.
    extra_patients
        Patient IDs that should appear in the output even if they have zero
        rows in the MAF (i.e. wild-type controls). Useful when the slide
        cohort is broader than the MAF cohort.
    hotspot_fn
        Hotspot-classification callable. Defaults to the primary codon-based
        definition (`is_alascca_hotspot`). Pass `is_alascca_hotspot_wide_exon`
        for the ALASCCA-literal sensitivity analysis (§8.5 of the protocol).

    Returns
    -------
    DataFrame with one row per patient and columns:
        patient_id, alascca_group, hotspot_alterations, nonhotspot_alterations,
        pik3ca_any, pik3r1_any, pten_any, kras_any, braf_v600e

    MSI status is NOT computed here — it comes from clinical annotations
    (TCGA MSI-Mono / MANTIS), not from the MAF. Join MSI status separately
    using `attach_msi_status()`.
    """
    df = maf.copy()

    if "Tumor_Sample_Barcode" not in df.columns:
        raise ValueError("MAF must include Tumor_Sample_Barcode column")

    df["patient_id"] = df["Tumor_Sample_Barcode"].map(_patient_id_from_barcode)

    # All patients seen in the raw MAF, even if every one of their rows is
    # later dropped by the germline filter — they should still appear as WT.
    all_maf_patients = set(df["patient_id"].unique())

    if not keep_germline and "Mutation_Status" in df.columns:
        df = df[df["Mutation_Status"].fillna("Somatic") == "Somatic"]

    rows: list[PatientLabel] = []
    for pid, sub in df.groupby("patient_id", sort=True):
        rows.append(classify_patient_alascca(sub, hotspot_fn=hotspot_fn))

    seen_ids = {r.patient_id for r in rows}
    # Patients whose only variants were germline → emit as WT.
    for pid in sorted(all_maf_patients - seen_ids):
        rows.append(PatientLabel(patient_id=pid, alascca_group="WT"))
        seen_ids.add(pid)
    # Slide-only controls with no MAF rows at all → also WT.
    for pid in (extra_patients or []):
        if pid not in seen_ids:
            rows.append(PatientLabel(patient_id=pid, alascca_group="WT"))

    out = pd.DataFrame([{
        "patient_id": r.patient_id,
        "alascca_group": r.alascca_group,
        "hotspot_alterations": "; ".join(r.hotspot_alterations),
        "nonhotspot_alterations": "; ".join(r.nonhotspot_alterations),
        "pik3ca_any": r.pik3ca_any,
        "pik3r1_any": r.pik3r1_any,
        "pten_any": r.pten_any,
        "kras_any": r.kras_any,
        "braf_v600e": r.braf_v600e,
        "msi_h": 0,             # placeholder; populate via attach_msi_status()
    } for r in rows])
    return out.sort_values("patient_id").reset_index(drop=True)


# ---------------------------------------------------------------------------
# MSI status (added v0.2 — auxiliary multi-task head per §8.7 of protocol)
# ---------------------------------------------------------------------------

def attach_msi_status(
    labels_df: pd.DataFrame,
    msi_df: pd.DataFrame,
    *,
    patient_col: str = "patient_id",
    status_col: str = "msi_status",
    msi_high_values: Iterable[str] = ("MSI-H", "MSI_HIGH", "HIGH", "H", "MSI"),
) -> pd.DataFrame:
    """Left-join MSI-H status onto a cohort labels dataframe.

    MSI labels in TCGA come from clinical metadata (MSI-Mono assay,
    MANTIS scores, or harmonised MSI calls), NOT from the MAF. This helper
    joins MSI status from an external dataframe.

    Parameters
    ----------
    labels_df
        Output of `label_cohort_from_maf`. Must have a `patient_id` column.
    msi_df
        Dataframe with patient identifier and an MSI status column.
    patient_col
        Column name in `msi_df` carrying the TCGA-XX-XXXX patient identifier.
    status_col
        Column name in `msi_df` carrying MSI status strings.
    msi_high_values
        Set of string values that are mapped to msi_h = 1. Anything else
        (including MSS, MSI-L, missing) is mapped to 0.

    Returns
    -------
    A copy of `labels_df` with the `msi_h` column populated. Patients absent
    from `msi_df` keep msi_h = 0 (treated as MSS by default — flag this in
    the manuscript if a meaningful fraction lacks MSI annotation).
    """
    msi_high_set = {v.upper() for v in msi_high_values}
    msi_lookup = (
        msi_df.set_index(patient_col)[status_col]
        .astype(str).str.upper().map(lambda s: int(s in msi_high_set))
        .to_dict()
    )
    out = labels_df.copy()
    out["msi_h"] = out["patient_id"].map(msi_lookup).fillna(0).astype(int)
    return out

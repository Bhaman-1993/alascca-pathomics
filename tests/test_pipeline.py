"""End-to-end pipeline tests for the ALASCCA pathomics repo.

Exercises every part of the pipeline that does NOT require torch / openslide /
timm to be installed — i.e. the ALASCCA labelling logic, the tissue-mask
heuristic, and the eligibility-report transform.

Run with:  pytest tests/  -v
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from pathomics.labels import (
    PIK3CA_HOTSPOTS,
    PIK3CA_EXON9_RANGE,
    PIK3CA_EXON20_RANGE,
    is_alascca_hotspot,
    is_alascca_hotspot_wide_exon,
    classify_patient_alascca,
    label_cohort_from_maf,
    attach_msi_status,
)
from pathomics.alascca import build_alascca_report, DecisionThresholds
from pathomics.tiling import hsv_otsu_tissue_mask, TilingConfig


# ---------------------------------------------------------------------------
# Hotspot detection
# ---------------------------------------------------------------------------

class TestHotspotDetection:
    def test_canonical_hotspots_pass(self):
        for hgvs in ["p.E542K", "p.E545K", "p.E545A", "p.Q546K",
                     "p.M1043I", "p.M1043V", "p.H1047R", "p.H1047L", "p.G1049R"]:
            assert is_alascca_hotspot("PIK3CA", hgvs, "Missense_Mutation"), hgvs

    def test_non_hotspot_codon_fails(self):
        # R88Q is a real PIK3CA mutation but not in the ALASCCA hotspot list.
        assert not is_alascca_hotspot("PIK3CA", "p.R88Q", "Missense_Mutation")

    def test_silent_at_hotspot_codon_fails(self):
        # Synonymous E545E should NOT count even at a hotspot codon.
        assert not is_alascca_hotspot("PIK3CA", "p.E545E", "Silent")

    def test_other_gene_at_545_fails(self):
        assert not is_alascca_hotspot("PTEN", "p.E545K", "Missense_Mutation")

    def test_frameshift_not_hotspot(self):
        # Frameshifts are deleterious but not "hotspot" by ALASCCA rule.
        assert not is_alascca_hotspot("PIK3CA", "p.E545fs", "Frame_Shift_Del")


# ---------------------------------------------------------------------------
# Cohort classification
# ---------------------------------------------------------------------------

@pytest.fixture
def synthetic_maf() -> pd.DataFrame:
    """Eight patients spanning every key scenario."""
    return pd.DataFrame([
        # P1: classic E545K → A
        dict(Tumor_Sample_Barcode="TCGA-01-0001-01A", Hugo_Symbol="PIK3CA",
             HGVSp_Short="p.E545K", Variant_Classification="Missense_Mutation",
             Mutation_Status="Somatic"),
        # P2: H1047R + non-hotspot R88Q → A wins
        dict(Tumor_Sample_Barcode="TCGA-01-0002-01A", Hugo_Symbol="PIK3CA",
             HGVSp_Short="p.H1047R", Variant_Classification="Missense_Mutation",
             Mutation_Status="Somatic"),
        dict(Tumor_Sample_Barcode="TCGA-01-0002-01A", Hugo_Symbol="PIK3CA",
             HGVSp_Short="p.R88Q", Variant_Classification="Missense_Mutation",
             Mutation_Status="Somatic"),
        # P3: PTEN frameshift → B
        dict(Tumor_Sample_Barcode="TCGA-01-0003-01A", Hugo_Symbol="PTEN",
             HGVSp_Short="p.K237fs", Variant_Classification="Frame_Shift_Del",
             Mutation_Status="Somatic"),
        # P4: PIK3R1 nonsense → B
        dict(Tumor_Sample_Barcode="TCGA-01-0004-01A", Hugo_Symbol="PIK3R1",
             HGVSp_Short="p.N564*", Variant_Classification="Nonsense_Mutation",
             Mutation_Status="Somatic"),
        # P5: KRAS only → WT for ALASCCA
        dict(Tumor_Sample_Barcode="TCGA-01-0005-01A", Hugo_Symbol="KRAS",
             HGVSp_Short="p.G12D", Variant_Classification="Missense_Mutation",
             Mutation_Status="Somatic"),
        # P6: silent PIK3CA E545E → WT
        dict(Tumor_Sample_Barcode="TCGA-01-0006-01A", Hugo_Symbol="PIK3CA",
             HGVSp_Short="p.E545E", Variant_Classification="Silent",
             Mutation_Status="Somatic"),
        # P7: germline E545K → filtered → WT
        dict(Tumor_Sample_Barcode="TCGA-01-0007-01A", Hugo_Symbol="PIK3CA",
             HGVSp_Short="p.E545K", Variant_Classification="Missense_Mutation",
             Mutation_Status="Germline"),
        # P8: BRAF V600E
        dict(Tumor_Sample_Barcode="TCGA-01-0008-01A", Hugo_Symbol="BRAF",
             HGVSp_Short="p.V600E", Variant_Classification="Missense_Mutation",
             Mutation_Status="Somatic"),
    ])


class TestCohortLabelling:
    def test_group_assignment(self, synthetic_maf):
        out = label_cohort_from_maf(synthetic_maf)
        groups = out.set_index("patient_id")["alascca_group"].to_dict()
        assert groups["TCGA-01-0001"] == "A"
        assert groups["TCGA-01-0002"] == "A"          # A precedence
        assert groups["TCGA-01-0003"] == "B"
        assert groups["TCGA-01-0004"] == "B"
        assert groups["TCGA-01-0005"] == "WT"
        assert groups["TCGA-01-0006"] == "WT"
        assert groups["TCGA-01-0007"] == "WT"          # germline filtered
        assert groups["TCGA-01-0008"] == "WT"          # BRAF doesn't qualify

    def test_a_precedence_captures_both_alterations(self, synthetic_maf):
        out = label_cohort_from_maf(synthetic_maf)
        p2 = out[out.patient_id == "TCGA-01-0002"].iloc[0]
        assert "p.H1047R" in p2["hotspot_alterations"]
        assert "p.R88Q" in p2["nonhotspot_alterations"]
        assert p2["alascca_group"] == "A"

    def test_braf_v600e_flag(self, synthetic_maf):
        out = label_cohort_from_maf(synthetic_maf)
        p8 = out[out.patient_id == "TCGA-01-0008"].iloc[0]
        assert p8["braf_v600e"] == 1

    def test_braf_v640e_ensembl_numbering(self):
        """GDC's Ensembl-canonical BRAF transcript numbers V600E as V640E.
        Both must set the braf_v600e flag; an unrelated codon-640 change must not."""
        maf = pd.DataFrame([
            dict(Tumor_Sample_Barcode="TCGA-01-1001-01A", Hugo_Symbol="BRAF",
                 HGVSp_Short="p.V640E", Variant_Classification="Missense_Mutation",
                 Mutation_Status="Somatic"),
            dict(Tumor_Sample_Barcode="TCGA-01-1002-01A", Hugo_Symbol="BRAF",
                 HGVSp_Short="p.V600E", Variant_Classification="Missense_Mutation",
                 Mutation_Status="Somatic"),
            dict(Tumor_Sample_Barcode="TCGA-01-1003-01A", Hugo_Symbol="BRAF",
                 HGVSp_Short="p.D594N", Variant_Classification="Missense_Mutation",
                 Mutation_Status="Somatic"),
        ])
        out = label_cohort_from_maf(maf).set_index("patient_id")
        assert out.loc["TCGA-01-1001", "braf_v600e"] == 1   # V640E (Ensembl)
        assert out.loc["TCGA-01-1002", "braf_v600e"] == 1   # V600E (MANE)
        assert out.loc["TCGA-01-1003", "braf_v600e"] == 0   # non-hotspot BRAF

    def test_extra_patients_added_as_wt(self, synthetic_maf):
        out = label_cohort_from_maf(synthetic_maf, extra_patients=["TCGA-99-9999"])
        assert "TCGA-99-9999" in set(out.patient_id)
        assert out[out.patient_id == "TCGA-99-9999"].iloc[0]["alascca_group"] == "WT"

    def test_group_counts(self, synthetic_maf):
        out = label_cohort_from_maf(synthetic_maf)
        counts = dict(out.alascca_group.value_counts())
        assert counts.get("A", 0) == 2
        assert counts.get("B", 0) == 2
        assert counts.get("WT", 0) == 4   # P5, P6, P7, P8


# ---------------------------------------------------------------------------
# ALASCCA decision logic
# ---------------------------------------------------------------------------

class TestALASCCAReport:
    def test_strong_a(self):
        r = build_alascca_report(
            "P1",
            head_probs={"pik3ca": 0.81, "pik3r1": 0.10, "pten": 0.15,
                        "kras": 0.4, "braf_v600e": 0.05},
            group_probs={"WT": 0.05, "A": 0.78, "B": 0.17},
        )
        assert r.predicted_group == "A"
        assert r.aspirin_eligible_pending_ngs is True
        assert r.confirmatory_ngs_recommended is True

    def test_pten_driven_b(self):
        r = build_alascca_report(
            "P2",
            head_probs={"pik3ca": 0.20, "pik3r1": 0.30, "pten": 0.74,
                        "kras": 0.6, "braf_v600e": 0.10},
            group_probs={"WT": 0.30, "A": 0.15, "B": 0.55},
        )
        assert r.predicted_group == "B"
        assert any("PTEN" in line for line in r.rationale)

    def test_not_eligible(self):
        r = build_alascca_report(
            "P3",
            head_probs={"pik3ca": 0.10, "pik3r1": 0.05, "pten": 0.08,
                        "kras": 0.6, "braf_v600e": 0.05},
            group_probs={"WT": 0.85, "A": 0.08, "B": 0.07},
        )
        assert r.predicted_group == "not_eligible"
        assert r.aspirin_eligible_pending_ngs is False
        assert r.confirmatory_ngs_recommended is False

    def test_a_precedence_when_a_and_b_tied(self):
        r = build_alascca_report(
            "P4",
            head_probs={"pik3ca": 0.65, "pik3r1": 0.55, "pten": 0.20,
                        "kras": 0.3, "braf_v600e": 0.05},
            group_probs={"WT": 0.10, "A": 0.45, "B": 0.45},
        )
        assert r.predicted_group == "A"   # A wins on equal probs

    def test_indeterminate(self):
        r = build_alascca_report(
            "P5",
            head_probs={"pik3ca": 0.32, "pik3r1": 0.28, "pten": 0.30,
                        "kras": 0.3, "braf_v600e": 0.05},
            group_probs={"WT": 0.50, "A": 0.25, "B": 0.25},
        )
        assert r.predicted_group == "indeterminate"
        assert r.confirmatory_ngs_recommended is True

    def test_pik3r1_alone_calls_b(self):
        r = build_alascca_report(
            "P6",
            head_probs={"pik3ca": 0.10, "pik3r1": 0.65, "pten": 0.10,
                        "kras": 0.3, "braf_v600e": 0.05},
            group_probs={"WT": 0.55, "A": 0.10, "B": 0.35},   # below B threshold
        )
        assert r.predicted_group == "B"
        assert any("PIK3R1" in line for line in r.rationale)


# ---------------------------------------------------------------------------
# Tissue mask heuristic
# ---------------------------------------------------------------------------

class TestTissueMask:
    def test_central_blob_is_tissue(self):
        thumb = np.full((256, 256, 3), 240, dtype=np.uint8)  # white background
        thumb[64:192, 64:192] = [180, 100, 150]              # tissue blob
        mask = hsv_otsu_tissue_mask(thumb)
        assert mask[128, 128]
        assert not mask[10, 10]
        # Coverage should be roughly the blob area (128² / 256² = 25%).
        assert 0.20 < mask.mean() < 0.30

    def test_pure_white_has_no_tissue(self):
        thumb = np.full((128, 128, 3), 245, dtype=np.uint8)
        mask = hsv_otsu_tissue_mask(thumb)
        assert mask.mean() < 0.05


# ---------------------------------------------------------------------------
# Module hygiene
# ---------------------------------------------------------------------------

def test_package_imports_without_heavy_deps():
    """Importing pathomics shouldn't require torch/openslide/timm."""
    import pathomics
    # Public symbols populated.
    for sym in ("PIK3CA_HOTSPOTS", "label_cohort_from_maf",
                "is_alascca_hotspot", "build_alascca_report"):
        assert hasattr(pathomics, sym), sym


def test_tiling_config_defaults():
    cfg = TilingConfig()
    assert cfg.target_mpp == 0.5
    assert cfg.tile_size == 256
    assert cfg.macenko_normalize is True


# ---------------------------------------------------------------------------
# v0.2 additions: wider exon hotspot rule + MSI head wiring
# ---------------------------------------------------------------------------

class TestWideExonHotspot:
    """Sensitivity-analysis rule: any PIK3CA missense in exon 9 (520-560)
    or exon 20 (1015-1068) codon range qualifies as Group A."""

    def test_codon_boundaries(self):
        # Boundary residues should pass.
        assert is_alascca_hotspot_wide_exon("PIK3CA", "p.E520K", "Missense_Mutation")
        assert is_alascca_hotspot_wide_exon("PIK3CA", "p.A560V", "Missense_Mutation")
        assert is_alascca_hotspot_wide_exon("PIK3CA", "p.R1015C", "Missense_Mutation")
        assert is_alascca_hotspot_wide_exon("PIK3CA", "p.L1068P", "Missense_Mutation")

    def test_outside_exon_ranges(self):
        # R88 is the regulatory-domain hotspot — NOT in ALASCCA Group A.
        assert not is_alascca_hotspot_wide_exon("PIK3CA", "p.R88Q", "Missense_Mutation")
        # C420 is the C2-domain hotspot — also not Group A.
        assert not is_alascca_hotspot_wide_exon("PIK3CA", "p.C420R", "Missense_Mutation")
        # Codon 700 falls between exon 9 and exon 20 windows.
        assert not is_alascca_hotspot_wide_exon("PIK3CA", "p.R700C", "Missense_Mutation")

    def test_other_gene_or_class(self):
        assert not is_alascca_hotspot_wide_exon("PTEN", "p.E545K", "Missense_Mutation")
        assert not is_alascca_hotspot_wide_exon("PIK3CA", "p.E545E", "Silent")
        assert not is_alascca_hotspot_wide_exon("PIK3CA", "p.E545fs", "Frame_Shift_Del")

    def test_wide_rule_catches_canonical_hotspots(self):
        """Every codon in PIK3CA_HOTSPOTS must also pass the wide rule —
        the wide rule is a superset of the strict rule."""
        for codon in PIK3CA_HOTSPOTS:
            hgvs = f"p.X{codon}K"   # any AA change at the codon
            assert is_alascca_hotspot_wide_exon("PIK3CA", hgvs, "Missense_Mutation"), codon

    def test_wide_rule_is_strict_superset_on_cohort(self):
        """A cohort labelled by the wide rule should have at least as many
        Group A patients as one labelled by the strict codon rule."""
        # Synthetic patient with a mid-exon-9 mutation that's NOT a canonical codon.
        maf = pd.DataFrame([
            dict(Tumor_Sample_Barcode="TCGA-AA-0001-01A", Hugo_Symbol="PIK3CA",
                 HGVSp_Short="p.K539R", Variant_Classification="Missense_Mutation",
                 Mutation_Status="Somatic"),
            dict(Tumor_Sample_Barcode="TCGA-AA-0002-01A", Hugo_Symbol="PIK3CA",
                 HGVSp_Short="p.E545K", Variant_Classification="Missense_Mutation",
                 Mutation_Status="Somatic"),
        ])
        strict = label_cohort_from_maf(maf)
        wide = label_cohort_from_maf(maf, hotspot_fn=is_alascca_hotspot_wide_exon)
        # Strict: only TCGA-AA-0002 (E545K) is Group A; TCGA-AA-0001 (K539R) → Group B.
        # Wide: both are Group A.
        assert strict.set_index("patient_id").loc["TCGA-AA-0001", "alascca_group"] == "B"
        assert wide.set_index("patient_id").loc["TCGA-AA-0001", "alascca_group"] == "A"
        # Canonical hotspot is Group A under both rules.
        assert strict.set_index("patient_id").loc["TCGA-AA-0002", "alascca_group"] == "A"
        assert wide.set_index("patient_id").loc["TCGA-AA-0002", "alascca_group"] == "A"


class TestMSIAttachment:
    def test_basic_msi_join(self):
        labels = pd.DataFrame([
            {"patient_id": "TCGA-AA-0001", "alascca_group": "A", "pik3ca_any": 1,
             "pik3r1_any": 0, "pten_any": 0, "kras_any": 0, "braf_v600e": 0, "msi_h": 0},
            {"patient_id": "TCGA-AA-0002", "alascca_group": "WT", "pik3ca_any": 0,
             "pik3r1_any": 0, "pten_any": 0, "kras_any": 0, "braf_v600e": 0, "msi_h": 0},
        ])
        msi = pd.DataFrame([
            {"patient_id": "TCGA-AA-0001", "msi_status": "MSI-H"},
            {"patient_id": "TCGA-AA-0002", "msi_status": "MSS"},
        ])
        out = attach_msi_status(labels, msi)
        d = out.set_index("patient_id")["msi_h"].to_dict()
        assert d["TCGA-AA-0001"] == 1
        assert d["TCGA-AA-0002"] == 0

    def test_missing_patient_defaults_to_zero(self):
        labels = pd.DataFrame([
            {"patient_id": "TCGA-AA-0001", "alascca_group": "A", "pik3ca_any": 1,
             "pik3r1_any": 0, "pten_any": 0, "kras_any": 0, "braf_v600e": 0, "msi_h": 0},
            {"patient_id": "TCGA-AA-0099", "alascca_group": "WT", "pik3ca_any": 0,
             "pik3r1_any": 0, "pten_any": 0, "kras_any": 0, "braf_v600e": 0, "msi_h": 0},
        ])
        msi = pd.DataFrame([{"patient_id": "TCGA-AA-0001", "msi_status": "MSI-H"}])
        out = attach_msi_status(labels, msi)
        d = out.set_index("patient_id")["msi_h"].to_dict()
        assert d["TCGA-AA-0001"] == 1
        assert d["TCGA-AA-0099"] == 0   # absent → MSS by default

    def test_various_msi_h_string_forms(self):
        labels = pd.DataFrame([
            {"patient_id": f"P{i}", "alascca_group": "WT", "pik3ca_any": 0,
             "pik3r1_any": 0, "pten_any": 0, "kras_any": 0, "braf_v600e": 0, "msi_h": 0}
            for i in range(5)
        ])
        msi = pd.DataFrame([
            {"patient_id": "P0", "msi_status": "MSI-H"},
            {"patient_id": "P1", "msi_status": "msi-h"},
            {"patient_id": "P2", "msi_status": "MSI_HIGH"},
            {"patient_id": "P3", "msi_status": "MSS"},
            {"patient_id": "P4", "msi_status": "MSI-L"},
        ])
        out = attach_msi_status(labels, msi).set_index("patient_id")["msi_h"].to_dict()
        assert out["P0"] == 1
        assert out["P1"] == 1
        assert out["P2"] == 1
        assert out["P3"] == 0
        assert out["P4"] == 0   # MSI-Low does NOT qualify per default mapping


def test_msi_h_appears_in_labels_default_output():
    """label_cohort_from_maf should emit a msi_h column (placeholder 0)
    so downstream BagDataset doesn't need to know whether MSI was attached."""
    maf = pd.DataFrame([
        dict(Tumor_Sample_Barcode="TCGA-AA-0001-01A", Hugo_Symbol="PIK3CA",
             HGVSp_Short="p.E545K", Variant_Classification="Missense_Mutation",
             Mutation_Status="Somatic"),
    ])
    out = label_cohort_from_maf(maf)
    assert "msi_h" in out.columns
    assert (out["msi_h"] == 0).all()

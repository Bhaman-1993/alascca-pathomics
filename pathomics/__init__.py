"""AI pathomics pipeline for ALASCCA-style aspirin eligibility prediction
from H&E whole-slide images of colorectal cancer.

Public API is exposed lazily — heavy deps (openslide, timm, torchstain, torch)
are only imported when the corresponding module is touched. So importing
`pathomics` itself is cheap and never fails on systems missing those libs.
"""

from .labels import (
    PIK3CA_HOTSPOTS,
    PIK3CA_HOTSPOT_CODONS,
    PIK3CA_EXON9_RANGE,
    PIK3CA_EXON20_RANGE,
    GROUP_B_GENES,
    DELETERIOUS_VARIANT_CLASSES,
    PatientLabel,
    is_alascca_hotspot,
    is_alascca_hotspot_wide_exon,
    classify_patient_alascca,
    label_cohort_from_maf,
    attach_msi_status,
)

__version__ = "0.1.0"

# Lazy re-export for the heavy modules. Importing them at package-init time
# would force torch/timm/openslide to load just to use the labels module.
_LAZY_ATTRS = {
    "GatedAttentionMIL":   ("pathomics.model",   "GatedAttentionMIL"),
    "MultiTaskMILHead":    ("pathomics.model",   "MultiTaskMILHead"),
    "multitask_loss":      ("pathomics.model",   "multitask_loss"),
    "BagDataset":          ("pathomics.dataset", "BagDataset"),
    "bag_collate":         ("pathomics.dataset", "bag_collate"),
    "ALASCCAReport":       ("pathomics.alascca", "ALASCCAReport"),
    "build_alascca_report":("pathomics.alascca", "build_alascca_report"),
    "tile_slide":          ("pathomics.tiling",  "tile_slide"),
    "extract_features":    ("pathomics.features","extract_features"),
}

def __getattr__(name):
    if name in _LAZY_ATTRS:
        import importlib
        mod_name, attr = _LAZY_ATTRS[name]
        return getattr(importlib.import_module(mod_name), attr)
    raise AttributeError(f"module 'pathomics' has no attribute {name!r}")


__all__ = [
    "PIK3CA_HOTSPOTS",
    "PIK3CA_HOTSPOT_CODONS",
    "PIK3CA_EXON9_RANGE",
    "PIK3CA_EXON20_RANGE",
    "GROUP_B_GENES",
    "DELETERIOUS_VARIANT_CLASSES",
    "PatientLabel",
    "is_alascca_hotspot",
    "is_alascca_hotspot_wide_exon",
    "classify_patient_alascca",
    "label_cohort_from_maf",
    "attach_msi_status",
    *list(_LAZY_ATTRS.keys()),
]

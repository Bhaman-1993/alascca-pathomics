# ALASCCA H&E Pathomics

Pre-registered deep-learning pipeline that predicts ALASCCA aspirin-eligibility (Group A / Group B / not-eligible) in colorectal cancer from routine H&E whole-slide images.

**Trained on** TCGA-COAD and TCGA-READ (612 patients).
**Pre-registered on** Open Science Framework (project: [osf.io/p2ctk](https://osf.io/p2ctk); registration: [osf.io/fbcpv](https://osf.io/fbcpv), embargoed until manuscript acceptance).
**Manuscript** targeting *The Lancet Digital Health* (2026).

> **Not a medical device.** This is a research pipeline. All model outputs must be confirmed by next-generation sequencing before informing any clinical decision.

---

## What the pipeline does

Diagnostic FFPE H&E whole-slide image → Otsu tissue detection → Macenko stain normalization → tile at 0.5 µm/px (≤1024 tiles per slide) → frozen [UNI2](https://huggingface.co/MahmoodLab/UNI) ViT-H/14 features (1,536-d per tile) → gated-attention multiple-instance-learning trunk → seven prediction heads:

- Six binary biomarker heads: PIK3CA-any, PIK3R1-any, PTEN-any, KRAS-any, BRAF V600E, MSI-H
- One three-way ALASCCA-group head (Group A vs Group B vs wild-type)

Cross-validation is patient-level 5-fold stratified. Statistical inference is 1,000-replicate non-parametric bootstrap on concatenated out-of-fold predictions. Pre-registered hypotheses (H1–H7) include a formal MSI-stratified confounding-control analysis (H7) and a multi-task vs single-task ablation (H5).

## Headline results (interim, 5-fold CV, 612 patients)

| Head | AUROC (95% bootstrap CI) |
|---|---|
| MSI-H | **0.814 (0.760–0.865)** |
| BRAF V600E | 0.799 (0.735–0.858) |
| 3-way ALASCCA group | 0.584 (0.542–0.624) |
| PIK3CA-any | 0.596 (0.537–0.650) |
| PTEN-any | 0.602 (0.508–0.706) |
| KRAS-any | 0.592 (0.544–0.635) |
| PIK3R1-any | 0.488 (0.373–0.601) |

BRAF V600E stratified by MSI status: 0.552 in MSI-H tumors (n=94), 0.757 in MSS tumors (n=518, 11 positives). See manuscript §3.4.

## Repository layout

```
pathomics/           Python package: model, training loop, MIL trunk, dataset, labels, tiling, features
scripts/             Pipeline orchestration (01_fetch → 02_tile → 03_extract → 04_train → 05_predict)
tests/               Unit tests for label logic and dataset assembly
study_protocol.md    Locked study protocol (v0.2)
osf_preregistration.md   Text of the OSF registration
literature_review.md Background lit review (Bilal 2021, Schrammen 2022, Wagner 2023, Gustav 2025)
manuscript_draft.md  Manuscript in progress
clinical_deployment_roadmap.md  Research → tool transition plan
data_access_plan.md  How TCGA / CPTAC data were obtained
mac_setup_guide.md   Local development environment (Apple Silicon MPS)
demo.py + demo_walkthrough.md  Illustrative single-slide demonstration
overview.html        Visual pipeline diagram
```

## Reproducing the primary result

Prerequisites: Python 3.9+, macOS (MPS) or Linux (CUDA), 24 GB RAM minimum for feature extraction, HuggingFace account with granted access to [MahmoodLab/UNI](https://huggingface.co/MahmoodLab/UNI).

```bash
# 1. Clone and set up the environment
git clone https://github.com/<YOUR-USERNAME>/alascca-pathomics.git
cd alascca-pathomics
python -m venv .venv && source .venv/bin/activate
pip install -e .

# 2. Fetch the TCGA-COAD / TCGA-READ cohort labels
python scripts/01_fetch_tcga.py --out data/

# 3. Download the slide manifest, then the slides themselves (~700 GB, cloud GPU recommended)
python download_full.py

# 4. Tile every slide
python scripts/02_tile_slides.py --slides data/slides --out data/tiles

# 5. Extract UNI2 features (requires HF authentication)
hf auth login
python scripts/03_extract_features.py --tiles data/tiles --out data/features

# 6. Merge in MSI status from cBioPortal
python scripts/fetch_msi_status.py

# 7. Five-fold cross-validation
python scripts/04b_cross_validate.py \
    --features data/features --labels-csv data/labels.csv \
    --out runs/cv5 --epochs 30

# 8. H7 sensitivity analysis (BRAF V600E stratified by MSI)
python scripts/05_h7_sensitivity.py \
    --cv-dir runs/cv5 --features data/features --labels-csv data/labels.csv \
    --out runs/cv5/h7_sensitivity.json
```

Feature extraction is the expensive step — approximately 30 hours of GPU time on 625 slides. Cross-validation and the H7 analysis run in a few hours on Apple Silicon MPS after features are cached.

## Prior art we build on

- Bilal M et al. *Lancet Digit Health* 2021 (weakly-supervised CRC mutation prediction; ~0.70 PIK3CA AUROC on multi-cohort data)
- Schrammen PL et al. *J Pathol* 2022 (multi-transformer targets)
- Wagner SJ et al. *Cell Reports Medicine* 2023 (SSL-based multi-cohort prediction; 0.74 PIK3CA)
- Gustav M et al. *Lancet Digit Health* 2025 (genotype-phenotype correlations in CRC)
- Ilse M, Tomczak J, Welling M. *Proc ICML* 2018 (attention-based MIL)
- Chen RJ et al. *Nat Med* 2024 (UNI foundation model)

## Citation

If you use this pipeline, please cite the pre-registration and (once published) the manuscript. A CITATION.cff will be added at manuscript acceptance.

```
Gangadharaiah B. AI Pathomics for ALASCCA Aspirin Eligibility in Colorectal Cancer.
Open Science Framework, 24 May 2026. https://osf.io/fbcpv
```

## License

MIT — see [LICENSE](LICENSE). Research use only; not for clinical decision-making. See LICENSE for the full medical-use disclaimer.

## Author

Bharath Gangadharaiah, MD
Department of Medical Oncology, CancerCare Manitoba, University of Manitoba
Winnipeg, MB, Canada

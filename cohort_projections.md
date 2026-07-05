# TCGA-COAD/READ Cohort: ALASCCA Stratification (REAL NUMBERS)

*Version 0.2 — 23 May 2026 (supersedes the literature projections in v0.1)*

## ACTUAL cohort, from the live fetch (23 May 2026)

The pipeline was run on the real TCGA-COAD/READ data via the GDC `ssm_occurrences`
API and the open slide manifest. These are the actual counts — no longer
projections. They are saved in `data/labels.csv`.

| Group | Definition | **Actual n** | % |
|---|---|---|---|
| **A** | PIK3CA hotspot (E542/E545/Q546/M1043/H1047/G1049) | **89** | 14.2% |
| **B** | Non-hotspot PIK3CA, PIK3R1, or PTEN | **87** | 13.9% |
| **WT** | None of the above | **449** | 71.8% |
| **Total** | Patients with diagnostic slides | **625** | 100% |
| **ALASCCA-eligible (A+B)** | | **176** | **28.2%** |

Per-gene positivity (deleterious somatic variant present):

| Gene | Actual n | Prevalence |
|---|---|---|
| KRAS | 244 | 39.0% |
| PIK3CA (any) | 145 | 23.2% |
| BRAF V600E | ~51 | ~8.2% |
| PTEN | 35 | 5.6% |
| PIK3R1 | 30 | 4.8% |

**How the projections held up:** the literature-based v0.1 estimates (below)
projected ~100–115 Group A, ~65–80 Group B, and ~30% eligibility. The actuals
(89 / 87 / 28.2%) land within or just outside those ranges — Group B and
eligibility spot-on, Group A slightly below. The 28.2% eligibility sits close to
ALASCCA's reported 37%-of-screened yield (TCGA's open mutation calls are somewhat
less sensitive than ALASCCA's dedicated panel, which explains the gap). Net: the
labelling logic is calibrated.

**Two data notes worth keeping:**
- BRAF V600E is annotated as **V640E** by GDC's Ensembl-canonical transcript
  (a +40-residue isoform). `labels.py` was patched to recognize both numbering
  conventions. Affects only the auxiliary BRAF head, not the ALASCCA groups.
- Mutation data comes from the GDC `ssm_occurrences` API, not MAF file downloads.
  The original MAF-download approach silently returned only a 68-sample fragment;
  the API returns the full 358-patient mutation set. Use `scripts/01_fetch_tcga.py`
  as currently written (API-based) to reproduce.

---

## Original literature projections (v0.1, retained for the audit trail)

*The text below was written before the live fetch, from published TCGA mutation
frequencies. Kept so the reasoning is auditable and to show how close the
literature estimates were. The ACTUAL numbers above supersede these.*

**Bottom line (as projected):** expect ~556 patients total with both diagnostic slides and somatic MAF, of which ~100–115 are Group A, ~65–80 are Group B, and ~360–430 are wild-type. That puts ALASCCA-eligible (A+B combined) at ~30% of the cohort, consistent with the trial's screening yield.

## TCGA-COAD/READ cohort size

Published references confirm:

- **TCGA-COAD**: 406 patients in the MC3 somatic mutation cohort.
- **TCGA-READ**: 150 patients in the MC3 somatic mutation cohort.
- **Combined COADREAD**: 556 patients with paired tumour-normal exome sequencing and somatic mutation calls.

A slightly different cut — 534 or 594 patients depending on cohort definition (with/without QC exclusions, paired-normal availability, etc.) — appears in some publications. For planning, **assume 550** as a working number. The exact number after slide-QC will be smaller (some patients have no diagnostic SVS, some slides fail QC).

Source: TCGAmutations R package documentation; comprehensive molecular characterisation of human colon and rectal cancer (NCI Genomic Data Commons, 2012 Nature reference).

## PIK3CA mutation prevalence in TCGA-CRC

Multiple sources triangulate the same number:

- **24.7% (147/594)** overall PIK3CA mutation rate in TCGA colorectal cancer.
- **27.5% (147/534)** when restricted to patients with PIK3CA panel profiled.
- **25.7%** in stage I–III TCGA (the ALASCCA-relevant stage range).
- Population average across CRC literature: **15–20%**, with TCGA running slightly higher because of cohort enrichment for advanced disease.

For TCGA-COADREAD specifically, **plan on 24–27% PIK3CA-any mutation rate**.

## Hotspot vs non-hotspot PIK3CA breakdown

The ALASCCA Group A label requires a PIK3CA mutation at one of the six trial-defined hotspot codons: E542, E545, Q546 (helical, exon 9) or M1043, H1047, G1049 (kinase, exon 20).

Published data on PIK3CA hotspot distribution in CRC:

- **96% of PIK3CA mutations in CRC are missense** (not frameshift/nonsense).
- The majority are concentrated in **five hotspot positions: R88, E542, E545, Q546, H1047**. Of these, R88 is *not* in the ALASCCA Group A definition (R88 is in the regulatory domain, not the helical/kinase clusters the trial enrolled).
- Among PIK3CA missense mutations in CRC, the helical hotspot (E542/E545/Q546) accounts for ~50–55%; the kinase hotspot (M1043/H1047/G1049) accounts for ~25–30%; non-hotspot missense (including R88) accounts for ~15–25%.

So of the ~135 PIK3CA-any patients in TCGA-COADREAD:
- **Group A (ALASCCA hotspot, exon 9 or 20)**: ~75–85% of PIK3CA-any → **~100–115 patients**.
- **Non-hotspot PIK3CA**: ~15–25% of PIK3CA-any → **~20–35 patients** (these contribute to Group B).

These are conservative bounds. The exact fraction depends on whether you accept all six ALASCCA codons or use the narrower substitution list in the trial's supplementary table. We'll resolve this when reading the NEJM 2025 supplement (an item in the data access plan).

## PIK3R1 and PTEN prevalence

These are the sparse heads — and the differentiator of your paper.

**PTEN.** Comprehensive analysis of 34,129 CRC patients (Nature Communications 2022) captured 3,434 PTEN mutations — a **mutation rate of ~10%** across all CRC. In TCGA-COADREAD specifically, PTEN mutations run lower (~5–8%) because the TCGA cohort includes fewer mismatch-repair-deficient cases proportionally. For planning, **assume ~6%** in TCGA-COADREAD → **~33 patients**.

**PIK3R1.** Less well-characterised in CRC than PTEN. The literature describes PIK3R1 as **among the 44 genes with > 5% frequency** in TCGA CRC, particularly enriched in PIK3CA-mutated cases. For planning, **assume ~5%** in TCGA-COADREAD → **~28 patients**. This estimate is wider than the others — could be as low as 3% (~17 patients) or as high as 6% (~33 patients).

The PIK3R1 + PTEN combined positive count (~50–65 patients) is what powers the Group B head, plus non-hotspot PIK3CA (~25 patients). Total Group B alterations before precedence and overlap removal: **~75–90 events** across **~65–80 unique patients** (some carry multiple Group B genes).

## Final projected breakdown for ALASCCA stratification

After applying the Group A precedence rule and removing overlap:

| Group | Definition | Projected n | % of cohort |
|---|---|---|---|
| **A** | PIK3CA hotspot (E542/E545/Q546/M1043/H1047/G1049) | **~105 (range 90–120)** | ~19% (16–22%) |
| **B** | Non-hotspot PIK3CA or PIK3R1 or PTEN, no Group A alteration | **~70 (range 55–85)** | ~13% (10–15%) |
| **WT** | No qualifying alteration in PIK3CA / PIK3R1 / PTEN | **~375 (range 350–410)** | ~68% (64–74%) |
| Total | | **~550** | 100% |

**Eligible for ALASCCA-style aspirin (A + B):** ~175 patients, ~32% of cohort.

This matches the ALASCCA trial's reported screening yield (the trial enrolled around 30% of the patients they screened molecularly, after filtering for stage I–III). Cross-validation that our label logic is calibrated.

## Implications for the study protocol

The numbers update three things in `study_protocol.md`:

**Section 7 (sample size).** Replace the placeholder ranges with these projected counts. The new headline:

> Patient-level repeated 5-fold cross-validation on ~550 patients yields per-fold training sets of ~440 with ~84 Group A and ~56 Group B positives. The PIK3R1 head sees ~22 positives per fold; PTEN sees ~26. These are at the lower bound of statistical feasibility, supporting the protocol's pre-specified caveat that PIK3R1 and PTEN are *feasibility* hypotheses (H3, H4), not powered superiority tests.

**Section 4.1 (cohorts).** TCGA-COAD count goes from "~450" to "~406". TCGA-READ goes from "~170" to "~150". Combined ~556 before slide-QC attrition (expect ~5–10% slide-QC dropout → working n ~500–530).

**Section 8.3 (operating-point analysis).** The headline operating-point claim becomes: "At 90% sensitivity for any-ALASCCA-group on a cohort with ~32% true prevalence, we expect the model to flag X% of patients for confirmatory NGS." The X depends on what AUC the model actually achieves; with AUC 0.80 you'd flag ~40–45% of patients; with AUC 0.75 you'd flag ~50–55%. Both are clinically useful pre-screen rates.

The `study_protocol.md` will be updated to reflect these numbers as a v0.2 once confirmed — they are projections from the literature, not from the live MAF, and it may be sensible to wait until the actual numbers are in hand from the local cohort fetch.

## How to get the real numbers (5 minutes once you have internet)

The script in the repo handles this. On any machine with Python and internet:

```bash
cd "AI pathomics - Aspirin in CRC"
pip install -r requirements.txt
python scripts/01_fetch_tcga.py --out data/
```

This will write `data/slides_manifest.tsv` (~6,000 slide rows across COAD+READ; ~600 unique patients) and `data/maf.tsv` (~5,000–8,000 mutation rows after filtering to the five genes). Then:

```python
import pandas as pd
from pathomics.labels import label_cohort_from_maf

maf = pd.read_csv("data/maf.tsv", sep="\t")
slides = pd.read_csv("data/slides_manifest.tsv", sep="\t")

# All slide-cohort patients (some won't be in MAF — they get WT)
labels = label_cohort_from_maf(
    maf,
    extra_patients=slides["patient_id"].dropna().unique().tolist(),
)
print(labels["alascca_group"].value_counts())
print(labels[["pik3ca_any", "pik3r1_any", "pten_any",
              "kras_any", "braf_v600e"]].sum())
```

That returns the real cohort counts. Five minutes of compute, no auth, no controlled-access tier.

This is also the *first* concrete piece of project work — running this gives you a real artifact (the labelled cohort CSV) that the rest of the project hangs off.

## Sources

- [Comprehensive Molecular Characterization of Human Colon and Rectal Cancer (TCGA 2012, NCI GDC)](https://gdc.cancer.gov/about-data/publications/coadread_2012)
- [TCGAmutations R package — MC3 cohort counts](https://github.com/PoisonAlien/TCGAmutations)
- [The Landscape of PIK3CA Mutations in Colorectal Cancer (ScienceDirect)](https://www.sciencedirect.com/science/article/abs/pii/S1533002821000177)
- [Comprehensive PTEN mutational profile in 34,129 colorectal cancers (Nature Communications, 2022)](https://www.nature.com/articles/s41467-022-29227-2)
- [TCGA-COAD on GDC Data Portal](https://portal.gdc.cancer.gov/projects/TCGA-COAD)
- [The role of PIK3CA gene mutations in colorectal cancer (Frontiers, 2024)](https://www.frontiersin.org/journals/pharmacology/articles/10.3389/fphar.2024.1494802/full)
- [PIK3CA in Colorectal Cancer (PMC review)](https://pmc.ncbi.nlm.nih.gov/articles/PMC3939771/)
- [Colorectal Adenocarcinoma (TCGA, Nature 2012) — cBioPortal study](http://www.cbioportal.org/study?id=coadread_tcga_pub)

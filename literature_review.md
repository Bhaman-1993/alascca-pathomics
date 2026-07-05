# Literature Review: H&E-Based Prediction of ALASCCA Aspirin Eligibility in Colorectal Cancer

*Working draft — 10 May 2026*

This review locates the proposed project (H&E whole-slide images → predicted ALASCCA Group A / B / neither, used as a pre-screen for confirmatory NGS) within the existing literature. The goal is to identify the precise gap the paper fills.

## 1. The clinical anchor: ALASCCA

The ALASCCA trial (NCT02647099) is the only randomised evidence supporting adjuvant aspirin in a biomarker-defined CRC population. Published in NEJM in September 2025, it enrolled patients with stage I–III rectal or stage II–III colon cancer carrying somatic PI3K-pathway alterations, randomised 1:1 to 160 mg/day aspirin vs placebo for 3 years.

Two molecular groups were defined a priori. Group A — PIK3CA hotspot mutations in exons 9 and 20 — showed a 51% reduction in 3-year recurrence (HR 0.49, 95% CI 0.24–0.98, p=0.044; recurrence 7.7% vs 14.1%). Group B — non-hotspot PIK3CA, PIK3R1, or PTEN alterations — showed a 58% reduction (HR 0.42, 95% CI 0.21–0.83, p=0.013; recurrence 7.7% vs 16.8%). Both groups met their primary endpoint.

This creates an immediate clinical-pathway problem: NGS testing for PIK3CA/PIK3R1/PTEN is not universally available, and even where it is, turnaround time and cost are not trivial. Roughly 25–30% of CRC patients are ALASCCA-eligible by molecular profile, but the front-line trigger for ordering an NGS panel is patchy. An H&E-based pre-screen that flags likely-eligible patients for confirmatory NGS would be a useful triage tool — and one no prior work has directly addressed in this framing.

## 2. What the field has already shown

### 2.1 Mutation prediction from H&E in CRC is feasible

The foundational work is **Bilal et al., Lancet Digital Health 2021** ([PMID 34686474](https://pubmed.ncbi.nlm.nih.gov/34686474/)), from Rajpoot's Tissue Image Analytics group at Warwick. Using a weakly-supervised deep-learning framework with iterative draw-and-rank sampling on TCGA-COAD plus external cohorts, they predicted molecular pathway status (hypermutation, MSI, chromosomal instability) plus key mutations (BRAF, TP53). PIK3CA was included in their broader pipeline but was not the headline result, and the achieved AUCs for PIK3CA specifically were in the 0.65–0.75 range — clinically suggestive, not deployment-ready.

**Schrammen et al. (Kather lab)** subsequently developed multi-target transformer architectures (J Pathol, 2022) showing that joint prediction across multiple mutations could match or exceed per-mutation single-target models, because shared morphological features (MSI-associated mucinous patterns, lymphocytic infiltration) carry signal for multiple genetic alterations simultaneously. Single-transformer multi-task heads are now the default architecture for this problem.

### 2.2 The most recent and competitive prior art

The closest prior work to the proposed project is **Kather lab's Lancet Digital Health paper, August 2025** ([PIIS2589-7500(25)00073-1](https://www.thelancet.com/journals/landig/article/PIIS2589-7500(25)00073-1/fulltext); [PMID 40829965](https://pubmed.ncbi.nlm.nih.gov/40829965/)). The team trained a single transformer-based multi-target model on the GECCO consortium dataset (1,376 patients with comprehensive panel sequencing), validated on two external public cohorts (536 additional patients), and predicted multiple genetic alterations directly from H&E slides. Their multi-target model matched and partly exceeded single-target models, and they framed the work as "cost-effective pre-screening" for precision oncology.

This is the paper your work must position against. It is *not*, however, framed around ALASCCA eligibility — they predict individual genes, not trial group labels. They likely did not validate against the specific ALASCCA hotspot list. And the PI3K-pathway genes (PIK3CA, PIK3R1, PTEN) are not the focus; they appear as part of a broader gene panel.

### 2.3 Pathology foundation models are now the input layer

Tile-level feature extraction has shifted decisively to large self-supervised foundation models in 2024–2025. The current generation includes UNI2 (Mahmood lab, ViT-H/14, 1.3B-image pretraining), Virchow2 (Paige), CONCH (vision-language, Mahmood lab), Phikon-v2 (Owkin), Prov-GigaPath, H-Optimus-0, and RudolfV. Recent benchmarks ([bioRxiv 2025.09.12](https://www.biorxiv.org/content/10.1101/2025.09.12.675923v1.full.pdf), [npj Digital Medicine](https://www.nature.com/articles/s41746-025-01848-z)) show no single dominant model — performance is task-specific. UNI2 leads on pan-cancer classification and the BACH benchmark; Virchow2 wins on CRC polyp classification and metastasis detection; CONCH shows better cross-cohort generalisation. The practical implication is that the choice of foundation model is itself a methodological decision worth justifying, and that ensembling or multi-backbone validation is increasingly common.

### 2.4 PTEN and PIK3R1 specifically — a sparse and underexplored area

A targeted search for PTEN loss prediction from H&E in colorectal cancer returned no dedicated studies. PTEN loss has been studied from H&E in prostate cancer (where it's a much higher-frequency event) but the CRC-specific literature is essentially silent. PIK3R1 prediction from H&E does not appear to have been published in any cancer type as a primary endpoint. Both genes are sparse in TCGA-COAD (≤5% positivity), which is part of why they have been overlooked.

This sparsity is the methodological challenge — and it is also the differentiator. The ALASCCA Group B label, which pools PIK3R1 / PTEN / non-hotspot PIK3CA into a single class, partly solves the sparsity problem: instead of three separate sparse heads, you have one moderately-represented class.

## 3. The gap your paper fills

Three things distinguish this project from the prior art:

**First, the trial-eligibility framing.** No published work predicts ALASCCA Group A / B / neither as a single clinical decision. All prior CRC mutation-prediction work targets individual gene or pathway status. The translation step from "PIK3CA-positive" to "ALASCCA-eligible" requires the specific hotspot logic (exons 9/20 codons E542/E545/Q546/M1043/H1047/G1049), the Group A precedence rule, and the right Group B pooling — none of which is in any current model. The clinical question your paper answers — "Would this patient have qualified for ALASCCA enrolment?" — is sharper and more actionable than "Does this patient have PIK3CA mutation?"

**Second, explicit attention to PIK3R1 and PTEN.** These genes are essentially unaddressed in the H&E literature, and they account for a substantial fraction of Group B eligibility (~12% of CRC). A paper that establishes feasibility, even with modest AUCs, on these two genes specifically is a contribution.

**Third, the pre-screening framing.** The proposed downstream pathway is H&E → predicted eligibility → confirmatory NGS → aspirin decision. This is operationally different from "AI replaces NGS" framings. Reviewers and editors find pre-screening framings easier to accept because they preserve the gold-standard step. The paper should frame the model not as a diagnostic but as a triage tool with a specified false-negative tolerance (you want high sensitivity, can accept modest specificity, because every flagged patient still gets NGS).

## 4. Specific design implications

Several methodological decisions follow from the prior-art review.

The Kather Lancet Digital Health 2025 paper sets the de-facto baseline for multi-target CRC mutation prediction. Any new paper must compare against it — either reproducing their architecture (multi-target transformer) and showing the ALASCCA framing improves clinical utility, or showing an architectural change (e.g., attention-MIL with explicit group head) outperforms it on the ALASCCA-specific evaluation.

Foundation-model choice is a defensible variable: justifying UNI2 over Virchow2 / CONCH / Phikon-v2 is worth a paragraph in the methods, ideally backed by ablation on a validation cohort. A robust paper would show results with at least two backbones to demonstrate the findings aren't specific to one foundation model.

The validation strategy must address sparsity. PIK3R1 with ~25 positives in TCGA-COAD cannot support a single train/test split. Patient-level repeated k-fold cross-validation with confidence intervals on AUC, plus external validation on CPTAC-COAD or CRC-DX, is the minimum acceptable design.

Reporting should follow **TRIPOD+AI** (the April 2024 standard, [BMJ](https://pmc.ncbi.nlm.nih.gov/articles/PMC11019967/)). This is now expected by Lancet Digital Health, Nature Medicine, JAMA, and most pathology journals. The 27-item checklist should be downloaded and filled in *during* the project, not retrofitted at submission. A pre-registration on OSF or a registered report at one of the participating journals provides additional methodological credibility.

The ALASCCA-specific evaluation should be the primary endpoint of the paper, not a secondary one. Frame it as: "Among 660 TCGA-COAD/READ patients, our model achieved AUC X for ALASCCA Group A vs (B or WT), AUC Y for Group B vs (A or WT), and at a sensitivity threshold of 90% required NGS confirmation in Z% of patients while capturing W% of true ALASCCA-eligible cases."

## 5. Candidate framing for the paper

Title (working): *Predicting ALASCCA-eligible PI3K-pathway alterations from H&E images of colorectal cancer: a multi-cohort retrospective study*

One-sentence summary: We trained an attention-MIL model on UNI2 tile features to predict the three-way ALASCCA eligibility label (Group A / B / not eligible) from H&E whole-slide images in TCGA-COAD + READ, and externally validated on [second cohort], with the goal of a clinical pre-screen that triages patients for confirmatory NGS.

Key claims to prove (or fail to prove):
1. The three-way ALASCCA group head achieves clinically useful AUC (target: ≥0.75 macro) on external validation.
2. The model identifies a clinically meaningful pre-screen threshold (e.g., 90% sensitivity for any-Group with ≤40% of patients flagged for NGS).
3. PIK3R1 and PTEN positives are detectable above chance from H&E alone — feasibility on the sparse heads is a contribution even if AUCs are modest.
4. The multi-task architecture (group head + auxiliary gene heads) outperforms separate per-gene single-task models on the ALASCCA evaluation.

## 6. Reference list

The papers below are the core literature to cite. I've grouped by topic and noted their role in the manuscript.

**ALASCCA trial**
- Hetman et al. *Low-Dose Aspirin for PI3K-Altered Localized Colorectal Cancer.* NEJM 2025. [DOI](https://www.nejm.org/doi/full/10.1056/NEJMoa2504650) · [PMID 40961426](https://pubmed.ncbi.nlm.nih.gov/40961426/). Primary trial reference — cite for clinical context, eligibility definitions, hazard ratios.
- Trial registration: [NCT02647099](https://clinicaltrials.gov/study/NCT02647099).
- Liao et al. *Aspirin Use, Tumor PIK3CA Mutation, and Colorectal-Cancer Survival.* NEJM 2012. [DOI](https://www.nejm.org/doi/full/10.1056/NEJMoa1207756). Original observational signal that motivated ALASCCA.

**CRC mutation prediction from H&E**
- Kather Lab. *Assessing genotype-phenotype correlations in colorectal cancer with deep learning: a multicentre cohort study.* Lancet Digital Health 2025; 7(8):100891. [DOI](https://www.thelancet.com/journals/landig/article/PIIS2589-7500(25)00073-1/fulltext) · [PMID 40829965](https://pubmed.ncbi.nlm.nih.gov/40829965/). **Primary competitor / baseline.**
- Bilal et al. *Development and validation of a weakly supervised deep learning framework to predict the status of molecular pathways and key mutations in colorectal cancer from routine histology images.* Lancet Digital Health 2021. [PMC8609154](https://pmc.ncbi.nlm.nih.gov/articles/PMC8609154/). Foundational CRC pathway-prediction work.
- Wagner et al. *Generalizable biomarker prediction from cancer pathology slides with self-supervised deep learning: a retrospective multi-centric study.* Cell Reports Medicine 2023. [DOI](https://www.cell.com/cell-reports-medicine/fulltext/S2666-3791(23)00086-1). Multi-cohort SSL baseline.
- Schrammen et al. *Weakly supervised annotation-free cancer detection and prediction of genotype in routine histopathology.* J Pathol 2022. Multi-target transformers in CRC.

**MSI from H&E (related, well-validated)**
- npj Digital Medicine 2025 systematic review and meta-analysis of deep learning for MSI-H in CRC. [DOI](https://www.nature.com/articles/s41746-025-01848-z). Cite as evidence that H&E → molecular prediction is a mature, validated paradigm.

**Pathology foundation models**
- Chen et al. (Mahmood lab). *Towards a general-purpose foundation model for computational pathology.* Nat Med 2024. UNI / UNI2. [GitHub](https://github.com/mahmoodlab/UNI).
- Lu et al. *A visual-language foundation model for computational pathology.* Nat Med 2024. CONCH.
- bioRxiv 2025 foundation-model comparison: [10.1101/2025.09.12.675923](https://www.biorxiv.org/content/10.1101/2025.09.12.675923v1.full.pdf).
- PathBench benchmark: [comprehensive comparison benchmark](https://www.themoonlight.io/en/review/pathbench-a-comprehensive-comparison-benchmark-for-pathology-foundation-models-towards-precision-oncology).

**Reporting standards**
- Collins et al. *TRIPOD+AI statement: updated guidance for reporting clinical prediction models that use regression or machine learning methods.* BMJ 2024. [PMC11019967](https://pmc.ncbi.nlm.nih.gov/articles/PMC11019967/). Mandatory for any paper claiming clinical relevance.

**Reviews / context**
- Annals of Oncology 2025. *Artificial intelligence entering the pathology arena in oncology: current applications and future perspectives.* [DOI](https://www.annalsofoncology.org/article/S0923-7534(25)00112-7/fulltext). Useful for the discussion section's clinical-pathway framing.

## 7. Open questions to resolve before starting the experiments

A few things I could not pin down from this search and would want to verify before locking the study design:

- Did the Kather Lancet Digital Health 2025 paper specifically include PIK3R1 in their gene set? If yes, what AUC? This determines whether PIK3R1 is genuinely novel or already partially reported.
- What's the exact PIK3CA hotspot list used in the ALASCCA protocol (their supplementary material)? Our hotspot codons may need to match theirs exactly for the eligibility framing to hold.
- Is there a CRC-DX or PAIP equivalent that has both H&E and validated PIK3CA/PIK3R1/PTEN status, for use as external validation in addition to CPTAC?
- What is the IRB-exempt status of TCGA secondary analysis at the specific institution? Some require letters, some accept the dbGaP DUC as sufficient.

Resolving these before submitting the dbGaP application would let us write a tighter research plan and avoid mid-project scope changes.

---

*Compiled from a focused web search, 10 May 2026. Each cited paper should be read in full before being cited in the manuscript — this review is an orientation, not a substitute for reading the primary literature.*

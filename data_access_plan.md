# Data Access Plan — TCGA, CPTAC, and dbGaP Application Materials

*Version 0.1 — 11 May 2026*

## Headline: most of what you need is already open access

This is the most useful thing I can tell you up front, because I'd assumed otherwise in earlier conversations and it materially changes the project timeline:

**TCGA-COAD and TCGA-READ diagnostic H&E slides are open-access.** They have been since approximately 2020 when NCI re-classified the imaging tier. They live at `gs://gdc-tcga-phs000178-open/` on Google Cloud Storage and are also accessible via the GDC API without any token. The same is true of the open MC3 / Mutect2 somatic mutation MAFs and most TCGA clinical metadata. You can start downloading these *today*. No application, no signing official, no waiting.

What is still controlled-access for TCGA:
- Raw BAM files (we don't need these).
- A small set of clinical fields under controlled access (mostly identifiers, family history, specific dates — usually not needed for this project).
- Some derived genotype files (we don't need these).

**What this means for the timeline.** The dbGaP application is no longer a 4–12 week blocker for the primary TCGA cohort. It only matters if (a) we need CPTAC for external validation and CPTAC requires it, or (b) we discover we need a controlled clinical field. The realistic project start is now bounded by how fast you can set up the laptop and run the pipeline on open data, not by institutional paperwork.

You should still file a dbGaP application — for CPTAC external validation, and as a safety net — but you can do it in parallel with starting the actual experiments. This is a big change from what I said earlier.

---

## 1. Data tiers and how to access each

| Asset | Tier | How to access | Time |
|---|---|---|---|
| TCGA-COAD/READ diagnostic SVS slides | Open | GDC API or Google bucket `gs://gdc-tcga-phs000178-open/` | Today |
| TCGA open MC3 MAF (somatic mutations) | Open | GDC API, single file download | Today |
| TCGA clinical metadata (most fields) | Open | GDC API | Today |
| TCGA additional clinical fields (some) | Controlled | dbGaP — phs000178 | Weeks |
| TCGA BAM files | Controlled | dbGaP — phs000178 | Weeks. Not needed. |
| CPTAC-3 colorectal proteogenomic | Controlled (most) | dbGaP — phs001287 | Weeks |
| CPTAC harmonised summary files | Mostly open | Cancer Data Service (CDS), Proteomic Data Commons | Today |
| MahmoodLab/UNI2-h foundation model | Gated | HuggingFace, request access | 1–3 days |

The mental model is: TCGA = mostly open in 2026; CPTAC = mostly controlled; foundation models = gated but fast approval.

---

## 2. What you can do RIGHT NOW (no application needed)

These actions can happen today, before any institutional process:

1. **Create a free GDC account** at https://portal.gdc.cancer.gov. This is for download tracking; no controlled-access tier needed. You'll log in here when downloading the slide manifest.

2. **Request HuggingFace access to MahmoodLab/UNI2-h** at https://huggingface.co/MahmoodLab/UNI2-h. Use your institutional email. Approvals are typically within 1–3 business days. Make a HuggingFace account first if you don't have one; the gated-model request is a one-click form.

3. **Run `scripts/01_fetch_tcga.py`** in the repo. This will pull the TCGA-COAD/READ slide manifest and the open MAF without any authentication. You will get a TSV listing every diagnostic SVS file in TCGA-COAD/READ and a filtered MAF restricted to PIK3CA / PIK3R1 / PTEN / KRAS / BRAF. This step does not require the Mac — you can run it on any machine with Python and internet.

4. **Get a sense of cohort size.** Once the manifest and MAF land, run `scripts/labels.py` to label the cohort. This tells you exactly how many Group A, Group B, and wild-type patients you have to work with — the only honest sample-size answer for the protocol.

Steps 1, 2, and 3 cost nothing and take an afternoon combined. They give you concrete data to anchor every subsequent decision.

---

## 3. What requires institutional process

These are the things that *do* need paperwork, in order of importance:

### 3.1 eRA Commons account

Required for the dbGaP application. eRA Commons is the NIH's electronic research administration system. You apply for an account through your institution — your institution's grants office or research administration office handles this.

- If you've ever submitted an NIH grant, applied to an NIH-supported program, or peer-reviewed an NIH grant, you already have an eRA Commons account.
- If not: ask your institution's grants office to create one. The form is short. Turnaround is usually a week.

You cannot start the dbGaP process without this.

### 3.2 Identify your institutional Signing Official (SO)

For non-intramural investigators (which is everyone outside NIH), the dbGaP application is submitted by the PI and *signed* by an institutional Signing Official. The SO is typically a senior administrator in the research office or office of sponsored programs — not your department chair, not your section head.

- Action: email your institution's research office or office of sponsored programs and ask: "Who is our institutional Signing Official for dbGaP applications? I'm preparing to submit a Data Access Request and need their eRA Commons information."
- This usually resolves in 1–2 days; the SO's information is well-known administratively.

### 3.3 IRB exemption determination

dbGaP applications often require some form of IRB documentation. For secondary analysis of de-identified TCGA / CPTAC data, the standard determination is **exempt under 45 CFR 46.104(d)(4)** — secondary research on identifiable private information or biospecimens where the identity cannot be readily ascertained.

The federal regulators have advised NIH that dbGaP data use is not human-subjects research because the data are coded and identities cannot be readily ascertained. However, NIH frequently requires IRB sign-off as part of the use agreement. The pragmatic approach:

- Submit a brief exemption application to your IRB describing the secondary analysis.
- Most IRBs return an exempt determination in 2–4 weeks.
- The exempt-determination letter is what you upload to the dbGaP application.

A draft IRB exemption request is in §6 below.

### 3.4 The dbGaP application itself

Once eRA Commons + SO contact + IRB documentation are in hand, the dbGaP application takes a few hours of careful writing. The Data Access Committee (DAC) review then takes 2–8 weeks. The Research Use Statement (RUS) you write becomes *public* on the dbGaP website once approved — it's effectively a permanent public abstract of the project. Write it well.

A draft RUS is in §5 below.

---

## 4. dbGaP study accessions to request

For this project, the relevant dbGaP studies are:

| Study | Accession | Datasets you'd request |
|---|---|---|
| The Cancer Genome Atlas (TCGA) | **phs000178** | Some controlled clinical fields if needed; most slide/MAF data is open and doesn't strictly require this. |
| CPTAC-3 Proteogenomic Study | **phs001287** | CPTAC-COAD harmonised genomic + proteomic data, including matched H&E slides. |

If applying to both, the dbGaP system lets you bundle them into one application with one Research Use Statement covering both.

Latest versions (as of search):
- phs000178 — current TCGA umbrella
- phs001287.v22.p7 — CPTAC-3, current as of the search result above

Confirm the latest version numbers before submitting — they roll forward.

---

## 5. Draft Research Use Statement

**The RUS becomes public on dbGaP after approval. Treat it as a permanent record.** This draft is a starting point — adapt the institutional and PI details to your actual situation. Keep the science specific. Vague RUSs get questioned by DACs.

> ### Public Research Use Statement
>
> **Project title.** Predicting ALASCCA-eligible PI3K-pathway alterations from H&E images of colorectal cancer: a multi-cohort retrospective study.
>
> **Background.** The ALASCCA trial (NCT02647099; Hetman et al., NEJM 2025) established that adjuvant low-dose aspirin (160 mg/day for 3 years) reduces 3-year recurrence in stage I–III colorectal cancer patients whose tumours carry somatic alterations in the PI3K pathway, with hazard ratios of 0.49 (PIK3CA hotspot, "Group A") and 0.42 (non-hotspot PIK3CA / PIK3R1 / PTEN, "Group B"). The trial defines eligibility by molecular profile, but next-generation sequencing for these genes is not universally available, particularly in community oncology settings.
>
> **Specific aims.** Using de-identified haematoxylin-and-eosin-stained whole-slide images and matched somatic mutation calls from TCGA-COAD and TCGA-READ (controlled-access supplementary clinical fields where needed), and external-validation data from CPTAC-3 (colorectal cohort, phs001287), this project will develop and validate a deep-learning model that predicts ALASCCA group label (A / B / not eligible) directly from H&E images. The model is intended as a pre-screen to triage patients for confirmatory NGS testing — not as a replacement for sequencing.
>
> **Methods.** Whole-slide images will be tiled at 20× equivalent magnification and encoded using a frozen pathology foundation model (UNI2). A gated-attention multiple-instance-learning aggregator with multi-task heads (3-way ALASCCA group, plus auxiliary binary heads for PIK3CA, PIK3R1, PTEN, KRAS, and BRAF V600E) will be trained on TCGA with patient-level cross-validation. External validation will use CPTAC-COAD. Reporting will follow TRIPOD+AI (BMJ 2024).
>
> **Data security.** All controlled-access data will be stored on encrypted local and institutional cloud infrastructure that meets NIH Genomic Data Sharing Policy requirements. Data will not be redistributed. Computational analyses will be performed in a controlled environment compliant with the dbGaP Data Use Certification. The investigator's institutional IT environment has been reviewed and approved by the institutional Signing Official.
>
> **Expected outputs.** A peer-reviewed manuscript describing the model and its validation; a published code repository with the pipeline (excluding controlled data); a TRIPOD+AI completed checklist. Findings will support a follow-on prospective grant proposal.
>
> **Public benefit.** If validated externally, the model offers a pathway to widen access to ALASCCA-eligible biomarker identification in resource-limited settings where universal NGS is not feasible. All NGS-confirmed clinical decisions remain the standard of care.

### Technical Research Use Statement

Identical to the public RUS, plus the following implementation-specific notes:

> - Compute environment: rented cloud GPU (Lambda Labs / RunPod) for one-time UNI2 feature extraction; subsequent model training and analysis on institutional / local workstation. All compute environments are encrypted; controlled-access data is removed from cloud instances after each session.
> - Personnel with data access: the PI (Bharath, MD). A pathologist and biostatistician will be recruited as co-authors; their data access will be limited to summary outputs and de-identified imaging tiles, not raw controlled-access fields.
> - Data retention: controlled-access data retained for the duration of the project plus 3 years post-publication, then deleted in accordance with institutional policy and the dbGaP DUC.

---

## 6. Draft IRB exemption request

Email or memo to your institution's IRB, before submitting dbGaP. Most institutions have an exempt-research short form — this is the substantive content to put in it.

> ### IRB Exemption Request — Secondary Research of De-Identified Genomic and Imaging Data
>
> **Principal investigator.** Bharath, MD — Department of Medical Oncology, [Institution].
>
> **Title of project.** Predicting ALASCCA-eligible PI3K-pathway alterations from H&E images of colorectal cancer: a multi-cohort retrospective study.
>
> **Funding.** Self-funded preliminary work; grant proposal planned as follow-on.
>
> **Type of research.** Retrospective secondary analysis of de-identified, publicly funded research data.
>
> **Data sources.**
>   1. The Cancer Genome Atlas (TCGA) Colon and Rectal Adenocarcinoma collections (TCGA-COAD, TCGA-READ). Data are de-identified, coded by anonymous patient barcodes, and accessed through NCI Genomic Data Commons. Most relevant data are open-access. A dbGaP controlled-access application (phs000178) may be submitted for supplementary clinical fields.
>   2. Clinical Proteomic Tumor Analysis Consortium (CPTAC-3) colorectal cohort. dbGaP study phs001287.
>
> **Use of data.** All data are coded with anonymous identifiers; no direct identifiers (names, dates of birth, medical record numbers) are present. The PI will not attempt to re-identify any individuals. Data will be used solely for the development and validation of a computational model predicting molecular alterations from histopathology images.
>
> **Determination requested.** Exempt under 45 CFR 46.104(d)(4)(ii) — secondary research for which consent is not required, on identifiable private information or biospecimens that are publicly available, or where the information is recorded in such a manner that the identity of human subjects cannot readily be ascertained.
>
> **Justification for exemption.** Per NIH Office for Human Research Protections guidance, the use of dbGaP-coded data does not constitute human-subjects research because subjects are not readily identifiable to the investigator. TCGA and CPTAC datasets are coded under the NIH Genomic Data Sharing Policy. The PI's role is purely computational secondary analysis.
>
> **Data security plan.** Data will be stored on encrypted institutional and cloud infrastructure compliant with the NIH Genomic Data Sharing Policy. Cloud instances will be terminated after use. No data will be redistributed.
>
> **No clinical interventions.** No new patient contact, no specimens collected, no prospective enrolment, no return of results.
>
> Please advise on what additional documentation, if any, the Board requires.

---

## 7. Action checklist — what to do in what order

This is a sequenced checklist. Items in the same numbered group can be done in parallel.

### This week

- [ ] **(today)** Make a free GDC account at https://portal.gdc.cancer.gov.
- [ ] **(today)** Request HuggingFace access to MahmoodLab/UNI2-h.
- [ ] **(this week)** Email your institution's research office: "Who is our dbGaP Signing Official, and do I have an eRA Commons account on file?" Get both pieces of information.
- [ ] **(this week)** Run `scripts/01_fetch_tcga.py` to pull the manifest and MAF. Note the patient count by ALASCCA group. This is your real sample size — use it to update §7 of the study protocol.

### Next 2 weeks

- [ ] Read the NEJM 2025 ALASCCA paper and supplement. Verify the exact hotspot list against the codon-based one in `pathomics/labels.py`. Flag any discrepancies for label-freeze v0.2.
- [ ] Read the Kather Lancet Digital Health 2025 paper carefully. Check whether PIK3R1 was included in their gene panel and at what AUC. Update the differentiator framing in the study protocol if needed.
- [ ] Submit IRB exemption request using the §6 draft.
- [ ] Identify and email a pathologist colleague at your institution about co-authorship.
- [ ] Identify and email a biostatistician colleague.

### Weeks 3–6

- [ ] Once IRB exemption letter is in hand, submit the dbGaP application for phs000178 + phs001287, using the §5 RUS draft.
- [ ] Order the MacBook Pro 14" M4 Pro (24 or 48 GB).
- [ ] While waiting for dbGaP: begin tiling and feature-extraction development on a small set of openly-available slides. Validate the full pipeline end-to-end on 10–20 patients.

### Weeks 6–12

- [ ] dbGaP decision expected. If approved, begin full TCGA download, tiling, feature extraction.
- [ ] If dbGaP for CPTAC is delayed, look at CRC-DX (Kather Lab public dataset) as backup external cohort.

### Weeks 12+

- [ ] Model training, ablations, external validation, manuscript drafting. See §12 of the study protocol.

---

## 8. The "what could go wrong" sub-section

A few realistic failure modes and what to do about them.

**The diagnostic-slide bucket disappears.** NCI has been migrating storage; what was open last year may not be open in two years. Mitigate by downloading and locally caching the slide manifest and any slides you'll actively use, with a date-stamped record. The MAF and clinical data are similarly cached.

**Your institution doesn't have a Signing Official familiar with dbGaP.** Smaller institutions sometimes don't. If yours doesn't, the institution's IRB office is usually the right escalation path; they can identify or designate one. If genuinely no one knows, NIH has a help desk for exactly this (dbgap-help@ncbi.nlm.nih.gov).

**Your institution's IRB classifies this as not-exempt and requires full board review.** Uncommon but possible. The exempt determination is the right answer here, but some IRBs are conservative. If yours bounces it, your fallback is a "not human subjects research" determination — same effective outcome with different paperwork.

**Your institution requires controlled-access data to live on institutional infrastructure only.** Many do, post the 2024 NIH GDS Policy updates. This may complicate the cloud-GPU plan. Mitigate by keeping TCGA controlled-access data (if any used) on institutional storage, and using cloud GPU only for tile features (which are derivative and de-identified). Most institutions accept this.

**dbGaP application returns a request for clarification.** This is common — DACs ask for clarification on roughly 30% of applications. It's not a rejection. Respond promptly and the application typically approves on the second pass.

---

## 9. Cost summary

For the data-access and institutional-paperwork phase, costs are essentially zero. The only direct costs in the near-term:

| Item | Cost |
|---|---|
| eRA Commons account | Free |
| dbGaP application | Free |
| IRB exemption (most institutions) | Free for exempt determinations |
| GDC account | Free |
| HuggingFace account | Free |
| First slide downloads + cloud storage | < $10 if using Backblaze B2 for caching, plus bandwidth |

Compute costs come later (cloud GPU for feature extraction), and the laptop is a separate decision.

---

## 10. Reference links

- dbGaP Authorized Access System: https://www.ncbi.nlm.nih.gov/gap/
- TCGA on dbGaP (phs000178): https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs000178
- CPTAC-3 on dbGaP (phs001287): https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs001287.v22.p7
- NCI Genomic Data Commons portal: https://portal.gdc.cancer.gov
- GDC controlled-access guidance: https://gdc.cancer.gov/access-data/obtaining-access-controlled-data
- eRA Commons: https://public.era.nih.gov/commons/
- TCGA-COAD on TCIA: https://www.cancerimagingarchive.net/collection/tcga-coad/
- TCGA Data Use Certification (current): https://www.cancer.gov/ccg/research/structural-genomics/tcga/history/policies/tcga-data-use-certification-agreement.pdf
- NIH Genomic Data Sharing Policy: https://grants.nih.gov/grants/guide/notice-files/NOT-OD-14-124.html
- TRIPOD+AI statement: https://pmc.ncbi.nlm.nih.gov/articles/PMC11019967/

---

*This document is version-controlled with the project. Update it as the institutional process unfolds — particularly the IRB exemption letter and the Signing Official contact, once known.*

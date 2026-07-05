# From Research Model to Clinical Tool — the Realistic Roadmap

*Drafted 24 May 2026. Read this before deciding which path the project takes after the paper publishes.*

This document is the honest answer to: *"What else needs to happen for this to be a tool a community oncologist can actually use to make decisions?"*

You have done the rare hard part — a validated, pre-registered pipeline. **The paper plus a prospective-validation grant is, however, only about the first 10–15% of the journey** between research and clinical deployment. The remaining 85% is regulatory, quality, integration, reimbursement, and implementation work — and it does not look like research. Most academic medical-AI projects stop at the paper. That's a legitimate choice, but it should be a *choice*, not a default driven by underestimating what comes next.

Below is the full stack, organized into five pillars, with realistic timelines and the key decision points.

---

## Where you are now, and where "clinical tool" actually means

| Stage | Status | Output |
|---|---|---|
| Hypothesis + design | Complete | Pre-registered protocol |
| Pipeline build + pilot validation | Complete | Validated end-to-end on real slides |
| Full-cohort retrospective study | Months | The paper |
| External + prospective validation | 2–4 years | Grant + multi-site trial |
| **Regulatory clearance** | 2–5 years | **Health Canada / FDA SaMD authorization** |
| Hospital IT integration | 6–18 months | Workflow-embedded tool |
| Reimbursement | 1–3 years | Provincial coverage / billing codes |
| Post-market surveillance | Ongoing | Drift monitoring, periodic re-validation |

"Clinical tool" — what we usually mean — is a regulated medical device, integrated into a clinical workflow, with a defined indication for use, validated for the population using it, monitored for safety, and reimbursable. The retrospective paper produces a *number* (AUC). A clinical tool requires everything below.

---

## Pillar 1 — Scientific & Clinical Validation (continued)

The paper is necessary but nowhere near sufficient.

### 1.1 Prospective external validation
A single retrospective external cohort (CPTAC) is the minimum for publication. For clinical use you need:
- **Prospective** cohort — slides scanned and entered as they accrue, not retrospective curation.
- **Multi-site** — typically three or more institutions across geographic and demographic lines. The point is to expose the model to scanner differences, staining protocol differences, patient mix differences.
- **Calibrated to the intended-use population** — if the eventual indication is community oncology, the validation cohort should come from community pathology labs, not just academic centers.
- **Pre-specified clinical-utility endpoint**, not just AUC: e.g., "the model flags X% of patients for NGS while capturing Y% of true eligibles, with a defined harm/benefit ratio."

Realistic: 2–4 years, $500 K – $2 M, depending on cohort size and number of sites.

### 1.2 Subgroup performance & equity audit
Required by Health Canada, FDA, and most journals: stratified performance across sex, age groups, racial/ethnic groups represented in the cohort, anatomic site (colon vs rectum), stage, and MSI status. If performance differs materially by subgroup, that becomes either a labeling restriction or grounds to redo development with a different cohort.

### 1.3 Comparator analyses
Versus what? Demonstrating the H&E pre-screen is useful means comparing against:
- Universal NGS (the standard).
- A "test everyone" naive policy.
- Other published H&E mutation predictors (e.g., the Kather 2025 model).
- Cost-effectiveness vs. each.

### 1.4 Failure-mode analysis
What does the model do on slides it should refuse to read? Insufficient tissue, severe artifact, frozen sections, unusual stains, paediatric cases, non-adenocarcinoma histology. A clinical tool needs an explicit refusal/abstention mechanism, not just a probability output.

---

## Pillar 2 — Regulatory & Quality

This is the hard part most academics underestimate. In Canada, the relevant regulator is **Health Canada (Medical Devices Bureau / Therapeutic Products Directorate)**; in the US, the **FDA Center for Devices and Radiological Health (CDRH)**. An H&E-based decision-support tool that affects an aspirin-eligibility decision is almost certainly classified as:

- **Health Canada:** Class II (probably) or Class III (if the indication is positioned as guiding therapy directly).
- **FDA:** Class II Software as a Medical Device, likely 510(k) or De Novo pathway.

### 2.1 Quality Management System (ISO 13485)
A documented QMS covering design controls, change management, supplier control, document control, CAPA (corrective and preventive action). This is not paperwork-as-formality; auditors examine it line by line. Establishing a compliant QMS at a university lab typically requires a consultant ($30–100 K) and 6–12 months. Most academic groups partner with an industry sponsor or spinout to handle this.

### 2.2 Software lifecycle (IEC 62304)
Software for medical devices must be developed under a defined lifecycle: requirements traceable to verification tests, version control with hashes/signatures, validated builds, security review, change management. The research code you have is not yet a medical-device-grade codebase — it would need to be re-engineered or wrapped in a compliant pipeline.

### 2.3 Risk management (ISO 14971)
A documented risk file: every plausible failure mode (model error, calibration drift, dataset shift, hardware failure, user error), mitigations, residual risk, acceptability. This file is the backbone of the regulatory submission.

### 2.4 Clinical evaluation (ISO 14155 / MDR equivalent)
A clinical evaluation plan and report linking the device's claims to clinical evidence. Often this is what the prospective trial (Pillar 1) produces, packaged for regulators.

### 2.5 Cybersecurity (FDA 2023+ guidance, Health Canada equivalents)
Threat modeling, software bill of materials (SBOM), vulnerability monitoring, update process. Increasingly required premarket.

### 2.6 Algorithmic bias documentation
Especially in the US: the FDA's evolving guidance on "Good Machine Learning Practice" requires explicit bias evaluation and a plan for monitoring it post-market. Health Canada is converging on similar expectations.

Realistic: assembling a regulatory submission takes a dedicated team 12–24 months and $300 K – $1.5 M. Clearance itself, once submitted, is typically 6–18 months.

---

## Pillar 3 — Implementation, Integration, Workflow

A cleared device that doesn't fit anyone's workflow goes unused.

### 3.1 Digital pathology infrastructure
Your hospital's pathology lab needs:
- Whole-slide scanners (most CRC labs in Canada are still glass-only or partial).
- A digital pathology platform (Sectra IDS7, Philips IntelliSite, Aiforia, etc.) with API access.
- Slide storage capacity (~1 TB per ~1,000 slides).
- Reporting integration with the laboratory information system (LIS).

If the local lab is not yet digital, *the lab going digital is on the project's critical path*, and it's not something the project can fix from outside.

### 3.2 Workflow integration
Concretely, when does the model run, and who sees the output?
- At surgical specimen sign-out? After tumour-board review? Triggered by the medical oncologist?
- Output appears in the pathology report, the EHR, or a separate dashboard?
- Who is responsible for ordering confirmatory NGS based on the flag?
- What happens with the "indeterminate" calls?

These decisions determine usability and need to be co-designed with pathology, oncology, and IT well before deployment.

### 3.3 Decision-support governance
Hospitals that handle clinical decision support increasingly require:
- An AI governance committee approval.
- A pilot phase with shadow-mode operation (model runs but outputs aren't shown to clinicians).
- Performance monitoring dashboards.
- A defined escalation path when the model disagrees with the clinician.

### 3.4 Training & change management
Pathologists need training on what the model does (and doesn't do); oncologists need training on how to interpret the output and the confirmatory-NGS step. Underestimating this is the #1 reason promising tools see low adoption in their first year.

---

## Pillar 4 — Reimbursement & Health-System Adoption

A cleared, integrated tool that isn't paid for won't be used routinely.

### 4.1 Canada
- Provincial coverage decisions (in Manitoba: MHSAL / CancerCare Manitoba's procurement and tariff process).
- CADTH or INESSS health-technology assessment.
- A cost-effectiveness submission demonstrating the H&E pre-screen reduces total cost vs. universal NGS *or* expands access without increasing per-patient cost above a willingness-to-pay threshold.

### 4.2 US
- CPT code application via the AMA (current pathway has Category III codes that may transition to Category I).
- CMS coverage decisions; private-payer policies tracked separately.

### 4.3 The cost-effectiveness study
A formal CEA — typically a Markov model with TreeAge or R-based decision modeling — is increasingly expected by both regulators and payers. This is usually a separate paper before, alongside, or after the validation paper.

Realistic: 1–3 years from regulatory clearance to broad reimbursement.

---

## Pillar 5 — Post-Market Monitoring, Ethics, Liability

Once deployed, the work doesn't stop.

### 5.1 Performance monitoring
A live dashboard tracking model AUC, calibration drift, refusal rate, distribution of inputs. Triggers for re-validation if performance degrades. Required by FDA's evolving Predetermined Change Control Plan framework.

### 5.2 Adverse-event reporting
Every false-negative (a true ALASCCA-eligible patient missed by the model and therefore never NGS-tested) is a clinically relevant adverse event. Required reporting to regulators in some jurisdictions.

### 5.3 Equity surveillance
Ongoing audit that performance hasn't degraded for specific subgroups since deployment.

### 5.4 Liability framework
- Who is responsible when the model is wrong: developer, hospital, ordering physician, pathologist?
- Documentation that informs the patient that AI was used in their workup (increasingly expected by ethics frameworks; in some jurisdictions, mandatory).
- Malpractice insurance coverage for clinicians using the tool.

### 5.5 Privacy and data handling
PHIPA (Manitoba), PIPEDA (Canada), HIPAA (US). De-identification at every layer. Defined retention. Audit logs. Encryption at rest and in transit.

---

## What this realistically takes — time, money, people

Honest order-of-magnitude estimates:

| Phase | Time | Money | Team |
|---|---|---|---|
| Research paper (current) | 6–9 months | < $50 K (self / pilot) | 1 oncologist + AI / pathology co-authors |
| External + prospective validation grant + study | 2–4 years | $500 K – $2 M | + biostatistician, regulatory consultant, clinical research coordinator |
| Regulatory submission (Health Canada / FDA) | 1–3 years | $300 K – $1.5 M | + QMS consultant, regulatory affairs, software engineering team |
| Hospital integration + reimbursement pilot | 1–2 years | $200 K – $1 M | + IT integrator, change-management lead, health economist |
| **Total to community-oncologist usability** | **5–10 years** | **$1 M – $5 M+** | A team of ~5–10 across disciplines |

This is why almost no academic medical-AI projects become clinical tools without industry partnership, a startup spinout, or a major institutional commitment.

---

## The strategic decision — your fork in the road

There are four legitimate paths after the paper. Each has different implications for time, money, control, and impact.

### Path A — Academic research, stop after the prospective study
Publish the retrospective paper. Apply for a grant. Run a prospective multi-site study. Publish that. End there. The work has moved the field forward; another group (or industry) eventually picks it up. **Most academic medical-AI projects take this path** because it's compatible with a clinical career and external funding.

Pros: feasible solo, no commercial complexity, stays close to clinical work.
Cons: the model never reaches patients directly.

### Path B — License to industry
Several pathology AI companies (Paige, PathAI, Owkin, Tempus, Sectra, others) acquire or in-license academic models. The university tech-transfer office negotiates terms. The company handles regulatory, integration, commercialization.

Pros: you retain authorship + scientific credit, the tool may reach patients, you get some royalty stream.
Cons: lose control over the eventual product, deal terms are usually unfavorable to inventors, may take years for the company to actually deploy.

### Path C — Spinout / startup
Co-found a startup, raise seed funding ($1–5 M), pursue regulatory clearance and commercialization. Typically with a CS / engineering co-founder.

Pros: maximum control + upside, most-likely-to-reach-patients path.
Cons: full-time job, founder dilution, high failure rate, may pull you out of clinical practice.

### Path D — Hospital-internal deployment
Some institutions develop and deploy AI tools internally without external commercialization. CancerCare Manitoba could in principle do this, with internal IT and clinical governance support. Requires institutional buy-in and budget.

Pros: stays within the public system, no commercialization complexity, addresses local need directly.
Cons: depends entirely on institutional appetite, doesn't scale beyond the home institution, still requires Health Canada clearance.

---

## What's most leveraged for you, right now

Given all of the above, the highest-leverage actions in the next 6–12 months are:

1. **Publish the retrospective paper.** This is the credibility currency for everything downstream.
2. **Secure a co-investigator relationship with an AI / ML group at U of M.** They unblock compute, modeling, and possibly regulatory expertise. The meeting you're about to have is the single most important step on this list.
3. **Submit a grant for prospective multi-site validation.** CIHR (Canadian Institutes of Health Research) Project Grant or Catalyst Grant; New Frontiers in Research Fund; potentially the Marathon of Hope cancer-data network. **This is where most of the money and timeline pressure lives.**
4. **Have one explicit conversation with your institution's tech-transfer office** about the long-term IP / commercialization landscape. They will tell you which paths are open, which are blocked, and how to keep options alive. *Do this before you co-author with industry or sign any data-use agreements that affect IP.*
5. **Identify a regulatory advisor early.** Even a 2-hour informal consultation with someone experienced in SaMD pathways will save months later. CADTH has resources; Health Canada has pre-submission consultation programs; some Canadian universities have offices that help.

You don't need to decide between Paths A, B, C, and D today. But know the menu, and know that decisions made now (who's on the data-use agreement, who's a co-author, who owns the model weights) shape which paths stay open.

---

## A grounding thought

The paper is the thing that proves the *idea* works. The next five years of work — regulatory, validation, integration, reimbursement — is what proves it *helps patients in the real world*. Both are valuable. They are different jobs, often done by different teams, with different funding sources and different career implications.

You are doing the first job well. Be deliberate about whether, when, and how you want to take on the second.

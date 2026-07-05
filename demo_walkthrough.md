# Live Demo Walkthrough — for a Medical-Oncology Colleague

*A 30–40 minute interactive demonstration that turns "I read your deck" into "I actually understand what you've built." This document is your script — what to open, in what order, what to say, what to point at.*

---

## Before they arrive (5 minutes)

Have these open on the Mac (don't switch apps while they're sitting down — it looks chaotic):

1. **Keynote / PowerPoint** with `meeting/colleague_explainer.pptx` loaded.
2. **A browser** with two tabs:
   - `overview.html` in the project folder (drag-drop it onto Chrome).
   - osf.io logged in, with your project page (osf.io/p2ctk) ready.
3. **Numbers (or Excel)** with `data/labels.csv` open.
4. **Finder** with `data/tiles/TCGA-3L-AA1B-…/` open showing the 500 tile thumbnails.
5. **Preview** with the demo figures from `data/demo/` open (run `python demo.py` first — see step "Run demo.py" below).
6. **A WSI viewer if available** — QuPath (free, qupath.github.io) loaded with one of the 3 pilot slides. If you don't have QuPath, skip this — the tile thumbnails in Finder are enough.

> **Run `python demo.py`** before they arrive. It writes three PNG figures to `data/demo/`:
> `fig_demo_tiles.png` (tile grid), `fig_demo_pca.png` (UNI2 PCA scatter), `fig_demo_feature.png` (one fingerprint).
> These are part of the demo and you should have them open in Preview, ready.

---

## The walkthrough (sequence + talk track)

### Step 1 — The 30-second pitch, verbal (no slides) — 1 min

Before opening anything. Sets context.

> *"You know ALASCCA. Aspirin halves recurrence in PI3K-altered CRC. The biomarker — PIK3CA, PIK3R1, PTEN — is what makes someone eligible. But NGS for these isn't universal, especially community sites. I've been building something that asks: can the H&E slide we already have for every patient flag who's likely eligible, so we use NGS as a triage step rather than a universal first test? Let me show you."*

### Step 2 — The deck (colleague_explainer.pptx) — 15 min

Open Keynote / PowerPoint. Walk through, narrating. Don't read the slides verbatim.

- Slide 2 (the 30-second version): use this as your roadmap.
- Slides 6–10 (the AI explainer): slow down here. This is where most colleagues check out — the analogies are deliberate; use them.
- Slide 11 (the cohort): "We'll look at this actual cohort in a minute."
- Slide 15 (what this is NOT): pause on this slide. Read it. Reviewers respect honest limits; so do peers.

### Step 3 — The cohort is real (`data/labels.csv`) — 4 min

Switch to Numbers / Excel.

> *"This is the actual labelled cohort the model trains on. 625 patients, every one from TCGA. Every label here was derived from real somatic mutation data, by code that's unit-tested on 30 scenarios."*

Do these three things:
- Sort by `alascca_group` — show them the 89 Group-A rows, then the Group B, then WT.
- Find one Group A patient and read out their mutation: "Here — `TCGA-3L-AA1B`, Group A. PIK3CA E545K hotspot. We're about to look at their slide."
- Filter by `pik3r1_any = 1` — show the 30 PIK3R1 patients. "This is the sparse head we pre-registered as feasibility, not powered."

> *"Notice 28% are eligible — that matches ALASCCA's actual screening yield of about 30%. Our labelling logic is calibrated."*

### Step 4 — The slide is real (QuPath, optional) — 4 min

If QuPath is installed, open `data/slides/TCGA-3L-AA1B-…svs`.

> *"This is the patient we just looked at. Real H&E. Stage I–III colon cancer. PIK3CA E545K confirmed by NGS in their TCGA record. Group A by ALASCCA criteria."*

Zoom around for 30 seconds. Point at obvious tumour, then obvious stroma, then a lymphocyte cluster. They'll do their own pathology — that's fine, they're a peer.

If you don't have QuPath, just say: *"That same patient's full slide image is 1–2 GB; we don't view it directly, the AI does."*

### Step 5 — What the AI actually sees (Finder + `fig_demo_tiles.png`) — 5 min

Switch to Finder, showing `data/tiles/TCGA-3L-AA1B-…/`.

> *"500 tiles per slide. Each one is 256 × 256 pixels at 20× magnification. The AI doesn't look at the whole slide at once — it processes each tile separately."*

Cmd-click a few thumbnails to open them in Preview. Show them obvious tumour tiles, obvious stroma tiles, mixed tiles.

Then switch to Preview with `fig_demo_tiles.png`.

> *"Here are three random tiles from each of three slides — one Group A patient, one Group B, one wild-type. This is the raw material the AI sees."*

### Step 6 — UNI2 is already learning (`fig_demo_pca.png`) — 5 min

Switch to Preview, `fig_demo_pca.png`.

> *"This is a 2D map of every single tile from those three slides — 1,500 dots, one per tile, colored by which patient. The map is made from the 1,536-number fingerprint UNI2 produces for each tile. We haven't trained anything yet. We've just run the foundation model."*

Pause for them to look. Most people see the clustering immediately.

> *"Each patient's tiles cluster together. That means UNI2's feature space already carries patient-level signal — biology that distinguishes one slide from another — before any task-specific training. The model we'll train sits on top of these features; it learns to combine them into a Group A / B / WT prediction. That's it. That's the whole technical idea."*

If they ask why the clusters separate — honest answer: *"Some of it is real biology, some of it is patient-specific things like tissue composition or scanner variation. That's exactly what training will sort out. And what MSI stratification controls for."*

### Step 7 — One tile, 1,536 numbers (`fig_demo_feature.png`) — 1 min

Briefly. Just to make "feature embedding" concrete.

> *"For interest — this is what one tile actually becomes. A 1,536-number vector. The whole pipeline is mapping each tile to a vector like this, then learning to weigh which tiles matter for the ALASCCA prediction."*

Don't dwell. It's a passing visual.

### Step 8 — The architecture (`overview.html`) — 3 min

Switch to the browser tab with `overview.html`.

> *"This is the whole pipeline on one page. Every box here is implemented in code, with tests. Each pre-registered hypothesis maps to one of these output heads."*

Trace your finger through: slides → tiles → UNI2 → attention-MIL → heads. Don't dwell on the architecture. Move on.

### Step 9 — The pre-registration is real (osf.io tab) — 3 min

Switch to the OSF tab.

> *"Before any modeling, the analysis plan is locked. Timestamp 24 May 2026. Embargoed for now — public at publication. Like ClinicalTrials.gov but for an observational study's methodology. It means we can't quietly change the primary endpoint when the data don't cooperate. Every deviation has to be declared."*

Show the date stamp. Show the registration card.

### Step 10 — Honest status (2 min)

Verbal again, no app to switch to. Run through:

> *"Where it stands: cohort labelled, pipeline validated on three real slides, pre-registered. Awaiting: full feature extraction on all 625 slides — talking to the U of M AI group about their cluster. Waiting for that, plus a pathologist co-author, plus dbGaP for CPTAC. Paper target: 6–8 months. Grant: year 2+."*

### Step 11 — Listen — 5–10 min

Stop talking. Ask:

> *"What's the part you're most skeptical of?"*

That question matters more than anything else you say. Peers reveal what's not landing when you give them permission to push.

---

## Total time

About 40 minutes if everything flows. Bias toward shorter — leave time for them to ask. If something is hitting, dwell; if it's not, move.

---

## Common colleague questions, and good answers

**"How is this different from the existing pathology AI tools?"**
> No commercial pathology AI tool predicts ALASCCA-eligibility specifically. Kather's 2025 paper is the closest precedent — they predicted other genes (APC, BMPR2, BRAF, KRAS, RNF43, TP53, ZNRF3), didn't address PIK3R1 / PTEN, didn't frame as trial eligibility. We're in a real gap.

**"How accurate will it be?"**
> The literature for similar tasks says 0.7–0.8 AUC for the single-gene heads. We haven't trained yet; we'll know in a few months. We pre-registered the thresholds: 0.75 macro-AUC on external validation for the headline claim.

**"Won't this just be picking up MSI?"**
> Best question. It's the one methodological landmine. We pre-registered an MSS-stratified analysis — if the signal collapses in MSS-only patients, we say so explicitly in the paper. It's not a thing we'd hide.

**"What about distribution shift — TCGA versus a real community lab?"**
> Real and acknowledged. TCGA training only takes you so far; external validation on CPTAC is the next test, and a prospective multi-site cohort is the grant proposal after that.

**"When will community oncologists actually be able to use it?"**
> Honest answer: years. Paper → prospective trial → regulatory clearance → integration. See `clinical_deployment_roadmap.md` for the full 5–10 year picture. The paper alone isn't a clinical tool.

**"Could it ever replace NGS?"**
> No, and we don't claim that. It's a pre-screen that decides who gets NGS. NGS remains the confirmatory test. Every flagged patient gets NGS; every NGS-confirmed patient is the one offered aspirin. The model just decides who skips the NGS-eligible queue and who joins it.

**"Why are you doing this?"**
> Because the ALASCCA result is good and the access gap to NGS is real. In settings without universal NGS, eligible patients aren't being identified. An H&E pre-screen is a credible way to close that gap without waiting for universal NGS to arrive.

**"What can I do?"**
> Pull `outreach_emails.md` — the section labelled "What I'd hope for from a medical-oncology colleague." Honest feedback, connections to AI / pathology people at U of M, and ideally enrolment of your own future CRC cases in a prospective cohort when we get there.

---

## After the demo — what to send them

Email them the `alascca_collaboration.zip` package. **START_HERE.md** inside tells them where to read next at their own pace.

If the demo went well, suggest a 20-minute follow-up in 2–3 weeks where they tell you what they thought.

If they want to be co-author, refer them to the OSF document and start the conversation about which contribution they'd make. **Don't** offer first or last authorship reflexively — those go to the people doing the work. Middle authorship is genuinely valuable and the right offer for "feedback + connections + maybe a clinical-framing review."

---

*This walkthrough assumes you've run `python demo.py` once before the meeting. If you haven't, do it now (~30 seconds) and have the three figures open in Preview before they arrive.*

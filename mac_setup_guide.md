# Mac Setup Guide — Day-One Environment for the Project

*Version 0.1 — 11 May 2026*

Goal: take a brand-new MacBook Pro out of the box and have it ready to run the project pipeline end-to-end, with one demo slide processed through tiling → features → prediction. Realistic total time: about half a day, mostly waiting on downloads and approval emails.

Written assuming Apple Silicon (M-series chip — M3 Pro, M3 Max, M4 Pro, M4 Max) and macOS Sequoia or later. Most steps work on Intel Macs too with minor adjustments noted.

You don't need a CS background to follow this. Every step has the exact command to copy-paste. When something looks like `this`, you type it into the Terminal application (Applications → Utilities → Terminal, or press ⌘+Space and type "Terminal").

---

## Before you start: what you'll have when done

After this guide:

- Mac configured with FileVault encryption (research-data appropriate).
- Homebrew package manager installed.
- OpenSlide system library installed (the bottleneck for almost everyone).
- Python 3.11 environment with the project's Python dependencies.
- HuggingFace account and CLI, logged in, UNI2 access requested.
- RunPod account with $20 credit, ready for cloud GPU work.
- The project repo cloned, all 29 unit tests passing.
- The TCGA fetch script run successfully — you'll have the real cohort numbers.

Total cost to get to this point: about $20 (the RunPod credit). Everything else is free.

---

## Step 0: macOS first-boot housekeeping (15 minutes)

When the Mac first powers on, walk through the standard setup wizard. Two things matter:

1. **Turn FileVault on.** System Settings → Privacy & Security → FileVault → Turn On. This encrypts the disk. Required for handling any patient-derived data, including TCGA. The Mac will keep working while it encrypts in the background.

2. **Choose where iCloud stores Documents.** System Settings → [Your Name] → iCloud → iCloud Drive → Apps that sync. Either turn iCloud Documents sync on or off — both are fine — but be intentional. Files in `~/Documents` will (or won't) sync to iCloud depending on what you pick. The project workspace folder (assumed to be `~/Documents/alascca-pathomics` throughout this guide — adjust for your local path) is small (~200 KB of docs + a few MB of code), so syncing it is harmless. *Slides and features should never live in iCloud-synced folders — they're too large.*

3. **Set up Time Machine** to an external SSD if you have one. The project's intellectual property is the code + documents (small, GitHub will back them up) and the trained model weights (medium, can be regenerated). The slides themselves don't need backup — re-downloadable from TCGA.

---

## Step 1: Install Xcode Command Line Tools (15 minutes, automated)

Open Terminal. Run:

```bash
xcode-select --install
```

A dialog will pop up asking to install the command line developer tools. Click Install. This downloads ~3 GB and takes 10–15 minutes depending on your connection. You can do other things while it runs.

When it finishes, verify with:

```bash
git --version
clang --version
```

Both should print version strings. If `git` is missing, the install didn't complete — re-run `xcode-select --install`.

---

## Step 2: Install Homebrew (5 minutes)

Homebrew is the macOS package manager. Almost every developer tool you'll need comes through it.

```bash
/bin/bash -c "$(curl -fsSL https://raw.githubusercontent.com/Homebrew/install/HEAD/install.sh)"
```

The installer will ask for your Mac password (the one you use to log in) and run for a few minutes. At the end it will print "Next steps:" with two `echo` commands — **copy and paste both of them** so that `brew` is on your PATH. They look like:

```bash
echo >> /Users/bharath/.zprofile
echo 'eval "$(/opt/homebrew/bin/brew shellenv)"' >> /Users/bharath/.zprofile
eval "$(/opt/homebrew/bin/brew shellenv)"
```

(Your username and path may differ — copy what the installer printed, not what's here.)

Verify:

```bash
brew --version
```

Should print something like `Homebrew 4.4.x`.

---

## Step 3: Install system libraries (10 minutes)

These are the underlying C libraries the Python pipeline needs.

```bash
brew install openslide python@3.11 git-lfs cmake
```

**OpenSlide** is the library that reads whole-slide pathology images (.svs files). It's a hard requirement for the tiling step. If this install fails, the pipeline will not work — don't proceed.

**python@3.11** is the Python interpreter version we'll target. (Python 3.12 also works; 3.13 may have minor compatibility quirks with some scientific libraries as of 2026.)

**git-lfs** is for handling large files in git (model checkpoints, if you ever commit them).

**cmake** is required by some scientific Python packages during install.

Verify:

```bash
openslide-show-properties --help     # should print usage
python3.11 --version                   # should print Python 3.11.x
```

If `openslide-show-properties` doesn't exist, try `which openslide` — Homebrew sometimes installs only the library, not the CLI tools, depending on version. The Python binding (`openslide-python`) doesn't need the CLI, only the library, so this is fine.

---

## Step 4: Set up Python environment for the project (10 minutes)

Navigate to your project folder. If you cloned this repo somewhere else, adjust the `cd` path:

```bash
cd ~/Documents/alascca-pathomics
```

Create a virtual environment so the project's dependencies don't conflict with your system Python:

```bash
python3.11 -m venv .venv
source .venv/bin/activate
```

You'll know it worked when your Terminal prompt shows `(.venv)` at the start. From now on, every time you open a new Terminal to work on this project, run:

```bash
cd ~/Documents/alascca-pathomics
source .venv/bin/activate
```

(Yes, this is annoying. You can add an alias to your `~/.zshrc` if you want it as a one-liner later.)

Upgrade pip and install the project's dependencies:

```bash
pip install --upgrade pip
pip install -r requirements.txt
```

This will pull torch, transformers, timm, openslide-python, torchstain, scikit-learn, pandas, etc. It takes 5–15 minutes. PyTorch is the largest at ~250 MB. On Apple Silicon, you get the MPS-enabled build automatically.

Verify the install:

```bash
python -c "
import torch
import openslide
import timm
import pandas
print('torch', torch.__version__, 'MPS available:', torch.backends.mps.is_available())
print('openslide', openslide.__library_version__)
print('timm', timm.__version__)
print('pandas', pandas.__version__)
"
```

You should see version strings and `MPS available: True`. If any import fails, that's where to focus your debugging.

Run the project's test suite:

```bash
python -m pytest tests/ -v
```

Expected: `29 passed`. If you see failures, something in the install didn't work — read the first failing test's error message and fix that before continuing.

---

## Step 5: HuggingFace setup and UNI2 access (15 minutes, plus 1–3 day wait)

The pathology foundation model lives on HuggingFace.

1. Go to https://huggingface.co and create a free account. Use your institutional email — gated-model requests are evaluated for academic affiliation.

2. After signing in, go to https://huggingface.co/MahmoodLab/UNI2-h. Click the "Agree and request access" button. Fill in the short form (your institutional affiliation, intended use). Submit.

3. While that's pending, generate an access token: https://huggingface.co/settings/tokens → New token. Name it "macbook-cli", choose "Read" permissions. Copy the token (it starts with `hf_`).

4. In your project terminal (with `.venv` active):

```bash
pip install huggingface-hub
huggingface-cli login
```

Paste the token when prompted. Press N when it asks about git credentials (unless you'll be pushing models, which you won't).

5. Verify the login:

```bash
huggingface-cli whoami
```

Should print your username.

The UNI2 access request typically gets approved within 1–3 business days. You'll get an email. Until then, you can do everything else; only the feature-extraction step needs UNI2.

If you want to start without waiting, the pipeline also supports ResNet50 (ImageNet-pretrained, no auth needed) as a baseline backbone via `scripts/03_extract_features.py --backbone resnet50`. AUCs will be lower than UNI2 but the plumbing works identically.

---

## Step 6: RunPod account for cloud GPU (15 minutes)

RunPod is the easiest cloud-GPU provider for sporadic research work. Lambda Labs and Vast.ai are alternatives.

1. Go to https://www.runpod.io and create an account.

2. Add $20 of credit (your card or PayPal). This is enough for a full TCGA-COAD feature extraction pass plus headroom for re-runs.

3. Familiarize yourself with the layout:
   - **Pods** = on-demand GPU instances. Spun up when you need them, shut down when you don't, billed per second.
   - **Templates** = pre-built Docker images. The "RunPod PyTorch 2.4" template is what you'll use — it has Python, PyTorch, CUDA, Jupyter pre-installed.
   - **Storage** = optional persistent volumes you can mount across pod sessions.

4. Test the workflow before you need it. Launch a small pod:
   - Click Deploy → Community Cloud (cheaper than Secure Cloud for this work) → choose any RTX 4090 instance at ~$0.40–0.60/hour → Template: RunPod PyTorch 2.4.
   - Wait 30–60 seconds for it to boot.
   - Click Connect → "Connect to HTTP Service (Port 8888)". This opens Jupyter Lab in your browser.
   - In Jupyter, open a terminal (File → New → Terminal) and run `nvidia-smi`. You should see GPU info.
   - Important: **click "Stop" on the pod when you're done.** Otherwise you keep getting billed by the second. The "Stop" preserves your storage; "Terminate" wipes it. For learning, Stop is fine.

You won't actually run the feature extractor today — that comes later when you have data. But you've now confirmed the cloud workflow works.

---

## Step 7: Run the cohort fetch — get your real numbers (5 minutes)

This is the first concrete piece of project work. It pulls the TCGA-COAD/READ slide manifest and open MAF, with no authentication needed.

In your project terminal (with `.venv` active):

```bash
mkdir -p data
python scripts/01_fetch_tcga.py --out data/
```

This writes:
- `data/slides_manifest.tsv` — about 6,000 rows describing every diagnostic SVS slide in TCGA-COAD+READ, with file_id, patient_id, file size, MD5.
- `data/maf.tsv` — about 5,000–8,000 mutation rows filtered to PIK3CA / PIK3R1 / PTEN / KRAS / BRAF.

Total time: 2–5 minutes. The MAF download is the slow part.

Now label the cohort:

```bash
python -c "
import pandas as pd
from pathomics.labels import label_cohort_from_maf

maf = pd.read_csv('data/maf.tsv', sep='\t', low_memory=False)
slides = pd.read_csv('data/slides_manifest.tsv', sep='\t')

# Patients with diagnostic slides
slide_patients = slides['patient_id'].dropna().unique().tolist()
print(f'Slide cohort: {len(slide_patients)} unique patients')

labels = label_cohort_from_maf(maf, extra_patients=slide_patients)
print(f'Total cohort: {len(labels)} patients')
print()
print('ALASCCA group breakdown:')
print(labels['alascca_group'].value_counts())
print()
print('Per-gene positivity:')
print(labels[['pik3ca_any','pik3r1_any','pten_any','kras_any','braf_v600e']].sum())
print()
labels.to_csv('data/labels.csv', index=False)
print('Saved → data/labels.csv')
"
```

Expected output (approximate, will vary by ±a few):

```
Slide cohort: ~620 unique patients
Total cohort: ~620 patients

ALASCCA group breakdown:
WT    ~430
A     ~110
B      ~75

Per-gene positivity:
pik3ca_any    ~135
pik3r1_any     ~28
pten_any       ~35
kras_any      ~250
braf_v600e     ~50
```

**This is the moment to update `study_protocol.md` §7.** Replace the projected ranges with point estimates. Update `cohort_projections.md` similarly. The numbers above are the real numbers — everything downstream now has a concrete denominator.

---

## Step 8: Smoke test on a single TCGA slide (45 minutes)

Optional but recommended before committing to a full cohort run. Picks one slide, runs it through the whole pipeline.

1. From `data/slides_manifest.tsv`, pick a slide with a known PIK3CA hotspot patient. Get its `file_id`. Or just take any Group A patient from `data/labels.csv` and find their slide in the manifest.

2. Download that one slide. Install gdc-client (~10 MB):

```bash
brew install gdc-client     # or download from https://gdc.cancer.gov/access-data/gdc-data-transfer-tool
```

Create a tiny manifest with just one slide:

```bash
head -1 data/slides_manifest.tsv > data/one_slide.tsv
grep -m1 "<FILE_ID_FROM_STEP_1>" data/slides_manifest.tsv >> data/one_slide.tsv
mkdir -p data/slides
gdc-client download -m data/one_slide.tsv -d data/slides
```

Slide downloads are 1–3 GB and take 5–20 minutes depending on connection.

3. Tile that slide:

```bash
python scripts/02_tile_slides.py --slides data/slides --out data/tiles --max-tiles 200
```

Should produce ~200 tile PNGs in `data/tiles/<slide_id>/` plus a `manifest.json`. Verify in Finder — open one of the PNGs to confirm tissue is actually visible.

4. Extract features (using a ResNet50 fallback if UNI2 access isn't granted yet):

```bash
# If UNI2 access is granted:
python scripts/03_extract_features.py --tiles data/tiles --out data/features

# Otherwise (no auth needed):
python scripts/03_extract_features.py --tiles data/tiles --out data/features --backbone resnet50
```

On an M3/M4 Pro this takes 1–3 minutes for 200 tiles. (UNI2 will be ~3× slower than ResNet50 but more meaningful features.) Verify `data/features/<slide_id>.npy` exists.

If you got this far, the full pipeline works on your machine. The remaining scaling is just "do this 600 more times" — which is where cloud GPU comes in.

---

## Step 9: Set up a Git repository for the project (10 minutes, optional but recommended)

You should version-control the code and documents. Initialize Git in the project folder if it isn't already a Git repo:

```bash
cd ~/Documents/alascca-pathomics
git status                   # if this errors, you need to init
git init
git add -A
git commit -m "Initial commit: project skeleton, v0.2 protocol, code + docs"
```

The `.gitignore` already excludes `data/`, `runs/`, `*.svs`, `*.npy`, and other large files — those should never be committed.

Push to a private repo on GitHub:

```bash
# After creating an empty repo on github.com:
git remote add origin git@github.com:<your-username>/alascca-pathomics.git
git branch -M main
git push -u origin main
```

(You'll need to set up an SSH key on GitHub first — instructions: https://docs.github.com/en/authentication/connecting-to-github-with-ssh)

Make the repo public **only after** the paper is published, not before.

---

## Troubleshooting cheat sheet

### `openslide-python` import fails with "cannot find OpenSlide"

The Python binding can't find the system library. Try:

```bash
brew reinstall openslide
echo 'export DYLD_LIBRARY_PATH="/opt/homebrew/lib:$DYLD_LIBRARY_PATH"' >> ~/.zshrc
source ~/.zshrc
```

Then in your venv: `pip install --force-reinstall --no-cache-dir openslide-python`.

### PyTorch MPS works but is slow on UNI2

This is expected. M-series GPU is roughly half the throughput of an NVIDIA RTX 4090 on ViT-H inference, and unified memory means you can't keep the model warm if you're also browsing. Recommendation: do UNI2 feature extraction on RunPod, MIL training on the Mac. The MIL trains on cached features in seconds per epoch.

### `pip install` is slow

Apple Silicon Macs get pre-built wheels for almost everything, so pip is fast for us. If something is genuinely slow, it's probably building from source — usually `lxml`, `Pillow`, or `opencv`. Wait it out; happens once. If a build fails, paste the last 30 lines of error into a help channel — Apple Silicon source builds occasionally fail on libraries that haven't updated for it yet.

### `pytest` can't find `pathomics`

You ran pytest from outside the project root, or you forgot to `source .venv/bin/activate`. Fix:

```bash
cd ~/Documents/alascca-pathomics
source .venv/bin/activate
python -m pytest tests/ -v
```

### HuggingFace UNI2 access denied

Reasons it can be denied: non-institutional email, missing affiliation, or unclear intended use. Re-apply with a more detailed use statement: "Retrospective methodological study predicting PI3K-pathway alterations from H&E in colorectal cancer. PI: Bharath, MD, [Institution]. Pre-registered on OSF (DOI ...). Code public on GitHub. Funded by [self/grant]." MahmoodLab approves academic-affiliated requests routinely.

### TCGA-COAD slide download fails on `gdc-client`

Most diagnostic slides are open-access, but some specific slides have access restrictions that gdc-client surfaces awkwardly. If a single slide errors, skip it (add the file_id to a `--skip` list, or just move on — you have many slides). If everything fails, you may need to update gdc-client (`brew upgrade gdc-client`) or check that you're not behind a corporate proxy that blocks `api.gdc.cancer.gov`.

### "Disk full" while tiling

A full TCGA-COAD cohort, tiled at 256×256 PNGs with ~1000 tiles per slide, is roughly 200–400 GB. Don't tile to your laptop SSD — tile to an external SSD, or do tiling on RunPod with a 500 GB volume mount, or use the in-memory tiling option (`--no-save-tiles` if you add that flag to the script).

---

## A realistic day-one timeline

For an oncologist without prior Mac developer experience, here's what a fully populated first day looks like:

| Time | Activity |
|---|---|
| 0:00 | Unbox Mac, run first-boot wizard, enable FileVault |
| 0:30 | `xcode-select --install` — let it run in background, get coffee |
| 0:45 | Install Homebrew |
| 1:00 | `brew install openslide python@3.11 git-lfs cmake` |
| 1:15 | Clone repo, create venv, `pip install -r requirements.txt` |
| 1:45 | Run `pytest` — 29 tests should pass |
| 2:00 | Create HuggingFace account, request UNI2 access, login via CLI |
| 2:15 | Create RunPod account, add $20 credit, test pod launch + shutdown |
| 2:45 | Run `scripts/01_fetch_tcga.py`, get real cohort numbers |
| 3:00 | Update `study_protocol.md` §7 with actual numbers; commit to Git |
| 3:30 | Done. Take a break. |

That gets you to "ready to run real experiments" in one afternoon, assuming nothing breaks. Allow another afternoon for inevitable troubleshooting.

The smoke-test step (downloading and tiling one slide) is optional for day one and is more useful to do after UNI2 access lands, so you can test features with the real backbone.

---

## What to do after day one

1. Send the pathologist outreach email (`outreach_emails.md`).
2. Email your institution to identify your dbGaP Signing Official.
3. Submit IRB exemption (template in `data_access_plan.md` §6).
4. Read the full NEJM ALASCCA paper (if your institution has access). Update `study_protocol.md` §4.4 if the substitution list differs from what we assumed.
5. When UNI2 access lands, run the smoke test on a single slide.
6. When the pathologist co-author is recruited, share the protocol and the labels.csv for joint review.
7. When the protocol is locked, pre-register on OSF.

These items aren't sequential — most can happen in parallel.

---

## A note on Apple Silicon specifically

The recommended config — MacBook Pro 14" with M4 Pro chip and 24–48 GB unified memory — is enough for everything except the UNI2 feature-extraction step. For that, the cloud GPU is the right answer.

If you ordered an M4 Max with 64+ GB, you have enough memory to run UNI2 inference locally, but it's still ~3× slower than an A100 on RunPod and you don't get much for the extra time. Stick with cloud GPU for feature extraction.

If you ordered a base-config M4 with 16 GB, MIL training will still work fine on cached features, but `pip install torch` might surprise you with memory pressure during install. Close other apps during setup.

---

*This guide assumes things go right. They mostly will. When they don't, the troubleshooting cheat sheet covers ~80% of common issues, and the rest are quick to find in StackOverflow or Apple Developer forums. Don't sink more than 30 minutes on any one error before asking for help.*

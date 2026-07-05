"""Download the FULL TCGA-COAD/READ slide cohort to data/slides/.

Run on the cloud pod (RunPod). Reads the slide manifest, downloads every
diagnostic SVS that is not already on disk. Resume-safe: re-running skips
any slide that already exists locally.

Usage:
    python download_full.py
    python download_full.py --max 50          # debug; cap at N slides
    python download_full.py --workers 4       # parallel downloads

Expected: ~700 GB to 1.8 TB total, 6-12 hours on a decent connection.
"""

import argparse
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import pandas as pd
import requests


def download_one(row, out_dir):
    fid = row["file_id"]
    fname = row["file_name"]
    pid = row.get("patient_id", "?")
    dest = out_dir / fname

    if dest.exists() and dest.stat().st_size > 1_000_000:
        return ("skip", pid, fname, dest.stat().st_size)

    url = f"https://api.gdc.cancer.gov/data/{fid}"
    tmp = dest.with_suffix(".tmp")
    t0 = time.time()
    try:
        with requests.get(url, stream=True, timeout=600) as r:
            r.raise_for_status()
            with open(tmp, "wb") as f:
                for chunk in r.iter_content(chunk_size=1 << 20):
                    f.write(chunk)
        tmp.rename(dest)
        elapsed = time.time() - t0
        return ("ok", pid, fname, dest.stat().st_size, elapsed)
    except Exception as e:
        if tmp.exists():
            tmp.unlink()
        return ("err", pid, fname, str(e))


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--manifest", default="data/slides_manifest.tsv")
    p.add_argument("--out", default="data/slides")
    p.add_argument("--max", type=int, default=None, help="cap for debugging")
    p.add_argument("--workers", type=int, default=2,
                   help="parallel downloads (be gentle with the GDC; 2-4 max)")
    args = p.parse_args(argv)

    manifest = pd.read_csv(args.manifest, sep="\t")
    if args.max:
        manifest = manifest.head(args.max)
    out_dir = Path(args.out); out_dir.mkdir(parents=True, exist_ok=True)

    total = len(manifest)
    print(f"Downloading up to {total} slides to {out_dir} "
          f"(workers={args.workers})", flush=True)

    n_ok = n_skip = n_err = 0
    n_bytes = 0
    t0 = time.time()
    rows = list(manifest.to_dict("records"))

    with ThreadPoolExecutor(max_workers=args.workers) as ex:
        futures = {ex.submit(download_one, r, out_dir): r for r in rows}
        for i, fut in enumerate(as_completed(futures), 1):
            res = fut.result()
            tag = res[0]
            if tag == "skip":
                n_skip += 1
                _, pid, fname, sz = res
                print(f"  [{i}/{total}] skip {pid} ({sz/1e6:.0f} MB - already on disk)",
                      flush=True)
            elif tag == "ok":
                n_ok += 1
                _, pid, fname, sz, dt = res
                n_bytes += sz
                rate = sz / dt / 1e6 if dt else 0
                gb_total = n_bytes / 1e9
                elapsed_min = (time.time() - t0) / 60
                print(f"  [{i}/{total}] ok   {pid} ({sz/1e6:.0f} MB at {rate:.1f} MB/s, "
                      f"cumulative {gb_total:.1f} GB in {elapsed_min:.1f} min)",
                      flush=True)
            else:
                n_err += 1
                _, pid, fname, errmsg = res
                print(f"  [{i}/{total}] ERR  {pid}: {errmsg}", flush=True)

    elapsed_min = (time.time() - t0) / 60
    print(f"\nDone. ok={n_ok}, skip={n_skip}, err={n_err}, "
          f"downloaded {n_bytes/1e9:.1f} GB in {elapsed_min:.1f} min", flush=True)
    if n_err:
        sys.exit(1)


if __name__ == "__main__":
    main()

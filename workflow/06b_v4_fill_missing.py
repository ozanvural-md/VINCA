#!/usr/bin/env python3
"""06b_v4_fill_missing.py — fills rows where the gnomAD v4 second filter was never applied (v4_* empty).

Context: when the downstream steps were run WITHOUT v4 (VINCAS_NOV4=1), the .v4.tsv files HAVE the v4_*
columns but they are ALL EMPTY (a fill that selects only v4_flag=="v4_fetcherr" rows does not find them).

This script selects rows with an EMPTY v4_af, fetches those positions from gnomAD v4.1 and updates ONLY
the v4_* columns; it does NOT touch the enrich column (hg38_variant). Do NOT use 06_gnomad_v4_cohort.py
for this: it REBUILDS .v4.tsv from .hg38.tsv and drops the columns added by later steps.

Idempotent: a fetched row gets "absent" or a value and is not selected again.

  python3 workflow/06b_v4_fill_missing.py --dry-run   # count first
  python3 workflow/06b_v4_fill_missing.py             # then run
"""
import csv, glob, os, sys, collections, argparse
from concurrent.futures import ThreadPoolExecutor
import importlib.util
_spec = importlib.util.spec_from_file_location(
    "gnomad_v4_cohort", os.path.join(os.path.dirname(os.path.abspath(__file__)), "06_gnomad_v4_cohort.py"))
g = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(g)   # same fetch + flag functions

ROOT = os.environ.get("VINCAS_ROOT", ".")
V4COLS = ["v4_af", "v4_ac", "v4_nhomalt", "v4_grpmax", "v4_flag"]

ap = argparse.ArgumentParser()
ap.add_argument("--dry-run", action="store_true")
ap.add_argument("--workers", type=int, default=8)
a = ap.parse_args()

FILES = [f for f in sorted(glob.glob(f"{ROOT}/vincas_out/PATIENT_*.candidates.v4.tsv"))
         if "/._" not in f]

def empty(v):
    # NOV4 mode writes "." as a placeholder in the v4 columns (NOT an empty string).
    # Real values are a numeric AF, fetched-but-absent rows are "absent" -> neither is selected.
    return v is None or str(v).strip() in ("", ".")

# 1) collect the unique positions of rows with an EMPTY v4
by_chrom = collections.defaultdict(set)
per_file = {}
n_rows = 0
for path in FILES:
    with open(path, newline="") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    if not rows:
        continue
    h = rows[0]
    try:
        ci = {c: h.index(c) for c in ["ref", "alt", "hg38_chrom", "hg38_pos",
                                      "gene_class"] + V4COLS}
    except ValueError:
        continue
    has = False
    for r in rows[1:]:
        if not r or len(r) <= ci["v4_flag"]:
            continue
        if not empty(r[ci["v4_af"]]):
            continue                      # already filled -> skip (idempotent)
        hp = r[ci["hg38_pos"]]
        if empty(hp):
            continue                      # lift-unmapped -> cannot be fetched
        by_chrom[r[ci["hg38_chrom"]]].add(int(hp))
        n_rows += 1
        has = True
    if has:
        per_file[path] = (h, rows, ci)

npos = sum(len(s) for s in by_chrom.values())
print(f"empty v4 in {len(per_file)} files, {n_rows} rows, {npos} unique positions, "
      f"{len(by_chrom)} chromosomes")
if not npos:
    print("no empty v4 - nothing to do."); sys.exit(0)
if a.dry_run:
    for c in sorted(by_chrom):
        print(f"  {c}: {len(by_chrom[c])} positions")
    print("\n(dry-run - nothing written)"); sys.exit(0)

# 2) fetch chromosome by chromosome in parallel (chunked + retry - g.fetch_chrom)
print(f"fetching ({a.workers} in parallel)...", flush=True)
v4 = {}; failed = []
with ThreadPoolExecutor(max_workers=a.workers) as ex:
    futs = {ex.submit(g.fetch_chrom, c, by_chrom[c], g.V4_REMOTE): c
            for c in sorted(by_chrom)}
    for fut in futs:
        c, d, ok = fut.result()
        if ok:
            v4.update(d); print(f"  {c}: {len(by_chrom[c])} positions -> {len(d)} records", flush=True)
        else:
            failed.append(c); print(f"  {c}: FETCH FAILED", flush=True)
if failed:
    print(f"!! chromosomes not fetched: {sorted(failed)} - those rows stay EMPTY, "
          f"the script can be run again.")

# 3) fill in (by column NAME; enrich columns untouched; atomic write)
found = absent = flagged = skipped = 0
for path, (h, rows, ci) in per_file.items():
    for r in rows[1:]:
        if not r or len(r) <= ci["v4_flag"]:
            continue
        if not empty(r[ci["v4_af"]]) or empty(r[ci["hg38_pos"]]):
            continue
        c = r[ci["hg38_chrom"]]
        if c in failed:
            skipped += 1; continue        # leave empty, can be retried
        key = (c, str(r[ci["hg38_pos"]]), r[ci["ref"]], r[ci["alt"]])
        rec = v4.get(key)
        if rec is None:
            r[ci["v4_af"]] = "absent"; r[ci["v4_ac"]] = ""; r[ci["v4_nhomalt"]] = ""
            r[ci["v4_grpmax"]] = ""; r[ci["v4_flag"]] = ""
            absent += 1
        else:
            af, ac, nh, gm = rec
            flag = g.v4_flag(r[ci["gene_class"]], af, nh, gm)
            r[ci["v4_af"]] = af; r[ci["v4_ac"]] = ac; r[ci["v4_nhomalt"]] = nh
            r[ci["v4_grpmax"]] = gm; r[ci["v4_flag"]] = flag
            found += 1
            if flag:
                flagged += 1
    tmp = path + ".tmp"
    with open(tmp, "w", newline="") as fh:
        csv.writer(fh, delimiter="\t", lineterminator="\n").writerows(rows)
    os.replace(tmp, path)

print(f"--- filled: in_v4={found} absent={absent} flagged={flagged} skipped={skipped}")
print("NEXT: python3 workflow/08_merge_cohort.py && python3 workflow/08b_tsv2xlsx.py review/all_candidates.v4.tsv")

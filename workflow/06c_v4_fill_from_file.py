#!/usr/bin/env python3
"""06c_v4_fill_from_file.py — fills v4 columns from a raw gnomAD v4 fetch made on ANOTHER machine.
Why: from some networks the remote gnomAD v4 fetch (GCS, HTTP/2) is blocked or very slow. The same
fetch can then be run on a machine with good access to the bucket -> raw output (chrom pos ref alt
AF AC nhomalt AF_grpmax), exactly the dict format produced by 06_gnomad_v4_cohort.fetch_chrom.

SAME fill logic as 06b; the only difference: read from a file instead of a remote fetch.
- Updates ONLY the 5 v4_* columns (by NAME) of v4_fetcherr rows; does NOT touch hg38_variant.
- v4_flag is computed with 06_gnomad_v4_cohort.v4_flag (dom grpmax>=1e-4 / rec >=1e-2 / nhomalt>2).
- Position fetched but allele missing -> 'absent' (= rare). Chromosome never fetched (alt contig)
  -> stays fetcherr (never wrongly called 'absent').
Usage: python3 workflow/06c_v4_fill_from_file.py [logs/v4_results.tsv]
Then:  python3 workflow/08_merge_cohort.py
"""
import csv, glob, os, sys
import importlib.util
_spec = importlib.util.spec_from_file_location(
    "gnomad_v4_cohort", os.path.join(os.path.dirname(os.path.abspath(__file__)), "06_gnomad_v4_cohort.py"))
g = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(g)   # same fetch + flag functions

ROOT = os.environ.get("VINCAS_ROOT", ".")
V4RES = sys.argv[1] if len(sys.argv) > 1 else f"{ROOT}/logs/v4_results.tsv"
FILES = [f for f in sorted(glob.glob(f"{ROOT}/vincas_out/PATIENT_*.candidates.v4.tsv")) if "/._" not in f]
V4COLS = ["v4_af", "v4_ac", "v4_nhomalt", "v4_grpmax", "v4_flag"]

# 1) load the external raw fetch: (chrom,pos,ref,alt) -> (af,ac,nhomalt,grpmax)
v4 = {}; qchrom = set()
with open(V4RES) as fh:
    for ln in fh:
        f = ln.rstrip("\n").split("\t")
        if len(f) < 8:
            continue
        v4[(f[0], f[1], f[2], f[3])] = (f[4], f[5], f[6], f[7])
        qchrom.add(f[0])                       # fetched chromosomes (to tell alt contigs apart)
print(f"external fetch: {len(v4)} v4 records, {len(qchrom)} chromosomes ({V4RES})")

# 2) fill the v4_fetcherr rows of every candidate file
tot_found = tot_absent = tot_flag = tot_err = tot_files = 0
for path in FILES:
    with open(path, newline="") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    if not rows:
        continue
    h = rows[0]
    try:
        ci = {c: h.index(c) for c in ["ref", "alt", "hg38_chrom", "hg38_pos", "gene_class"] + V4COLS}
    except ValueError:
        continue
    changed = False
    for r in rows[1:]:
        if not r or r[ci["v4_flag"]] != "v4_fetcherr":
            continue
        chrom = r[ci["hg38_chrom"]]
        key = (chrom, str(r[ci["hg38_pos"]]), r[ci["ref"]], r[ci["alt"]])
        rec = v4.get(key)
        if rec is not None:
            af, ac, nh, gm = rec
            flag = g.v4_flag(r[ci["gene_class"]], af, nh, gm)
            r[ci["v4_af"]], r[ci["v4_ac"]], r[ci["v4_nhomalt"]], r[ci["v4_grpmax"]], r[ci["v4_flag"]] = af, ac, nh, gm, flag
            tot_found += 1
            if flag:
                tot_flag += 1
            changed = True
        elif chrom in qchrom:                  # position fetched, allele missing -> absent
            r[ci["v4_af"]] = "absent"; r[ci["v4_ac"]] = ""; r[ci["v4_nhomalt"]] = ""
            r[ci["v4_grpmax"]] = ""; r[ci["v4_flag"]] = ""
            tot_absent += 1
            changed = True
        else:                                  # chromosome never fetched (alt contig) -> keep fetcherr
            tot_err += 1
    if changed:
        tmp = path + ".tmp"
        with open(tmp, "w", newline="") as fh:
            csv.writer(fh, delimiter="\t", lineterminator="\n").writerows(rows)
        os.replace(tmp, path)
        tot_files += 1

print(f"--- {tot_files} files filled: in_v4={tot_found}  absent={tot_absent}  flagged={tot_flag}  still_fetcherr={tot_err}")
print("NEXT: python3 workflow/08_merge_cohort.py")

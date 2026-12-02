#!/usr/bin/env python3
"""
06_gnomad_v4_cohort.py — COHORT-level gnomAD v4 second filter (efficient).

Takes many candidate hg38 TSVs, pools ALL positions and runs ONE v4 query per chromosome (not per
patient) -> adds the v4 columns to every file. The costly remote tabix index fetch is thus paid once for
the cohort, not once per patient.

Applies the SAME gates as the filter to v4 but does NOT delete: rows are flagged (warning approach).
Match: hg38_chrom:hg38_pos:ref:alt (ref/alt from hg19; identical on the + strand).

Usage:
  python3 06_gnomad_v4_cohort.py --tsvs vincas_out/*.candidates.hg38.tsv
  (each X.candidates.hg38.tsv -> X.candidates.v4.tsv)
  --v4-base can point to a local folder instead.
"""
import argparse
import csv
import os
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor

# VEP_BCFTOOLS env > 'bcftools' on PATH (the vep conda env)
BCFTOOLS = os.environ.get("VEP_BCFTOOLS", "bcftools")
V4_REMOTE = ("https://storage.googleapis.com/gcp-public-data--gnomad/"
             "release/4.1/vcf/exomes")
NHOM_MAX = 2
AF_DOM = 1e-4
AF_REC = 1e-2
COLS = ("ref", "alt", "hg38_chrom", "hg38_pos", "lift_status", "gene_class")


def fnum(x):
    if x in (".", "", None):
        return None
    try:
        return float(x)
    except ValueError:
        return None


def inum(x):
    v = fnum(x)
    return int(v) if v is not None else None


# The remote gnomAD files are very large (chrX 5.7 GB). Fetching all positions in ONE long stream can hit
# an HTTP/2 "framing layer" error on GCS (libcurl error 16): the stream may break half-way; bcftools then
# returns rc!=0 AND an INCOMPLETE set of records. Ignoring rc = silent loss of variants (wrong AF gate).
# Fix: split the positions into small groups; short streams do not hit the framing error. A group with
# rc!=0 is retried; if no attempt returns rc=0 the fetch is unreliable (ok=False -> caller flags 'v4_fetcherr').
FETCH_CHUNK = 10
FETCH_BATCH_RETRIES = 5


def _fetch_batch(chrom, positions, url):
    """One bcftools fetch (short stream) -> (dict, ok). ok=False on a pipe/remote error."""
    with tempfile.NamedTemporaryFile("w", suffix=".reg", delete=False) as rf:
        for p in sorted(positions):
            rf.write(f"{chrom}\t{p}\n")
        regpath = rf.name
    fmt = "%CHROM\\t%POS\\t%REF\\t%ALT\\t%INFO/AF\\t%INFO/AC\\t%INFO/nhomalt\\t%INFO/AF_grpmax\\n"
    try:
        p1 = subprocess.Popen([BCFTOOLS, "view", "-R", regpath, url],
                              stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
        p2 = subprocess.Popen([BCFTOOLS, "norm", "-m-any"],
                              stdin=p1.stdout, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
        p3 = subprocess.Popen([BCFTOOLS, "query", "-f", fmt],
                              stdin=p2.stdout, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
        p1.stdout.close(); p2.stdout.close()
        out, _ = p3.communicate()
        rc1 = p1.wait()
    finally:
        os.unlink(regpath)
    d = {}
    for line in out.splitlines():
        f = line.split("\t")
        if len(f) < 8:
            continue
        d[(f[0], f[1], f[2], f[3])] = (f[4], f[5], f[6], f[7])
    return d, (rc1 == 0)


def _fetch_batch_retry(chrom, batch, url, retries):
    for attempt in range(1, retries + 1):
        bd, bok = _fetch_batch(chrom, batch, url)
        if bok:
            return bd, True
        time.sleep(1.0 * attempt)
    return {}, False


def _fetch_once(chrom, positions, v4_base):
    """ADAPTIVE fetch: first ONE large request (all positions; fast on normal chromosomes, one stream).
    If it fails (HTTP/2 framing on a large file such as chrX) that part is split, down to FETCH_CHUNK.
    Most chromosomes thus finish in one request (~10x faster) and only the problematic one falls back to
    small parts. -> (dict, ok). ok=False: a sub-part could not be fetched at all."""
    url = f"{v4_base}/gnomad.exomes.v4.1.sites.{chrom}.vcf.bgz"
    pos = sorted(positions)
    d = {}

    def fetch(batch, size):
        """split batch into sub-groups of `size`; split a failing sub-group further."""
        for i in range(0, len(batch), size):
            sub = batch[i:i + size]
            bd, ok = _fetch_batch_retry(chrom, sub, url, retries=3)
            if ok:
                d.update(bd)
            elif size > FETCH_CHUNK:
                smaller = max(FETCH_CHUNK, size // 5)
                if not fetch(sub, smaller):      # go down to smaller parts
                    return False
            else:
                return False                     # failed even at the smallest size -> unreliable
        return True

    ok = fetch(pos, max(len(pos), 1))            # first attempt: ONE request (all positions)
    return d, ok


def fetch_chrom(chrom, positions, v4_base, retries=3):
    """Fetch with retries -> (chrom, dict, ok). ok=False if every attempt failed."""
    for attempt in range(1, retries + 1):
        d, ok = _fetch_once(chrom, positions, v4_base)
        if ok:
            return chrom, d, True
        if attempt < retries:
            time.sleep(2 * attempt)   # simple backoff
    return chrom, {}, False


def v4_flag(gene_class, af, nh, grpmax):
    """Frequency-based v4 flag. NOTE: the raw het-count gate was REMOVED: v4's 730k samples are ~6x v2's
    125k, so the '>2 carriers' gate tuned for v2 wrongly flagged even ultra-rare variants in v4.
    A frequency (grpmax) does not depend on sample size."""
    reasons = []
    nhv = inum(nh)
    gmv, afv = fnum(grpmax), fnum(af)
    freq = gmv if gmv is not None else afv      # grpmax (pop-max) preferred; else global AF
    gc = (gene_class or "").lower()
    if freq is not None:
        if "recessive" in gc:
            if freq >= AF_REC:
                reasons.append("v4_af_res")
        elif freq >= AF_DOM:       # dominant / X-linked / hemizygous / unclassified -> strict dominant gate (safety net)
            reasons.append("v4_af_dom")
    if nhv is not None and nhv > NHOM_MAX:       # healthy homozygotes: cannot occur for ultra-rare variants
        reasons.append("v4_nhomalt")
    return ";".join(reasons)


def main():
    global AF_DOM, AF_REC, NHOM_MAX
    ap = argparse.ArgumentParser()
    ap.add_argument("--tsvs", nargs="+", required=True)
    ap.add_argument("--v4-base", default=V4_REMOTE)
    ap.add_argument("--workers", type=int, default=8, help="chromosomes fetched in parallel")
    ap.add_argument("--af-dominant", type=float, default=AF_DOM,
                    help="dominant gene: flag if v4 grpmax >= this (frequency, sample-size independent). 1e-5 = stricter near-absence")
    ap.add_argument("--af-recessive", type=float, default=AF_REC,
                    help="recessive gene: flag if v4 grpmax >= this")
    ap.add_argument("--nhom-max", type=int, default=NHOM_MAX, help="flag if v4 nhomalt > this")
    args = ap.parse_args()
    AF_DOM, AF_REC, NHOM_MAX = args.af_dominant, args.af_recessive, args.nhom_max

    # 1) Read all files; pool the lifted ('ok') positions per chromosome
    files = {}
    by_chrom = {}
    for path in args.tsvs:
        with open(path, newline="") as fh:
            rows = list(csv.reader(fh, delimiter="\t"))
        if not rows:
            continue
        h = rows[0]
        idx = {c: h.index(c) for c in COLS}
        files[path] = (rows, idx)
        for r in rows[1:]:
            if r and r[idx["lift_status"]] == "ok":
                by_chrom.setdefault(r[idx["hg38_chrom"]], set()).add(int(r[idx["hg38_pos"]]))

    # 2) ONE v4 fetch per chromosome (PARALLEL + retry)
    npos = sum(len(s) for s in by_chrom.values())
    print(f"{len(files)} files, {npos} unique positions, {len(by_chrom)} chromosomes -> "
          f"fetching v4 ({args.workers} in parallel, with retries)...")
    v4 = {}
    failed = set()
    with ThreadPoolExecutor(max_workers=args.workers) as ex:
        futs = [ex.submit(fetch_chrom, c, by_chrom[c], args.v4_base) for c in sorted(by_chrom)]
        for fut in futs:
            c, d, ok = fut.result()
            if ok:
                v4.update(d)
                print(f"  {c}: {len(by_chrom[c])} positions -> {len(d)} records in v4")
            else:
                failed.add(c)
                print(f"  {c}: {len(by_chrom[c])} positions -> FETCH FAILED (retries exhausted) [run again]")
    if failed:
        print(f"!! WARNING: {len(failed)} chromosomes could not be fetched: {sorted(failed)} "
              f"-> these candidates get v4_flag='v4_fetcherr' (run again).")

    # 3) Write the v4 columns to every file
    print("--- per-file summary ---")
    for path, (rows, idx) in files.items():
        h = rows[0]
        new_rows = [h + ["v4_af", "v4_ac", "v4_nhomalt", "v4_grpmax", "v4_flag"]]
        found = absent = skipped = flagged = ferr = 0
        for r in rows[1:]:
            if not r:
                continue
            st = r[idx["lift_status"]]
            if st != "ok":
                new_rows.append(r + ["", "", "", "", st]); skipped += 1; continue
            c = r[idx["hg38_chrom"]]
            if c in failed:                       # fetch failed -> "absent" would be UNRELIABLE
                new_rows.append(r + ["?", "", "", "", "v4_fetcherr"]); ferr += 1; continue
            key = (c, r[idx["hg38_pos"]], r[idx["ref"]], r[idx["alt"]])
            rec = v4.get(key)
            if rec is None:
                new_rows.append(r + ["absent", "", "", "", ""]); absent += 1; continue
            af, ac, nh, gm = rec
            flag = v4_flag(r[idx["gene_class"]], af, nh, gm)
            new_rows.append(r + [af, ac, nh, gm, flag]); found += 1
            if flag:
                flagged += 1
        out = path.replace(".hg38.tsv", ".v4.tsv") if path.endswith(".hg38.tsv") else path + ".v4.tsv"
        tmp = out + ".tmp"
        with open(tmp, "w", newline="") as fh:
            csv.writer(fh, delimiter="\t", lineterminator="\n").writerows(new_rows)
        os.replace(tmp, out)
        print(f"  {os.path.basename(out)}: in v4 {found} / absent {absent} / skipped {skipped} / "
              f"fetch_error {ferr} -> v4_FLAGGED={flagged}")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
08_merge_cohort.py — merges all PATIENT_*.candidates.v4.tsv files into one review table.

Adds the source and a 'status' column and puts CLEAN candidates (rare in both v2 and v4) on top.
Filter on 'status' in Excel.

status:
  CLEAN-v4absent    : lifted + NOT in v4 at all -> STRONGEST candidate (rare in both databases)
  CLEAN-v4rare      : lifted + in v4 but below the gates -> strong candidate
  cohort-recurrent  : the same variant in > K patients -> suspected artefact (overrides, see below)
  v4-frequent       : above a v4 gate (suspected false positive) -> v4_flag gives the reason
  v4-fetch-failed   : remote fetch failed (run again)
  lift-unmapped / lift-neg_strand : not lifted to hg38 (check by hand)

Cohort recurrence: when the same variant (chrom:pos:ref:alt) is seen in many patients of the cohort, it is
not a real rare pathogenic variant but a recurrent sequencing/mapping artefact (a local artefact passes the
v4 gate even when it is rare in gnomAD). cohort_n = number of DISTINCT patients carrying the variant.
If cohort_n > K the status becomes 'cohort-recurrent' (drops out of CLEAN but is not deleted; the cohort_n
column stays visible). Threshold: --cohort-max (default 7) or VINCAS_COHORT_MAX.
NOTE: the count covers only the patients processed so far; it grows with the cohort.

Output: review/all_candidates.v4.tsv
"""
import argparse
import collections
import csv
import glob
import os

ROOT = os.environ.get("VINCAS_ROOT", ".")
SRC = os.path.join(ROOT, "vincas_out")
DST = os.path.join(ROOT, "review")
WORKLIST = os.path.join(ROOT, "logs", "worklist.tsv")

PRIORITY = {"CLEAN-v4absent": 0, "CLEAN-v4rare": 1, "CLEAN-v4pending": 1,
            "cohort-recurrent": 2, "v4-frequent": 3,
            "v4-fetch-failed": 4, "lift-unmapped": 5, "lift-neg_strand": 6}

# NO_V4=1 (env VINCAS_NOV4): the remote v4 fetch was not run / failed -> IGNORE v4.
# Candidates have already passed the v2 gnomAD and cohort filters; status depends only on lift + cohort.
# 'CLEAN-v4pending' = clean in v2, v4 second filter not applied yet (updated by a later full run).
NO_V4 = os.environ.get("VINCAS_NOV4", "") not in ("", "0")


def status(lift_status, v4_af, v4_flag):
    if lift_status != "ok":
        return f"lift-{lift_status}"
    if NO_V4:
        return "CLEAN-v4pending"
    if v4_af == "?" or v4_flag == "v4_fetcherr":
        return "v4-fetch-failed"
    if v4_af == "absent":
        return "CLEAN-v4absent"
    if v4_flag:
        return "v4-frequent"
    return "CLEAN-v4rare"


def load_worklist():
    """coded ID -> source label. Only the label is read; file paths never reach the output."""
    m = {}
    if os.path.exists(WORKLIST):
        for r in csv.reader(open(WORKLIST), delimiter="\t"):
            if len(r) >= 2:
                m[r[0]] = r[1]
    return m


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cohort-max", type=int,
                    default=int(os.environ.get("VINCAS_COHORT_MAX", "7")),
                    help="a variant in MORE patients than this is 'cohort-recurrent' (artefact). default 7")
    args = ap.parse_args()
    KMAX = args.cohort_max

    os.makedirs(DST, exist_ok=True)
    source = load_worklist()
    files = sorted(glob.glob(os.path.join(SRC, "PATIENT_*.candidates.v4.tsv")))
    if not files:
        print("ERROR: no PATIENT_*.candidates.v4.tsv found (run liftover + v4 first).")
        return

    # 1) Read all files; at the same time variant -> set of distinct patients (cohort recurrence).
    parsed = []                                  # (full row, column index)
    var_pat = collections.defaultdict(set)       # (chrom,pos,ref,alt) -> {sample_id}
    header = None
    for f in files:
        rr = list(csv.reader(open(f), delimiter="\t"))
        if not rr:
            continue
        h = rr[0]
        I = {c: h.index(c) for c in
             ("sample_id", "lift_status", "v4_af", "v4_flag", "chrom", "pos", "ref", "alt")}
        if header is None:
            header = (["status", "cohort_n", "source"] + h)
        for r in rr[1:]:
            if not r:
                continue
            sid = r[I["sample_id"]]
            var_pat[(r[I["chrom"]], r[I["pos"]], r[I["ref"]], r[I["alt"]])].add(sid)
            parsed.append((r, I))

    # 2) Assign status; a variant in > KMAX patients becomes 'cohort-recurrent' (drops out of CLEAN).
    rows_out = []
    counts = {}
    demote = 0
    for r, I in parsed:
        kn = len(var_pat[(r[I["chrom"]], r[I["pos"]], r[I["ref"]], r[I["alt"]])])
        d = status(r[I["lift_status"]], r[I["v4_af"]], r[I["v4_flag"]])
        if kn > KMAX:
            if d.startswith("CLEAN"):
                demote += 1
            d = "cohort-recurrent"                # artefact: overrides every status (not deleted)
        counts[d] = counts.get(d, 0) + 1
        rows_out.append([d, kn, source.get(r[I["sample_id"]], "?")] + r)

    # CLEAN on top: status priority, then sample, then gene
    si = header.index("sample_id")
    gi = header.index("symbol")
    rows_out.sort(key=lambda r: (PRIORITY.get(r[0], 9), r[si], r[gi]))

    fname = "all_candidates.no_v4.tsv" if NO_V4 else "all_candidates.v4.tsv"
    out = os.path.join(DST, fname)
    tmp = out + ".tmp"
    with open(tmp, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows_out)
    os.replace(tmp, out)

    total = len(rows_out)
    n_recurrent = sum(1 for s in var_pat.values() if len(s) > KMAX)
    print(f"review/{fname} written: {len(files)} patients, {total} candidate rows"
          + ("   [NO-V4 MODE - v4 second filter not applied]" if NO_V4 else ""))
    print(f"cohort-recurrent threshold: >{KMAX} patients -> {n_recurrent} variants flagged as artefact, "
          f"{demote} CLEAN candidates demoted")
    for d in sorted(counts, key=lambda x: PRIORITY.get(x, 9)):
        print(f"  {d}: {counts[d]}")
    clean = (counts.get("CLEAN-v4pending", 0) if NO_V4
             else counts.get("CLEAN-v4absent", 0) + counts.get("CLEAN-v4rare", 0))
    print(f"  >> CLEAN (review first): {clean} / {total}")


if __name__ == "__main__":
    main()

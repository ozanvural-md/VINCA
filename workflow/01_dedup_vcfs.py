#!/usr/bin/env python3
"""Deduplicate the VCF inventory to one file per patient and assign coded IDs (PATIENT_ + running number).

Input : the inventory written by 00_vcf_inventory.py (source, chr_prefix, mito, readable, path ...).
Output: <outdir>/worklist.tsv    (coded_id, source, chr_prefix, mito, path)  -> input of 04_run_batch.sh
        <outdir>/duplicates.tsv  (coded_id, n_versions, sources, kept_source)

The sample code is parsed from the file name with a local pattern (VINCAS_ID_REGEX in config/config.sh,
not in this repository). Without a pattern, the file name without its VCF extension is the sample code.
When a patient has several files, the source with the highest priority is kept. The order is set locally
with VINCAS_SOURCE_PRIORITY="labelA,labelB,..." (first = highest); unlisted sources come last. Files without a code
are listed but not processed. The worklist links each code to its file: it stays with the study team (never publish it).
"""
import sys, os, re, csv
from collections import defaultdict, Counter

PRIORITY = {lab.strip(): i for i, lab in enumerate(os.environ.get("VINCAS_SOURCE_PRIORITY", "").split(',')) if lab.strip()}
ID_RE = re.compile(os.environ["VINCAS_ID_REGEX"]) if os.environ.get("VINCAS_ID_REGEX") else None
VCF_EXT = re.compile(r'(\.g)?\.vcf(\.gz|\.bgz)?$', re.I)


def extract_id(filename, rx=None):
    rx = rx if rx is not None else ID_RE
    if rx is None:
        return VCF_EXT.sub('', filename).upper() or None
    cands = rx.findall(filename)
    if not cands:
        return None
    def score(c): return sum(ch.isdigit() for ch in c)
    cands.sort(key=score, reverse=True)
    return cands[0].upper()


def main():
    inventory = sys.argv[1] if len(sys.argv) > 1 else "logs/vcf_inventory.tsv"
    outdir = sys.argv[2] if len(sys.argv) > 2 else "logs/"
    rows = []
    with open(inventory) as f:
        r = csv.DictReader(f, delimiter='\t')
        for row in r:
            rows.append(row)
    by_patient = defaultdict(list)
    no_code = []; unreadable = []
    for row in rows:
        path = row['path']; fn = os.path.basename(path)
        if row.get('readable', 'True') == 'False':
            unreadable.append(path); continue
        pid = extract_id(fn)
        if pid is None:
            no_code.append(path); continue
        by_patient[pid].append(row)   # lowest-priority source is used only if nothing else exists
    selected = []; multi = 0
    for pid, versions in by_patient.items():
        if len(versions) > 1:
            multi += 1
        versions.sort(key=lambda r: PRIORITY.get(r['source'], 9))
        keep = versions[0]
        selected.append((pid, keep, len(versions),
                         ";".join(sorted(set(v['source'] for v in versions)))))
    selected.sort(key=lambda x: x[0])
    os.makedirs(outdir, exist_ok=True)
    with open(os.path.join(outdir, "worklist.tsv"), 'w', newline='') as fo:
        w = csv.writer(fo, delimiter='\t', lineterminator='\n')
        w.writerow(["coded_id", "source", "chr_prefix", "mito", "path"])
        for i, (pid, keep, nver, srcs) in enumerate(selected, 1):
            w.writerow([f"PATIENT_{i:04d}", keep['source'], keep['chr_prefix'], keep['mito'], keep['path']])
    with open(os.path.join(outdir, "duplicates.tsv"), 'w', newline='') as fo:
        w = csv.writer(fo, delimiter='\t', lineterminator='\n')
        w.writerow(["coded_id", "n_versions", "sources", "kept_source"])
        for i, (pid, keep, nver, srcs) in enumerate(selected, 1):
            w.writerow([f"PATIENT_{i:04d}", nver, srcs, keep['source']])
    print("=== DEDUPLICATION SUMMARY ===", file=sys.stderr)
    print(f"unique patients (coded file names): {len(selected)}", file=sys.stderr)
    print(f"  with more than one version: {multi}", file=sys.stderr)
    total = sum(x[2] for x in selected)
    print(f"  coded files: {total} -> {len(selected)} unique", file=sys.stderr)
    print(f"not processed: no code in file name {len(no_code)}, unreadable {len(unreadable)}", file=sys.stderr)
    print(f"kept source: {dict(Counter(k['source'] for _, k, _, _ in selected))}", file=sys.stderr)
    print(f"written: {outdir}worklist.tsv and duplicates.tsv", file=sys.stderr)


if __name__ == "__main__":
    main()

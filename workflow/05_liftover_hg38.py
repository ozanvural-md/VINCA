#!/usr/bin/env python3
"""
05_liftover_hg38.py — adds hg38 coordinates to a VINCAS candidate TSV (annotation layer).

Lifts the hg19/GRCh37 coordinates (chrom/pos columns) to hg38 with the UCSC chain and adds the columns
hg38_chrom / hg38_pos / lift_status. The hg19 file is NOT changed. No row is dropped: a row that cannot be
lifted is marked 'unmapped'.

CAVEAT: liftover moves coordinates only; it does NOT check that the REF base is the same in hg38
(no hg38 FASTA is used). Minus-strand SNVs are marked 'neg_strand' (check REF/ALT by hand). For indels
the start is lifted, END is not followed. Acceptable for a candidate confirmation layer.

Usage:
  python3 05_liftover_hg38.py --tsv vincas_out/<SID>.candidates.tsv \
      --out vincas_out/<SID>.candidates.hg38.tsv
  (default chain: $VINCAS_CHAIN)
"""
import argparse
import csv
import os
import sys
from pyliftover import LiftOver


def to_ucsc_chrom(c):
    """Ensembl GRCh37 style ('2','X','MT') -> UCSC ('chr2','chrX','chrM')."""
    c = c.strip()
    if c.lower().startswith("chr"):
        c = c[3:]
    if c in ("MT", "M", "mt", "m"):
        return "chrM"
    return "chr" + c


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tsv", required=True, help="input candidate TSV (hg19)")
    ap.add_argument("--out", required=True, help="output TSV (with the hg38 columns)")
    ap.add_argument("--chain", default=os.environ.get("VINCAS_CHAIN", "hg19ToHg38.over.chain.gz"))
    args = ap.parse_args()

    if not os.path.exists(args.chain):
        sys.exit(f"ERROR: chain file not found: {args.chain}")

    lo = LiftOver(args.chain)

    with open(args.tsv, newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        rows = list(reader)
    if not rows:
        sys.exit(f"ERROR: empty file: {args.tsv}")

    header = rows[0]
    try:
        ci = header.index("chrom")
        pi = header.index("pos")
    except ValueError:
        sys.exit(f"ERROR: no 'chrom'/'pos' column. Header: {header}")

    new_header = header + ["hg38_chrom", "hg38_pos", "lift_status"]
    out_rows = [new_header]
    counts = {"ok": 0, "unmapped": 0, "multi": 0, "neg_strand": 0}

    for row in rows[1:]:
        if not row:
            continue
        chrom_uc = to_ucsc_chrom(row[ci])
        try:
            pos1 = int(row[pi])              # 1-based
        except ValueError:
            out_rows.append(row + [".", ".", "bad_pos"])
            counts["unmapped"] += 1
            continue
        res = lo.convert_coordinate(chrom_uc, pos1 - 1)   # 0-based query
        if not res:
            out_rows.append(row + [".", ".", "unmapped"])
            counts["unmapped"] += 1
            continue
        nchrom, npos0, strand = res[0][0], res[0][1], res[0][2]
        if strand == "-":
            status = "neg_strand"
        elif len(res) > 1:
            status = "multi"
        else:
            status = "ok"
        counts[status] += 1
        out_rows.append(row + [nchrom, str(npos0 + 1), status])   # back to 1-based

    tmp = args.out + ".tmp"
    with open(tmp, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerows(out_rows)
    os.replace(tmp, args.out)

    n = sum(counts.values())
    print(f"{os.path.basename(args.tsv)}: {n} candidates -> "
          f"ok={counts['ok']} unmapped={counts['unmapped']} "
          f"multi={counts['multi']} neg_strand={counts['neg_strand']}")


if __name__ == "__main__":
    main()

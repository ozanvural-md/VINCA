#!/usr/bin/env python3
"""
07_enrich.py — adds a paste-ready hg38 variant column to the final candidate TSVs (idempotent):
  - hg38_variant : "chrN-pos-ref-alt" (lift must be 'ok', otherwise '.')

Usage: python3 07_enrich.py --tsvs vincas_out/PATIENT_*.candidates.v4.tsv
"""
import argparse
import csv
import os


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tsvs", nargs="+", required=True)
    args = ap.parse_args()

    for path in args.tsvs:
        rows = list(csv.reader(open(path), delimiter="\t"))
        if not rows:
            continue
        h = rows[0]
        new_h = []
        for col in h:
            new_h.append(col)
            if col == "hg38_pos" and "hg38_variant" not in h:
                new_h.append("hg38_variant")

        out_rows = [new_h]
        n = 0
        for r in rows[1:]:
            if not r:
                continue
            d = dict(zip(h, r))
            d["hg38_variant"] = (f'{d["hg38_chrom"]}-{d["hg38_pos"]}-{d["ref"]}-{d["alt"]}'
                                 if d.get("lift_status") == "ok" else ".")
            if d["hg38_variant"] != ".":
                n += 1
            out_rows.append([d.get(c, ".") for c in new_h])

        tmp = path + ".tmp"
        with open(tmp, "w", newline="") as fh:
            csv.writer(fh, delimiter="\t", lineterminator="\n").writerows(out_rows)
        os.replace(tmp, path)
        print(f"  {os.path.basename(path)}: hg38_variant={n}")


if __name__ == "__main__":
    main()

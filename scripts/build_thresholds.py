#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Build the gene threshold table read by workflow/vincas_filter.py (--xlsx).

LOEUF_v4 comes from the preprint Guez, Karczewski, Samocha et al., medRxiv 2026.03.23.26349081
("Integrating 730,947 exome sequences with clinical literature improves gene discovery"; data released
under the MIT licence, ATGU):

  sheet "LOEUF_v4"  ensg, gene_symbol, LOEUF_v4   <- Figure_6/data/data_loeuf_v4_clean.xlsx
                     (sheet LOEUF_v4, 19,372 genes; rows without a symbol or value dropped)

The threshold LOEUF_v4 < 0.45 (original run)
selects the most constrained 17.8 % of genes; the script prints this percentile so it can be checked.

Usage: python3 scripts/build_thresholds.py <data_loeuf_v4_clean.xlsx> <out.xlsx>
"""
import bisect
import sys

import openpyxl


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    loeuf_xlsx, out = sys.argv[1:]

    wb = openpyxl.load_workbook(loeuf_xlsx, data_only=True, read_only=True)
    ws = wb["LOEUF_v4"]
    rows = ws.iter_rows(values_only=True)
    hdr = [str(h).strip() if h else "" for h in next(rows)]
    I = {h: i for i, h in enumerate(hdr)}
    trunc = [(r[I["ensg"]], r[I["gene_symbol"]], r[I["LOEUF_v4"]]) for r in rows
             if r[I["gene_symbol"]] and isinstance(r[I["LOEUF_v4"]], (int, float))]
    wb.close()

    L = sorted(v for _, _, v in trunc)
    p45 = 100 * bisect.bisect_left(L, 0.45) / len(L)
    print(f"{len(trunc)} genes, LOEUF_v4 < 0.45 = most constrained {p45:.1f} %")

    nwb = openpyxl.Workbook()
    w1 = nwb.active; w1.title = "LOEUF_v4"
    w1.append(["ensg", "gene_symbol", "LOEUF_v4"])
    for e, g, v in trunc:
        w1.append([e, g, v])
    nwb.save(out)
    print("written:", out)


if __name__ == "__main__":
    main()

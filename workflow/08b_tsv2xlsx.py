#!/usr/bin/env python3
"""08b_tsv2xlsx.py — FAST xlsx for large VINCAS TSVs (openpyxl write_only streaming mode).
The standard openpyxl mode is very slow on large tables (all cells in memory + an O(columns x rows) width
scan). This version streams. The status column is colour-coded; header frozen + auto-filter.
Usage: python3 08b_tsv2xlsx.py review/all_candidates.v4.tsv"""
import csv, os, sys
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.cell import WriteOnlyCell
from openpyxl.utils import get_column_letter

STATUS_FILL = {
    "CLEAN-v4absent": "C6EFCE", "CLEAN-v4rare": "E2EFDA", "CLEAN-v4pending": "C6EFCE",
    "v4-frequent": "D9D9D9", "cohort-recurrent": "D9D9D9",
    "lift-unmapped": "FFEB9C", "lift-neg_strand": "FFEB9C", "v4-fetch-failed": "FFC7CE",
}

def num(x):
    if x in (".", "", "absent", "?", None):
        return x
    try:
        f = float(x)
        return int(f) if f.is_integer() and "e" not in x.lower() and "." not in x else f
    except (ValueError, AttributeError):
        return x

def convert(path):
    with open(path) as fh:
        rdr = csv.reader(fh, delimiter="\t")
        h = next(rdr)
        H = {c: i for i, c in enumerate(h)}
        di = H.get("status")
        fills = {k: PatternFill("solid", fgColor=v) for k, v in STATUS_FILL.items()}
        wb = openpyxl.Workbook(write_only=True)
        ws = wb.create_sheet("candidates")
        ws.freeze_panes = "A2"
        # column width from the header (one pass, no scan)
        for ci, col in enumerate(h, 1):
            ws.column_dimensions[get_column_letter(ci)].width = min(max(len(col) + 2, 10), 40)
        # header
        hdr = []
        for col in h:
            c = WriteOnlyCell(ws, value=col)
            c.font = Font(bold=True, color="FFFFFF")
            c.fill = PatternFill("solid", fgColor="305496")
            c.alignment = Alignment(horizontal="center")
            hdr.append(c)
        ws.append(hdr)
        n = 0
        for r in rdr:
            if not r:
                continue
            cells = [num(v) for v in r]
            if di is not None and di < len(r) and r[di] in fills:
                c = WriteOnlyCell(ws, value=num(r[di]))
                c.fill = fills[r[di]]
                cells[di] = c
            ws.append(cells)
            n += 1
        ws.auto_filter.ref = f"A1:{get_column_letter(len(h))}{n + 1}"
        out = path[:-4] + ".xlsx"
        wb.save(out)
        print(f"  {os.path.basename(out)}  ({n} rows, {len(h)} columns)")

if __name__ == "__main__":
    for p in sys.argv[1:]:
        if p.endswith(".tsv"):
            convert(p)

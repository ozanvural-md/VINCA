#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Gene-level score layer — OMELET_XGB + Discovery Potential + LOEUF_MIS.

Preprint (media-2.tsv): OMELET_XGB = the best gene metric for clinical relevance free of literature bias.
This script ADDS OMELET_XGB, OMELET_XGB_pct, Discovery_Potential_pct and LOEUF_MIS from media-2 to any
candidate/variant table (gene level; it does not change the filter, it is for RANKING).

  omelet_xgb_pct : predicted clinical relevance (0-100, high = relevant) -> solve the patient
  dispo_pct      : discovery potential (0-100, high = constrained but little characterised)
  loeuf_mis      : combined missense + pLoF constraint (LOEUF_MIS; low = constrained) — information only

Join key: ensg (if present) -> symbol -> query_gene (fallback chain).
MULTI-SHEET: applied to EVERY sheet with a 'symbol' or 'query_gene' column (other sheets are skipped).
Nothing is deleted; 4 columns are added.

  python3 workflow/10_gene_scores.py -i INPUT.xlsx -m $VINCAS_MEDIA2 -o OUTPUT.xlsx
"""
import argparse, shutil, sys
import openpyxl

def fnum(v):
    try: return float(v)
    except (TypeError, ValueError): return None

def load_media2(path):
    omap={}; smap={}
    with open(path) as f:
        hdr=f.readline().rstrip("\n").split("\t")
        ix={h:i for i,h in enumerate(hdr)}
        need=("ensg","gene_symbol","OMELET_XGB","OMELET_XGB_pct","Discovery_Potential_pct","LOEUF_MIS")
        miss=[k for k in need if k not in ix]
        if miss: sys.exit(f"missing columns in media-2: {miss}")
        for line in f:
            p=line.rstrip("\n").split("\t")
            if len(p)<len(hdr): continue
            rec=(fnum(p[ix["OMELET_XGB"]]), fnum(p[ix["OMELET_XGB_pct"]]), fnum(p[ix["Discovery_Potential_pct"]]),
                 fnum(p[ix["LOEUF_MIS"]]))
            if p[ix["ensg"]]: omap[p[ix["ensg"]]]=rec
            if p[ix["gene_symbol"]]: smap[p[ix["gene_symbol"]]]=rec
    return omap, smap

def process_sheet(ws, omap, smap):
    """Adds 4 columns to a sheet. Returns None if the sheet has no symbol/query_gene column."""
    hdr=[str(c.value) for c in ws[1]]
    idx={h:i for i,h in enumerate(hdr)}
    key_cols=[k for k in ("ensg","symbol","query_gene") if k in idx]
    if not any(k in idx for k in ("symbol","query_gene")):
        return None  # not a data sheet
    # do not add twice (idempotent)
    if "omelet_xgb_pct" in idx:
        return ("already present", 0, 0)
    c_om=ws.max_column+1; c_omp=ws.max_column+2; c_dp=ws.max_column+3; c_lm=ws.max_column+4
    ws.cell(row=1,column=c_om, value="omelet_xgb")
    ws.cell(row=1,column=c_omp,value="omelet_xgb_pct")
    ws.cell(row=1,column=c_dp, value="dispo_pct")
    ws.cell(row=1,column=c_lm, value="loeuf_mis")
    matched=0; nomatch=0; nogenes=set()
    for r in range(2, ws.max_row+1):
        rec=None
        if "ensg" in idx:
            rec=omap.get(str(ws.cell(row=r,column=idx["ensg"]+1).value))
        if rec is None and "symbol" in idx:
            rec=smap.get(str(ws.cell(row=r,column=idx["symbol"]+1).value))
        if rec is None and "query_gene" in idx:
            rec=smap.get(str(ws.cell(row=r,column=idx["query_gene"]+1).value))
        # skip empty rows
        anyval=any(ws.cell(row=r,column=idx[k]+1).value not in (None,"") for k in key_cols)
        if not anyval:
            continue
        if rec is None:
            nomatch+=1
            for k in ("symbol","query_gene"):
                if k in idx:
                    g=ws.cell(row=r,column=idx[k]+1).value
                    if g: nogenes.add(str(g)); break
            continue
        matched+=1
        if rec[0] is not None: ws.cell(row=r,column=c_om, value=rec[0])
        if rec[1] is not None: ws.cell(row=r,column=c_omp,value=rec[1])
        if rec[2] is not None: ws.cell(row=r,column=c_dp, value=rec[2])
        if rec[3] is not None: ws.cell(row=r,column=c_lm, value=rec[3])
    return (f"key={'+'.join(key_cols)}", matched, nomatch, nogenes)

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("-i","--input",required=True)
    ap.add_argument("-m","--media2",required=True)
    ap.add_argument("-o","--output",required=True)
    args=ap.parse_args()

    omap,smap=load_media2(args.media2)
    print(f"media-2: {len(omap)} genes (ensg), {len(smap)} (symbol)")

    shutil.copyfile(args.input,args.output)
    wb=openpyxl.load_workbook(args.output)
    total_m=0; total_nm=0
    for sn in wb.sheetnames:
        res=process_sheet(wb[sn], omap, smap)
        if res is None:
            print(f"  [{sn}] skipped (not a data sheet)")
            continue
        if res[0]=="already present":
            print(f"  [{sn}] columns already present, skipped"); continue
        keyinfo, m, nm, nog = res
        total_m+=m; total_nm+=nm
        ex = (" unmatched, e.g.: "+", ".join(sorted(nog)[:8])) if nog else ""
        print(f"  [{sn}] {keyinfo}: matched {m}, unmatched {nm}{ex}")
    wb.save(args.output)
    print(f"TOTAL matched {total_m}, unmatched {total_nm}")
    print(f"written: {args.output}")

if __name__=="__main__":
    main()

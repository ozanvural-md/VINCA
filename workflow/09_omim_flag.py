#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
OMIM clinical phenotype flag — separates known disease genes from the candidate gene search.

VINCA/VINCAS looks for candidate (NEW) genes: a gene that ALREADY has an OMIM phenotype is a known disease
gene, not a candidate (a distractor). This script ADDS two columns to every variant table, by gene symbol
(nothing is deleted):
  omim           : YES / NO   -> candidate pool = filter to NO
  omim_phenotype : OMIM disease name(s) (for the clinician)

Source: HPO genes_to_phenotype.txt (OMIM disease annotation, keyed by symbol, ~4980 genes) +
phenotype.hpoa (OMIM:id -> disease name). MULTI-SHEET, joins on symbol/query_gene, idempotent.

  python3 workflow/09_omim_flag.py --suffix _omim \
     --gtp $VINCAS_HPO_GTP --hpoa $VINCAS_HPO_HPOA \
     file1.xlsx file2.xlsx ...
"""
import argparse, os, shutil, sys
import openpyxl

def build_omim(gtp_path, hpoa_path, max_names=5):
    # OMIM:id -> disease name
    id2name={}
    with open(hpoa_path, encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("#") or line.startswith("database_id"): continue
            p=line.split("\t")
            if len(p)>=2 and p[0].startswith("OMIM:"):
                id2name.setdefault(p[0], p[1].strip())
    # gene_symbol -> set(OMIM ids)
    gene_ids={}
    with open(gtp_path, encoding="utf-8", errors="replace") as f:
        hdr=f.readline().rstrip("\n").split("\t")
        gi=hdr.index("gene_symbol"); di=hdr.index("disease_id")
        for line in f:
            p=line.rstrip("\n").split("\t")
            if len(p)<=max(gi,di): continue
            if p[di].startswith("OMIM:"):
                gene_ids.setdefault(p[gi], set()).add(p[di])
    # gene -> (YES, "name1; name2; ...")
    gene_omim={}
    for g, ids in gene_ids.items():
        names=sorted({id2name[i] for i in ids if i in id2name})
        txt="; ".join(names[:max_names]) + ("; …" if len(names)>max_names else "")
        gene_omim[g]=("YES", txt if txt.strip("; …") else "YES (no name)")
    return gene_omim

def process_sheet(ws, gene_omim):
    hdr=[str(c.value) for c in ws[1]]
    idx={h:i for i,h in enumerate(hdr)}
    if not any(k in idx for k in ("symbol","query_gene")):
        return None
    if "omim" in idx:
        return ("already present",0,0)
    c_om=ws.max_column+1; c_ph=ws.max_column+2
    ws.cell(row=1,column=c_om,value="omim")
    ws.cell(row=1,column=c_ph,value="omim_phenotype")
    keyc=[k for k in ("symbol","query_gene") if k in idx]
    yes=0; no=0
    for r in range(2, ws.max_row+1):
        rec=None; gene=None
        for k in keyc:
            g=ws.cell(row=r,column=idx[k]+1).value
            if g not in (None,""):
                gene=str(g); rec=gene_omim.get(gene)
                if rec: break
        if gene is None:
            continue
        if rec:
            ws.cell(row=r,column=c_om,value=rec[0])
            ws.cell(row=r,column=c_ph,value=rec[1])
            yes+=1
        else:
            ws.cell(row=r,column=c_om,value="NO")
            no+=1
    return (f"key={'+'.join(keyc)}", yes, no)

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("inputs", nargs="+")
    ap.add_argument("--gtp", required=True)
    ap.add_argument("--hpoa", required=True)
    ap.add_argument("--suffix", default="_omim")
    args=ap.parse_args()

    gene_omim=build_omim(args.gtp, args.hpoa)
    print(f"OMIM: {len(gene_omim)} genes (with a phenotype)\n")

    for inp in args.inputs:
        stem, ext = os.path.splitext(inp)
        out=stem+args.suffix+ext
        shutil.copyfile(inp, out)
        wb=openpyxl.load_workbook(out)
        print(f"### {os.path.basename(inp)}")
        tyes=0; tno=0
        for sn in wb.sheetnames:
            res=process_sheet(wb[sn], gene_omim)
            if res is None:
                print(f"  [{sn}] skipped (not a data sheet)"); continue
            if res[0]=="already present":
                print(f"  [{sn}] omim column already present, skipped"); continue
            keyinfo,v,y=res; tyes+=v; tno+=y
            print(f"  [{sn}] {keyinfo}: OMIM YES {v}, NO {y}")
        wb.save(out)
        print(f"  -> {os.path.basename(out)}  (YES {tyes} / NO {tno})\n")

if __name__=="__main__":
    main()

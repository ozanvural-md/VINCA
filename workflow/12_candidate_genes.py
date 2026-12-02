#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Strongest candidate (NEW disease) gene list — composite filter + gene-level ranking
+ WHICH PATIENTS carry each gene.

Filters new-gene candidates from the VINCAS cohort table (all_candidates.*.xlsx).

COMPOSITE FILTER (row level):
  status=CLEAN  +  omim=NO  +  (truncating -> lof_action=keep)  +  warning="."

RANKING (gene level): number of distinct patients, then omelet_xgb_pct.

OUTPUT: two sheets —
  [candidate_genes]  gene-level summary + `patients` (list of sample_id)
  [variant_detail]   every variant: coded patient ID (sample_id)
                     + variant + zygosity + predictors (so the clinician can trace it)

CAUTION: the cohort is phenotypically heterogeneous -> recurrence alone is a weak signal. This list is a
hypothesis generator, not a diagnosis.

  python3 workflow/12_candidate_genes.py -i all_candidates.v4.final.xlsx \
          -o top_candidate_genes.xlsx
"""
import argparse, sys
from collections import defaultdict, Counter
import openpyxl

def f1(x, n=1):
    return round(x, n) if isinstance(x, (int, float)) else None

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("-i","--input",required=True)
    ap.add_argument("-o","--output",required=True)
    ap.add_argument("--min-patients", type=int, default=1)
    args=ap.parse_args()

    wb=openpyxl.load_workbook(args.input, read_only=True); ws=wb[wb.sheetnames[0]]
    it=ws.iter_rows(values_only=True); h=[str(c) for c in next(it)]; ix={k:h.index(k) for k in h}
    need=["status","omim","flow","lof_action","warning","symbol","ensg","sample_id",
          "chrom","pos","ref","alt","consequence","zygosity",
          "gene_class","omelet_xgb_pct","dispo_pct","loeuf","gnomad_af"]
    miss=[k for k in need if k not in ix]
    if miss: sys.exit(f"missing columns: {miss}")
    def get(r,c): return r[ix[c]] if c in ix else None

    g=defaultdict(lambda:{"ensg":"","patients":set(),"var":set(),"trunc":0,"hemi":0,
                          "het":0,"hom":0,"om":None,"dp":None,"loeuf":None,"gc":Counter()})
    records=[]   # variant detail
    kept=0; reason=Counter()
    for r in it:
        status=str(get(r,"status")); omim=str(get(r,"omim")); flow=str(get(r,"flow"))
        lofa=str(get(r,"lof_action")) if get(r,"lof_action") is not None else ""
        warning=str(get(r,"warning"))
        if not status.startswith("CLEAN"): reason["status!=CLEAN"]+=1; continue
        if omim!="NO": reason["omim=YES"]+=1; continue
        if "trunc" in flow and lofa!="keep": reason["trunc-NMD-escape/weak"]+=1; continue
        if warning not in (".","","None"): reason["warning-artefact"]+=1; continue
        kept+=1
        sym=str(get(r,"symbol")); d=g[sym]; d["ensg"]=str(get(r,"ensg"))
        sid=str(get(r,"sample_id"))
        d["patients"].add(sid)
        d["var"].add((get(r,"chrom"),get(r,"pos"),get(r,"ref"),get(r,"alt")))
        if "hemi" in flow: d["hemi"]+=1
        else: d["trunc"]+=1
        z=str(get(r,"zygosity")).upper()
        if "HOM" in z: d["hom"]+=1
        elif "HET" in z: d["het"]+=1
        for k,col in (("om","omelet_xgb_pct"),("dp","dispo_pct")):
            v=get(r,col)
            if v is not None: d[k]=float(v)
        lo=get(r,"loeuf")
        if lo is not None:
            lo=float(lo); d["loeuf"]=lo if d["loeuf"] is None else min(d["loeuf"],lo)
        if get(r,"gene_class") is not None: d["gc"][str(get(r,"gene_class"))]+=1
        records.append([sym, d["ensg"], sid] + [
                        get(r,"chrom"), get(r,"pos"), get(r,"ref"), get(r,"alt"),
                        get(r,"consequence"), flow, get(r,"zygosity"), get(r,"gene_class"),
                        lofa or ".", f1(get(r,"loeuf"),2), get(r,"gnomad_af"),
                        f1(get(r,"omelet_xgb_pct")), f1(get(r,"dispo_pct"))])
    wb.close()

    print(f"rows passing the composite filter: {kept}")
    print("removed:", dict(reason)); print(f"unique candidate genes: {len(g)}")

    # gene-level ranking
    genrows=[]
    rank={}
    for sym,d in g.items():
        npat=len(d["patients"])
        if npat<args.min_patients: continue
        gc=";".join(f"{k}({v})" for k,v in d["gc"].most_common(2))
        patients="; ".join(sorted(d["patients"]))
        genrows.append([sym, d["ensg"], npat, len(d["var"]), d["trunc"], d["hemi"],
                        d["het"], d["hom"], f1(d["om"]), f1(d["dp"]), f1(d["loeuf"],2), gc, patients])
    genrows.sort(key=lambda x:(-x[2], -(x[8] or 0), -(x[9] or 0)))   # n_patients, omelet, dispo
    for i,gr in enumerate(genrows): rank[gr[0]]=i   # gene order

    # detail: by gene order, then patient
    records.sort(key=lambda x:(rank.get(x[0], 1e9), x[2]))

    wbo=openpyxl.Workbook()
    ws1=wbo.active; ws1.title="candidate_genes"
    ws1.append(["symbol","ensg","n_patients","n_variants","n_truncating","n_hemi",
                "n_HET","n_HOM","omelet_xgb_pct","dispo_pct","loeuf_min","gene_class","patients"])
    for r in genrows: ws1.append(r)
    ws1.freeze_panes="A2"

    ws2=wbo.create_sheet("variant_detail")
    ws2.append(["symbol","ensg","sample_id","chrom","pos","ref","alt",
                "consequence","flow","zygosity","gene_class","lof_action","loeuf","gnomad_af",
                "omelet_xgb_pct","dispo_pct"])
    for r in records: ws2.append(r)
    ws2.freeze_panes="A2"
    wbo.save(args.output)

    print(f"\nin >=2 patients: {sum(1 for r in genrows if r[2]>=2)} ; >=3: {sum(1 for r in genrows if r[2]>=3)}")
    print(f"[candidate_genes] {len(genrows)} genes, [variant_detail] {len(records)} variants")
    print(f"\nEXAMPLE - patients of the first 3 genes:")
    for r in genrows[:3]:
        print(f"  {r[0]} ({r[2]} patients): {r[12][:90]}")
    print(f"\nwritten: {args.output}")

if __name__=="__main__":
    main()

#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Reads the VAF of candidate variants from the source VCFs and flags low VAF.

The VINCAS candidate table has no VAF (zygosity only). This script reads the real allele fraction of every
candidate in variant_detail from prepped/{sample_id}.vcf.gz (FORMAT/AD): VAF = alt / (ref+alt).
VAF < threshold -> "mosaic/artefact-suspected".

A real germline HET is ~50 %, HOM ~100 %. A systematically low VAF (5-30 %) = mosaicism, low quality or a
mapping artefact.

Adds 3 columns to variant_detail: vaf_pct, dp_vcf, vaf_warning
Adds to candidate_genes: n_low_vaf (number of the gene's candidate variants below the threshold)

  python3 workflow/13_vaf_flag.py -i top_candidate_genes.xlsx -o ...vaf.xlsx \
          --prepped $VINCAS_ROOT/prepped --threshold 30
"""
import argparse, os, subprocess, sys, tempfile
from collections import defaultdict
import openpyxl

BCFTOOLS=os.environ.get("VEP_BCFTOOLS", "bcftools")

def vaf_from_ad(ad):
    # AD "ref,alt" (biallelic after norm -m) -> alt/(ref+alt)*100
    if not ad or ad in (".","./."): return None,None
    parts=ad.split(",")
    try:
        vals=[int(x) for x in parts if x not in (".","")]
    except ValueError:
        return None,None
    if len(vals)<2: return None,None
    ref,alt=vals[0],vals[1]
    dp=ref+alt
    if dp==0: return None,0
    return round(100.0*alt/dp,1), dp

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("-i","--input",required=True)
    ap.add_argument("-o","--output",required=True)
    ap.add_argument("--prepped",default=os.path.join(os.environ.get("VINCAS_ROOT", "."), "prepped"))
    ap.add_argument("--threshold",type=float,default=30.0)
    args=ap.parse_args()

    wb=openpyxl.load_workbook(args.input)
    ws=wb["variant_detail"]
    hdr=[str(c.value) for c in ws[1]]; idx={h:i for i,h in enumerate(hdr)}
    for k in ("symbol","sample_id","chrom","pos","ref","alt"):
        if k not in idx: sys.exit(f"no '{k}' in variant_detail")

    # patient -> [(row, chrom, pos, ref, alt)]
    byp=defaultdict(list)
    for r in range(2, ws.max_row+1):
        sid=str(ws.cell(row=r,column=idx["sample_id"]+1).value)
        chrom=str(ws.cell(row=r,column=idx["chrom"]+1).value).replace("chr","")
        pos=ws.cell(row=r,column=idx["pos"]+1).value
        ref=str(ws.cell(row=r,column=idx["ref"]+1).value)
        alt=str(ws.cell(row=r,column=idx["alt"]+1).value)
        if pos is None: continue
        byp[sid].append((r,chrom,int(pos),ref,alt))

    # add the columns
    c_vaf=ws.max_column+1; c_dp=ws.max_column+2; c_uy=ws.max_column+3
    ws.cell(row=1,column=c_vaf,value="vaf_pct")
    ws.cell(row=1,column=c_dp, value="dp_vcf")
    ws.cell(row=1,column=c_uy, value="vaf_warning")

    gene_low=defaultdict(int); gene_tot=defaultdict(int)
    n_done=0; n_novcf=0; n_nofound=0; n_low=0; n_ok=0; n_novaf=0
    npat=len(byp)
    for i,(sid,vs) in enumerate(byp.items()):
        vcf=os.path.join(args.prepped, f"{sid}.vcf.gz")
        found={}
        if os.path.exists(vcf):
            with tempfile.NamedTemporaryFile("w",suffix=".txt",delete=False) as tf:
                for _,c,p,_,_ in sorted(vs,key=lambda x:(x[1],x[2])):
                    tf.write(f"{c}\t{p}\n")
                regfile=tf.name
            try:
                out=subprocess.run([BCFTOOLS,"query","-f",
                    "%CHROM\\t%POS\\t%REF\\t%ALT[\\t%AD]\\n","-R",regfile,vcf],
                    capture_output=True,text=True,timeout=120)
                for line in out.stdout.splitlines():
                    pp=line.split("\t")
                    if len(pp)<5: continue
                    key=(pp[0].replace("chr",""),int(pp[1]),pp[2],pp[3])
                    found[key]=pp[4]
            except Exception:
                pass
            finally:
                os.unlink(regfile)
        else:
            n_novcf+=len(vs)

        for (row,c,p,ref,alt) in vs:
            gene=str(ws.cell(row=row,column=idx["symbol"]+1).value)
            gene_tot[gene]+=1
            ad=found.get((c,p,ref,alt))
            if ad is None and os.path.exists(vcf):
                # fallback: position match (different ref/alt representation)
                for (kc,kp,kr,ka),v in found.items():
                    if kc==c and kp==p: ad=v; break
            vaf,dp=vaf_from_ad(ad) if ad is not None else (None,None)
            if vaf is None:
                if not os.path.exists(vcf): note="no-VCF"
                elif ad is None: note="variant-not-found"; n_nofound+=1
                else: note="no-AD"; n_novaf+=1
            elif vaf<args.threshold:
                note="mosaic/artefact-suspected"; n_low+=1; gene_low[gene]+=1
            else:
                note="."; n_ok+=1
            if vaf is not None: ws.cell(row=row,column=c_vaf,value=vaf)
            if dp   is not None: ws.cell(row=row,column=c_dp, value=dp)
            ws.cell(row=row,column=c_uy,value=note)
            n_done+=1
        if (i+1)%200==0: print(f"  ...{i+1}/{npat} patients", flush=True)

    # gene-level low-VAF count in candidate_genes
    ws2=wb["candidate_genes"]
    h2=[str(c.value) for c in ws2[1]]; idx2={h:i for i,h in enumerate(h2)}
    c_lv=ws2.max_column+1
    ws2.cell(row=1,column=c_lv,value=f"n_low_vaf(<{int(args.threshold)})")
    for r in range(2, ws2.max_row+1):
        g=str(ws2.cell(row=r,column=idx2["symbol"]+1).value)
        ws2.cell(row=r,column=c_lv,value=gene_low.get(g,0))
    wb.save(args.output)

    print(f"\nvariants processed: {n_done}")
    print(f"  clean (VAF>={int(args.threshold)}%): {n_ok}")
    print(f"  LOW VAF (<{int(args.threshold)}%) mosaic/artefact-suspected: {n_low}")
    print(f"  variant-not-found: {n_nofound}, no-AD: {n_novaf}, no-VCF: {n_novcf}")
    print(f"written: {args.output}")

if __name__=="__main__":
    main()

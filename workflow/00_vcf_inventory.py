#!/usr/bin/env python3
"""Inventory of all VCF files under a root folder: source, chr prefix, mito contig, assembly hint, readability.
Usage: python3 00_vcf_inventory.py <vcf_root> <out.tsv>   (the output lists file paths: keep it local)"""
import sys, os, gzip, csv
from collections import Counter

def open_vcf(path):
    try:
        if path.endswith('.gz') or path.endswith('.bgz'):
            return gzip.open(path, 'rt', errors='replace')
        return open(path, 'rt', errors='replace')
    except Exception:
        return None

def inspect(path, max_data=300):
    info = {"chr_prefix":"?","mito":"none","filter_vals":set(),
            "gt_example":"?","assembly_hint":"","n_scanned":0,"readable":False}
    fh = open_vcf(path)
    if fh is None: return info
    try:
        chroms_seen=set(); ndata=0
        for line in fh:
            if line.startswith('##'):
                low=line.lower()
                if not info["assembly_hint"]:
                    for tok in ('GRCh37','GRCh38','hg19','hg38','b37','b38'):
                        if tok.lower() in low:
                            info["assembly_hint"]=tok; break
                continue
            if line.startswith('#'): continue
            f=line.rstrip('\n').split('\t')
            if len(f)<8: continue
            chroms_seen.add(f[0])
            if len(f)>=7: info["filter_vals"].add(f[6])
            if info["gt_example"]=="?" and len(f)>=10:
                fmt=f[8].split(':')
                if 'GT' in fmt:
                    gi=fmt.index('GT'); samp=f[9].split(':')
                    if len(samp)>gi: info["gt_example"]=samp[gi]
            ndata+=1
            if ndata>=max_data: break
        info["n_scanned"]=ndata; info["readable"]=ndata>0
        prefixed=sum(1 for c in chroms_seen if c.startswith('chr'))
        if chroms_seen:
            info["chr_prefix"]="yes" if prefixed>len(chroms_seen)/2 else "no"
        for m in ('chrMT','chrM','MT','M'):
            if m in chroms_seen: info["mito"]=m; break
    except Exception as e:
        info["error"]=str(e)
    finally:
        fh.close()
    return info

# Optional local source rules, set in config/config.sh (not in this repository):
#   VINCAS_SOURCE_RULES="label:text,label:text,..."
# The first rule whose text occurs in the file name or in the top-level folder name (case-insensitive)
# gives the source label. Without a matching rule the source is the top-level folder name.
SOURCE_RULES = [tuple(x.split(':', 1)) for x in os.environ.get("VINCAS_SOURCE_RULES", "").split(',') if ':' in x]

def guess_source(path, root, rules=None):
    rel=os.path.relpath(path, root); parts=rel.split(os.sep)
    top=parts[0] if len(parts)>1 else "ROOT"
    name=os.path.basename(path).lower()
    for label, text in (SOURCE_RULES if rules is None else rules):
        if text.lower() in name or text.lower() in top.lower():
            return label, top
    return top, top

def main():
    if len(sys.argv)<2: sys.exit("usage: 00_vcf_inventory.py <vcf_root> [out.tsv]")
    root=sys.argv[1]
    out =sys.argv[2] if len(sys.argv)>2 else "vcf_inventory.tsv"
    vcfs=[]
    for dirpath,dirs,files in os.walk(root):
        for fn in files:
            if fn.startswith('._'): continue
            if fn.endswith('.vcf.gz') or fn.endswith('.vcf') or fn.endswith('.vcf.bgz'):
                vcfs.append(os.path.join(dirpath, fn))
    print(f"{len(vcfs)} VCF files found. Inspecting...", file=sys.stderr)
    rows=[]
    for i,p in enumerate(vcfs):
        src,top=guess_source(p, root)
        info=inspect(p)
        rows.append({"source":src,"top_folder":top,"chr_prefix":info["chr_prefix"],
            "mito":info["mito"],"filter_vals":";".join(sorted(info["filter_vals"]))[:60],
            "gt_example":info["gt_example"],"assembly":info["assembly_hint"],
            "readable":info["readable"],"path":p})
        if (i+1)%200==0: print(f"  {i+1}/{len(vcfs)} ...", file=sys.stderr)
    cols=["source","top_folder","chr_prefix","mito","filter_vals","gt_example","assembly","readable","path"]
    with open(out,'w',newline='') as fo:
        w=csv.DictWriter(fo, fieldnames=cols, delimiter='\t', lineterminator='\n')
        w.writeheader()
        for r in rows: w.writerow(r)
    print(f"\n=== INVENTORY SUMMARY ({len(rows)} files) ===", file=sys.stderr)
    print("source:", dict(Counter(r["source"] for r in rows)), file=sys.stderr)
    print("chr prefix:", dict(Counter(r["chr_prefix"] for r in rows)), file=sys.stderr)
    print("mitochondria:", dict(Counter(r["mito"] for r in rows)), file=sys.stderr)
    print("assembly:", dict(Counter(r["assembly"] for r in rows)), file=sys.stderr)
    print("unreadable:", sum(1 for r in rows if not r["readable"]), file=sys.stderr)
    print(f"written: {out}", file=sys.stderr)

if __name__=="__main__":
    main()

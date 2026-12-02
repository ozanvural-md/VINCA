#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
LoF confidence (NMD) layer for VINCAS truncating candidates.

The VINCAS output (all_candidates.v4.xlsx) has no `exon` column and the intermediate VEP VCFs are not kept.
This script builds ONE small VCF of the unique truncating variants, runs VEP on it once (cache + --numbers
only; NO gnomAD), reads EXON from the CSQ field, computes the NMD class and ADDS TWO COLUMNS to the table
(nothing is deleted):
  lof_confidence : mechanistic NMD class
  lof_action     : keep / low-priority / review

NOTE: the VINCAS table has no ACMG/ClinVar -> there is no "keep P/LP" branch; every NMD escape is
low-priority and exon-unknown is review. The clinician combines this with the `status` / `warning` columns.

Limits (awaiting LOFTEE-2): catches the last exon; no penultimate-exon 50-nt rule and no splice prediction.

Run (conda vep env):
  python3 workflow/11_lof_nmd.py -i review/all_candidates.v4.xlsx \
          -o review/all_candidates.v4.lof.xlsx
"""
import argparse, os, re, subprocess, sys, tempfile
import openpyxl

VEP = os.environ.get("VEP_BIN", "vep")            # from the vep conda env on PATH
BCFTOOLS = os.environ.get("VEP_BCFTOOLS", "bcftools")

def chrom_key(c):
    c = c.replace("chr", "")
    return {"X": 23, "Y": 24, "MT": 25, "M": 25}.get(c, int(c) if c.isdigit() else 99)

def parse_exon(e):
    if e is None or str(e).strip() in ("", ".", "None"):
        return (None, None)
    m = re.match(r'^\s*(\d+)(?:-(\d+))?\s*/\s*(\d+)\s*$', str(e).strip())
    if not m:
        return (None, None)
    return (int(m.group(2) or m.group(1)), int(m.group(3)))

def classify(cons, exon_raw):
    """VINCAS: no ACMG -> no "keep P/LP" branch."""
    c = (str(cons) or "").lower()
    n, m = parse_exon(exon_raw)
    is_ptc = ("stop_gained" in c) or ("frameshift" in c)
    has_canonical_splice = ("splice_donor_variant" in c) or ("splice_acceptor_variant" in c)

    if "start_lost" in c and not is_ptc and not has_canonical_splice:
        confidence = "weak-start-lost"
    elif has_canonical_splice:
        confidence = "NMD-triggering"
    elif "splice_donor_5th_base" in c:
        confidence = "weak-splice-+5"
    elif is_ptc:
        if n is None or m is None:
            confidence = "exon-unknown"
        elif m == 1:
            confidence = "NMD-escape-single-exon"
        elif n == m:
            confidence = "NMD-escape-last-exon"
        else:
            confidence = "NMD-triggering"
    else:
        confidence = "NMD-triggering"

    escape = confidence.startswith("NMD-escape") or confidence.startswith("weak") or confidence == "exon-unknown"
    if not escape:
        action = "keep"
    elif confidence == "exon-unknown":
        action = "review"
    else:
        action = "low-priority"
    return confidence, action

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-i", "--input", required=True)
    ap.add_argument("-o", "--output", required=True)
    ap.add_argument("--root", default=os.environ.get("VINCAS_ROOT", "."))
    ap.add_argument("--work", default=None, help="folder for intermediate files")
    args = ap.parse_args()

    root = args.root
    fasta = os.environ.get("VINCAS_FASTA", f"{root}/ref/Homo_sapiens.GRCh37.dna.primary_assembly.fa")
    cache = os.environ.get("VINCAS_VEP_CACHE", f"{root}/vep_cache")
    work = args.work or tempfile.mkdtemp(prefix="vincas_lof_")
    os.makedirs(work, exist_ok=True)
    vcf = f"{work}/trunc.vcf"
    vep_out = f"{work}/trunc.vep.vcf"
    split_tsv = f"{work}/trunc.split.tsv"

    # --- 1) xlsx -> VCF of unique truncating variants ---
    print("[1/4] reading xlsx, extracting truncating variants...")
    wb = openpyxl.load_workbook(args.input, read_only=True)
    ws = wb[wb.sheetnames[0]]
    it = ws.iter_rows(values_only=True)
    hdr = [str(c) for c in next(it)]
    idx = {h: i for i, h in enumerate(hdr)}
    for need in ("chrom", "pos", "ref", "alt", "flow", "consequence", "symbol"):
        if need not in idx:
            sys.exit(f"ERROR: no '{need}' column")
    uniq = {}
    for r in it:
        flow = r[idx["flow"]]
        if not flow or "trunc" not in str(flow).lower():
            continue
        key = (str(r[idx["chrom"]]), int(r[idx["pos"]]), str(r[idx["ref"]]), str(r[idx["alt"]]))
        uniq[key] = True
    wb.close()
    print(f"      unique truncating variants: {len(uniq)}")

    variants = sorted(uniq.keys(), key=lambda k: (chrom_key(k[0]), k[1]))
    with open(vcf, "w") as f:
        f.write("##fileformat=VCFv4.2\n")
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for c, p, ref, alt in variants:
            f.write(f"{c.replace('chr','')}\t{p}\t.\t{ref}\t{alt}\t.\t.\t.\n")

    # --- 2) VEP (cache + --numbers only; NO gnomAD) ---
    reuse = os.path.exists(vep_out) and os.path.getsize(vep_out) > 1000
    if reuse:
        print(f"[2/4] reusing the existing VEP output: {vep_out}")
    else:
        print("[2/4] running VEP (cache + exon numbers)...")
        cmd = [VEP, "--offline", "--cache", "--dir_cache", cache, "--cache_version", "115",
               "--assembly", "GRCh37", "--fasta", fasta, "-i", vcf, "-o", vep_out,
               "--vcf", "--force_overwrite", "--symbol", "--canonical", "--mane",
               "--numbers", "--no_stats"]
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode != 0:
            sys.stderr.write(r.stderr[-2000:])
            sys.exit(f"VEP rc={r.returncode}")

    # --- 3) parse CSQ directly (bcftools +split-vep segfaults on a VCF without contig lines) ---
    print("[3/4] parsing CSQ -> canonical EXON...")
    csq_fields = None
    exon_map = {}          # (chrom,pos,ref,alt,symbol) -> exon
    exon_map_novar = {}    # (chrom,pos,ref,alt) -> exon  (fallback without symbol)
    with open(vep_out) as f:
        for line in f:
            if line.startswith("##INFO=<ID=CSQ"):
                m = re.search(r'Format:\s*([^">]+)', line)
                if m:
                    csq_fields = m.group(1).strip().split("|")
                continue
            if line.startswith("#"):
                continue
            if csq_fields is None:
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 8:
                continue
            chrom = cols[0].replace("chr", ""); pos = int(cols[1])
            ref = cols[3]; alt = cols[4]
            info = cols[7]
            mcsq = re.search(r'(?:^|;)CSQ=([^;]+)', info)
            if not mcsq:
                continue
            fi = {name: i for i, name in enumerate(csq_fields)}
            for entry in mcsq.group(1).split(","):
                parts = entry.split("|")
                if len(parts) != len(csq_fields):
                    continue
                if parts[fi["CANONICAL"]] != "YES":
                    continue
                sym = parts[fi["SYMBOL"]]
                exon = parts[fi["EXON"]]
                exon_map[(chrom, pos, ref, alt, sym)] = exon
                exon_map_novar[(chrom, pos, ref, alt)] = exon
    if csq_fields is None:
        sys.exit("ERROR: no CSQ Format header found")
    print(f"      canonical exon matches: {len(exon_map)}")

    # --- 4) add two columns to the table ---
    print("[4/4] adding lof_confidence + lof_action to the table...")
    import shutil
    shutil.copyfile(args.input, args.output)
    wb = openpyxl.load_workbook(args.output)
    ws = wb[wb.sheetnames[0]]
    hdr = [str(c.value) for c in ws[1]]
    idx = {h: i for i, h in enumerate(hdr)}
    cg = ws.max_column + 1
    ca = ws.max_column + 2
    ws.cell(row=1, column=cg, value="lof_confidence")
    ws.cell(row=1, column=ca, value="lof_action")
    from collections import Counter
    gcnt, acnt = Counter(), Counter()
    nomatch = 0
    for r in range(2, ws.max_row + 1):
        flow = ws.cell(row=r, column=idx["flow"] + 1).value
        if not flow or "trunc" not in str(flow).lower():
            continue
        c = str(ws.cell(row=r, column=idx["chrom"] + 1).value).replace("chr", "")
        pos = int(ws.cell(row=r, column=idx["pos"] + 1).value)
        ref = str(ws.cell(row=r, column=idx["ref"] + 1).value)
        alt = str(ws.cell(row=r, column=idx["alt"] + 1).value)
        sym = str(ws.cell(row=r, column=idx["symbol"] + 1).value)
        cons = ws.cell(row=r, column=idx["consequence"] + 1).value
        exon = exon_map.get((c, pos, ref, alt, sym))
        if exon is None:
            exon = exon_map_novar.get((c, pos, ref, alt))
            if exon is None:
                nomatch += 1
        g, a = classify(cons, exon)
        ws.cell(row=r, column=cg, value=g)
        ws.cell(row=r, column=ca, value=a)
        gcnt[g] += 1; acnt[a] += 1
    wb.save(args.output)

    print(f"\nlof_confidence:")
    for k, v in gcnt.most_common():
        print(f"  {k:24s} {v:6d}")
    print("lof_action:")
    for k in ("keep", "low-priority", "review"):
        print(f"  {k:24s} {acnt[k]:6d}")
    print(f"no exon match (counted as exon-unknown): {nomatch}")
    print(f"\nwritten: {args.output}")
    print(f"intermediate files: {work}")

if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""VINCAS truncating candidate filter: gene constraint (LOEUF) + gnomAD nhomalt/het gates + sex-aware hemizygosity.

Input : one split-vep table per sample (03_annotate_sample.sh).
Output: <out>.candidates.tsv (+ .meta provenance sidecar).

This is the truncating part of the filter used in the original run of this study. The missense flow belongs to the
separate missense analysis and is not part of this repository.
"""
import argparse, sys, os, datetime, hashlib, re
from collections import defaultdict

try:
    import openpyxl
except ImportError:
    sys.exit("openpyxl required: pip install openpyxl")

TRUNCATING_SET = {"frameshift_variant","splice_donor_5th_base_variant","stop_gained",
                  "stop_lost","start_lost","splice_donor_variant","splice_acceptor_variant"}
# Polymorphic / artefact-prone genes: highly polymorphic mucins + segmental-duplication/repeat region genes.
# Candidates in these genes are FLAGGED "polymorphic" (not removed). Editable.
POLYMORPHIC_GENES = {
    "MUC2","MUC3A","MUC4","MUC5AC","MUC5B","MUC6","MUC12","MUC16","MUC17","MUC19","MUC20","MUC21","MUC22",
    "ANKRD36","ANKRD36B","ANKRD36C","NBPF1","NBPF10","NBPF14","PRAMEF1","PRAMEF2","FRG1","FRG2",
}
COMPHET_CLUSTER_DIST = 20  # comp-het alleles of one gene within this many bp = "cluster" (cis / single event suspected)
_OR_RE = re.compile(r'^OR\d+[A-Z]')   # olfactory receptor family (OR4C5, OR11G2 ...); ORC/ORM/ORAI/ORMDL excluded
def is_polymorphic(symbol):
    s = str(symbol).upper()
    return s in POLYMORPHIC_GENES or bool(_OR_RE.match(s))

# split-vep columns (03_annotate_sample.sh)
COL = {"CHROM":0,"POS":1,"REF":2,"ALT":3,"FILTER":4,"Gene":5,"SYMBOL":6,
       "Consequence":7,"CANONICAL":8,"MANE_SELECT":9,"gnomADe_AF":10,
       "gnomADe_AC":11,"gnomADe_nhomalt":12,"GT":13}

GNOMAD_NHOM_MAX = 2
GNOMAD_HET_MAX  = 2
# Threshold can be overridden with VINCAS_LOEUF (original run: 0.45 = most constrained 17.8 % of genes).
LOEUF_V4_THR = float(os.environ.get("VINCAS_LOEUF", "0.45"))

def strip_ver(e): return e.split('.')[0] if e else e

def load_thresholds(xlsx_path):
    """Gene -> LOEUF_v4 from the threshold table (scripts/build_thresholds.py): sheet "LOEUF_v4", or the only
    sheet whose header has the columns ensg, gene_symbol and LOEUF_v4."""
    wb = openpyxl.load_workbook(xlsx_path, data_only=True)
    name, ecol, scol, vcol = "LOEUF_v4", "ensg", "gene_symbol", "LOEUF_v4"
    if name in wb.sheetnames:
        ws = wb[name]
    else:
        cand = [w for w in wb.worksheets if all(c in [x.value for x in w[1]] for c in (ecol, scol, vcol))]
        if len(cand) != 1:
            sys.exit(f"{xlsx_path}: no unique LOEUF_v4 sheet; rebuild it with scripts/build_thresholds.py")
        ws = cand[0]
    hdr = [c.value for c in ws[1]]
    ei, si, vi = hdr.index(ecol), hdr.index(scol), hdr.index(vcol)
    by_ensg = {}; by_sym = {}
    for r in range(2, ws.max_row+1):
        e = ws.cell(r, ei+1).value; s = ws.cell(r, si+1).value; v = ws.cell(r, vi+1).value
        if not isinstance(v, (int, float)): continue
        if e: by_ensg[strip_ver(str(e))] = v
        if s: by_sym[str(s).upper()] = v
    return by_ensg, by_sym

def lookup_loeuf(ensg, symbol, by_ensg, by_sym):
    if ensg in by_ensg:
        return by_ensg[ensg], "ensg"
    if symbol and symbol.upper() in by_sym:
        return by_sym[symbol.upper()], "symbol"
    return None, None

def parse_zygosity(gt):
    gt=gt.replace('|','/'); a=gt.split('/')
    if '.' in a: return "SKIP"
    if gt=='0/0': return "SKIP"
    if len(a)==1: return "HOM" if a[0]!='0' else "SKIP"
    return "HET" if a[0]!=a[1] else "HOM"

def parse_af(af_str):
    if af_str in ('.','',None): return None
    if '&' in af_str:
        vals=[float(x) for x in af_str.split('&') if x not in ('.','')]
        return max(vals) if vals else None
    try: return float(af_str)
    except ValueError: return None

def af_pass(af, threshold):
    if af is None: return True
    return af < threshold

def parse_count(s):
    if s in ('.','',None): return None
    if '&' in s:
        vals=[int(float(x)) for x in s.split('&') if x not in ('.','')]
        return max(vals) if vals else None
    try: return int(float(s))
    except ValueError: return None

def hom_reject(nhomalt):
    if nhomalt is None: return False
    return nhomalt > GNOMAD_NHOM_MAX

def het_reject(ac, nhomalt):
    if ac is None: return False
    nh = nhomalt if nhomalt is not None else 0
    return (ac - 2*nh) > GNOMAD_HET_MAX

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--tsv",required=True)
    ap.add_argument("--xlsx",required=True)
    ap.add_argument("--sample-id",required=True)
    ap.add_argument("--out",required=True)
    ap.add_argument("--filter-pass-only",action="store_true")
    ap.add_argument("--af-dominant",type=float,default=0.0001)
    ap.add_argument("--af-recessive",type=float,default=0.01)
    ap.add_argument("--sex",choices=["male","female","unknown"],default="unknown")
    ap.add_argument("--comphet-min",type=int,default=2,
                    help="min. distinct qualifying HET alleles in one gene for a biallelic candidate")
    ap.add_argument("--comphet",action="store_true",help="enable the comp-het flow (default OFF; noisy, needs phasing)")
    args=ap.parse_args()

    v4_ensg, v4_sym = load_thresholds(args.xlsx)
    seen=set(); out_rows=[]; stats=defaultdict(int)
    comphet=defaultdict(list)   # ensg -> qualifying HET alleles (written at the end if >= comphet_min)

    with open(args.tsv) as fh:
        for line in fh:
            f=line.rstrip('\n').split('\t')
            if len(f)<=COL["GT"]: continue
            if args.filter_pass_only and f[COL["FILTER"]]!="PASS":
                stats["filtered_quality"]+=1; continue
            # only the MANE / canonical transcript is evaluated (consistent consequence and LOEUF).
            # GRCh37 has no MANE_SELECT -> Ensembl CANONICAL. For multi-gene variants each gene keeps its
            # own canonical row.
            _mane = f[COL["MANE_SELECT"]] not in (".","")
            _canon = f[COL["CANONICAL"]]=="YES"
            if not (_mane or _canon):
                stats["skip_noncanonical"]+=1; continue

            chrom=f[COL["CHROM"]]; pos=f[COL["POS"]]
            ref=f[COL["REF"]]; alt=f[COL["ALT"]]
            ensg=strip_ver(f[COL["Gene"]])
            symbol=f[COL["SYMBOL"]]
            terms=set(f[COL["Consequence"]].split('&'))
            if not (terms & TRUNCATING_SET):
                continue
            af=parse_af(f[COL["gnomADe_AF"]])
            ac=parse_count(f[COL["gnomADe_AC"]])
            nhomalt=parse_count(f[COL["gnomADe_nhomalt"]])
            zyg=parse_zygosity(f[COL["GT"]])
            if zyg=="SKIP": stats["skip_zygosity"]+=1; continue
            gt_single = len(f[COL["GT"]].replace('|','/').split('/'))==1
            male_sex_chrom = (args.sex=="male" and chrom in ("X","Y","chrX","chrY"))
            is_hemi = gt_single or male_sex_chrom
            vkey=(chrom,pos,ref,alt)

            if is_hemi:
                L, mtype = lookup_loeuf(ensg, symbol, v4_ensg, v4_sym)
                if L is not None and af_pass(af,args.af_recessive):
                    # gnomAD count gate: nhomalt > 2 -> drop. On chrX non-PAR gnomAD nhomalt also counts
                    # hemizygous males, which is the right metric for X-linked disease.
                    # (no het-carrier gate: in X-linked recessive disease het females are expected carriers.)
                    if hom_reject(nhomalt):
                        stats["hemi_truncating_hom_rejected"]+=1
                    else:
                        k=(vkey,ensg,"hemi_truncating")
                        if k not in seen:
                            seen.add(k)
                            lbl="LoF-intolerant" if L<LOEUF_V4_THR else "LoF-tolerant"
                            out_rows.append([args.sample_id,chrom,pos,ref,alt,ensg,symbol,
                                "hemizygous_truncating",f[COL['Consequence']],"HEMI","hemi",
                                "%.4f"%L,("." if af is None else "%.6g"%af),"X-linked/"+lbl,mtype])
                            stats["hemi_truncating_collected"]+=1
                            if mtype=="symbol": stats["sym_rescued"]+=1
                continue

            L, mtype = lookup_loeuf(ensg, symbol, v4_ensg, v4_sym)
            if L is not None:
                collect=False; gclass=None
                if   L<LOEUF_V4_THR and zyg=="HET": collect,gclass=True,"LoF-intolerant/dominant"
                elif zyg=="HOM":  # every HOM truncating is a biallelic -> recessive candidate (constrained genes too)
                    collect=True; gclass=("LoF-intolerant/recessive(HOM)" if L<LOEUF_V4_THR else "LoF-tolerant/recessive")
                # comp-het alleles: tolerant gene + HET; AF < recessive threshold + nhomalt <= 2
                # (no het-carrier gate: recessive carriers are expected).
                if args.comphet and L>LOEUF_V4_THR and zyg=="HET" \
                   and af_pass(af,args.af_recessive) and not hom_reject(nhomalt):
                    comphet[ensg].append({"chrom":chrom,"pos":pos,"ref":ref,"alt":alt,
                        "symbol":symbol,"cons":f[COL['Consequence']],"loeuf":L,"af":af,
                        "mtype":mtype})
                if collect:
                    thr = args.af_dominant if zyg=="HET" else args.af_recessive
                    if not af_pass(af,thr): stats["truncating_af_filtered"]+=1
                    elif zyg=="HET" and het_reject(ac,nhomalt): stats["truncating_het_rejected"]+=1
                    elif zyg=="HOM" and hom_reject(nhomalt): stats["truncating_hom_rejected"]+=1
                    else:
                        k=(vkey,ensg,"truncating")
                        if k not in seen:
                            seen.add(k)
                            out_rows.append([args.sample_id,chrom,pos,ref,alt,ensg,symbol,
                                "truncating",f[COL['Consequence']],zyg,
                                "hemi" if is_hemi else "diploid",
                                "%.4f"%L,("." if af is None else "%.6g"%af),gclass,mtype])
                            stats["truncating_collected"]+=1
                            if mtype=="symbol": stats["sym_rescued"]+=1

    # --- comp-het: >= N distinct qualifying HET alleles in one gene -> biallelic candidate (phase unknown) ---
    if args.comphet:
        def _ck(c): return int(c) if str(c).isdigit() else 99
        for g, alleles in comphet.items():
            uniq={}
            for a in alleles: uniq[(a["chrom"],a["pos"],a["ref"],a["alt"])]=a
            if len(uniq) >= args.comphet_min:
                stats["comphet_genes"]+=1
                for a in sorted(uniq.values(), key=lambda x:(_ck(x["chrom"]), int(x["pos"]))):
                    out_rows.append([args.sample_id,a["chrom"],a["pos"],a["ref"],a["alt"],g,
                        a["symbol"],"comp_het",a["cons"],"HET","diploid",
                        "%.4f"%a["loeuf"],("." if a["af"] is None else "%.6g"%a["af"]),
                        "comp-het/recessive(phase?)",a["mtype"]])
                    stats["comphet_collected"]+=1

    # same-position dedup: one candidate per (chrom, pos, ensg) (multiallelic / overlapping records)
    _seen_pos=set(); _dd=[]
    for r in out_rows:
        key=(r[1],r[2],r[5])   # chrom,pos,ensg
        if key in _seen_pos: continue
        _seen_pos.add(key); _dd.append(r)
    n_pos_dedup=len(out_rows)-len(_dd); out_rows=_dd

    header=["sample_id","chrom","pos","ref","alt","ensg","symbol","flow",
            "consequence","zygosity","hemizygous","loeuf","gnomad_af","gene_class","match_type","warning"]
    # --- artefact WARNING flags (flagged, not removed; warning="." = clean) ---
    #   MNV: ref and alt both >1 bp (multi-nucleotide call that can bypass gnomAD)
    #   polymorphic: mucin / segdup artefact gene (POLYMORPHIC_GENES)
    #   cluster: within COMPHET_CLUSTER_DIST bp of another comp-het allele of the same gene -> cis / single event
    _ch_pos=defaultdict(set)
    for r in out_rows:
        if r[7]=="comp_het": _ch_pos[r[5]].add(int(r[2]))
    _clustered=set()
    for g,ps in _ch_pos.items():
        ps=sorted(ps)
        for p in ps:
            if any(p!=q and abs(p-q)<=COMPHET_CLUSTER_DIST for q in ps): _clustered.add((g,p))
    def _flags(r):
        fl=[]
        if len(str(r[3]))>1 and len(str(r[4]))>1: fl.append("MNV")
        if is_polymorphic(r[6]): fl.append("polymorphic")
        if r[7]=="comp_het" and (r[5],int(r[2])) in _clustered: fl.append("cluster")
        return ";".join(fl) if fl else "."
    n_mnv =sum(1 for r in out_rows if len(str(r[3]))>1 and len(str(r[4]))>1)
    n_poly=sum(1 for r in out_rows if is_polymorphic(r[6]))
    n_cluster=sum(1 for r in out_rows if r[7]=="comp_het" and (r[5],int(r[2])) in _clustered)
    n_flag=sum(1 for r in out_rows if _flags(r)!=".")
    # atomic write: .tmp then rename -> a half-written file is never taken as done (safe batch resume)
    tmp=args.out+".tmp"
    with open(tmp,'w') as o:
        o.write('\t'.join(header)+'\n')
        for r in out_rows: o.write('\t'.join(map(str,r))+'\t'+_flags(r)+'\n')
    os.replace(tmp, args.out)
    # provenance sidecar (.meta): script version, parameters, date
    try: fmd5=hashlib.md5(open(__file__,'rb').read()).hexdigest()[:12]
    except Exception: fmd5="?"
    with open(args.out+".meta",'w') as m:
        m.write("# VINCAS candidates provenance\n")
        m.write("sample_id\t%s\n" % args.sample_id)
        m.write("date\t%s\n" % datetime.datetime.now().isoformat(timespec='seconds'))
        m.write("filter_script\t%s (md5:%s)\n" % (os.path.basename(__file__), fmd5))
        m.write("gene_table\t%s\n" % os.path.basename(args.xlsx))
        m.write("input_tsv\t%s\n" % os.path.basename(args.tsv))
        m.write("parameters\taf_dominant=%s af_recessive=%s comphet=%s comphet_min=%s sex=%s pass_only=%s\n" % (
            args.af_dominant, args.af_recessive, args.comphet, args.comphet_min, args.sex, args.filter_pass_only))
        m.write("fixed_thresholds\tLOEUF_v4=%s gnomAD_nhom_max=%s gnomAD_het_max=%s\n" % (
            LOEUF_V4_THR, GNOMAD_NHOM_MAX, GNOMAD_HET_MAX))
        m.write("n_candidates\t%d\n" % len(out_rows))
        m.write("flagged\ttotal=%d (MNV=%d polymorphic=%d cluster=%d)\n" % (n_flag,n_mnv,n_poly,n_cluster))
        m.write("same_position_dedup\t%d\n" % n_pos_dedup)

    sys.stderr.write("[%s] sex=%s collected: trunc=%d, hemi_t=%d, comp_het(gene/allele)=%d/%d | af_filter=%d, HOM_rej=%d, HET_rej=%d, hemi_HOM_rej=%d, zyg_skip=%d, SYMBOL=%d\n" % (
        args.sample_id, args.sex, stats['truncating_collected'], stats['hemi_truncating_collected'],
        stats['comphet_genes'], stats['comphet_collected'],
        stats['truncating_af_filtered'], stats['truncating_hom_rejected'], stats['truncating_het_rejected'],
        stats['hemi_truncating_hom_rejected'], stats['skip_zygosity'], stats['sym_rescued']))

if __name__=="__main__":
    main()

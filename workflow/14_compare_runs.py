# -*- coding: utf-8 -*-
"""vincas_out/ (old threshold table) vs vincas_out_new/ (new threshold table or cut-off; 04b_refilter.sh)

What changed: number of candidates, number of genes, genes gained and lost, distribution by flow.
Does NOT touch the canonical files; read only.

python3 workflow/14_compare_runs.py [--old DIR] [--new DIR] [--gtp genes_to_phenotype.txt] [--genes G1,G2,...]
"""
import argparse, os, csv, re, glob, statistics as st
from collections import defaultdict, Counter

ROOT = os.environ.get("VINCAS_ROOT", ".")
OLD = f"{ROOT}/vincas_out"
NEW = f"{ROOT}/vincas_out_new"
G2P  = os.environ.get("VINCAS_HPO_GTP", "genes_to_phenotype.txt")
FOLLOW = []   # optional genes to follow (--genes); empty by default

JUNK = re.compile(r"^(OR\d|KRTAP|LCE\d|MUC\d|GOLGA|POTE|NBPF|SPANX|PRAME|CCDC144|LILR|NUTM2|TCP10|FCGBP)")


def known_genes():
    AD, AR, any_disease = set(), set(), set()
    try:
        for r in csv.DictReader(open(G2P), delimiter="\t"):
            s = (r["gene_symbol"] or "").strip().upper()
            if not s or s == "-":
                continue
            any_disease.add(s)
            if r["hpo_id"] == "HP:0000006":
                AD.add(s)
            elif r["hpo_id"] == "HP:0000007":
                AR.add(s)
    except FileNotFoundError:
        print("  WARNING: no genes_to_phenotype -> known-gene analysis skipped")
    return AD - AR, any_disease


def read_candidates(path):
    """candidates.tsv -> (number of rows, gene set, gene_class counter)"""
    n = 0
    genes = set()
    classes = Counter()
    with open(path) as f:
        hdr = f.readline().rstrip("\n").split("\t")
        try:
            gi = hdr.index("symbol"); ci = hdr.index("gene_class")
        except ValueError:
            gi, ci = 6, 13
        for line in f:
            fl = line.rstrip("\n").split("\t")
            if len(fl) <= max(gi, ci):
                continue
            n += 1
            genes.add(fl[gi].upper())
            classes[fl[ci]] += 1
    return n, genes, classes


def main():
    global OLD, NEW, G2P, FOLLOW
    ap = argparse.ArgumentParser()
    ap.add_argument("--old", default=OLD); ap.add_argument("--new", default=NEW)
    ap.add_argument("--gtp", default=G2P); ap.add_argument("--genes", default="")
    a = ap.parse_args()
    OLD, NEW, G2P = a.old, a.new, a.gtp
    FOLLOW = [g for g in a.genes.split(",") if g]
    AD, any_disease = known_genes()
    common = []
    for p in sorted(glob.glob(f"{NEW}/*.candidates.tsv")):
        sid = os.path.basename(p).replace(".candidates.tsv", "")
        if os.path.exists(f"{OLD}/{sid}.candidates.tsv"):
            common.append(sid)
    print(f"patients compared: {len(common)}\n")

    o_tot, n_tot = [], []
    o_gen, n_gen = set(), set()
    o_cls, n_cls = Counter(), Counter()
    o_pat, n_pat = Counter(), Counter()   # gene -> number of patients (counted in one pass)
    for sid in common:
        a, ag, asf = read_candidates(f"{OLD}/{sid}.candidates.tsv")
        b, bg, bsf = read_candidates(f"{NEW}/{sid}.candidates.tsv")
        o_tot.append(a); n_tot.append(b)
        o_gen |= ag; n_gen |= bg
        o_cls += asf; n_cls += bsf
        for g in ag: o_pat[g] += 1
        for g in bg: n_pat[g] += 1

    print(f"{'':34s} {'OLD':>10s} {'NEW':>10s} {'change':>9s}")
    print(f"{'candidates / patient (median)':34s} {st.median(o_tot):>10.1f} {st.median(n_tot):>10.1f} {st.median(n_tot)/st.median(o_tot):>8.2f}x")
    print(f"{'candidates / patient (mean)':34s} {st.mean(o_tot):>10.1f} {st.mean(n_tot):>10.1f} {st.mean(n_tot)/st.mean(o_tot):>8.2f}x")
    print(f"{'TOTAL candidates':34s} {sum(o_tot):>10d} {sum(n_tot):>10d} {sum(n_tot)/sum(o_tot):>8.2f}x")
    print(f"{'unique genes':34s} {len(o_gen):>10d} {len(n_gen):>10d} {len(n_gen)/len(o_gen):>8.2f}x")
    if AD:
        print(f"{'  -> known dominant genes':34s} {len(o_gen&AD):>10d} {len(n_gen&AD):>10d}")
        print(f"{'  -> any disease gene':34s} {len(o_gen&any_disease):>10d} {len(n_gen&any_disease):>10d}")
    print(f"{'  -> artefact-family genes':34s} {len([g for g in o_gen if JUNK.match(g)]):>10d} {len([g for g in n_gen if JUNK.match(g)]):>10d}")

    print(f"\n### candidates BY FLOW")
    for k in sorted(set(o_cls) | set(n_cls)):
        print(f"   {k:38s} {o_cls.get(k,0):>7d} -> {n_cls.get(k,0):>7d}")

    gained = n_gen - o_gen
    lost = o_gen - n_gen
    print(f"\n### GENE DIFFERENCE")
    print(f"   GAINED : {len(gained)}" + (f" | known dominant {len(gained&AD)} | artefact family {len([g for g in gained if JUNK.match(g)])}" if AD else ""))
    print(f"   LOST   : {len(lost)}" + (f" | known dominant {len(lost&AD)}" if AD else ""))
    if lost:
        print(f"      -> {sorted(lost)[:25]}")
    if AD and gained & AD:
        print(f"   examples of gained known dominant genes: {sorted(gained & AD)[:25]}")

    print(f"\n### FOLLOWED GENES (patients: old -> new)")
    for gene in FOLLOW:
        a, b = o_pat.get(gene,0), n_pat.get(gene,0)
        if a or b:
            ok = "=" if a==b else ("▲" if b>a else "▼")
            print(f"   {gene:9s} {a:>3d} -> {b:>3d}  {ok}")

    print(f"\n### GAINED genes seen in the MOST patients (new-gene signal)")
    for g, c in sorted(((g, n_pat[g]) for g in gained), key=lambda x: -x[1])[:15]:
        tag = " [known dominant]" if g in AD else (" [artefact family]" if JUNK.match(g) else "")
        print(f"   {g:12s} {c:>3d} patients{tag}")


if __name__ == "__main__":
    main()

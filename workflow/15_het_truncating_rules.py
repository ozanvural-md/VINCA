#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""15_het_truncating_rules.py — rules for HETEROZYGOUS truncating candidates,
with the corrected repeat-cluster rule.

Why: most rare heterozygous truncating calls are either artefacts or inherited, not de novo.
Each HET truncating row is therefore tested against four questions before parental testing:
  1) Is it a real LoF call?   strict consequence (stop_gained, frameshift, canonical +-1/2 splice);
                              not in an artefact gene family; not in a repeat/alignment cluster; adjacent
                              indels in the same sample do not restore the reading frame; VAF 35-65 %, DP >= 10;
                              NMD escape (step 11) goes to its own basket.
  2) Is it really rare?       gnomAD AF <= 2e-6 (or absent) in r2.1.1 and v4.1 grpmax, and carried by ONE
                              person in the cohort (recurrence is an elimination reason, not a score).
  3) Does the gene fit?       A = known monoallelic gene (G2P definitive/strong/moderate) not yet in OMIM,
                              B = constrained new gene, C = recessive gene (single HET), '-' = no model.
                              OMIM disease genes are reported separately (basket OMIM_GENE).
  4) De novo plausible?       consanguinity proxy: the person's number of rare HOM calls in the table;
                              top 25 % of the cohort -> flag (recessive model first).

CORRECTED RULE (repeat/alignment cluster). The original run eliminated every truncating indel when, within
60 bp of the same gene, at least 3 people carried at least 3 different indels. Low-VAF calls, which are
often artefacts themselves, could form such a cluster and remove a clean call next to them. Corrected:
calls with a known VAF below --cluster-min-vaf (default 30 %) do not count towards a cluster. Calls with unknown VAF still count. --cluster-min-vaf 0 reproduces the original rule.

Input : the cohort table of step 08-11 (review/all_candidates.v4.final.xlsx) or any TSV/XLSX with the columns
        sample_id, chrom, pos, ref, alt, symbol, consequence, zygosity, gnomad_af
        (optional, used when present: v4_grpmax, v4_af, loeuf, omim, lof_action, vaf_pct, dp_vcf)
Optional files (TSV with a header):
  --prepped DIR     pre-processed VCFs (step 02) -> VAF/DP from FORMAT/AD (bcftools)
  --person-map      sample_id <tab> person_id     (several samples of one person count once)
  --family-map      sample_id <tab> family_id     (carriers in one family = inherited, not cohort recurrence)
  --gene-table      gene, g2p_allelic_requirement, g2p_confidence, loeuf, lof_exp, shet, paralog_pct_id
  --phenotype       sample_id, gene, pheno_score (0-1, e.g. Exomiser)
Output: TSV with one row per HET truncating call: basket, reasons, flags, priority score (default
        review/het_truncating.tsv). Baskets: A_KNOWN_GENE, B_NEW_GENE, B_AWAITING_PHENOTYPE, C_RECESSIVE_SINGLE_HET,
        NMD_ESCAPE, OMIM_GENE, ELIMINATED.
"""
import argparse
import csv
import os
import re
import subprocess
import tempfile
from collections import defaultdict

STRICT_LOF = {"stop_gained", "frameshift_variant", "splice_acceptor_variant", "splice_donor_variant"}
ARTEFAKT_RE = re.compile(r"^(KRTAP|OR\d|MUC\d|HLA-|PCDH[ABG]\d|TBC1D3|NBPF|GOLGA[68]|NPIP|POTE|FAM90|USP17L|DEFB|"
                         r"PRAMEF|SPATA31|ANKRD36|AGAP\d|NOTCH2NL|RGPD|FOXD4L|HRNR|AHNAK2|ZNF\d+P$)")
REPEAT_GENES = {"GIGYF2", "PPM1E", "IPO7", "L1CAM-AS1"}       # coding repeat / poly-Q region genes


def fnum(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def read_table(path):
    if path.lower().endswith((".xlsx", ".xlsm")):
        import openpyxl
        wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
        it = wb[wb.sheetnames[0]].iter_rows(values_only=True)
        hdr = [str(c) for c in next(it)]
        rows = [{h: ("" if v is None else str(v)) for h, v in zip(hdr, r)} for r in it]
        wb.close()
        return hdr, rows
    with open(path, newline="") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        return rd.fieldnames, list(rd)


def read_map(path, key, val):
    if not path:
        return {}
    with open(path, newline="") as fh:
        return {r[key]: r[val] for r in csv.DictReader(fh, delimiter="\t") if r.get(key)}


def is_indel(r):
    return len(r["ref"]) != len(r["alt"])


def net_len(r):
    return len(r["alt"]) - len(r["ref"])


def vaf_dp_from_prepped(rows, prepped, bcftools):
    """Fill vaf_pct / dp_vcf from FORMAT/AD of <prepped>/<sample_id>.vcf.gz (alt / (ref+alt))."""
    by_s = defaultdict(list)
    for r in rows:
        by_s[r["sample_id"]].append(r)
    for sid, rs in by_s.items():
        vcf = os.path.join(prepped, f"{sid}.vcf.gz")
        if not os.path.exists(vcf):
            continue
        with tempfile.NamedTemporaryFile("w", suffix=".reg", delete=False) as tf:
            for r in sorted(rs, key=lambda x: (x["chrom"], int(float(x["pos"])))):
                tf.write(f"{r['chrom']}\t{int(float(r['pos']))}\n")
            reg = tf.name
        try:
            out = subprocess.run([bcftools, "query", "-R", reg, "-f", "%CHROM\t%POS\t%REF\t%ALT[\t%AD]\n", vcf],
                                 capture_output=True, text=True, timeout=300).stdout
        finally:
            os.unlink(reg)
        ad = {}
        for line in out.splitlines():
            p = line.split("\t")
            if len(p) >= 5:
                ad[(p[0], p[1], p[2], p[3])] = p[4]
        for r in rs:
            a = ad.get((r["chrom"], str(int(float(r["pos"]))), r["ref"], r["alt"]))
            try:
                ref_n, alt_n = [int(x) for x in a.split(",")[:2]]
            except Exception:
                continue
            if ref_n + alt_n > 0:
                r["vaf_pct"] = f"{100.0 * alt_n / (ref_n + alt_n):.1f}"
                r["dp_vcf"] = str(ref_n + alt_n)


def repeat_clusters(calls, window, min_people, min_vaf):
    """Set of (sample_id, chrom, pos, ref, alt) inside a repeat/alignment cluster: within `window` bp of one
    gene, >= min_people distinct people with >= min_people distinct indels. Calls with known VAF < min_vaf
    are ignored (corrected rule); min_vaf = 0 counts every call (original rule)."""
    out = set()
    by_gene = defaultdict(list)
    for c in calls:
        if not is_indel(c):
            continue
        v = fnum(c.get("vaf_pct"))
        if min_vaf > 0 and v is not None and v < min_vaf:
            continue
        by_gene[c["symbol"]].append(c)
    for g, cs in by_gene.items():
        cs.sort(key=lambda c: int(float(c["pos"])))
        pos = [int(float(c["pos"])) for c in cs]
        j = 0
        for i in range(len(cs)):
            while j < len(cs) and pos[j] <= pos[i] + window:
                j += 1
            win = cs[i:j]
            people = {c["_person"] for c in win}
            alleles = {(c["pos"], c["ref"], c["alt"]) for c in win}
            if len(people) >= min_people and len(alleles) >= min_people:
                out |= {(c["sample_id"], c["chrom"], c["pos"], c["ref"], c["alt"]) for c in win}
    return out


def adjacent_indels(calls, window):
    """(sample_id, chrom, pos, ref, alt) -> 'in_frame' (all indels, net length multiple of 3: frame restored)
    or 'complex' (complex: flag for IGV) for >= 2 truncating calls of one sample/gene within `window` bp."""
    out = {}
    by = defaultdict(dict)
    for c in calls:
        by[(c["sample_id"], c["symbol"])][(c["chrom"], c["pos"], c["ref"], c["alt"])] = c
    for key, d in by.items():
        cs = list(d.values())
        if len(cs) < 2:
            continue
        p = [int(float(c["pos"])) for c in cs]
        if max(p) - min(p) > window:
            continue
        kind = "in_frame" if all(is_indel(c) for c in cs) and sum(net_len(c) for c in cs) % 3 == 0 else "complex"
        for c in cs:
            out[(c["sample_id"], c["chrom"], c["pos"], c["ref"], c["alt"])] = kind
    return out


def gene_path(g, row_loeuf, gt):
    """A / B / C / '-' and a short note. Without a gene table only the row's LOEUF is used (B if < 0.35)."""
    r = gt.get(g)
    if r is None:
        if row_loeuf is not None and row_loeuf < 0.35:
            return "B", f"LOEUF {row_loeuf:.2f}"
        return "-", ""
    req = (r.get("g2p_allelic_requirement") or "").lower()
    conf = (r.get("g2p_confidence") or "").lower()
    lo = fnum(r.get("loeuf")); lo = row_loeuf if lo is None else lo
    lexp = fnum(r.get("lof_exp")) or 0
    sh = fnum(r.get("shet")) or 0
    strong = any(x in conf for x in ("definitive", "strong", "moderate"))
    if "monoallelic" in req and strong and ((lo is not None and lo < 0.6) or sh >= 0.05):
        return "A", f"G2P {req} ({conf})"
    if ((lo is not None and lo < 0.35 and lexp >= 10) or sh >= 0.1) and "biallelic" not in req:
        return "B", f"LOEUF {lo if lo is not None else float('nan'):.2f} · sHet {sh:.2f}"
    if "biallelic" in req and strong:
        return "C", f"G2P {req} ({conf})"
    return "-", ""


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("-i", "--input", required=True)
    ap.add_argument("-o", "--output", default=os.path.join(os.environ.get("VINCAS_ROOT", "."), "review", "het_truncating.tsv"))
    ap.add_argument("--prepped", default=None)
    ap.add_argument("--person-map"); ap.add_argument("--family-map")
    ap.add_argument("--gene-table"); ap.add_argument("--phenotype")
    ap.add_argument("--max-af", type=float, default=2e-6)
    ap.add_argument("--vaf-min", type=float, default=35); ap.add_argument("--vaf-max", type=float, default=65)
    ap.add_argument("--dp-min", type=float, default=10)
    ap.add_argument("--cluster-window", type=int, default=60)
    ap.add_argument("--cluster-min-people", type=int, default=3)
    ap.add_argument("--cluster-min-vaf", type=float, default=30,
                    help="calls with known VAF below this do not count towards a repeat cluster (0 = original rule)")
    ap.add_argument("--adjacent-window", type=int, default=30)
    ap.add_argument("--rare-hom-af", type=float, default=1e-3)
    args = ap.parse_args()

    hdr, rows = read_table(args.input)
    need = {"sample_id", "chrom", "pos", "ref", "alt", "symbol", "consequence", "zygosity", "gnomad_af"}
    miss = need - set(hdr)
    if miss:
        raise SystemExit(f"missing columns: {sorted(miss)}")
    person = read_map(args.person_map, "sample_id", "person_id")
    family = read_map(args.family_map, "sample_id", "family_id")
    gt = {}
    if args.gene_table:
        with open(args.gene_table, newline="") as fh:
            gt = {r["gene"]: r for r in csv.DictReader(fh, delimiter="\t")}
    pheno = {}
    if args.phenotype:
        with open(args.phenotype, newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                pheno[(r["sample_id"], r["gene"])] = fnum(r.get("pheno_score"))
    for r in rows:
        r["_person"] = person.get(r["sample_id"], r["sample_id"])
        r["zygosity"] = r["zygosity"].upper()
    if args.prepped:
        vaf_dp_from_prepped(rows, args.prepped, os.environ.get("VEP_BCFTOOLS", "bcftools"))

    trunc = [r for r in rows if set(re.split(r"[&,]", r["consequence"])) & STRICT_LOF]
    clusters = repeat_clusters(trunc, args.cluster_window, args.cluster_min_people, args.cluster_min_vaf)
    adjacent = adjacent_indels(trunc, args.adjacent_window)
    carriers = defaultdict(set)
    for r in trunc:
        carriers[(r["chrom"], r["pos"], r["ref"], r["alt"])].add(r["_person"])
    # consanguinity proxy: rare HOM calls per person in the table, percentile in the cohort
    nhom = defaultdict(int)
    for r in rows:
        af = fnum(r.get("gnomad_af"))
        if r["zygosity"] == "HOM" and (af is None or af < args.rare_hom_af):
            nhom[r["_person"]] += 1
    people = sorted({r["_person"] for r in rows})
    counts = sorted(nhom.get(p, 0) for p in people)
    def pct(n):
        return sum(1 for c in counts if c <= n) / len(counts) if counts else 0.0

    het = [r for r in trunc if r["zygosity"] == "HET"]    # strict-LoF HET calls only (as in the original run)
    WEAK = {"start_lost", "stop_lost", "splice_donor_5th_base_variant"}
    n_weak = sum(1 for r in rows if r["zygosity"] == "HET"
                 and set(re.split(r"[&,]", r["consequence"])) & WEAK and not set(re.split(r"[&,]", r["consequence"])) & STRICT_LOF)
    out = []
    for r in het:
        key = (r["sample_id"], r["chrom"], r["pos"], r["ref"], r["alt"])
        g = r["symbol"]
        reasons, flags = [], []
        # 1) real LoF?  (strict consequence is guaranteed by the selection above)
        if ARTEFAKT_RE.match(g) or (fnum(gt.get(g, {}).get("paralog_pct_id")) or 0) >= 90:
            reasons.append("artefact gene family / paralog >= 90 %")
        if g in REPEAT_GENES:
            reasons.append("coding repeat / poly-Q region gene")
        if key in clusters:
            reasons.append(f"repeat/alignment cluster (>= {args.cluster_min_people} people, different indels within {args.cluster_window} bp)")
        kind = adjacent.get(key)
        if kind == "in_frame":
            reasons.append("adjacent indels restore the reading frame (net length multiple of 3): not truncating")
        elif kind == "complex":
            flags.append(f"second truncating call within {args.adjacent_window} bp in this sample: complex indel, check IGV")
        nmd = r.get("lof_action", "")
        nmd_escape = nmd not in ("", "keep")
        vaf, dp = fnum(r.get("vaf_pct")), fnum(r.get("dp_vcf"))
        if vaf is not None and not (args.vaf_min <= vaf <= args.vaf_max):
            reasons.append(f"VAF {vaf:.0f}")
        if vaf is None:
            flags.append("VAF unknown")
        if dp is not None and dp < args.dp_min:
            reasons.append(f"DP {dp:.0f}")
        # 2) rare?
        afs = [fnum(r.get(c)) for c in ("gnomad_af", "v4_grpmax", "v4_af")]
        afs = [a for a in afs if a is not None]
        if afs and max(afs) > args.max_af:
            reasons.append(f"gnomAD AF {max(afs):.1e}")
        car = carriers.get((r["chrom"], r["pos"], r["ref"], r["alt"]), {r["_person"]})
        if len(car) > 1:
            fams = {family.get(s, s) for s in car}
            if family and len(fams) == 1:
                reasons.append("other carriers in the same family: inherited")
            else:
                reasons.append(f"cohort recurrence: {len(car)} people")
        # 3) gene model
        loeuf = fnum(r.get("loeuf"))
        path, gnote = gene_path(g, loeuf, gt)
        if path == "-":
            reasons.append("gene does not fit a model (not constrained / unknown)")
        # 4) family / de novo plausibility
        n_h = nhom.get(r["_person"], 0); p_h = pct(n_h)
        if p_h >= 0.75 and n_h > 0:
            flags.append(f"consanguinity proxy high (rare HOM {n_h}, cohort {p_h * 100:.0f}th percentile)")
        ps = pheno.get((r["sample_id"], g))
        fit = "none" if ps is None else ("high" if ps >= 0.7 else "medium" if ps >= 0.55 else "low")
        # basket
        if r.get("omim", "") == "YES":
            basket = "OMIM_GENE"
        elif path == "C":
            basket = ("C_RECESSIVE_SINGLE_HET" if not [x for x in reasons if not x.startswith("gene ")] and not nmd_escape
                      and fit in ("high", "medium") else "ELIMINATED")
        elif reasons:
            basket = "ELIMINATED"
        elif nmd_escape and path in ("A", "B"):
            basket = "NMD_ESCAPE"
        elif path == "A":
            basket = "A_KNOWN_GENE"
        else:
            basket = "B_NEW_GENE" if fit in ("high", "medium") else "B_AWAITING_PHENOTYPE"
        out.append(dict(r, basket=basket, gene_path=path, gene_note=gnote, reasons="; ".join(reasons),
                        flags="; ".join(flags), cohort_people=len(car), pheno_fit=fit,
                        _loeuf=loeuf, _vaf=vaf, _dp=dp, _cons=any(f.startswith("consanguinity") for f in flags)))

    # gene-level burden: distinct people with a clean HET truncating call (no quality/artefact reason, AF <= 1e-4)
    dirty = re.compile(r"cluster|frame|artefact|repeat|VAF|DP ")
    gpeople = defaultdict(set)
    for o in out:
        afs = [fnum(o.get(c)) for c in ("gnomad_af", "v4_grpmax")]
        if not dirty.search(o["reasons"]) and all(a is None or a <= 1e-4 for a in afs):
            gpeople[o["symbol"]].add(o["_person"])
    for o in out:
        n = len(gpeople.get(o["symbol"], ()))
        lo, sh = o["_loeuf"], fnum(gt.get(o["symbol"], {}).get("shet"))
        score = (2 if lo is not None and lo <= 0.20 else 1 if lo is not None and lo <= 0.35 else 0) \
            + (1 if sh is not None and sh >= 0.30 else 0) \
            + (1 if o["_vaf"] is not None and 40 <= o["_vaf"] <= 60 and (o["_dp"] or 0) >= 20 else 0) \
            + (-2 if o["_cons"] else 0) \
            + (1 if n <= 1 else 0 if n == 2 else -2)
        o["gene_people"] = n
        o["priority_score"] = score

    order = {"A_KNOWN_GENE": 0, "B_NEW_GENE": 1, "C_RECESSIVE_SINGLE_HET": 2, "NMD_ESCAPE": 3, "B_AWAITING_PHENOTYPE": 4,
             "OMIM_GENE": 5, "ELIMINATED": 6}
    out.sort(key=lambda o: (order[o["basket"]], -o["priority_score"], o["symbol"], o["sample_id"]))
    keep = [c for c in ("sample_id", "chrom", "pos", "ref", "alt", "symbol", "consequence", "zygosity", "gnomad_af",
                        "v4_grpmax", "loeuf", "omim", "lof_action", "vaf_pct", "dp_vcf") if c in hdr or c in ("vaf_pct", "dp_vcf")]
    cols = ["basket", "priority_score"] + keep + ["gene_path", "gene_note", "cohort_people", "gene_people",
                                                  "pheno_fit", "reasons", "flags"]
    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
    with open(args.output, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        for o in out:
            w.writerow([o.get(c, "") for c in cols])
    n_b = defaultdict(int)
    for o in out:
        n_b[o["basket"]] += 1
    print(f"HET rows without a strict LoF consequence (start/stop_lost, +5 splice), not evaluated: {n_weak}")
    print(f"HET strict-LoF rows: {len(out)} -> " + ", ".join(f"{k} {n_b[k]}" for k in order if n_b[k]))
    print(f"repeat clusters: {len(clusters)} calls (cluster-min-vaf {args.cluster_min_vaf:g}) · "
          f"adjacent: {sum(1 for v in adjacent.values() if v == 'in_frame')} frame-restoring, "
          f"{sum(1 for v in adjacent.values() if v == 'complex')} complex")
    print("written:", args.output)


if __name__ == "__main__":
    main()

"""Unit tests for workflow/vincas_filter.py on a hand-made split-vep table (no VEP needed).

Every row is synthetic: positions are arbitrary, gene names are real only so that the rules read naturally.
"""
import csv
import os
import subprocess
import sys

import openpyxl
import pytest

HERE = os.path.dirname(__file__)
FILTER = os.path.join(HERE, "..", "workflow", "vincas_filter.py")

# gene -> (ensg, LOEUF_v4)
GENES = {
    "KMT2D": ("ENSG00000167548", 0.10),   # constrained
    "PAH":   ("ENSG00000171759", 0.90),   # tolerant
    "DMD":   ("ENSG00000198947", 0.30),
}


def thresholds(path):
    wb = openpyxl.Workbook()
    w1 = wb.active; w1.title = "LOEUF_v4"; w1.append(["ensg", "gene_symbol", "LOEUF_v4"])
    for g, (e, l) in GENES.items():
        w1.append([e, g, l])
    wb.save(path)


def row(chrom, pos, ref, alt, gene, cons, gt, af=".", ac=".", nhom=".", canonical="YES", flt="PASS"):
    e = GENES[gene][0]
    return [chrom, str(pos), ref, alt, flt, e, gene, cons, canonical, ".", af, ac, nhom, gt]


def run(tmp_path, rows, sex="female", extra=()):
    tsv = tmp_path / "in.tsv"; xlsx = tmp_path / "thr.xlsx"; out = tmp_path / "cand.tsv"
    thresholds(xlsx)
    with open(tsv, "w") as fh:
        for r in rows:
            fh.write("\t".join(r) + "\n")
    env = dict(os.environ, VINCAS_LOEUF="0.45")
    subprocess.run([sys.executable, FILTER, "--tsv", str(tsv), "--xlsx", str(xlsx), "--sample-id", "S1",
                    "--out", str(out), "--filter-pass-only", "--sex", sex, *extra],
                   check=True, env=env, capture_output=True)
    with open(out) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def by_pos(cands):
    return {c["pos"]: c for c in cands}


def test_truncating_rules(tmp_path):
    c = by_pos(run(tmp_path, [
        row("12", 100, "C", "T", "KMT2D", "stop_gained", "0/1"),                 # HET, constrained -> kept
        row("12", 200, "C", "T", "PAH", "stop_gained", "0/1"),                   # HET, tolerant -> dropped
        row("12", 300, "CA", "C", "PAH", "frameshift_variant", "1/1"),           # HOM, any gene -> kept (recessive)
        row("12", 400, "C", "T", "KMT2D", "stop_gained", "0/1", af="0.001"),     # HET, AF >= 1e-4 -> dropped
        row("12", 500, "C", "T", "PAH", "stop_gained", "1/1", af="0.001", nhom="5"),  # HOM, nhomalt > 2 -> dropped
        row("12", 600, "C", "T", "KMT2D", "stop_gained", "0/1", canonical="."),  # non-canonical -> skipped
        row("12", 700, "C", "T", "KMT2D", "stop_gained", "0/1", flt="LowQual"),  # not PASS -> skipped
    ]))
    assert set(c) == {"100", "300"}
    assert c["100"]["gene_class"] == "LoF-intolerant/dominant"
    assert c["300"]["gene_class"] == "LoF-tolerant/recessive"


def test_non_truncating_is_ignored(tmp_path):
    assert run(tmp_path, [row("12", 100, "C", "T", "KMT2D", "missense_variant", "0/1"),
                          row("12", 200, "C", "T", "PAH", "synonymous_variant", "1/1")]) == []


def test_male_x_is_hemizygous(tmp_path):
    c = run(tmp_path, [row("X", 100, "C", "T", "DMD", "stop_gained", "1/1")], sex="male")
    assert len(c) == 1 and c[0]["flow"] == "hemizygous_truncating" and c[0]["zygosity"] == "HEMI"


def test_flags_mnv_and_same_position_dedup(tmp_path):
    c = run(tmp_path, [
        row("12", 100, "CA", "TG", "KMT2D", "stop_gained", "0/1"),               # MNV -> kept but flagged
        row("12", 100, "CA", "TT", "KMT2D", "stop_gained", "0/1"),               # same position -> one record
    ])
    assert len(c) == 1 and "MNV" in c[0]["warning"]

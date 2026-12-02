"""Tests for workflow/15_het_truncating_rules.py on synthetic rows (no real data)."""
import csv
import os
import subprocess
import sys

SCRIPT = os.path.join(os.path.dirname(__file__), "..", "workflow", "15_het_truncating_rules.py")
COLS = ["sample_id", "chrom", "pos", "ref", "alt", "symbol", "consequence", "zygosity", "gnomad_af",
        "loeuf", "omim", "lof_action", "vaf_pct", "dp_vcf"]


def sid(n):
    return "S" + str(n).zfill(3)


def call(n, pos, ref, alt, gene="GENEA", cons="frameshift_variant", zyg="HET", af=".", loeuf="0.10",
         omim="NO", lof="keep", vaf="48", dp="40"):
    return [sid(n), "1", str(pos), ref, alt, gene, cons, zyg, af, loeuf, omim, lof, vaf, dp]


def run(tmp_path, rows, *extra):
    inp = tmp_path / "in.tsv"; out = tmp_path / "out.tsv"
    with open(inp, "w") as fh:
        fh.write("\t".join(COLS) + "\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")
    subprocess.run([sys.executable, SCRIPT, "-i", str(inp), "-o", str(out), *extra], check=True, capture_output=True)
    with open(out) as fh:
        return {(r["sample_id"], r["pos"]): r for r in csv.DictReader(fh, delimiter="\t")}


def low_vaf_neighbour_case():
    # index call: clean HET dup (VAF 45 %); three other people carry different low-VAF indels nearby
    return [call(1, 1000, "C", "CG", vaf="45", dp="20"),
            call(2, 975, "C", "CG", vaf="28"), call(3, 976, "C", "CGCCC", vaf="21"), call(4, 975, "C", "CG", vaf="21")]


def test_corrected_cluster_rule_keeps_clean_call(tmp_path):
    out = run(tmp_path, low_vaf_neighbour_case())
    assert "cluster" not in out[(sid(1), "1000")]["reasons"]
    assert "VAF 28" in out[(sid(2), "975")]["reasons"]            # low-VAF neighbours are removed by the VAF rule


def test_original_cluster_rule_removes_it(tmp_path):
    out = run(tmp_path, low_vaf_neighbour_case(), "--cluster-min-vaf", "0")
    assert "cluster" in out[(sid(1), "1000")]["reasons"]
    assert out[(sid(1), "1000")]["basket"] == "ELIMINATED"


def test_real_cluster_with_good_vaf_is_still_removed(tmp_path):
    rows = [call(1, 1000, "C", "CG"), call(2, 1010, "C", "CGG", vaf="50"), call(3, 1020, "CA", "C", vaf="44")]
    out = run(tmp_path, rows)
    assert all("cluster" in r["reasons"] for r in out.values())


def test_adjacent_indels_restoring_frame(tmp_path):
    rows = [call(1, 1000, "C", "CGC"), call(1, 1001, "A", "AG")]                 # +2 +1 = +3 -> in frame
    out = run(tmp_path, rows)
    assert all("restore the reading frame" in r["reasons"] for r in out.values())
    rows = [call(1, 1000, "C", "CG"), call(1, 1010, "A", "AG")]                  # +1 +1 = +2 -> complex, flag
    out = run(tmp_path, rows)
    assert all("complex indel" in r["flags"] and r["reasons"] == "" for r in out.values())


def test_rarity_recurrence_and_quality(tmp_path):
    rows = [call(1, 1000, "C", "T", cons="stop_gained", af="0.00001"),           # AF > 2e-6
            call(2, 2000, "C", "T", cons="stop_gained"), call(3, 2000, "C", "T", cons="stop_gained"),  # 2 people
            call(4, 3000, "C", "T", cons="stop_gained", vaf="20"),               # VAF outside 35-65
            call(5, 4000, "C", "T", cons="stop_gained", dp="6")]                 # DP < 10
    out = run(tmp_path, rows)
    assert "gnomAD AF" in out[(sid(1), "1000")]["reasons"]
    assert "cohort recurrence: 2 people" in out[(sid(2), "2000")]["reasons"]
    assert "VAF 20" in out[(sid(4), "3000")]["reasons"]
    assert "DP 6" in out[(sid(5), "4000")]["reasons"]


def test_family_carriers_are_inherited_not_recurrence(tmp_path):
    fam = tmp_path / "fam.tsv"
    fam.write_text("sample_id\tfamily_id\n" + f"{sid(2)}\tF1\n{sid(3)}\tF1\n")
    rows = [call(2, 2000, "C", "T", cons="stop_gained"), call(3, 2000, "C", "T", cons="stop_gained")]
    out = run(tmp_path, rows, "--family-map", str(fam))
    assert "same family: inherited" in out[(sid(2), "2000")]["reasons"]


def test_baskets(tmp_path):
    rows = [call(1, 1000, "C", "T", cons="stop_gained"),                          # clean, constrained, no phenotype
            call(2, 2000, "C", "T", gene="GENEB", cons="stop_gained", omim="YES"),             # OMIM gene
            call(3, 3000, "C", "T", gene="GENEC", cons="stop_gained", lof="low-priority"),    # NMD escape
            call(4, 4000, "C", "T", gene="GENED", cons="stop_gained", loeuf="0.90"),           # not constrained
            call(5, 5000, "C", "T", gene="GENEE", cons="start_lost")]          # not a strict LoF -> not evaluated
    out = run(tmp_path, rows)
    assert out[(sid(1), "1000")]["basket"] == "B_AWAITING_PHENOTYPE"
    assert out[(sid(2), "2000")]["basket"] == "OMIM_GENE"
    assert out[(sid(3), "3000")]["basket"] == "NMD_ESCAPE"
    assert out[(sid(4), "4000")]["basket"] == "ELIMINATED"
    assert (sid(5), "5000") not in out
    ph = tmp_path / "ph.tsv"
    ph.write_text("sample_id\tgene\tpheno_score\n" + f"{sid(1)}\tGENEA\t0.8\n")
    out = run(tmp_path, rows, "--phenotype", str(ph))
    assert out[(sid(1), "1000")]["basket"] == "B_NEW_GENE"
    # LOEUF <= 0.20 +2, VAF 40-60 with DP >= 20 +1, only carrier of the gene +1
    assert int(out[(sid(1), "1000")]["priority_score"]) == 4

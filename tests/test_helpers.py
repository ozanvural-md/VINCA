"""Unit tests for small, pure helper functions of the workflow (no reference data needed)."""
import importlib.util
import os
import re

import pytest

WF = os.path.join(os.path.dirname(__file__), "..", "workflow")


def load(name, fname):
    spec = importlib.util.spec_from_file_location(name, os.path.join(WF, fname))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_lof_nmd_classification():
    m = load("lof", "11_lof_nmd.py")
    assert m.classify("stop_gained", "5/20") == ("NMD-triggering", "keep")
    assert m.classify("stop_gained", "20/20") == ("NMD-escape-last-exon", "low-priority")
    assert m.classify("frameshift_variant", "1/1") == ("NMD-escape-single-exon", "low-priority")
    assert m.classify("stop_gained", None) == ("exon-unknown", "review")
    assert m.classify("splice_donor_variant", None) == ("NMD-triggering", "keep")
    assert m.classify("start_lost", "1/9") == ("weak-start-lost", "low-priority")


def test_gnomad_v4_flag():
    m = load("v4", "06_gnomad_v4_cohort.py")
    assert m.v4_flag("LoF-intolerant/dominant", "0.00005", "0", "0.00005") == ""
    assert m.v4_flag("LoF-intolerant/dominant", "0.0002", "0", "0.0002") == "v4_af_dom"
    assert m.v4_flag("LoF-tolerant/recessive", "0.005", "1", "0.005") == ""
    assert m.v4_flag("LoF-tolerant/recessive", "0.02", "1", "0.02") == "v4_af_res"
    assert "v4_nhomalt" in m.v4_flag("LoF-tolerant/recessive", "0.001", "3", "0.001")


def test_merge_status():
    m = load("merge", "08_merge_cohort.py")
    assert m.status("ok", "absent", "") == "CLEAN-v4absent"
    assert m.status("ok", "0.00001", "") == "CLEAN-v4rare"
    assert m.status("ok", "0.01", "v4_af_dom") == "v4-frequent"
    assert m.status("ok", "?", "v4_fetcherr") == "v4-fetch-failed"
    assert m.status("unmapped", "", "") == "lift-unmapped"


def test_dedup_sample_code():
    m = load("dedup", "01_dedup_vcfs.py")
    rx = re.compile(r"ID\d+")
    assert m.extract_id("RUN1_ID0042_S5.vcf.gz", rx) == "ID0042"
    assert m.extract_id("no_code_here.vcf", rx) is None
    m.ID_RE = None                                   # no local pattern: the file name is the code
    assert m.extract_id("sample_a.g.vcf.gz") == "SAMPLE_A"


def test_gene_scores_columns(tmp_path):
    import openpyxl, subprocess, sys
    media2 = tmp_path / "media2.tsv"
    media2.write_text("gene_symbol\tensg\tOMELET_XGB\tOMELET_XGB_pct\tDiscovery_Potential_pct\tLOEUF_MIS\n"
                      "GENEA\tENSG01\t0.9\t95.0\t80.0\t0.30\n")
    inp = tmp_path / "in.xlsx"; out = tmp_path / "out.xlsx"
    wb = openpyxl.Workbook(); ws = wb.active; ws.append(["ensg", "symbol"]); ws.append(["ENSG01", "GENEA"]); ws.append(["", "GENEB"])
    wb.save(inp)
    subprocess.run([sys.executable, os.path.join(WF, "10_gene_scores.py"), "-i", str(inp), "-m", str(media2), "-o", str(out)],
                   check=True, capture_output=True)
    rows = list(openpyxl.load_workbook(out).active.iter_rows(values_only=True))
    assert rows[0][-4:] == ("omelet_xgb", "omelet_xgb_pct", "dispo_pct", "loeuf_mis")
    assert rows[1][-4:] == (0.9, 95.0, 80.0, 0.30)
    assert rows[2][-4:] == (None, None, None, None)      # no score for GENEB


def test_merge_has_no_file_names(tmp_path):
    import csv, subprocess, sys
    sid = "PATIENT_" + "1".zfill(4)
    (tmp_path / "vincas_out").mkdir(); (tmp_path / "logs").mkdir()
    (tmp_path / "logs" / "worklist.tsv").write_text(
        "coded_id\tsource\tchr_prefix\tmito\tpath\n" + f"{sid}\tsynthetic\tno\tnone\t/data/run7/CODE_file.vcf.gz\n")
    cols = ["sample_id", "chrom", "pos", "ref", "alt", "symbol", "lift_status", "v4_af", "v4_flag"]
    (tmp_path / "vincas_out" / f"{sid}.candidates.v4.tsv").write_text(
        "\t".join(cols) + "\n" + "\t".join([sid, "1", "100", "C", "T", "GENEA", "ok", "absent", ""]) + "\n")
    script = os.path.join(WF, "08_merge_cohort.py")
    env = dict(os.environ, VINCAS_ROOT=str(tmp_path))
    out = tmp_path / "review" / "all_candidates.v4.tsv"
    subprocess.run([sys.executable, script], check=True, env=env, capture_output=True)
    rows = list(csv.reader(open(out), delimiter="\t"))
    assert rows[0][:4] == ["status", "cohort_n", "source", "sample_id"] and rows[1][2] == "synthetic"
    assert "CODE_file" not in out.read_text() and "run7" not in out.read_text()

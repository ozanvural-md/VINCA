#!/usr/bin/env python3
"""Pre-commit privacy check: fails if any tracked (or given) file looks like it carries patient data,
secrets or machine-specific paths.

  python3 tools/phi_check.py            # scans `git ls-files` (or every file if not a git repo)
  python3 tools/phi_check.py FILE ...   # scans the given files

Optional local inputs (NEVER committed; usually set in config/config.sh):
  VINCAS_PHI_PATTERNS=/path/patterns.txt   one regular expression per line (e.g. local sample ID
                                           formats); '#' lines are comments
  VINCAS_NAME_LIST=/path/names.txt         personal names, one per line, searched case-insensitively

Rules
  - patient identifiers: PATIENT_<4 digits> and HASTA_<4 digits> (coded IDs of the original run);
    sample-code formats only through VINCAS_PHI_PATTERNS
  - secrets: bearer tokens, cookies, Authorization headers, API keys, request.txt
  - machine paths: /Users/<name>/, /Volumes/<disk>/, /home/<name>/
  - data files: VCF / BAM / xlsx / pkl / large tsv inside the repository
Lines may be whitelisted with the marker `phi-ok` (use sparingly and explain why next to it).
"""
import os
import re
import subprocess
import sys

PATTERNS = {
    "patient id (PATIENT_nnnn / HASTA_nnnn)": re.compile(r"\b(PATIENT|HASTA)_\d{4}\b"),
    "secret": re.compile(r"(?i)\b(bearer\s+[a-z0-9._-]{10,}|authorization:|set-cookie|cookie:|api[_-]?key\s*=|request\.txt|password\s*=)"),
    "machine path": re.compile(r"(/Users/(?!<)[A-Za-z0-9._-]+/|/Volumes/[^/\s]+|/home/(?!<)[A-Za-z0-9._-]+/)"),
    "e-mail": re.compile(r"\b[\w.+-]+@[\w-]+\.[\w.]+\b"),
}
DATA_EXT = (".vcf", ".vcf.gz", ".bam", ".cram", ".xlsx", ".xls", ".pkl", ".docx", ".bgz", ".tbi")
SKIP_FILES = {"tools/phi_check.py"}          # this file contains the patterns themselves
TEXT_EXT = (".py", ".sh", ".md", ".txt", ".yml", ".yaml", ".cff", ".tsv", ".cfg", ".toml", ".json", "")
EXAMPLE_ALLOW = ("examples/", "tests/data/")  # synthetic data lives here


def tracked_files():
    try:
        out = subprocess.run(["git", "ls-files"], capture_output=True, text=True, check=True).stdout
        return [f for f in out.splitlines() if f]
    except Exception:
        files = []
        for d, dirs, fs in os.walk("."):
            dirs[:] = [x for x in dirs if x not in (".git", "__pycache__")]
            files += [os.path.relpath(os.path.join(d, f)) for f in fs]
        return files


def main(argv):
    files = argv or tracked_files()
    names = []
    nl = os.environ.get("VINCAS_NAME_LIST")
    if nl and os.path.exists(nl):
        names = [n.strip() for n in open(nl, encoding="utf-8") if len(n.strip()) >= 4]
    patterns = dict(PATTERNS)
    pl = os.environ.get("VINCAS_PHI_PATTERNS")
    if pl and os.path.exists(pl):
        for k, ln in enumerate(open(pl, encoding="utf-8"), 1):
            ln = ln.strip()
            if ln and not ln.startswith("#"):
                patterns[f"local pattern {k}"] = re.compile(ln)
    hits = 0
    for f in files:
        if f in SKIP_FILES or not os.path.isfile(f):
            continue
        low = f.lower()
        if low.endswith(DATA_EXT) and not low.startswith(EXAMPLE_ALLOW):
            print(f"{f}: data file type should not be in the repository"); hits += 1; continue
        if not low.endswith(TEXT_EXT) and "." in os.path.basename(low):
            continue
        if os.path.getsize(f) > 2_000_000:
            print(f"{f}: file larger than 2 MB"); hits += 1; continue
        try:
            lines = open(f, encoding="utf-8").read().splitlines()
        except UnicodeDecodeError:
            continue
        for i, line in enumerate(lines, 1):
            if "phi-ok" in line:
                continue
            for name, rx in patterns.items():
                m = rx.search(line)
                if m:
                    print(f"{f}:{i}: {name}: {m.group(0)!r}"); hits += 1
            for n in names:
                if n.lower() in line.lower():
                    print(f"{f}:{i}: personal name from local list"); hits += 1
    print(f"phi_check: {len(files)} files scanned, {hits} finding(s)")
    return 1 if hits else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))

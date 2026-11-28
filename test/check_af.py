#!/usr/bin/env python3
"""Regression checks for alignment-fraction columns in genome-alignment.csv.

For each config: delete its OUTPUT_DIR (must be under test/output/), run
MANIAC from scratch, then check
  1. no AF column (af_*) exceeds 1;
  2. pair-level columns (af_mean, af_jaccard, wgANI/wgAAI) are equal in the
     A->B and B->A rows of each pair.

A pair with only one row cannot be checked for symmetry. It is reported, and
counts as a failure only with --require-reciprocal.

Run from the repository root, in the MANIAC conda env:
    python test/check_af.py                      # the four default configs
    python test/check_af.py test/configs/X.yml   # specific configs
    python test/check_af.py --no-run             # check existing outputs only
Exit status is 1 if any check fails.
"""
import argparse
import csv
import os
import shutil
import subprocess
import sys
from pathlib import Path

import yaml

DEFAULT_CONFIGS = [
    "test/configs/easy-fragment-based.yml",
    "test/configs/easy-cds-nt.yml",
    "test/configs/easy-cds-aa.yml",
    "test/configs/fragment-duplication.yml",
]
PAIR_COLUMNS = ["af_mean", "af_jaccard", "wgANI", "wgAAI"]  # wgAAI in CDS_AA mode
TOL = 1e-6        # outputs are rounded to 6 decimals
MAX_SHOWN = 10    # violations printed per check


def clean_output(out_dir):
    """Delete a previous run's output so MANIAC starts from scratch.

    Needed because a failed run leaves MMseqs2 databases behind and mmseqs
    refuses to overwrite them. Only directories under test/output/ are removed.
    """
    out_dir = out_dir.resolve()
    allowed = Path("test/output").resolve()
    if allowed not in out_dir.parents:
        sys.exit(f"refusing to delete {out_dir}: OUTPUT_DIR must be under {allowed}")
    shutil.rmtree(out_dir, ignore_errors=True)


def run_maniac(config, cores):
    cmd = [sys.executable, "-m", "snakemake", "--cores", str(cores), "--quiet",
           "--snakefile", "MANIAC", "--configfile", config]
    # Put this interpreter's env first on PATH so the rules find the env's bash,
    # parallel, Rscript etc., even when python is invoked by full path.
    env = dict(os.environ)
    env["PATH"] = os.path.dirname(sys.executable) + os.pathsep + env.get("PATH", "")
    result = subprocess.run(cmd, capture_output=True, text=True, env=env)
    if result.returncode != 0:
        sys.stdout.write(result.stdout[-2000:] + result.stderr[-2000:])
        return False
    return True


def check_output(path, require_reciprocal):
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh))
    if not rows:
        return [f"{path} has no rows"]
    af_cols = [c for c in rows[0] if c.startswith("af_")]
    pair_cols = [c for c in PAIR_COLUMNS if c in rows[0]]
    failures = []

    # 1. AF columns bounded by 1
    over = [(r["Seq1"], r["Seq2"], c, r[c]) for r in rows for c in af_cols
            if float(r[c]) > 1 + TOL]
    print(f"  bound:     {len(rows)} rows x {len(af_cols)} AF columns, "
          f"{len(over)} values > 1")
    for s1, s2, c, v in over[:MAX_SHOWN]:
        failures.append(f"{c} = {v} > 1 in {s1} -> {s2}")

    # 2. pair-level columns symmetric
    by_pair = {(r["Seq1"], r["Seq2"]): r for r in rows}
    checked, unpaired, mismatches = 0, [], []
    for (s1, s2), r in by_pair.items():
        rev = by_pair.get((s2, s1))
        if rev is None:
            unpaired.append((s1, s2))
            continue
        if s1 > s2:  # each pair once
            continue
        checked += 1
        for c in pair_cols:
            if abs(float(r[c]) - float(rev[c])) > TOL:
                mismatches.append(f"{c} differs for {s1} <-> {s2}: "
                                  f"{r[c]} (A->B) vs {rev[c]} (B->A)")
    print(f"  symmetry:  {checked} pairs with both directions, "
          f"{len(mismatches)} mismatched values, {len(unpaired)} rows without a reciprocal")
    failures += mismatches[:MAX_SHOWN]
    if unpaired:
        msg = f"{len(unpaired)} rows have no reciprocal row, e.g. {unpaired[0][0]} -> {unpaired[0][1]}"
        if require_reciprocal:
            failures.append(msg)
        else:
            print(f"  note:      {msg} (not checked; use --require-reciprocal to fail)")
    return failures


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("configs", nargs="*", default=DEFAULT_CONFIGS)
    ap.add_argument("--cores", type=int, default=8)
    ap.add_argument("--no-run", action="store_true",
                    help="skip running MANIAC; check existing outputs")
    ap.add_argument("--require-reciprocal", action="store_true",
                    help="fail if any row lacks its B->A counterpart")
    args = ap.parse_args()

    any_failed = False
    for config in args.configs:
        print(f"=== {config}")
        with open(config) as fh:
            out_dir = Path(yaml.safe_load(fh)["OUTPUT_DIR"])
        out = out_dir / "genome-alignment.csv"
        if not args.no_run:
            clean_output(out_dir)
            if not run_maniac(config, args.cores):
                print("  FAIL: MANIAC run failed")
                any_failed = True
                continue
        if not out.exists():
            print(f"  FAIL: {out} not found")
            any_failed = True
            continue
        failures = check_output(out, args.require_reciprocal)
        for f in failures:
            print(f"  FAIL: {f}")
        print("  PASS" if not failures else f"  FAILED ({len(failures)} shown)")
        any_failed |= bool(failures)
    sys.exit(1 if any_failed else 0)


if __name__ == "__main__":
    main()

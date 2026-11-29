#!/usr/bin/env python3
"""Regression checks for alignment-fraction columns in genome-alignment.csv.

For each config: delete its OUTPUT_DIR (must be under test/output/), run
MANIAC from scratch, then check
  1. columns: the output matches exactly one mode's signature columns
     (fragment or CDS; otherwise "unrecognised format") and has that mode's columns;
  2. one row per pair: no pair appears twice, in either order;
  3. bound: no AF column (af_*) exceeds 1;
  4. consistency: af_seq1/af_seq2 equal the aligned length over the genome
     length, and af_mean, af_min, af_max, af_jaccard and wgANI/wgAAI are
     rebuilt from them; in fragment mode ANI is the mean of the directions
     present (ani_1to2, ani_2to1);
  5. expected values, for configs listed in EXPECTED.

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
AF_COLUMNS = ["af_seq1", "af_seq2", "af_mean", "af_min", "af_max", "af_jaccard"]
FRAGMENT_COLUMNS = ["Seq1", "Seq2", "ANI", "ani_1to2", "ani_2to1", "len_1", "len_2",
                    "alnlen_seq1", "alnlen_seq2", *AF_COLUMNS, "wgANI"]
CDS_COLUMNS = ["Seq1", "Seq2", "len_1", "len_2", "alnlen_shared", *AF_COLUMNS]
# Columns that identify each mode's output; a file must match exactly one.
FRAGMENT_SIGNATURE = {"alnlen_seq1", "alnlen_seq2", "ani_1to2", "ani_2to1"}
CDS_SIGNATURE = {"alnlen_shared"}
# Per-genome AF expected for (config, Seq1, Seq2): (af_seq1, af_seq2), within EXPECTED_TOL.
# fragment-duplication: LONG_DUPLICATED carries SHORT_GENOME twice, so all of
# SHORT_GENOME aligns, and 2 x 10,200 of LONG_DUPLICATED's 61,200 bp align.
EXPECTED = {
    "test/configs/fragment-duplication.yml": {("LONG_DUPLICATED", "SHORT_GENOME"): (1 / 3, 1.0)},
}
EXPECTED_TOL = 0.01  # aligned length is matches + mismatches, so gap columns are not counted
TOL = 2e-6        # outputs are rounded to 6 decimals; derived values may round twice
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


def num(value):
    """Parse a CSV number; fwrite writes NA as an empty field."""
    return None if value in ("", "NA") else float(value)


def check_output(path, expected=None):
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh))
    if not rows:
        return [f"{path} has no rows"]
    cols = list(rows[0])
    failures = []

    # 1. columns of the mode, recognised by each mode's signature columns
    is_fragment = FRAGMENT_SIGNATURE <= set(cols)
    is_cds = CDS_SIGNATURE <= set(cols)
    retired = [c for c in ("af_1", "af_2", "ani_alnlen") if c in cols]
    if is_fragment == is_cds:
        reason = "matches both modes" if is_fragment else "matches neither mode"
        hint = f"; retired columns present: {', '.join(retired)}" if retired else ""
        print(f"  columns:   unrecognised format ({reason})")
        return [f"unrecognised format: {reason} (fragment needs {', '.join(sorted(FRAGMENT_SIGNATURE))}; "
                f"CDS needs {', '.join(sorted(CDS_SIGNATURE))}){hint}"]
    fragment = is_fragment
    required = FRAGMENT_COLUMNS if fragment else CDS_COLUMNS
    missing = [c for c in required if c not in cols]
    print(f"  columns:   {'fragment' if fragment else 'CDS'} mode, "
          f"{len(missing)} missing, {len(retired)} retired present")
    if missing:
        failures.append(f"missing columns: {', '.join(missing)}")
    if retired:
        failures.append(f"retired columns present: {', '.join(retired)}")
    if missing:
        return failures

    # 2. one row per pair
    seen, dups = set(), []
    for r in rows:
        key = frozenset((r["Seq1"], r["Seq2"]))
        if r["Seq1"] == r["Seq2"] or key in seen:
            dups.append(f"{r['Seq1']} <-> {r['Seq2']}")
        seen.add(key)
    print(f"  pairs:     {len(rows)} rows, {len(dups)} self or repeated pairs")
    failures += [f"self or repeated pair: {d}" for d in dups[:MAX_SHOWN]]

    # 3. AF columns bounded by 1
    over = [(r["Seq1"], r["Seq2"], c, r[c]) for r in rows for c in AF_COLUMNS
            if float(r[c]) > 1 + TOL]
    print(f"  bound:     {len(rows)} rows x {len(AF_COLUMNS)} AF columns, "
          f"{len(over)} values > 1")
    failures += [f"{c} = {v} > 1 for {s1}, {s2}" for s1, s2, c, v in over[:MAX_SHOWN]]

    # 4. derived columns consistent with af_seq1 / af_seq2
    ani_col = "AAI" if "AAI" in cols else "ANI"
    wg_col = "wgAAI" if "wgAAI" in cols else "wgANI"
    bad = []
    for r in rows:
        len1, len2 = float(r["len_1"]), float(r["len_2"])
        if fragment:
            l1, l2 = float(r["alnlen_seq1"]), float(r["alnlen_seq2"])
        else:
            l1 = l2 = float(r["alnlen_shared"])
        af1, af2, af_mean = float(r["af_seq1"]), float(r["af_seq2"]), float(r["af_mean"])
        want = {
            "af_seq1": l1 / len1,
            "af_seq2": l2 / len2,
            "af_mean": (l1 + l2) / (len1 + len2),
            "af_min": min(af1, af2),
            "af_max": max(af1, af2),
            "af_jaccard": (l1 + l2) / (2 * (len1 + len2) - l1 - l2),
            wg_col: float(r[ani_col]) * af_mean,
        }
        if fragment:
            present = [v for v in (num(r["ani_1to2"]), num(r["ani_2to1"])) if v is not None]
            want["ANI"] = sum(present) / len(present) if present else float("nan")
            if (num(r["ani_1to2"]) is None) != (l1 == 0) or (num(r["ani_2to1"]) is None) != (l2 == 0):
                bad.append(f"missing direction does not match zero aligned length for {r['Seq1']}, {r['Seq2']}")
        for c, w in want.items():
            if not abs(float(r[c]) - w) <= TOL:
                bad.append(f"{c} = {r[c]}, expected {w:.6f} for {r['Seq1']}, {r['Seq2']}")
    print(f"  derived:   {len(bad)} inconsistent values")
    failures += bad[:MAX_SHOWN]

    # 5. expected values
    for (s1, s2), (e1, e2) in (expected or {}).items():
        r = next((r for r in rows if (r["Seq1"], r["Seq2"]) in ((s1, s2), (s2, s1))), None)
        if r is None:
            failures.append(f"expected pair {s1}, {s2} not found")
            continue
        if (r["Seq1"], r["Seq2"]) != (s1, s2):
            e1, e2 = e2, e1
        got = (float(r["af_seq1"]), float(r["af_seq2"]))
        ok = abs(got[0] - e1) <= EXPECTED_TOL and abs(got[1] - e2) <= EXPECTED_TOL
        print(f"  expected:  {r['Seq1']}, {r['Seq2']}: af_seq1 = {got[0]}, af_seq2 = {got[1]} "
              f"(want {e1:.4f}, {e2:.4f})")
        if not ok:
            failures.append(f"af_seq1, af_seq2 = {got} for {r['Seq1']}, {r['Seq2']}; expected ({e1:.4f}, {e2:.4f})")
    return failures


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("configs", nargs="*", default=DEFAULT_CONFIGS)
    ap.add_argument("--cores", type=int, default=8)
    ap.add_argument("--no-run", action="store_true",
                    help="skip running MANIAC; check existing outputs")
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
        failures = check_output(out, EXPECTED.get(config))
        for f in failures:
            print(f"  FAIL: {f}")
        print("  PASS" if not failures else f"  FAILED ({len(failures)} shown)")
        any_failed |= bool(failures)
    sys.exit(1 if any_failed else 0)


if __name__ == "__main__":
    main()

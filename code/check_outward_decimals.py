#!/usr/bin/env python3
"""
Automated outward-decimal containment verification for:
  Exact Superradiant Instability Mode Count for a Charged Klein-Gordon Field
  in a Subextremal Reissner-Nordstrom Black-Hole Cavity.

Verifies using exact rational arithmetic (fractions.Fraction + decimal.Decimal)
that every decimal interval and binary64 hex bound printed in:
  - results/spot_O0.txt, results/spot_O2.txt, results/spot_san.txt (11 rows each)
  - README.md and release/README.md (4 rows each)
  - paper.md Table 1 (11 rows)
strictly encloses its exact IEEE-754 binary64 hex interval (0 inward endpoints),
with exact per-file label Counter matching and --self-test.
"""
import argparse
from collections import Counter
from decimal import Decimal, InvalidOperation
from fractions import Fraction
import os
import re
import sys

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
PKG_DIR = os.path.dirname(SCRIPT_DIR)

NUM_RE = r"[+-]?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?"
HEX_LINE_RE = re.compile(
    r"^\s+(.*?)\s+=\s+\[([^\],]+),\s*([^\]]+)\]\s+\(\[([^\],]+),\s*([^\]]+)\],\s*rad=([^\)]+)\)"
)

EXPECTED_CERT_LABELS = Counter(
    [
        "b1_rp",
        "b1_rm",
        "b1_h_b3",
        "b1_h_b6",
        "b1_h_b9",
        "b1_r1",
        "b1_r2",
        "b1_r3",
        "b2_h_b4",
        "b2_h_b8",
        "b2_r1",
    ]
)

README_EXPECTED = Counter(
    [
        "b1_r1",
        "b1_r2",
        "b1_r3",
        "b2_r1",
    ]
)


def hex_to_fraction(hex_str):
    return Fraction(float.fromhex(hex_str.strip()))


def _normalize_tex_num(raw):
    s = raw.strip().replace(r"\,", "").replace(" ", "")
    s = re.sub(r"\\mathrm\{e\}\{(-?\d+)\}", r"e\1", s)
    s = re.sub(r"\\times10\^\{(-?\d+)\}", r"e\1", s)
    return s


def check_containment(label, dec_lo, dec_hi, hex_lo, hex_hi, errors):
    try:
        q_dec_lo = Fraction(Decimal(dec_lo.strip()))
        q_dec_hi = Fraction(Decimal(dec_hi.strip()))
    except (InvalidOperation, ValueError) as exc:
        errors.append(f"UNPARSEABLE DECIMAL in {label}: [{dec_lo!r}, {dec_hi!r}] ({exc})")
        return
    q_hex_lo = hex_to_fraction(hex_lo)
    q_hex_hi = hex_to_fraction(hex_hi)
    if q_dec_lo > q_hex_lo:
        errors.append(
            f"INWARD LOWER ENDPOINT in {label}: dec_lo={dec_lo} > hex_lo={hex_lo} ({float(q_hex_lo):.19g})"
        )
    if q_dec_hi < q_hex_hi:
        errors.append(
            f"INWARD UPPER ENDPOINT in {label}: dec_hi={dec_hi} < hex_hi={hex_hi} ({float(q_hex_hi):.19g})"
        )


def _parse_cert_text(text):
    rows = []
    for line in text.splitlines():
        m = HEX_LINE_RE.match(line)
        if m:
            rows.append(
                {
                    "name": m.group(1).strip(),
                    "dec_lo": m.group(2).strip(),
                    "dec_hi": m.group(3).strip(),
                    "hex_lo": m.group(4).strip(),
                    "hex_hi": m.group(5).strip(),
                    "rad": m.group(6).strip(),
                }
            )
    return rows


def check_cert_outputs(errors, cert_overrides=None):
    ref_rows = None
    checked = 0
    for fn in ("spot_O0.txt", "spot_O2.txt", "spot_san.txt"):
        if cert_overrides is not None and fn in cert_overrides:
            text = cert_overrides[fn]
            if text is None:
                errors.append(f"MISSING CERT OUTPUT: results/{fn}")
                continue
        else:
            path = os.path.join(PKG_DIR, "results", fn)
            if not os.path.isfile(path):
                errors.append(f"MISSING CERT OUTPUT: results/{fn}")
                continue
            with open(path, "r", encoding="utf-8") as fh:
                text = fh.read()
        rows = _parse_cert_text(text)
        got = Counter(r["name"] for r in rows)
        if got != EXPECTED_CERT_LABELS:
            errors.append(f"CERT LABEL MISMATCH in {fn}: {got} != {EXPECTED_CERT_LABELS}")
        for r in rows:
            check_containment(f"{fn}:{r['name']}", r["dec_lo"], r["dec_hi"], r["hex_lo"], r["hex_hi"], errors)
            checked += 1
        if ref_rows is None:
            ref_rows = rows
        elif rows != ref_rows:
            errors.append(f"PARITY MISMATCH: {fn} differs from spot_O0.txt")
    return checked, ref_rows


def check_readme(ref_by_name, errors, rel_path="README.md", readme_override=None):
    if readme_override is not None:
        text = readme_override
    else:
        path = os.path.join(PKG_DIR, rel_path)
        if not os.path.isfile(path):
            errors.append(f"MISSING README: {rel_path}")
            return 0
        with open(path, "r", encoding="utf-8") as fh:
            text = fh.read()
    pat = re.compile(rf"`([A-Za-z0-9_.]+)\s*=\s*\[({NUM_RE}),\s*({NUM_RE})\]`")
    hits = pat.findall(text)
    got = Counter(name for name, _, _ in hits)
    if got != README_EXPECTED:
        errors.append(f"{rel_path} LABEL MISMATCH: {got} != {README_EXPECTED}")
    for name, dlo, dhi in hits:
        if name not in ref_by_name:
            errors.append(f"{rel_path} UNKNOWN LABEL: {name}")
            continue
        r = ref_by_name[name]
        check_containment(f"{rel_path}:{name}", dlo, dhi, r["hex_lo"], r["hex_hi"], errors)
    return len(hits)


def check_paper(ref_by_name, errors, paper_override=None):
    if paper_override is not None:
        text = paper_override
    else:
        path = os.path.join(PKG_DIR, "paper.md")
        if not os.path.isfile(path):
            errors.append("MISSING PAPER: paper.md")
            return 0
        with open(path, "r", encoding="utf-8") as fh:
            text = fh.read()
    pat = re.compile(
        r"`([A-Za-z0-9_.]+)`[^|\n]*\|\s*[`$]*\[("
        + NUM_RE
        + r"),\$?\s*\$?("
        + NUM_RE
        + r")\][`$]*\s*\|\s*`([^`]+)`,\s*`([^`]+)`\s*\|"
    )
    hits = pat.findall(text)
    got = Counter(name for name, _, _, _, _ in hits)
    if got != EXPECTED_CERT_LABELS:
        errors.append(f"paper.md LABEL MISMATCH: {got} != {EXPECTED_CERT_LABELS}")
        return len(hits)
    for name, dlo, dhi, ph_lo, ph_hi in hits:
        if name not in ref_by_name:
            errors.append(f"paper.md UNKNOWN LABEL: {name}")
            continue
        r = ref_by_name[name]
        if ph_lo.strip() != r["hex_lo"] or ph_hi.strip() != r["hex_hi"]:
            errors.append(
                f"paper.md HEX MISMATCH in {name}: [{ph_lo}, {ph_hi}] != [{r['hex_lo']}, {r['hex_hi']}]"
            )
        check_containment(f"paper.md:{name}", dlo, dhi, r["hex_lo"], r["hex_hi"], errors)
    return len(hits)


def run_self_test(ref_rows):
    if not ref_rows:
        raise RuntimeError("No reference rows available for --self-test")
    first = ref_rows[0]
    bad_lo = str(Decimal(first["dec_lo"]) + Decimal("0.1"))
    mutated = (
        f"  {first['name']:22s} = [{bad_lo}, {first['dec_hi']}] "
        f"([{first['hex_lo']}, {first['hex_hi']}], rad={first['rad']})\n"
    )
    errs = []
    check_containment("self_test_inward", bad_lo, first["dec_hi"], first["hex_lo"], first["hex_hi"], errs)
    if not errs:
        raise AssertionError("Self-test failed to reject inward lower endpoint")
    errs2 = []
    check_cert_outputs(errs2, cert_overrides={"spot_O0.txt": mutated})
    if not errs2:
        raise AssertionError("Self-test failed to reject mutated cert output")
    errs3 = []
    check_cert_outputs(errs3, cert_overrides={"spot_san.txt": None})
    if not errs3:
        raise AssertionError("Self-test failed to reject missing spot_san.txt")
    print("  [PASS] In-memory outward-decimal mutation and missing-input self-test rejected mutants")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    errors = []
    checked, ref_rows = check_cert_outputs(errors)
    ref_by_name = {r["name"]: r for r in (ref_rows or [])}
    r_cnt = check_readme(ref_by_name, errors, "README.md")
    rr_cnt = check_readme(ref_by_name, errors, "release/README.md")
    p_cnt = check_paper(ref_by_name, errors)
    if args.self_test and ref_rows:
        run_self_test(ref_rows)
    print(
        f"OUTWARD DECIMAL CHECK: cert_rows={checked}, readme_rows={r_cnt}, "
        f"release_readme_rows={rr_cnt}, paper_rows={p_cnt}, errors={len(errors)}"
    )
    if errors:
        for e in errors:
            print("ERROR:", e, file=sys.stderr)
        sys.exit(1)
    print("ALL OUTWARD DECIMALS CONTAINED")


if __name__ == "__main__":
    main()

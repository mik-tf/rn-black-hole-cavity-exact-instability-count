#!/usr/bin/env python3
"""
Replay wrapper for cert_rn_cavity_O2 (--spot and --corridor).
"""
import argparse
import os
import subprocess
import sys

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
PKG_DIR = os.path.dirname(SCRIPT_DIR)
SRC_C = os.path.join(SCRIPT_DIR, "cert_rn_cavity.c")
BIN_O2 = os.path.join(PKG_DIR, "results", "cert_rn_cavity_O2")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--mode", choices=["spot", "corridor"], required=True)
    args = parser.parse_args()
    built_here = False
    if not os.path.isfile(BIN_O2):
        cc = os.environ.get("CC", "gcc")
        cflags = [
            "-std=c99", "-Wall", "-Wextra", "-Werror",
            "-ffp-contract=off", "-frounding-math", "-fno-fast-math",
            "-mno-fma", "-mno-80387", "-fno-builtin", "-fno-math-errno", "-O2",
        ]
        cres = subprocess.run([cc, *cflags, "-o", BIN_O2, SRC_C], capture_output=True, text=True)
        if cres.returncode != 0:
            print(f"ERROR: failed to build {BIN_O2}: {cres.stderr}", file=sys.stderr)
            sys.exit(cres.returncode or 1)
        built_here = True
    try:
        flag = "--spot" if args.mode == "spot" else "--corridor"
        res = subprocess.run([BIN_O2, flag], check=False)
        if res.returncode != 0:
            sys.exit(res.returncode)
        if args.mode == "spot":
            expected_reasons = {
                1: "reason=MXCSR_ROUNDING",
                2: "reason=FROBENIUS_MAJORANT",
                3: "reason=PICARD_ENCLOSURE",
                4: "reason=SIGN_DEFINITENESS",
                5: "reason=SIGN_DEFINITENESS",
                6: "reason=CONTOUR_BOUND_A",
                7: "reason=CONTOUR_WINDING_MISMATCH",
                8: "reason=CONTOUR_MAX_DEPTH",
            }
            for sid in range(1, 9):
                sres = subprocess.run([BIN_O2, "--sabotage", str(sid)], capture_output=True, text=True)
                expected_msg = f"SABOTAGE S{sid} REJECTED AS EXPECTED"
                expected_reason = expected_reasons[sid]
                if sres.returncode != 2 or expected_msg not in sres.stdout or expected_reason not in sres.stdout:
                    print(
                        f"ERROR: sabotage S{sid} exit={sres.returncode}, stdout={sres.stdout!r}, stderr={sres.stderr!r}",
                        file=sys.stderr,
                    )
                    sys.exit(1)
            print("REPLAY SABOTAGE 8/8 REJECTIONS CONFIRMED (REASON-VERIFIED)", file=sys.stderr)
    finally:
        if built_here and os.path.isfile(BIN_O2):
            os.unlink(BIN_O2)


if __name__ == "__main__":
    main()

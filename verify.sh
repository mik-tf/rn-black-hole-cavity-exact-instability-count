#!/usr/bin/env bash
set -euo pipefail

PKG_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$PKG_DIR"

export PATH="$HOME/.elan/bin:$PATH"

FAST=0
if [ "${1:-}" = "--fast" ]; then
  FAST=1
fi

CC="${CC:-gcc}"
PYTHON="${PYTHON:-python3}"
CFLAGS_BASE="-std=c99 -Wall -Wextra -Werror -ffp-contract=off -frounding-math -fno-fast-math -mno-fma -mno-80387 -fno-builtin -fno-math-errno"

if [ "${SKIP_LEAN:-0}" = "1" ]; then
  echo "ERROR: SKIP_LEAN=1 is forbidden for verification (requires fresh Lean 4 build, leanchecker, and AxiomsCheck)" >&2
  exit 1
fi

grep_must_not_match() {
  local msg="$1"; shift
  local rc=0
  grep "$@" && rc=0 || rc=$?
  if [ "$rc" -eq 0 ]; then
    echo "ERROR: $msg" >&2
    return 1
  elif [ "$rc" -ne 1 ]; then
    echo "ERROR: grep failed with status $rc while checking: $msg" >&2
    return 1
  fi
}

count_matches() {
  local pat="$1"
  local input="$2"
  local out=""
  local rc=0
  out=$(printf '%s\n' "$input" | grep -cE "$pat") && rc=0 || rc=$?
  if [ "$rc" -ne 0 ] && [ "$rc" -ne 1 ]; then
    echo "ERROR: grep -cE failed with status $rc for pattern: $pat" >&2
    return 1
  fi
  printf '%s' "$out"
}

echo "=== [1/7] Hygiene & em/en dash check ==="
grep_must_not_match "em/en dash found in package files" \
  -rnIP '[\x{2013}\x{2014}]' "$PKG_DIR" \
  --exclude-dir=.lake --exclude-dir=__pycache__ --exclude="lit-check-*.md"
shopt -s nullglob
pdf_files=("$PKG_DIR"/*.pdf "$PKG_DIR"/intro/*.pdf)
shopt -u nullglob
if [ "${#pdf_files[@]}" -gt 0 ]; then
  if ! command -v pdftotext >/dev/null 2>&1; then
    echo "ERROR: pdftotext is required when PDFs are present" >&2
    exit 1
  fi
  for pdf in "${pdf_files[@]}"; do
    if ! pdf_txt="$(pdftotext "$pdf" -)"; then
      echo "ERROR: pdftotext failed on $pdf" >&2
      exit 1
    fi
    txt_rc=0
    printf '%s' "$pdf_txt" | grep -qP '[\x{2013}\x{2014}]' && txt_rc=0 || txt_rc=$?
    if [ "$txt_rc" -eq 0 ]; then
      echo "ERROR: em/en dash found in extracted text of $pdf" >&2
      exit 1
    elif [ "$txt_rc" -ne 1 ]; then
      echo "ERROR: grep failed with status $txt_rc checking $pdf" >&2
      exit 1
    fi
  done
fi
echo "HYGIENE: zero em/en dashes"

echo "=== [2/7] Build zero-libm C99 certifiers (-O0, -O2, UBSan+ASan) ==="
$CC $CFLAGS_BASE -O0 -o results/cert_rn_cavity_O0 code/cert_rn_cavity.c
$CC $CFLAGS_BASE -O2 -o results/cert_rn_cavity_O2 code/cert_rn_cavity.c
$CC $CFLAGS_BASE -O1 -fsanitize=undefined,address -fno-sanitize-recover=all -o results/cert_rn_cavity_san code/cert_rn_cavity.c

echo "=== [3/7] Binary disassembly, symbol, & libm audit ==="
$CC --version | head -n 1
{
  for b in results/cert_rn_cavity_O0 results/cert_rn_cavity_O2 results/cert_rn_cavity_san; do
    mnem=$(objdump -d "$b" | awk -F '\t' 'NF >= 3 { split($3, a, /[[:space:]]+/); print a[1] }')
    elf=$(readelf -d "$b")
    ldout=$(ldd "$b")
    fma=$(count_matches '^v?(fmadd|fmsub|fnmadd|fnmsub|fmaddsub|fmsubadd)' "$mnem")
    hws=$(count_matches '^v?sqrt(sd|ss|pd|ps)' "$mnem")
    x87=$(count_matches '^f(ld|st|add|sub|mul|div|sqrt|sin|cos|yl2x|2xm1|ptan|patan)' "$mnem")
    libm_elf=$(count_matches 'libm' "$elf")
    libm_ldd=$(count_matches 'libm' "$ldout")
    if [ "$b" = "results/cert_rn_cavity_san" ]; then
      bad_sym=$(nm -u "$b" | awk '{print $NF}' | sed 's/@.*//' | grep -E '^(sin|cos|tan|asin|acos|atan|atan2|sinh|cosh|tanh|exp|exp2|expm1|log|log10|log2|log1p|pow|sqrt|cbrt|hypot|erf|erfc|gamma|lgamma|tgamma|ceil|floor|trunc|round|fmod|remainder|fma|fabs|copysign|nextafter)f?l?$' || true)
    else
      bad_sym=$(nm -u "$b" | awk '{print $NF}' | sed 's/@.*//' | awk '!/^(__|_|(printf|fprintf|sprintf|snprintf|puts|putchar|fwrite|fflush|strcmp|strncmp|strlen|strtod|atoi|strtol|exit|abort|malloc|free|calloc|realloc|memcpy|memset|memmove)$)/ {print}')
    fi
    m=0
    if [ -n "$bad_sym" ]; then
      m=$(printf '%s\n' "$bad_sym" | wc -l)
      echo "ERROR: unexpected external symbols in $b: $bad_sym" >&2
    fi
    echo "$b: FMA=$fma hwsqrt=$hws x87=$x87 libm_elf=$libm_elf libm_ldd=$libm_ldd bad_math_sym=$m"
    test "$fma" -eq 0
    test "$hws" -eq 0
    test "$x87" -eq 0
    test "$libm_elf" -eq 0
    test "$m" -eq 0
    if [ "$b" != "results/cert_rn_cavity_san" ]; then
      test "$libm_ldd" -eq 0
    fi
  done
} | tee results/binary_audit.txt

echo "=== [4/7] Run --spot (Benchmarks + 8/8 Sabotage) & 3-way parity ==="
timeout 1200 ./results/cert_rn_cavity_O0 --spot > results/spot_O0.txt
timeout 1200 ./results/cert_rn_cavity_O2 --spot > results/spot_O2.txt
ASAN_OPTIONS=detect_leaks=0 timeout 1200 ./results/cert_rn_cavity_san --spot > results/spot_san.txt
cmp results/spot_O0.txt results/spot_O2.txt
cmp results/spot_O2.txt results/spot_san.txt
grep -qx "ALL CERTIFICATIONS PASSED" <(tail -n 1 results/spot_O2.txt)
declare_sab_reason() {
  case "$1" in
    1) printf "reason=MXCSR_ROUNDING" ;;
    2) printf "reason=FROBENIUS_MAJORANT" ;;
    3) printf "reason=PICARD_ENCLOSURE" ;;
    4) printf "reason=SIGN_DEFINITENESS" ;;
    5) printf "reason=SIGN_DEFINITENESS" ;;
    6) printf "reason=CONTOUR_BOUND_A" ;;
    7) printf "reason=CONTOUR_WINDING_MISMATCH" ;;
    8) printf "reason=CONTOUR_MAX_DEPTH" ;;
  esac
}
for sid in 1 2 3 4 5 6 7 8; do
  sab_rc=0
  sab_out=$(./results/cert_rn_cavity_O2 --sabotage "$sid" 2>&1) || sab_rc=$?
  if [ "$sab_rc" -ne 2 ]; then
    echo "ERROR: sabotage S$sid exited $sab_rc (expected 2): $sab_out" >&2
    exit 1
  fi
  if ! printf '%s\n' "$sab_out" | grep -q "SABOTAGE S$sid REJECTED AS EXPECTED"; then
    echo "ERROR: sabotage S$sid missing rejection diagnostic: $sab_out" >&2
    exit 1
  fi
  exp_reason=$(declare_sab_reason "$sid")
  if ! printf '%s\n' "$sab_out" | grep -q "$exp_reason"; then
    echo "ERROR: sabotage S$sid missing $exp_reason: $sab_out" >&2
    exit 1
  fi
done
{
  echo "Spot parity: -O0 == -O2 == UBSan+ASan (byte-identical)"
  sha256sum results/spot_O0.txt results/spot_O2.txt results/spot_san.txt
} | tee results/parity_summary.txt

if [ "$FAST" -eq 0 ]; then
  echo "=== [5/7] Run --corridor (contiguous t in [0, 1] homotopy cover, parallel shards) ==="
  rm -f results/.corridor_slab_*.txt
  NJOBS=$(nproc 2>/dev/null || echo 4)
  seq 0 63 | timeout 1800 xargs -P "$NJOBS" -I{} bash -c './results/cert_rn_cavity_O2 --slab {} > results/.corridor_slab_{}.txt'
  {
    echo "=== RN Black-Hole Cavity Homotopy Corridor t in [0, 1] (--corridor) ==="
    TOTAL_SLABS=0
    for s in $(seq 0 63); do
      sf="results/.corridor_slab_${s}.txt"
      if ! grep -q "^SLAB .* COVERED\|^ALL .* CONTIGUOUS CORRIDOR SLABS" "$sf"; then
        echo "ERROR: slab $s did not finish cleanly" >&2
        exit 1
      fi
      grep "^  slab " "$sf"
      c=$(grep -c "^  slab " "$sf")
      TOTAL_SLABS=$((TOTAL_SLABS + c))
    done
    echo "ALL ${TOTAL_SLABS} CONTIGUOUS CORRIDOR SLABS COVERING [0, 1] PASSED"
  } > results/corridor_all.txt
  rm -f results/.corridor_slab_*.txt
else
  echo "=== [5/7] --fast mode: skipping --corridor ==="
fi

echo "=== [6/7] SymPy, 50-digit mpmath, outward-decimal, & Lean 4 verification ==="
$PYTHON -B code/mpmath_crosscheck.py --sympy-only > results/sympy_identities.txt
$PYTHON -B code/mpmath_crosscheck.py --boundary-scan > results/boundary_scan.txt
if [ "$FAST" -eq 0 ]; then
  $PYTHON -B code/mpmath_crosscheck.py > results/mpmath_crosscheck.txt
fi
$PYTHON -B code/check_outward_decimals.py --self-test > results/outward_decimals.txt

(
  cd lean
  lake build
  lake env leanchecker RNCavity
  lake env lean AxiomsCheck.lean > axioms_check.txt
  if grep -q "sorryAx" axioms_check.txt; then
    echo "ERROR: sorryAx detected in axioms_check.txt" >&2
    exit 1
  fi
  for thm in \
    RNCavity.pencil_energy_bound \
    RNCavity.real_axis_flux_noncrossing \
    RNCavity.marginal_zero_simple \
    RNCavity.halfPlane_segment_avoids_zero \
    RNCavity.edgeCrossStep_neg_strict \
    RNCavity.homotopy_slab_chain_constant \
    RNCavity.rn_cavity_exact_instability_count \
    RNCavity.benchmark1_exact_counts \
    RNCavity.benchmark1_corridor_homotopy; do
    if ! grep -q "'$thm'" axioms_check.txt; then
      echo "ERROR: missing axiom check output for $thm" >&2
      exit 1
    fi
  done
  echo "LEANCHECKER_EXIT=0" > leanchecker.txt
)

echo "=== [7/7] SHA256SUMS check ==="
if [ -f results/SHA256SUMS ]; then
  (cd results && sha256sum -c SHA256SUMS)
fi
echo "VERIFY PASSED"

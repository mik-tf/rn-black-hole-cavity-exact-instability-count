# Exact Superradiant Instability Mode Count for a Charged Klein-Gordon Field in a Subextremal Reissner-Nordstrom Black-Hole Cavity

Michaël Perreault (ORCID 0009-0003-0017-7658), Independent researcher

Version 1.0.1, 2026-12-28.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25798685.svg)](https://doi.org/10.5281/zenodo.25798685)

Analytic proof establishing that for any subextremal Reissner-Nordstrom black hole ($M = 1$, $0 < Q < 1$, $q > 0$, $\mu \ge 0$, $\ell \ge 0$) enclosed in a Dirichlet mirror at $b > r_+$, the exact number of growing superradiant instability modes ($\mathrm{Im}(\omega) > 0$, counted with determinant multiplicity) equals the exact number of zeros of the real zero-frequency solution $h(r)$ in $(r_+, b)$. The benchmark enclosures and continuum contour windings are certified by a zero-libm directed-rounding C99 interval certifier (`code/`) cross-checked by SymPy and 50-digit mpmath, and conditional algebraic/combinatorial implications are checked in Lean 4.36.0 (`lean/`, without deriving the analytic ODE proof or C99 intervals inside Lean).

## Main certified enclosures

- `b1_r1 = [4.1683079616725446, 4.1683079616818582]`
- `b1_r2 = [7.2115970478486293, 7.2115970478579419]`
- `b1_r3 = [10.324906711117362, 10.324906711140646]`
- `b2_r1 = [6.5291493243305023, 6.5291493243421437]`

## Contents

- `rn-black-hole-cavity-exact-instability-count.pdf` and `paper.md`: the research paper.
- `intro/`: companion plain-language introduction (`intro.md`, `intro.pdf`, and `intro/figures/`).
- `figures/`: publication figures and `figures/make_figures.py`.
- `code/`: standalone directed-rounding C99 interval certifier (`code/rn_interval.h`, `code/cert_rn_cavity.c`), outward-decimal verifier (`code/check_outward_decimals.py`), 50-digit mpmath + SymPy cross-check (`code/mpmath_crosscheck.py`).
- `lean/`: standalone zero-sorry Lean 4.36.0 conditional algebraic and combinatorial kernel (`lean/`).
- `results/`: certified outputs and `results/SHA256SUMS`.
- `verify.sh`: end-to-end verification script.
- `PROVENANCE.md`: timeline and authorship record.

## Verification

On x86-64 Linux with `gcc`, `objdump`, `nm`, `readelf`, `ldd`, Python 3 (`sympy`, `mpmath`), and Lean 4.36.0:

```bash
bash verify.sh --fast
bash verify.sh
```

## Licenses

The manuscripts and figures are under CC BY 4.0 (`LICENSE-paper.md`). The code is under the MIT license (`LICENSE`).

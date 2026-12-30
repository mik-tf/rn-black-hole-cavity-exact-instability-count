# Provenance

Paper: "Exact Superradiant Instability Mode Count for a Charged Klein-Gordon Field in a Subextremal Reissner-Nordstrom Black-Hole Cavity", author Michaël Perreault. Dates are local time (UTC-5). Commits are those of the research repository.

## Timeline

| Date | Step | Commit |
|---|---|---|
| 2026-12-28 | Analytic proof verification and 50-digit pilot (`code/mpmath_crosscheck.py`, `results/mpmath_crosscheck.txt`) establishing global non-crossing on `Im(z) = 0 \ {0}`, uniform energy bound `|z| < A(b)`, conserved marginal Wronskian `h_x(b) Im g(b) = 1`, Sturm oscillation identification on `(r_+, b)`, and exact roots `4.16830796...`, `7.21159705...`, `10.32490671...`. | the commits that add this folder |
| 2026-12-28 | Standalone directed-rounding C99 interval certifier (`code/rn_interval.h`, `code/cert_rn_cavity.c`) certifying horizon Frobenius majorants, 4D Lohner-QR Taylor propagation, exact real zero enclosures, continuum complex contour winding `W in {0, 1, 2}` across `t in [0, 1]`, dual-compiler GCC 13.3.0 and GCC 15.2.0 `-O0 == -O2 == UBSan+ASan` byte-identity, 8/8 single-target sabotage rejections, outward-rounded decimal containment (`code/check_outward_decimals.py`), and zero-sorry Lean 4.36.0 conditional algebraic/combinatorial kernel (`lean/`, `leanchecker` exit 0, standard axioms only). | the commits that add this folder |
| 2026-12-28 | Manuscript (`paper.md`), companion introduction (`intro/intro.md`), publication figures (`figures/make_figures.py`), six-source literature audit, release metadata (`README.md`, `CITATION.cff`, `.zenodo.json`), and full verification suite (`verify.sh`, `results/SHA256SUMS`). | the commits that add this folder |

Working records (literature check and review logs) are kept in the research repository outside any public release file list. The certified program outputs and SHA-256 checksums are in `results/` and `results/SHA256SUMS`.

## Authorship and Cross-Family Verification

- Named author: Michaël Perreault, ORCID 0009-0003-0017-7658.
- Author model family: Gemini (Google).
- Referee model family: ChatGPT (OpenAI) and Qwen (Alibaba).
- Priority auditor model family: ChatGPT (OpenAI).
- AI tools were used under the author's direction, as described in the paper (`Gemini (Google)`, `ChatGPT (OpenAI)`, `Qwen (Alibaba)` and `Grok (xAI)`). None of them is a named author.
- Prior work by others is cited in the paper.

## Unformalized-Prose Lemma Inventory

Lean 4.36.0 (`lean/RNCavity/`, `leanchecker` exit 0, standard axioms `[propext, Quot.sound]` only) formalizes only conditional algebraic and combinatorial implications (ordered-field quadratic-pencil energy bound, real-axis flux cancellation, marginal Wronskian nonvanishing, open-half-plane convex-combination zero avoidance, discrete integer polygon crossing reversal, positive length and endpoint ordering on a contiguous integer index chain without constraining the label `w`, and conditional witness composition taking the equality hypotheses as inputs). The general index theorem is proved analytically in `paper.md`, and the C99 interval enclosures, continuum winding loops, and Benchmark 1-2 counts are certified by `code/cert_rn_cavity.c` rather than derived inside Lean. The unformalized analytic bridges and their cross-family verification are itemized below:

| Lemma / Result | Status | Kind | Verification & Reviewer Family |
|---|---|---|---|
| Lemma 2.1 (`lem.analyticity`): Volterra kernel `(exp(2iz tau) - 1)/(2iz)` and holomorphic extension of ingoing Jost determinant `D_t(z)` to `Im(z) > -f'(r_+)/2` | `new` (adaptation of standard Volterra Neumann and Frobenius ODE methods to subextremal RN horizon) | Volterra Neumann series + Frobenius recursion | Analytic proof in `paper.md` + SymPy check in `code/mpmath_crosscheck.py`, ChatGPT (OpenAI) R1/R2 audit |
| Lemma 2.2 (`lem.bounds`): Uniform energy bound `|z| < A(b)` for `Im(z) > 0`, `t in [0, 1]` and real-axis flux non-crossing on `R \ {0}` | `new` (standard integration-by-parts energy and flux method adapted to RN Dirichlet cavity + Lean 4 algebraic core) | Integration by parts + conserved current | `RNCavity.pencil_energy_bound`, `RNCavity.real_axis_flux_noncrossing`, SymPy, ChatGPT (OpenAI) R1/R2 audit |
| Lemma 2.3 (`lem.threshold`): Marginal Wronskian `h_x(b) Im g(b) = 1` and simplicity of `D_t(0) = 0` at `h(b) = 0` | `new` (global Wronskian identity adapted from `[Zhe25]`'s differentiated-flux argument + Lean 4 algebraic core) | Conserved Wronskian + Volterra asymptotics | `RNCavity.marginal_zero_simple`, SymPy + 50-digit mpmath, ChatGPT (OpenAI) R1/R2 audit |
| Lemma 2.4 (`lem.sturm`): Half-line Sturm oscillation on `(r_+, b)` at `t = 0`, uniform far-horizon tail positivity, and `x_m'(0) = 1/h_x(b)^2 > 0` | `new` (standard Sturm oscillation adapted to non-self-adjoint horizon threshold + Volterra tail) | Sturm comparison + Volterra bound + derivative sign | Analytic proof in `paper.md` + 50-digit mpmath + C99 interval enclosures, ChatGPT (OpenAI) R1/R2 audit |
| Theorem 1.1 & Benchmark Certificates (`thm.main`): Global equality `N_grow(1) = N_zeros(h; (r_+, b))` and certified benchmarks (`b in {3, 6, 9}` and `Q = 0.6, l = 1`) | `new` (global index equality; numerical enclosures via `[Loh87]` QR method and C99 certifier) | Argument principle homotopy + 4D Lohner-QR + adaptive contour winding | C99 MXCSR certifier (`code/cert_rn_cavity.c`), Lean 4 `RNCavity` conditional assembly, `code/mpmath_crosscheck.py`, ChatGPT (OpenAI) R1/R2 audit |

## Cross-Family Adversarial Priority Audit

- Priority auditor model family: ChatGPT (OpenAI).
- Scope verified: Inspected proof bodies, boundary conditions, and intermediate estimates of adjacent Reissner-Nordstrom cavity, charged black-hole bomb, and quadratic-pencil literature (`[Hod13]`, `[HDR13]`, `[DH13]`, `[DPW15]`, `[Hod16]`, `[SGF16]`, `[DM18]`, `[BS19]`, `[DMR21]`, `[GHIW23]`, `[Zhe25]`, `[SBH25]`, `[BJK12]`, `[QZ26]`). In the six-source search (2026-12-29 UTC), two Zenodo queries were run with one timeout and 27 looser hits, and a separate R1 focused Zenodo retry returned one unrelated record.
- Verdict: Bounded priority finding: prior work derives stationary mirror radii (`[Hod13]`), numerical mode transitions (`[HDR13]`, `[DH13]`, `[DM18]`), and differentiated horizon-flux local branches (`[Zhe25]`), but no examined work proves the global equality `N_grow = #{r in (r_+, b) : h(r) = 0}` with determinant multiplicity across every subextremal Reissner-Nordstrom Dirichlet cavity. Completed R1 priority audit confirmed by ChatGPT (OpenAI).

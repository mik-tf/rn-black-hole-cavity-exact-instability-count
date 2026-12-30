---
title: "Counting Black-Hole Bomb Instabilities From a Single Real Wave"
description: "An accessible introduction to an exact index theorem showing that the number of exponentially growing superradiant modes of a charged scalar field around a Reissner-Nordstrom black hole in a reflecting cavity equals the number of radial nodes of one zero-frequency wave."
author: "Michaël Perreault"
date: "2026-12-28"
format: "article"
toc: false
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "Counting black-hole bomb instabilities"
header-includes:
  - \usepackage{float}
  - \floatplacement{figure}{H}
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** Place a charged black hole inside a spherical mirror and send in a charged wave: if the wave extracts electrostatic energy from the horizon faster than it leaks back in, the trapped field amplifies exponentially into a "charged black-hole bomb." Finding how many unstable frequencies exist for a given mirror radius normally requires hunting for complex-valued frequencies across the upper half-plane, where growth rates can be tiny and standard root-finders easily lose modes. Here we explain an exact theorem proving that this complex eigenvalue search is unnecessary: the exact number of growing superradiant instability modes (counted with determinant multiplicity per angular harmonic $\ell$) in any subextremal Reissner-Nordstrom cavity $(r_+, b)$ equals the number of zeros crossed by a single real zero-frequency wave $h(r)$ between the event horizon $r_+$ and the mirror $b$.

**Keywords.** Reissner-Nordstrom black hole, charged black-hole bomb, superradiance, Sturm oscillation, index theorem, interval arithmetic, Lean 4.

*Version 1.0.1, 2026-12-28. DOI: [10.5281/zenodo.25798685](https://doi.org/10.5281/zenodo.25798685). Companion introduction to the research paper. This work is licensed under CC BY 4.0; the accompanying code is MIT-licensed.*

# The charged black-hole bomb and why complex searches struggle {#sec.intro}

An electrically charged Reissner-Nordstrom black hole stores electrostatic energy outside its event horizon $r_+$. A scalar field of charge $q$ and mass $\mu$ scattering off the black hole extracts energy whenever its frequency $\omega$ lies in the positive-frequency superradiant range $0 < \mathrm{Re}\omega < qQ/r_+$, with propagating waves above the mass threshold [Hod16, DM18]. Surround the black hole with a perfectly reflecting spherical mirror at radius $b > r_+$, and those amplified waves cannot escape to infinity. Instead they bounce back and forth between the mirror and the black hole, growing exponentially in time like $e^{(\mathrm{Im}\omega) t}$ whenever $\mathrm{Im}\omega > 0$ (though a cavity need not be unstable at every radius).

Determining *how many* unstable frequencies (counted with determinant multiplicity for each fixed angular harmonic $\ell$) exist for a given mirror radius $b$ normally means solving a non-self-adjoint eigenvalue problem for complex frequencies $z = \omega - qQ/r_+$ in the upper half-plane $\mathrm{Im} z > 0$. In practice, physical superradiant growth rates $\mathrm{Im}\omega$ are often very small, sitting within $10^{-3}$ of the real axis, so numerical root-finders easily miss overtones or jump between branches.

# One real zero-frequency wave counts every unstable mode {#sec.idea}

Our main theorem replaces the entire complex search with a single integration of one real ordinary differential equation at zero shifted frequency ($z = 0$). Starting from the event horizon $r_+$ with the unique ingoing normalization $h \to 1$ and $h_x \to 0$, integrate $h(r)$ outward once. Every time $h(r)$ crosses zero, say at radii $r_1 < r_2 < r_3 < \dots$, a new growing instability mode enters the cavity as the mirror radius $b$ passes that node.

![Zero-frequency nodes count the exact number of growing superradiant modes. As the mirror radius $b$ moves outward from the horizon $r_+ = 1.6$ (for $M=1, Q=0.8, q=2, \mu=0.25, \ell=0$), each zero $r_1 \approx 4.17$, $r_2 \approx 7.21$, $r_3 \approx 10.32$ crossed by the real zero-frequency field $h(r)$ adds exactly one exponentially growing instability mode.](figures/fig1_rn_cavity_overview.pdf)

<!-- audio-description
Plot of the real zero-frequency radial field h(r) from r = 1.6 to r = 11.2, oscillating across zero at r_1 approx 4.17, r_2 approx 7.21, and r_3 approx 10.32, with shaded bands labeling 0 unstable modes for b < r_1, 1 unstable mode for r_1 < b < r_2, 2 unstable modes for r_2 < b < r_3, and 3 for b > r_3.
-->

Figure 1 shows this node-counting staircase for a concrete benchmark ($Q = 0.8, q = 2, \mu = 0.25, \ell = 0$). A mirror at $b = 3$ encloses zero nodes of $h$ and admits no exponentially growing separated mode in that channel; at $b = 6$ it encloses one node ($r_1 \approx 4.1683$) and supports one growing mode; at $b = 9$ it encloses two nodes ($r_1$ and $r_2 \approx 7.2116$) and supports two growing modes.

# Why the count never changes along the homotopy {#sec.why}

How do we know complex modes cannot appear or vanish out of nowhere? We introduce a smooth knob $t \in [0, 1]$ multiplying the non-self-adjoint frequency-linear term $2 t z A(r)$ in the wave equation. At $t = 1$, we have the true charged black-hole equation; at $t = 0$, the equation becomes a purely self-adjoint Sturm-Liouville problem whose unstable modes sit strictly on the imaginary axis and are counted by the zeros of $h(r)$ in $(r_+, b)$.

Three exact conservation laws prevent any mode from crossing the boundary of the upper half-plane as $t$ dials from $0$ to $1$:

1. **Bounded energy ceiling:** Every growing mode satisfies $|z| < A(b) = qQ(1/r_+ - 1/b)$, so no mode can escape to infinity.
2. **Horizon flux barrier:** At any nonzero real frequency $z \in \mathbb{R} \setminus \{0\}$, the absorbing horizon drains flux $-z \ne 0$ while the reflecting mirror allows zero flux, an impossibility.
3. **Locked threshold at $z = 0$:** At $z = 0$, the wave function equals $h(r)$ independently of $t$. Even when a mirror sits exactly on a node $h(b) = 0$, an exact Wronskian identity $h_x(b)\mathrm{Im} D_t'(0) = 1$ proves the zero at $z = 0$ is simple and pinned at the origin for every $t \in [0, 1]$.

Because modes can neither cross the real axis nor escape to infinity, the integer count at $t = 1$ must equal the Sturm-Liouville node count at $t = 0$.

# Independent computer verification {#sec.cert}

To verify the theorem concretely alongside the general analytic proof, we ship a standalone directed-rounding C99 interval certifier (`code/cert_rn_cavity.c`) that computes exact outward-rounded enclosures for the nodes $r_1, r_2, r_3$ and rigorously certifies the complex argument-principle contour winding numbers $W = 0, 1, 2$ across $b = 3, 6, 9$ for $t \in \{0, 0.5, 1\}$ (with byte-identical results across GCC 13.3.0 and GCC 15.2.0 and 8/8 negative-control sabotage rejections), paired with 50-digit mpmath cross-checks and a zero-sorry Lean 4.36.0 formalization of the conditional algebraic and combinatorial kernel (`lean/`).

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to Shahar Hod, whose lower bound on the charge-to-mass ratio in *The charged black-hole bomb: A lower bound on the charge-to-mass ratio of the explosive scalar field*, Phys. Lett. B 755 [Hod16], and Weihao Zheng, whose differentiated horizon-flux argument in *Exponentially-Growing Mode Instability on the Reissner-Nordstrom-anti-de-Sitter Black Holes*, Commun. Math. Phys. 406 [Zhe25], led us to the exact cavity mode count on which the paper is built. The full literature bibliography is given in the companion research paper.

# Use of AI {#sec.ai .unnumbered}

Gemini (Google), ChatGPT (OpenAI), Qwen (Alibaba) and Grok (xAI) were used in December 2026, under the author's direction, for drafting, figures and checks.

# References {#sec.references .unnumbered}

**[DM18]** O. J. C. Dias and R. Masachs, *Charged black hole bombs in a Minkowski cavity*, Class. Quant. Grav. **35** (2018), 184001, arXiv:1801.10176.

**[Hod16]** S. Hod, *The charged black-hole bomb: A lower bound on the charge-to-mass ratio of the explosive scalar field*, Phys. Lett. B **755** (2016), 177-182, arXiv:1606.00444.

**[SBH25]** N. Sanchis-Gual, A. Belchí, C. Herdeiro, and J. A. Font, *Reducing the irreducible: the charged black hole bomb in a moving cavity*, arXiv:2506.06527.

**[Zhe25]** W. Zheng, *Exponentially-Growing Mode Instability on the Reissner-Nordstrom-anti-de-Sitter Black Holes*, Commun. Math. Phys. **406** (2025), 258, doi:10.1007/s00220-025-05436-w.

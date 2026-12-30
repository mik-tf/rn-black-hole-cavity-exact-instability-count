---
title: "Exact Superradiant Instability Mode Count for a Charged Klein-Gordon Field in a Subextremal Reissner-Nordstrom Black-Hole Cavity"
description: "We prove analytically that for any subextremal Reissner-Nordstrom black hole in a spherical Dirichlet cavity (r = b > r_+), the exact number of growing superradiant Klein-Gordon instability modes (Im(omega) > 0, counted with multiplicity) equals the zero count of the real zero-frequency solution h(r) in (r_+, b), paired with C99 interval certificates and Lean 4.36.0."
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
header_title: "Reissner-Nordstrom cavity instability index"
header-includes:
  - \usepackage{float}
  - \floatplacement{figure}{H}
  - \usepackage{needspace}
  - \numberwithin{theorem}{section}
  - \numberwithin{lemma}{section}
  - \theoremstyle{remark}
  - \newtheorem{remark}[theorem]{Remark}
  - \makeatletter\AtBeginDocument{\let\c@corollary\c@theorem\let\thecorollary\thetheorem}\makeatother
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** We prove an exact global index theorem for the linear charged massive Klein-Gordon equation on any subextremal Reissner-Nordstrom black hole ($M = 1$, $0 < Q < 1$, scalar charge $q > 0$, mass $\mu \ge 0$, angular momentum $\ell \in \mathbb{Z}_{\ge 0}$) confined by a Dirichlet mirror at radius $b > r_+$. Writing $z = \omega - qQ/r_+$ for the horizon-shifted frequency in convention $e^{-i\omega t}$ and $x(r)$ for the tortoise coordinate ($dx/dr = 1/f$, $x(b) = 0$), let $h(r)$ be the unique real zero-frequency ($z = 0$) solution with $h \to 1$ and $h_x \to 0$ as $x \to -\infty$. We prove that the number of growing superradiant modes ($\mathrm{Im}\omega > 0$, counted by vanishing order of the ingoing Dirichlet determinant $D(z) = R(b; z)$) equals the number of zeros of $h(r)$ in $(r_+, b)$, excluding any zero at $r = b$. The proof combines: (i) holomorphic extension of $D_t(z)$ along $H R - 2 t z A R = z^2 R$ ($t \in [0, 1]$) onto the open half-plane $\Omega_0 = \{\mathrm{Im} z > -\frac{1}{2}f'(r_+)\}$; (ii) the upper-half-plane energy bound $|z| < A(b)$ and $\mathrm{Re} z = -t\langle A \rangle$; (iii) real-axis flux conservation forbidding $z \in \mathbb{R} \setminus \{0\}$ together with $h_x(b)\mathrm{Im} D_t'(0) = 1$ at $z = 0$; and (iv) half-line Sturm oscillation at $t = 0$. We complement the proof with a directed-rounding C99 interval certifier (8/8 sabotage rejections), SymPy and 50-digit mpmath cross-checks, and a zero-sorry Lean 4.36.0 conditional algebraic and combinatorial kernel.

**Keywords.** Reissner-Nordstrom black hole, charged black-hole bomb, superradiant instability, quadratic operator pencil, Sturm oscillation, interval arithmetic, Lean 4, computer-assisted proof.

**MSC 2020.** 83C57, 34B24, 34L40, 47A56, 65G20.

*Version 1.0.1, 2026-12-28. DOI: [10.5281/zenodo.25798685](https://doi.org/10.5281/zenodo.25798685). Research paper. This work is licensed under CC BY 4.0; the accompanying code is MIT-licensed.*

# Introduction {#sec.intro}

A charged massive scalar field $\Phi$ of mass $\mu \ge 0$ and charge $q > 0$ propagating on a subextremal Reissner-Nordstrom black hole of mass $M = 1$ and electric charge $0 < Q < 1$ extracts electrostatic energy from the black hole whenever a positive-frequency propagating wave from infinity satisfies $\mu < \omega < qQ/r_+$ (more generally $0 < \mathrm{Re}\omega < q Q / r_+$ for superradiant amplification of positive-frequency waves). When a spherical reflecting mirror is placed at a fixed radius $b > r_+$, amplified superradiant waves bounce repeatedly between the event horizon and the mirror and can produce exponentially growing modes ($\mathrm{Im}\omega > 0$) known as the charged black-hole bomb [DH13, DPW15, Hod16, DM18, DMR21, SBH25] (though a cavity need not be unstable at every radius, as $b = 3$ in Benchmark 1 illustrates).

On the exterior domain $r \in (r_+, b)$, separating variables as $\Phi(t, r, \theta, \varphi) = e^{-i\omega t} r^{-1} R(r) Y_{\ell m}(\theta, \varphi)$ ($\ell \in \mathbb{Z}_{\ge 0}$) in the tortoise coordinate $x(r)$ defined by $dx/dr = 1/f(r)$ with $x(b) = 0$ yields the radial wave equation
$$-\frac{d^2 R}{dx^2} + U(r) R = \left(\omega - \frac{qQ}{r}\right)^2 R, \tag{1.1}$$
where the metric lapse function and centrifugal-curvature potential are
$$f(r) = 1 - \frac{2}{r} + \frac{Q^2}{r^2} = \frac{(r - r_+)(r - r_-)}{r^2}, \qquad U(r) = f(r)\left(\mu^2 + \frac{\ell(\ell+1)}{r^2} + \frac{f'(r)}{r}\right), \tag{1.2}$$
with outer and inner horizon radii $r_\pm = 1 \pm \sqrt{1 - Q^2}$ satisfying $0 < r_- < 1 < r_+ < 2$. Introducing the horizon-shifted spectral parameter $z := \omega - qQ/r_+$ and the nonnegative gauge-potential shift
$$A(r) := q Q \left(\frac{1}{r_+} - \frac{1}{r}\right) = \frac{q Q (r - r_+)}{r_+ r} > 0 \qquad (r > r_+), \tag{1.3}$$
the radial problem (1.1) takes the form of a non-self-adjoint quadratic operator pencil on $(-\infty, 0)$:
$$H R - 2 z A(r) R = z^2 R, \qquad H := -\frac{d^2}{dx^2} + V_{\mathrm{eff}}(r), \qquad V_{\mathrm{eff}}(r) := U(r) - A(r)^2, \tag{1.4}$$
subject to a Dirichlet reflecting boundary condition $R(b) = 0$ at $x = 0$ and the purely ingoing horizon normalization $R(x) e^{i z x} \to 1$ as $x \to -\infty$. Because $\mathrm{Im} z = \mathrm{Im}\omega$, a growing superradiant instability mode corresponds to a zero $z$ with $\mathrm{Im} z > 0$ of the ingoing Dirichlet determinant $D(z) := R(b; z)$, where $R(\cdot; z)$ is the unique ingoing solution of (1.4).

Previous analytic and numerical studies derived stationary mirror radii in near-horizon approximations [Hod13], traced numerical mode transitions with cavity radius [HDR13, DH13], established necessary charge-to-mass lower bounds for instability [Hod16], mapped superradiant versus near-horizon condensation regimes in parameter space [DM18, DMR21], evolved nonlinear cavity collapses and moving mirrors [SGF16, SBH25, QZ26], and constructed local growing branches on Reissner-Nordstrom-AdS exteriors using differentiated imaginary-flux arguments [Zhe25], alongside abstract quadratic-pencil index theories under compactness assumptions that exclude continuous horizon spectra [BJK12]. A six-source literature search executed on 28 December 2026 (2026-12-29 UTC) across arXiv, OpenAlex, Crossref, Zenodo (where two targeted queries were run, one timed out while the search returned 27 looser records, and a focused follow-up query returned one unrelated record), GitHub, and Hexagon, complemented by inspection of the proof bodies and boundary conditions of adjacent literature [Hod13, HDR13, DH13, DPW15, Hod16, SGF16, DM18, BS19, DMR21, GHIW23, Zhe25, SBH25, BJK12, QZ26], found prior stationary mirror radii, numerical onset curves, and differentiated horizon flux arguments, but no theorem equating the full growing-frequency count, with determinant multiplicity, to the open-interval threshold node count across every subextremal Reissner-Nordstrom Dirichlet cavity.

```{=latex}
\begin{theorem}[Exact global instability mode count]\label{thm.main}
Let $M = 1$, $0 < Q < 1$, $q > 0$, $\mu \ge 0$, integer $\ell \ge 0$, and $b > r_+ = 1 + \sqrt{1 - Q^2}$. Let $h(r)$ be the unique real solution of the zero-frequency ($z = 0$) equation $H h = 0$ on $(r_+, b]$ satisfying $h(x) \to 1$ and $h_x(x) \to 0$ as $x \to -\infty$. Then:
\begin{enumerate}[label=(\arabic*)]
\item \textbf{Exact mode-count equality.} The total number $N_{\mathrm{grow}}$ of growing superradiant instability frequencies $\omega$ with $\mathrm{Im}\omega > 0$ (counted according to the order of vanishing of the ingoing Dirichlet determinant $D(z) = R(b; z)$ in $\mathrm{Im} z > 0$) equals the exact number of zeros of $h(r)$ in the open cavity interval $(r_+, b)$:
\[N_{\mathrm{grow}}(Q, q, \mu, \ell, b) = \#\{r \in (r_+, b) : h(r) = 0\},\]
excluding any zero located exactly at the mirror $r = b$. Every successive zero of $h$ crossed as $b$ increases adds exactly one growing instability mode.
\item \textbf{Uniform spectral localization.} Every growing mode $z = \omega - qQ/r_+$ ($\mathrm{Im} z > 0$) lies strictly inside the second-quadrant half-disk
\[-A(b) < \mathrm{Re} z < 0, \qquad 0 < \mathrm{Im} z < |z| < A(b) = q Q \left(\frac{1}{r_+} - \frac{1}{b}\right),\]
and no nonzero real mode $z \in \mathbb{R} \setminus \{0\}$ can exist for any $(Q, q, \mu, \ell, b)$.
\item \textbf{Certified benchmarks and homotopy verification.} For Benchmark 1 ($Q = 4/5$, $q = 2$, $\mu = 1/4$, $\ell = 0$), our zero-library directed-rounding C99 interval certifier encloses the first three simple zeros of $h$ at
\begin{align*}
r_1 &\in [4.1683079616725446,\; 4.1683079616818582], \\
r_2 &\in [7.2115970478486293,\; 7.2115970478579419], \\
r_3 &\in [10.324906711117362,\; 10.324906711140646],
\end{align*}
proves strict sign definiteness between roots, and certifies exact continuum complex contour winding numbers $W = 0, 1, 2$ at cavity radii $b = 3, 6, 9$ across $t \in \{0, 0.5, 1\}$ (plus Benchmark 2: $Q = 3/5$, $q = 5/2$, $\mu = 1/5$, $\ell = 1$, $r_1 \in [6.5291493243305023, 6.5291493243421437]$, $W = 0, 1$ at $b = 4, 8$ and $t = 1$).
\end{enumerate}
\end{theorem}
```

<!-- statement
id: thm-main
label: PROVED
certificate: [results/spot_O2.txt, results/sympy_identities.txt]
-->

Figure 1 illustrates Theorem 1.1 on Benchmark 1 using numerical DOP853 radial integrations alongside the certified onset intervals: the single real integration $h(r)$ predicts the exact onset radii $r_1, r_2, r_3$ where successive superradiant growing modes enter the upper half-plane.

![Zero-frequency oscillation and exact instability mode onset for Benchmark 1 ($M=1, Q=0.8, q=2, \mu=0.25, \ell=0$). Panel (a) plots the numerical DOP853 profile of the real zero-frequency solution $h(r)$ normalized by $h(r_+)=1$, crossing zero transversely near the certified C99 nodes $r_1 \approx 4.168308$, $r_2 \approx 7.211597$, and $r_3 \approx 10.324907$, with vertical dotted lines marking cavity mirrors at $b = 3$ (0 zeros), $b = 6$ (1 zero), and $b = 9$ (2 zeros). Panel (b) compares the numerical growth rates $\mathrm{Im}(\omega_1)$ and $\mathrm{Im}(\omega_2)$ at $t = 1$ against the integer staircase $N_{\mathrm{zeros}}(h; (r_+, b))$, illustrating each growing mode emerging at the corresponding zero of $h$.](figures/fig1_zero_frequency_oscillation.pdf)

<!-- audio-description
Two-panel figure for Benchmark 1. Panel (a) plots the oscillatory curve h(r) starting at 1.0 at r_+ = 1.6 and crossing zero at r_1 approx 4.168, r_2 approx 7.212, and r_3 approx 10.325, with vertical dotted lines at b = 3, 6, 9 showing 0, 1, and 2 interior zeros. Panel (b) plots the physical growth rates Im(omega_1) and Im(omega_2) emerging from zero precisely as b crosses r_1 and r_2, matching the dashed integer staircase N_zeros(h; (r_+, b)).
-->

As Figure 1 shows, the physical superradiant growth rates $\mathrm{Im}(\omega_j)$ at $t = 1$ lift smoothly off the threshold $\mathrm{Im}\omega = 0$ precisely as the mirror radius $b$ crosses each simple zero of $h(r)$, while remaining confined well below $A(b)$. Section~\ref{sec.analytic} establishes this correspondence analytically for all subextremal parameters.

# Analytic Proof of the Exact Index Theorem {#sec.analytic}

Fix arbitrary subextremal parameters $M = 1$, $0 < Q < 1$, $q > 0$, $\mu \ge 0$, integer $\ell \ge 0$, and $b > r_+$. Introduce the homotopy parameter $t \in [0, 1]$ and consider the deformed quadratic pencil on $x \in (-\infty, 0)$ (where $x(b) = 0$):
$$H R - 2 t z A(r) R = z^2 R, \qquad R(x) e^{i z x} \to 1 \quad (x \to -\infty). \tag{2.1}$$
At $t = 1$, (2.1) is the physical charged Klein-Gordon equation (1.4); at $t = 0$, it reduces to the self-adjoint Sturm-Liouville eigenvalue equation $H R = z^2 R$.

## Horizon Jost analyticity across the continuous-spectrum threshold {#sec.analytic.jost}

Near the simple event horizon $r \to r_+^+$, we have $r - r_- \ge r_+ - r_- = 2\sqrt{1 - Q^2} > 0$ and $f'(r_+) = (r_+ - r_-)/r_+^2 > 0$. Integrating $dx/dr = 1/f(r)$ yields $x(r) = \frac{1}{f'(r_+)}\ln(r - r_+) + O(1)$ as $r \to r_+^+$, so $r - r_+ = O(e^{f'(r_+) x})$ exponentially as $x \to -\infty$. Consequently, both $U(r)$ and $A(r)$ (hence $V_{\mathrm{eff}}(r) = U(r) - A(r)^2$) decay exponentially like $O(e^{f'(r_+) x})$ as $x \to -\infty$.

Factoring out the ingoing plane wave via $R_t(x; z) = e^{-i z x} y_t(r; z)$ converts (2.1) into the radial ODE in $w = r - r_+$:
$$f(r) y_{rr} + (f'(r) - 2 i z) y_r + \left(\frac{A(r)^2 + 2 t z A(r) - U(r)}{f(r)}\right) y = 0. \tag{2.2}$$
Clearing denominators by $r^4 (w + d_{pm})$, where $d_{pm} := r_+ - r_-$, yields the polynomial-coefficient ODE
$$P_2(w) y''(w) + P_1(w) y'(w) + P_0(w) y(w) = 0, \tag{2.3}$$
with polynomials of degree at most $5$
\begin{align*}
P_2(w) &= w (r_+ + w)^2 (d_{pm} + w)^2, \\
P_1(w) &= (r_+ + w)(d_{pm} + w)\big(2(r_+ + w - Q^2) - 2 i z (r_+ + w)^3\big), \\
P_0(w) &= a^2 w (r_+ + w)^4 + 2 t z a (r_+ + w)^5 - \mu^2 (r_+ + w)^4 (d_{pm} + w) \\
       &\quad - \ell(\ell+1)(r_+ + w)^2(d_{pm} + w) - 2(r_+ + w - Q^2)(d_{pm} + w),
\end{align*}
where $a := qQ/r_+$. Using $2(r_+ - Q^2) = r_+ d_{pm}$, the Frobenius indicial equation at $w = 0$ is $\rho(f'(r_+) \rho - 2 i z) = 0$, with roots $\rho_1 = 0$ and $\rho_2 = 2 i z / f'(r_+)$.

```{=latex}
\begin{lemma}[Analyticity of the Jost determinant through the real axis]\label{lem.analyticity}
Let $\Omega_0 := \{z \in \mathbb{C} : \mathrm{Im} z > -\frac{1}{2} f'(r_+)\}$. For every $(t, z) \in [0, 1] \times \Omega_0$, equation (2.1) admits a unique ingoing solution $R_t(x; z) = e^{-i z x} y_t(r; z)$ with $y_t(r_+; z) = 1$, where $y_t$ is holomorphic in $r$ on a neighborhood of $[r_+, b]$ (including the double-root horizon point $z = 0$). Moreover, $D_t(z) := R_t(b; z) = y_t(b; z)$ is jointly continuous on $[0, 1] \times \Omega_0$ and holomorphic in $z \in \Omega_0$.
\end{lemma}
```

<!-- statement
id: lem-analyticity
label: PROVED
certificate: results/sympy_identities.txt
-->

```{=latex}
\begin{proof}
In the tortoise coordinate, $y_t(x; z)$ solves the Volterra integral equation
\[y_t(x; z) = 1 + \int_{-\infty}^x \frac{e^{2 i z (x - s)} - 1}{2 i z} \big(V_{\mathrm{eff}}(r(s)) - 2 t z A(r(s))\big) y_t(s; z)\, ds.\]
Because $K(\tau, z) := (e^{2 i z \tau} - 1)/(2 i z) = \int_0^\tau e^{2 i z u}\, du$ is an entire function of $z$ (smoothly equal to $\tau$ at $z = 0$), we have $|K(\tau, z)| \le \tau$ for $\mathrm{Im} z \ge 0$ and $|K(\tau, z)| \le \tau e^{2|\mathrm{Im} z|\tau}$ for $-\frac{1}{2} f'(r_+) < \mathrm{Im} z < 0$. Put $\alpha := f'(r_+) > 0$. On any compact subset $K_0 \subset \Omega_0$, let $\beta := \max(0, -2 \inf_{z \in K_0}\mathrm{Im} z) < \alpha$. Since $|V_{\mathrm{eff}}(r(s))| + |A(r(s))| \le C_0 e^{\alpha s}$ for $s \le 0$ and $t$ lies in any bounded complex disk, for $s \le x \le 0$ the absolute integrand factor multiplying $y_t(s; z)$ is bounded by $C(-s)e^{(\alpha - \beta)s}$, whose integral over $(-\infty, 0]$ equals $C/(\alpha - \beta)^2 < \infty$. Ordered iteration bounds the $n$-th Neumann term by $(C/(\alpha - \beta)^2)^n / n!$, proving uniform convergence, holomorphy in $z \in \Omega_0$, and joint continuity in $(t, z) \in [0, 1] \times \Omega_0$. On $[r_+, b]$, $w = 0$ is a regular singular point of (2.3) with indicial denominator $n r_+^2 d_{pm}(n d_{pm} - 2 i z r_+^2)$ at order $n \ge 1$, which satisfies $\mathrm{Re}(n d_{pm} - 2 i z r_+^2) = n d_{pm} + 2 r_+^2 \mathrm{Im} z > (n - 1) d_{pm} \ge 0$ on $\Omega_0$. Thus the unique regular Frobenius series with $c_0 = 1$ exists with zero $\ln w$ terms even at $z = 0$; because its derivative satisfies $y_x = O(e^{\alpha x})$ and $\alpha + 2\mathrm{Im} z > 0$, integrating from the horizon identifies it with the Volterra solution. Hence $D_t(z) = y_t(b; z)$ is holomorphic in $z \in \Omega_0$ (with $z$-derivatives controlled uniformly on compact sets by Cauchy's integral formula on small circles) and jointly continuous on $[0, 1] \times \Omega_0$.
\end{proof}
```

## Uniform energy bound, flux non-crossing, and threshold simplicity {#sec.analytic.bounds}

For any nontrivial $R_t(\cdot; z) \in H^1((-\infty, 0); dx)$, write $\langle A \rangle := \int_{-\infty}^0 A |R_t|^2\, dx / \|R_t\|_{L^2}^2$ and $\langle H \rangle := \int_{-\infty}^0 (|(R_t)_x|^2 + V_{\mathrm{eff}} |R_t|^2)\, dx / \|R_t\|_{L^2}^2$ for the normalized expectation values.

```{=latex}
\begin{lemma}[Upper-half-plane confinement and real-axis non-crossing]\label{lem.bounds}
For every $t \in [0, 1]$:
\begin{enumerate}[label=(\alph*)]
\item If $z$ satisfies $\mathrm{Im} z > 0$ and $D_t(z) = 0$, then $R_t(\cdot; z) \in L^2((-\infty, 0); dx)$, $\langle A \rangle \in (0, A(b))$, and
\[\mathrm{Re} z = -t \langle A \rangle, \qquad |z|^2 = -\langle H \rangle < A(b)^2,\]
so that $\mathrm{Re} z = 0$ at $t = 0$ and $\mathrm{Re} z \in (-t A(b), 0)$ for $t > 0$.
\item No $z \in \mathbb{R} \setminus \{0\}$ can satisfy $D_t(z) = 0$.
\end{enumerate}
\end{lemma}
```

<!-- statement
id: lem-bounds
label: PROVED
certificate: results/sympy_identities.txt
-->

```{=latex}
\begin{proof}
For (a), $\mathrm{Im} z > 0$ implies $|R_t(x; z)| = O(e^{(\mathrm{Im} z) x})$ and $|(R_t)_x(x; z)| = O(e^{(\mathrm{Im} z) x})$ as $x \to -\infty$, while $R_t(0; z) = D_t(z) = 0$. Multiplying (2.1) by $\overline{R_t}$ and integrating by parts over $(-\infty, 0)$ gives
\[z^2 + 2 t \langle A \rangle z - \langle H \rangle = 0.\]
Writing $z = \xi + i\eta$ with $\eta = \mathrm{Im} z > 0$, the imaginary part is $2\eta(\xi + t\langle A \rangle) = 0$, forcing $\xi = -t\langle A \rangle$. Substituting this into the real part $\xi^2 - \eta^2 + 2 t \langle A \rangle \xi = \langle H \rangle$ yields $-\xi^2 - \eta^2 = \langle H \rangle$, i.e., $|z|^2 = -\langle H \rangle$. For every $r > r_+$, we have $r > 1 > Q^2$, so $f'(r) = 2(r - Q^2)/r^3 > 0$ and $U(r) > 0$. Since $A(r)$ is strictly increasing on $(r_+, b]$ with $0 < A(r) < A(b)$ for all $r \in (r_+, b)$, it follows that $\langle A \rangle \in (0, A(b))$ and $\langle H \rangle > -A(b)^2$, giving $|z| < A(b)$, $\mathrm{Re} z = 0$ when $t = 0$, and $-t A(b) < \mathrm{Re} z < 0$ when $t > 0$.

For (b), suppose $z \in \mathbb{R} \setminus \{0\}$ and $D_t(z) = 0$. Define the conserved Wronskian flux $J(x) := \mathrm{Im}\big(\overline{R_t(x; z)} (R_t)_x(x; z)\big)$. Because $t, z, U, A$ are all real, differentiating gives $J'(x) = \mathrm{Im}\big((U - A^2 - 2 t z A - z^2)|R_t|^2\big) = 0$, so $J(x)$ is constant on $(-\infty, 0]$. At $x = 0$, $R_t(0; z) = 0$ implies $J(0) = 0$. As $x \to -\infty$, $y_t(x; z) \to 1$ and $(y_t)_x = f y_{t,r} \to 0$, so $\overline{R_t}(R_t)_x = \overline{y_t}(y_t)_x - i z |y_t|^2 \to -i z$, giving $\lim_{x \to -\infty} J(x) = -z$. Hence $0 = -z$, contradicting $z \ne 0$.
\end{proof}
```

It remains to control the single threshold point $z = 0$ along the homotopy $t \in [0, 1]$, where the horizon ingoing/outgoing waves coalesce into the continuous-spectrum edge.

```{=latex}
\begin{lemma}[Threshold Wronskian and simplicity at $z = 0$]\label{lem.threshold}
At $z = 0$, the ingoing solution $R_t(x; 0) \equiv h(r)$ is real and independent of $t \in [0, 1]$, so $D_t(0) = h(b)$ is independent of $t$. Moreover, if $h(b) = 0$, then $z = 0$ is a simple zero of $D_t$ for every $t \in [0, 1]$, with
\[h_x(b) \mathrm{Im} D_t'(0) = 1 \qquad \forall t \in [0, 1],\]
and $\widetilde{D}_t(z) := D_t(z)/z$ is jointly continuous on $[0, 1] \times \Omega_0$, holomorphic in $z \in \Omega_0$, and satisfies $\widetilde{D}_t(0) = D_t'(0) \ne 0$ for all $t \in [0, 1]$.
\end{lemma}
```

<!-- statement
id: lem-threshold
label: PROVED
certificate: results/sympy_identities.txt
-->

```{=latex}
\begin{proof}
Setting $z = 0$ eliminates the $t$-dependent term $2 t z A$ from (2.1) and gives $H h = 0$ with $y_t(r_+; 0) = 1$, which is purely real and independent of $t$. Suppose $h(b) = 0$ and define $g(x) := \partial_z R_t(x; z)\big|_{z=0}$. Differentiating (2.1) with respect to $z$ at $z = 0$ gives $H g = 2 t A h$. Differentiating $R_t(x; z) = e^{-i z x} y_t(r; z)$ at $z = 0$ gives
\[g(x) = -i x h(x) + \partial_z y_t(r; 0).\]
Because $y_t(r_+; z) \equiv 1$ for all $z \in \Omega_0$, we have $\partial_z y_t(r_+; 0) = 0$ and hence $\partial_z y_t(r; 0) = O(e^{f'(r_+) x})$ and $\partial_x \partial_z y_t(r; 0) = O(e^{f'(r_+) x})$ as $x \to -\infty$. Since $h(x) = 1 + O(e^{f'(r_+) x})$ and $h_x(x) = O(e^{f'(r_+) x})$, we obtain $g(x) = -i x + O(|x| e^{f'(r_+) x})$ and $g_x(x) = -i + O(|x| e^{f'(r_+) x})$ as $x \to -\infty$. Computing the derivative of the Wronskian $W(h, g) := h g_x - h_x g$ yields
\[\frac{d}{dx}(h g_x - h_x g) = h g_{xx} - h_{xx} g = -2 t A h^2 \in \mathbb{R}.\]
Taking imaginary parts gives $\frac{d}{dx}\mathrm{Im}(h g_x - h_x g) \equiv 0$. Evaluating the limit as $x \to -\infty$ gives $\lim_{x \to -\infty} \mathrm{Im}(h g_x - h_x g) = -1$, so $\mathrm{Im}(h(x) g_x(x) - h_x(x) g(x)) \equiv -1$ for all $x \in (-\infty, 0]$. Evaluating at $x = 0$ ($r = b$) where $h(b) = 0$ yields $-h_x(b)\mathrm{Im} g(b) = -1$, i.e., $h_x(b)\mathrm{Im} D_t'(0) = 1$. Since $h(b) = 0$ and $D_t$ is holomorphic on $\Omega_0$, $\widetilde{D}_t(z) = D_t(z)/z$ extends holomorphically across $z = 0$ with value $D_t'(0) \ne 0$, and joint continuity follows from Cauchy's integral formula on a small circle around $0$.
\end{proof}
```

## Half-line Sturm oscillation at $t = 0$ and proof of Theorem 1.1 {#sec.analytic.sturm}

```{=latex}
\begin{lemma}[Sturm oscillation identification at $t = 0$]\label{lem.sturm}
At $t = 0$, every zero of $D_0(z)$ in $\mathrm{Im} z > 0$ lies on the imaginary segment $z = i\kappa$ with $\kappa \in (0, A(b))$ and is simple. Moreover, the exact number of such zeros equals $\#\{r \in (r_+, b) : h(r) = 0\}$.
\end{lemma}
```

<!-- statement
id: lem-sturm
label: PROVED
certificate: [results/spot_O2.txt, results/sympy_identities.txt]
-->

```{=latex}
\begin{proof}
By Lemma~\ref{lem.bounds}(a) at $t = 0$, any zero of $D_0(z)$ in $\mathrm{Im} z > 0$ satisfies $\mathrm{Re} z = 0$ and $|z| < A(b)$, so $z = i\kappa$ with $0 < \kappa < A(b)$, and $R_0(x; i\kappa) = e^{\kappa x} y_0(r; i\kappa)$ is real and in $L^2((-\infty, 0); dx)$. Differentiating $H R_0 = z^2 R_0$ with respect to $z$ at $z = i\kappa$ yields $H(\partial_z R_0) - z^2(\partial_z R_0) = 2 z R_0$. Multiplying by $R_0$ and integrating over $(-\infty, 0)$ gives the Wronskian identity
\[-\partial_x R_0(0; i\kappa)\, D_0'(i\kappa) = -2 i \kappa \int_{-\infty}^0 R_0(x; i\kappa)^2\, dx \ne 0.\]
Since $R_0(0; i\kappa) = 0$ and $R_0 \not\equiv 0$, ODE uniqueness implies $\partial_x R_0(0; i\kappa) \ne 0$, whence $D_0'(i\kappa) \ne 0$ and every upper-half-plane zero of $D_0$ is simple.

To identify this count with the interior zeros of $h$, observe that for $\kappa \ge 0$ and $\tau = x - s \ge 0$, the Volterra kernel satisfies $0 \le (1 - e^{-2\kappa \tau})/(2\kappa) \le \tau$. Because $|V_{\mathrm{eff}}(r(s))| \le C e^{f'(r_+) s}$ as $s \to -\infty$, choosing $X_0 < 0$ sufficiently negative so that $\int_{-\infty}^{X_0} (X_0 - s)|V_{\mathrm{eff}}(r(s))|\, ds \le 1/3$ yields the uniform Neumann bound $y_0(x; i\kappa) \ge 1/2$ for all $x \le X_0$ and all $\kappa \ge 0$. Thus $R_0(x; i\kappa) > 0$ has no zeros on $(-\infty, X_0]$ for any $\kappa \ge 0$. On $[X_0, 0]$, $R_0(\cdot; i\kappa)$ has only isolated simple zeros $x_j(\kappa) \in (X_0, 0]$, and $R_0(\cdot; i\kappa) \to h$ in $C^1([X_0, 0])$ as $\kappa \to 0^+$. Applying the same integrated Wronskian identity on $(-\infty, x_j(\kappa)]$ with $\partial_\kappa = i \partial_z$ gives
\[\partial_x R_0(x_j; i\kappa)\, \partial_\kappa R_0(x_j; i\kappa) = -2\kappa \int_{-\infty}^{x_j} R_0(x; i\kappa)^2\, dx < 0 \qquad (\kappa > 0).\]
Differentiating $R_0(x_j(\kappa); i\kappa) = 0$ therefore yields
\[x_j'(\kappa) = -\frac{\partial_\kappa R_0(x_j; i\kappa)}{\partial_x R_0(x_j; i\kappa)} = \frac{2\kappa}{(\partial_x R_0(x_j; i\kappa))^2} \int_{-\infty}^{x_j} R_0(x; i\kappa)^2\, dx > 0 \qquad (\kappa > 0).\]
Thus every zero of $R_0(\cdot; i\kappa)$ moves strictly to the right as $\kappa$ increases, cannot escape through $X_0$, and vanishes from $(-\infty, 0]$ once $\kappa \ge A(b)$ (where $V_{\mathrm{eff}} + \kappa^2 > 0$). Each interior zero of $h$ in $(-\infty, 0)$ therefore crosses $x = 0$ at a unique $\kappa_j \in (0, A(b))$. Finally, if $h(b) = 0$ ($x_m(0) = 0$), Lemma~\ref{lem.threshold} gives $\partial_\kappa R_0(0; 0) = i g(0) = -\mathrm{Im} g(0) = -1/h_x(0)$, so
\[x_m'(0) = -\frac{\partial_\kappa R_0(0; 0)}{h_x(0)} = \frac{1}{h_x(0)^2} > 0.\]
Hence a boundary zero at $r = b$ moves immediately into $x > 0$ ($r > b$) for $\kappa > 0$ and contributes zero eigenvalues in $\mathrm{Im} z > 0$, establishing the open-interval count $\#\{r \in (r_+, b) : h(r) = 0\}$.
\end{proof}
```

```{=latex}
\begin{proof}[Proof of Theorem~\ref{thm.main}]
Fix $B > A(b)$ and let $\Gamma \subset \Omega_0$ be the open upper half-disk $\{z \in \mathbb{C} : \mathrm{Im} z > 0,\; |z| < B\}$ (or the upper half-rectangle $(-B, B) + i(0, B)$). Let $F_t(z) := D_t(z)$ if $h(b) \ne 0$, and $F_t(z) := \widetilde{D}_t(z) = D_t(z)/z$ if $h(b) = 0$. By Lemmas~\ref{lem.analyticity}, \ref{lem.bounds}, and \ref{lem.threshold}, for every $t \in [0, 1]$, $F_t(z)$ is holomorphic on an open neighborhood of $\overline{\Gamma}$, jointly continuous in $(t, z) \in [0, 1] \times \overline{\Gamma}$, has the exact same zeros and multiplicities inside $\Gamma$ as $D_t(z)$, and never vanishes on $\partial\Gamma$. By the argument principle, the integer-valued zero count inside $\Gamma$,
\[N_{\mathrm{grow}}(t) = \frac{1}{2\pi i} \oint_{\partial\Gamma} \frac{F_t'(z)}{F_t(z)}\, dz,\]
is continuous in $t \in [0, 1]$ and therefore constant: $N_{\mathrm{grow}}(1) = N_{\mathrm{grow}}(0)$. By Lemma~\ref{lem.sturm}, $N_{\mathrm{grow}}(0) = \#\{r \in (r_+, b) : h(r) = 0\}$, proving parts (1) and (2). Part (3) is established by the certified C99 interval enclosures and continuum contour winding computations verified in Section~\ref{sec.results}.
\end{proof}
```

```{=latex}
\begin{remark}[Equality with analytic operator-pencil algebraic multiplicity]\label{rem.multiplicity}
For the natural fixed Dirichlet quadratic pencil $P_t(z) := H - 2 t z A - z^2 : H^2(-\infty, 0) \cap H^1_0(-\infty, 0) \to L^2(-\infty, 0)$ on $\mathrm{Im} z > 0$, the free operator $-d^2/dx^2 - z^2$ is invertible on $\mathrm{Im} z > 0$ and the exponentially decaying multiplication terms $V_{\mathrm{eff}} - 2 t z A$ define compact operators from $H^2$ to $L^2$. Hence $P_t(z)$ is analytic Fredholm of index zero on $\mathrm{Im} z > 0$ and invertible away from isolated eigenvalues by Lemma~\ref{lem.bounds}(a). At any zero $z_0$ with $\mathrm{Im} z_0 > 0$, the decaying solution $R_t(\cdot; z)$ spans the one-dimensional $L^2$ kernel (by the Wronskian), and its $z$-Taylor coefficients $R_j$ at $z_0$ lie in $H^2(-\infty, 0)$ by local uniform exponential decay. If $D_t(z)$ vanishes to order $m$ at $z_0$, then $R_0, \dots, R_{m-1}$ satisfy the Dirichlet root-chain equations; conversely, subtracting scalar multiples of these Taylor coefficients successively from any Keldysh chain leaves an $L^2$ homogeneous solution at each step, forcing every chain to agree to its length with a scalar series times $R_t$, so the boundary trace cannot vanish past order $m$. Geometric dimension one therefore yields a single partial multiplicity $m$, matching the order of vanishing of $D_t(z)$.
\end{remark}
```

# Certified Numerical Benchmarks and Lean 4 Kernel {#sec.results}

To complement the general analytic proof of Theorem 1.1 with an independently checkable computer-assisted realization across concrete subextremal black-hole-bomb regimes, we implement a standalone directed-rounding C99 interval certifier (`code/cert_rn_cavity.c`, `code/rn_interval.h`) without linking the C math library, a SymPy and 50-digit mpmath cross-check (`code/mpmath_crosscheck.py`), and a zero-sorry Lean 4.36.0 structural kernel (`lean/RNCavity/`) formalizing the conditional algebraic and combinatorial skeleton.

## Horizon Frobenius majorant, 4D Lohner-QR integration, and continuum contour winding {#sec.results.c99}

Every interval operation in `code/rn_interval.h` executes in x86-64 SSE MXCSR upward rounding (`RC = +inf`, `FTZ = 0`, `DAZ = 0`), with zero `<math.h>`, zero external math library symbols, zero FMA, zero hardware square-root, and zero x87 instructions. Non-dyadic rational inputs are constructed via interval division (`irat`), and square roots ($r_+$, $r_-$, and interval Euclidean magnitudes) use 64-step monotone interval bisection (`isqrt_iv`). Outward-rounded decimal endpoints are emitted via exact integer-limb formatting (`rn_format_outward_dec` in `code/rn_interval.h`) and verified against exact `%a` binary64 hexadecimal intervals using exact rational arithmetic (`fractions.Fraction` and `decimal.Decimal`) in `code/check_outward_decimals.py`. Polynomial derivative shifting (`cpoly_deriv_enclose`) is self-tested (`test_cpoly_deriv_enclose`) across all monomials $s^d$ ($d = 0, \dots, 5$) and derivatives $m = 0, \dots, 5$ on nontrivial intervals prior to integration.

On $[0, w_0]$ ($w_0$ enclosed from the rational $1/20$, $R_f = 0.15$ in binary64, $N = 45$), the certifier evaluates the complex Frobenius series of (2.3) and verifies the one-step geometric induction inequality
$$\alpha_2 + \frac{\alpha_1}{N+1} + \frac{\alpha_0}{(N+1)^2} \le 0.99 < 1, \tag{3.1}$$
where $\alpha_2, \alpha_1, \alpha_0$ bound the polynomial tail contributions normalized by $D_{\min} = \underline{r_+^2 d_{pm}^2}$, proving $|c_n| \le M_f R_f^{-n}$ for all $n \ge N - 5$ across any box $Z$ with $\mathrm{Im} Z \ge 0$ that passes condition (3.1) (the frequency-dependent coefficients in $P_1, P_0$ grow with $|z|$, so (3.1) is verified per contour box rather than uniformly over the unbounded upper half-plane). From $r_+ + w_0$ to the cavity walls $b$, the 4D real state $(\mathrm{Re} y, \mathrm{Im} y, \mathrm{Re} y', \mathrm{Im} y')$ is propagated by a degree-14 Lohner-QR Taylor integrator (`step_lohner_4d`, following [Loh87]) with an explicit 1-step Picard a priori enclosure $\mathcal{B}_0$ on $[0, h]$, an exact degree-15 interval Taylor remainder $U_{15} h^{15}$ (and $15 U_{15} h^{14}$ for $y'$), and a rigorous Schulz-Neumann enclosure $J_{\mathrm{inv}} \supset Q_{k+1}^{-1}$.

For the real $z = 0$ function $h(r)$, `certify_real_zeros_ex` certifies strict sign definiteness on every intermediate integration step via `integrate_targets_ex`, halting before each bracket boundary without overshooting and checking the terminal sliver $[w_k, w_{\mathrm{end}}]$ via Picard enclosure $\mathcal{B}_0$ so adjacent sign-definite and monotone intervals overlap without gaps, and then tightens each unique root bracket via up to 34 bisection steps using interval $\tau$ (`eval_y_at_targets_ex`, e.g., shrinking the first bracket of width $0.04$ to $\approx 9.31 \times 10^{-12}$ in 32 halvings). For the complex contour $\partial\Gamma = \partial([-B, B] + i[0, B])$ (checking $A(b_{\max}) < B$ in interval arithmetic), `certify_contour_ex` adaptively bisects each side while preserving directed counterclockwise traversal across descending top and left edges, verifies exact directed endpoint adjacency, all four corner transitions, and perimeter closure (archiving leaf counts per side, i.e., $24$ plus the number of binary splits on that side), and requires every complex interval box $W_j \supset D_t(Z_j)$ to avoid $0$ while adjacent boxes $(W_j, W_{j+1})$ lie in a common open half-plane ($\mathrm{Re} > 0$, $\mathrm{Re} < 0$, $\mathrm{Im} > 0$, or $\mathrm{Im} < 0$). Because a shared open half-plane is convex and avoids $0$, the continuous loop $D_t(\partial\Gamma)$ is homotopic in $\mathbb{C} \setminus \{0\}$ to the midpoint polygon, whose exact integer winding number $W(b, t)$ is computed solely via interval cross-product determinants $u_1 v_2 - u_2 v_1$ with zero trigonometric calls.

```{=latex}
\pagebreak
```

| Quantity | Outward decimal $[lo, hi]$ | Exact binary64 hex (`%a`) |
|----------|-------------------------------------------------|-------------------------------------------------|
| `b1_rp` | $[1.5999999999999998,$ $1.6000000000000004]$ | `0x1.9999999999999p+0`, `0x1.999999999999bp+0` |
| `b1_rm` | $[0.3999999999999998,$ $0.40000000000000014]$ | `0x1.9999999999996p-2`, `0x1.999999999999cp-2` |
| `b1_h_b3` | $[1.117261761177438,$ $1.1172617611831431]$ | `0x1.1e04dde55415ep+0`, `0x1.1e04dde55a5bbp+0` |
| `b1_h_b6` | $[-0.8810202974388155,$ $-0.88102029743389764]$ | `-0x1.c31517a9394bap-1`, `-0x1.c31517a92e7b2p-1` |
| `b1_h_b9` | $[0.85340322926855305,$ $0.85340322927370871]$ | `0x1.b4f144a004b93p-1`, `0x1.b4f144a0100f9p-1` |
| `b1_r1` | $[4.1683079616725446,$ $4.1683079616818582]$ | `0x1.0ac58ec1c28f6p+2`, `0x1.0ac58ec1c51ecp+2` |
| `b1_r2` | $[7.2115970478486293,$ $7.2115970478579419]$ | `0x1.cd8ace581c292p+2`, `0x1.cd8ace581eb87p+2` |
| `b1_r3` | $[10.324906711117362,$ $10.324906711140646]$ | `0x1.4a65a2c24ffffp+3`, `0x1.4a65a2c253332p+3` |
| `b2_h_b4` | $[5.1072949425572016,$ $5.1072949425604897]$ | `0x1.46ddeb9b53ccep+2`, `0x1.46ddeb9b54b44p+2` |
| `b2_h_b8` | $[-3.9393640335884133,$ $-3.9393640335850057]$ | `-0x1.f83d14a5a6834p+1`, `-0x1.f83d14a5a4a3bp+1` |
| `b2_r1` | $[6.5291493243305023,$ $6.5291493243421437]$ | `0x1.a1dd9520acccep+2`, `0x1.a1dd9520b0001p+2` |

: Certified zero-frequency wall amplitudes $h(b)$ and interior zero enclosures for Benchmark 1 ($Q=0.8, q=2, \mu=0.25, \ell=0$) and Benchmark 2 ($Q=0.6, q=2.5, \mu=0.2, \ell=1$) from `results/spot_O2.txt`.

Figure 2 displays numerical DOP853 illustrations of the complex homotopy paths $z_j(t)$ for Benchmark 1 ($b = 6, 9$) from $t = 0$ to $t = 1$ inside the certified contour $\partial\Gamma$ and energy bound disk $|z| < A(b)$, together with the sampled unwrapped boundary phase (120 points per contour side) illustrating $W = 0, 1, 2$ at $t = 1$.

![Complex homotopy paths and sampled boundary phase winding for Benchmark 1 (numerical DOP853 illustration). Panel (a) shows the growing-mode eigenvalues $z_j(t)$ ($t \in [0, 1]$, hollow markers at $t = 0$ to filled markers at $t = 1$) inside the certified contour $\partial\Gamma$ and the uniform energy bound $|z| < A(9) \approx 0.8222$: for $b = 6$, the mode migrates from $0.378294 i$ to $-0.167952 + 0.006435 i$; for $b = 9$, the two modes migrate from $0.604185 i$ and $0.323783 i$ to $-0.350652 + 0.004001 i$ and $-0.111771 + 0.004168 i$. Panel (b) plots the sampled unwrapped phase $\Delta\arg D_1(z)/(2\pi)$ along $\partial\Gamma$ at $t = 1$ (120 points per side), illustrating the exact certified integer winding counts $W = 0$ ($b = 3$), $W = 1$ ($b = 6$), and $W = 2$ ($b = 9$).](figures/fig2_complex_homotopy_and_winding.pdf)

<!-- audio-description
Two-panel figure. Panel (a) plots the upper half complex z-plane with the rectangular contour [-1.1, 1.1] + i[0, 1.1], the semicircular energy bound |z| = 0.8222, and three curves starting on the imaginary axis at t=0 and curving into the upper-left quadrant (-Re(z) > 0, Im(z) > 0) toward t=1 near Im(z) = 0.004 to 0.006. Panel (b) plots cumulative boundary phase winding in units of 2*pi against contour parameter s in [0, 1] for b=3 (returning to 0), b=6 (reaching +1), and b=9 (reaching +2).
-->

Across Benchmark 1, `cert_rn_cavity` certifies continuum contour windings $W = [0, 1, 2]$ across $b \in \{3, 6, 9\}$ at $t = 0.0$ (182 segments, $\min|D| \ge 0.104578$), $t = 0.5$ (1217 segments, $\min|D| \ge 0.129750$), and $t = 1.0$ (2902 segments, $\min|D| \ge 0.068426$), plus a contiguous interval cover of $t \in [0, 1]$ archived in `results/corridor_all.txt`, and across Benchmark 2 certifies $W = [0, 1]$ at $b \in \{4, 8\}$, $t = 1.0$ (1388 segments, $\min|D| \ge 0.014960$), where every lower bound on $\min|D|$ is rounded strictly downward (`rn_format_outward_dec`). Note how close the physical ($t = 1$) superradiant modes sit to the real axis ($\mathrm{Im} z \approx 0.004$ to $0.006$), illustrating why direct complex root-finding is delicate while Theorem 1.1 reads the exact count off a single real integration of $h(r)$.

## Dual-compiler parity, paired sabotages, and Lean 4.36.0 structural kernel {#sec.results.parity}

The numerical and structural verification suite rests on three independent checks covering compiler reproducibility, adversarial negative controls, and formal proof-kernel checking.

1. **Dual-compiler 3-way parity and outward decimals.** Both GCC 15.2.0 (`-Wall -Wextra -Werror`) and GCC 13.3.0 compile `code/cert_rn_cavity.c` with `FMA=0`, `hwsqrt=0`, `x87=0`, `libm_elf=0`, and `bad_math_sym=0` (and `libm_ldd=0` on `-O0` and `-O2`), producing byte-identical `--spot` outputs across `-O0`, `-O2`, and `-O1 -fsanitize=undefined,address` (full logs archived in `results/gcc15_parity.log` and `results/gcc13_parity.log`). The script `code/check_outward_decimals.py --self-test` verifies exact rational containment of every decimal and `%a` hex interval across `results/spot_*.txt`, `README.md`, and Table 1 above with zero inward endpoints. Independent SymPy identities and mpmath cross-checks run at 50 decimal working digits for real runs (verifying root residuals $|h| < 10^{-35}$) and 35 working digits for complex homotopy runs (verifying $|D| < 10^{-20}$).
2. **Eight paired negative-control sabotages (8/8).** The valid baseline passes while every single-target sabotage exits with status 2 and asserts its own specific failure reason (`reason=...`): `S1` (corrupted MXCSR rounding mode, `MXCSR_ROUNDING`), `S2` (invalid Frobenius majorant radius $R_f = 1.5$, `FROBENIUS_MAJORANT`), `S3` (zero-width Picard enclosure failure, `PICARD_ENCLOSURE`), `S4` (shifted $r_1$ bracket $[3.0, 3.5]$, `SIGN_DEFINITENESS`), `S5` (shifted $r_2$ bracket $[5.0, 5.5]$, `SIGN_DEFINITENESS`), `S6` (shrunk contour $B = 0.25 < A(9)$ failing the uniform energy bound, `CONTOUR_BOUND_A`), `S7` (false winding target 99 at $b = 6$, `CONTOUR_WINDING_MISMATCH`), and `S8` (restricted subdivision depth `max_depth = 1` failing adaptive contour resolution, `CONTOUR_MAX_DEPTH`).
3. **Zero-sorry Lean 4.36.0 conditional algebraic and combinatorial kernel.** The Lean package `lean/RNCavity/` formalizes only conditional algebraic and combinatorial implications: the ordered-field quadratic-pencil energy identity (`pencil_energy_bound`), real-axis flux cancellation (`real_axis_flux_noncrossing`), marginal threshold nonvanishing (`marginal_zero_simple`), open-half-plane convex-combination zero avoidance (`halfPlane_segment_avoids_zero`), discrete integer polygon crossing reversal (`edgeCrossStep_neg_strict`), positive chain length and endpoint ordering on a contiguous integer index list (`homotopy_slab_chain_constant`, without proving constancy of the index label `w`), and conditional witness composition (`rn_cavity_exact_instability_count`, `benchmark1_exact_counts`, `benchmark1_corridor_homotopy`) taking the external equality hypotheses as inputs, passing `lake build`, `lake env leanchecker RNCavity`, and `AxiomsCheck.lean` with standard Lean axioms only (`[propext, Quot.sound]`). The general theorem is proved analytically in Section 2, the C99 numerical enclosures and continuum winding loops are certified by `code/cert_rn_cavity.c` (with SymPy and 50-digit mpmath cross-checks), and Lean proves only those conditional implications.

Together, these checks confirm that the C99 interval enclosures, high-precision cross-checks, and Lean 4 conditional implications are mutually consistent and reproducible.

# Concluding remarks {#sec.concluding}

We have established analytically an exact global index theorem showing that for any subextremal Reissner-Nordstrom black hole ($M = 1, 0 < Q < 1$) in a reflecting spherical Dirichlet cavity $r = b > r_+$, the number of growing superradiant Klein-Gordon instability modes (counted with multiplicity) equals the number of zeros of the single real zero-frequency solution $h(r)$ in $(r_+, b)$; concrete benchmark onset counts and continuum homotopy winding numbers are certified by our directed-rounding C99 interval certifier (cross-checked with SymPy and 50-digit mpmath), and the conditional algebraic and combinatorial implications are verified in our Lean 4 kernel.

Three scope boundaries apply. First, Theorem 1.1 governs the linearized charged Klein-Gordon test field on a fixed subextremal Reissner-Nordstrom spacetime; gravitational-electromagnetic backreaction and nonlinear hairy black-hole saturation [SGF16, SBH25, QZ26] are outside this linear scope. Second, strict subextremality ($0 < Q < 1$) is used explicitly so that $f'(r_+) > 0$ produces exponential decay of $U(r)$ and $A(r)$ as $x \to -\infty$; extremal horizons ($Q = 1$) possess a double zero of $f$, a double pole of $1/f$, and a first-order inverse tortoise tail in $A(r)$ requiring separate analysis. Third, the boundary condition is a fixed spherical Dirichlet mirror $R(b) = 0$; real homogeneous Robin and Neumann wall conditions also give zero wall flux, but they alter the wall determinant and potentially the energy boundary term, while asymptotically AdS boundaries [Zhe25] change the exterior potential and remain distinct problems.

# Code and data {#sec.code}

The code and data are archived at https://github.com/mik-tf/rn-black-hole-cavity-exact-instability-count (DOI: 10.5281/zenodo.25798685). All source code, Lean 4 proofs, verification logs, and figure scripts live in `code/`, `lean/`, `results/`, and `figures/`. The standalone C99 certifier (`code/cert_rn_cavity.c`, `code/rn_interval.h`) compiles cleanly under `-std=c99 -Wall -Wextra -Werror -ffp-contract=off -frounding-math -fno-fast-math -mno-fma -mno-80387 -fno-builtin -fno-math-errno`, producing byte-identical `--spot` output across `-O0`, `-O2`, and `-O1 -fsanitize=undefined,address`. Run `bash verify.sh --fast` for all spot, parity, sabotage, outward-decimal, SymPy, and Lean 4 checks, or `bash verify.sh` for the full 50-digit mpmath and continuous homotopy corridor sweep.

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to Shahar Hod, whose lower bound on the charge-to-mass ratio in *The charged black-hole bomb: A lower bound on the charge-to-mass ratio of the explosive scalar field*, Phys. Lett. B 755 [Hod16], and Weihao Zheng, whose differentiated horizon-flux argument in *Exponentially-Growing Mode Instability on the Reissner-Nordstrom-anti-de-Sitter Black Holes*, Commun. Math. Phys. 406 [Zhe25], are the starting point of the exact cavity mode count and threshold analysis. We also acknowledge Oscar J. C. Dias, Ramon Masachs, Nicolas Sanchis-Gual, Carlos Herdeiro, Stephen R. Green, Stefan Hollands, and collaborators for their foundational contributions [HDR13, DM18, DMR21, GHIW23, SBH25].

# Use of AI {#sec.ai .unnumbered}

Gemini (Google), ChatGPT (OpenAI), Qwen (Alibaba) and Grok (xAI) were used in December 2026, under the author's direction, for exploratory computation, derivations, code, checks, figures, literature search and drafting.

# References {#sec.references .unnumbered}

**[BJK12]** J. Bronski, M. A. Johnson, and T. Kapitula, *An instability index theory for quadratic pencils and applications*, arXiv:1207.3764.

**[BS19]** C. Baer and A. Strohmaier, *An index theorem for Lorentzian manifolds with compact spacelike Cauchy boundary*, Amer. J. Math. **141** (2019), 1421-1455, arXiv:1506.00959.

**[DH13]** J. C. Degollado and C. A. R. Herdeiro, *Time evolution of superradiant instabilities for charged black holes in a cavity*, Phys. Rev. D **89** (2014), 063005, arXiv:1312.4579.

**[DM18]** O. J. C. Dias and R. Masachs, *Charged black hole bombs in a Minkowski cavity*, Class. Quant. Grav. **35** (2018), 184001, arXiv:1801.10176.

**[DMR21]** A. Davey, O. J. C. Dias, and P. Rodgers, *Phase diagram of the charged black hole bomb system*, JHEP **07** (2021), 086, arXiv:2103.12752.

**[DPW15]** S. R. Dolan, S. Ponglertsakul, and E. Winstanley, *Stability of black holes in Einstein-charged scalar field theory in a cavity*, Phys. Rev. D **92** (2015), 124047, arXiv:1507.02156.

**[GHIW23]** S. R. Green, S. Hollands, L. Sberna, V. Toomani, and P. Zimmerman, *Conserved currents for a Kerr black hole and orthogonality of quasinormal modes*, Phys. Rev. D **107** (2023), 064030, arXiv:2210.15935.

**[HDR13]** C. A. R. Herdeiro, J. C. Degollado, and H. F. Rúnarsson, *Rapid growth of superradiant instabilities for charged black holes in a cavity*, arXiv:1305.5513.

**[Hod13]** S. Hod, *Analytic treatment of the charged black-hole-mirror bomb in the highly explosive regime*, Phys. Rev. D **88** (2013), 064055, arXiv:1310.6101.

**[Hod16]** S. Hod, *The charged black-hole bomb: A lower bound on the charge-to-mass ratio of the explosive scalar field*, Phys. Lett. B **755** (2016), 177-182, arXiv:1606.00444.

**[Loh87]** R. J. Lohner, *Enclosing the solutions of ordinary initial and boundary value problems*, in E. Kaucher, U. Kulisch, and Ch. Ullrich (eds.), *Computer Arithmetic: Scientific Computation and Programming Languages*, B. G. Teubner, Stuttgart, 1987, 255-286.

**[QZ26]** B.-W. Qin and Y.-P. Zhang, *Effects of nonlinear interactions on the superradiant instability of charged black holes*, arXiv:2602.05268.

**[SBH25]** N. Sanchis-Gual, A. Belchí, C. Herdeiro, and J. A. Font, *Reducing the irreducible: the charged black hole bomb in a moving cavity*, arXiv:2506.06527.

**[SGF16]** N. Sanchis-Gual, J. C. Degollado, P. J. Montero, J. A. Font, and C. Herdeiro, *Explosion and final state of an unstable Reissner-Nordstrom black hole*, Phys. Rev. Lett. **116** (2016), 141101, arXiv:1512.05358.

**[Zhe25]** W. Zheng, *Exponentially-Growing Mode Instability on the Reissner-Nordstrom-anti-de-Sitter Black Holes*, Commun. Math. Phys. **406** (2025), 258, doi:10.1007/s00220-025-05436-w.

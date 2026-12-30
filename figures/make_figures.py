#!/usr/bin/env python3
"""Generate publication-grade vector PDF (and PNG preview) figures for:
  Exact Superradiant Instability Mode Count for a Charged Klein-Gordon Field
  in a Subextremal Reissner-Nordstrom Black-Hole Cavity.

Outputs:
  figures/fig1_zero_frequency_oscillation.pdf (and .png)
  figures/fig2_complex_homotopy_and_winding.pdf (and .png)
  intro/figures/fig1_rn_cavity_overview.pdf (and .png)
"""
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import root
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
FIG_DIR = Path(__file__).resolve().parent
INTRO_FIG_DIR = ROOT / "intro" / "figures"
INTRO_FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 9.5,
    "axes.labelsize": 10.0,
    "axes.titlesize": 10.2,
    "legend.fontsize": 7.8,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "axes.linewidth": 0.8,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

# Benchmark 1 parameters: M=1, Q=0.8, q=2.0, mu=0.25, l=0
Q_VAL = 0.8
q_VAL = 2.0
MU_VAL = 0.25
L_VAL = 0
RP = 1.0 + np.sqrt(1.0 - Q_VAL**2)   # 1.6
RM = 1.0 - np.sqrt(1.0 - Q_VAL**2)   # 0.4
A_CONST = q_VAL * Q_VAL / RP         # 1.0
FP = (RP - RM) / (RP**2)             # 0.46875


def integrate_y(z, t, r_grid):
    """Integrate y(r; z, t) in radial variable r from horizon Frobenius start to r_grid."""
    eps = 1e-5
    denom0 = FP - 2j * z
    p0 = (MU_VAL**2 + L_VAL * (L_VAL + 1) / RP**2 + FP / RP - 2.0 * t * z * A_CONST * RP / (RP - RM)) / denom0
    y0 = 1.0 + eps * p0

    def rhs(r, Y):
        y, p = Y
        f = (r - RP) * (r - RM) / (r**2)
        g = 2.0 * (r - Q_VAL**2) / (r**3)
        u_f = MU_VAL**2 + L_VAL * (L_VAL + 1) / (r**2) + g / r
        a_term = (A_CONST**2 * (r - RP) + 2.0 * t * z * A_CONST * r) / (r - RM)
        return [p, ((u_f - a_term) * y - (g - 2j * z) * p) / f]

    r_eval = np.asarray(r_grid, dtype=float)
    sol = solve_ivp(
        rhs,
        (RP + eps, float(r_eval[-1])),
        [complex(y0), complex(p0)],
        t_eval=r_eval,
        rtol=1e-11,
        atol=1e-13,
        method="DOP853",
    )
    return sol.y[0], sol.y[1]


def find_mode_z(b_val, t_val, z_guess):
    def obj(xy):
        z = xy[0] + 1j * xy[1]
        y, _ = integrate_y(z, t_val, [b_val])
        v = y[-1]
        return [v.real, v.imag]

    res = root(obj, [z_guess.real, z_guess.imag], tol=1e-12)
    return res.x[0] + 1j * res.x[1]


def make_fig1():
    r_grid = np.linspace(RP + 1e-4, 11.2, 1200)
    h_vals, _ = integrate_y(0.0, 0.0, r_grid)
    h_real = h_vals.real

    # Exact roots from certified C99 brackets
    roots = [4.168307961676, 7.211597047853, 10.324906711126]

    # Compute physical growth rate Im(omega) = Im(z) for mode 1 and mode 2 vs b
    b_scan1 = np.linspace(4.25, 11.2, 35)
    im1 = []
    z_cur = -0.02 + 0.002j
    for bv in b_scan1:
        z_cur = find_mode_z(float(bv), 1.0, z_cur)
        im1.append(z_cur.imag)

    b_scan2 = np.linspace(7.30, 11.2, 25)
    im2 = []
    z_cur2 = -0.02 + 0.002j
    for bv in b_scan2:
        z_cur2 = find_mode_z(float(bv), 1.0, z_cur2)
        im2.append(z_cur2.imag)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 3.9), constrained_layout=True)

    # Panel (a): h(r) and mirror radii
    ax1.axhline(0.0, color="#666666", lw=0.8, ls="--")
    ax1.plot(r_grid, h_real, color="#1b4f72", lw=1.8, label=r"$h(r)$ ($z = 0$)")
    for idx, rr in enumerate(roots, 1):
        ax1.plot(rr, 0.0, "o", color="#d35400", ms=5.5, zorder=5)
        ax1.annotate(rf"$r_{idx}$", (rr, 0.0), xytext=(0, 8 if idx % 2 == 1 else -13),
                     textcoords="offset points", ha="center", fontsize=8.5, color="#a04000")
    for bv, cnt in [(3.0, 0), (6.0, 1), (9.0, 2)]:
        ax1.axvline(bv, color="#2e86c1", lw=0.9, ls=":")
        ax1.text(bv + 0.12, 1.13 - 0.10 * cnt, rf"$b={int(bv)}$ ({cnt})",
                 fontsize=7.6, color="#1f618d")
    ax1.set_xlim(1.5, 11.3)
    ax1.set_ylim(-1.15, 1.32)
    ax1.set_xlabel(r"Radial coordinate $r$")
    ax1.set_ylabel(r"Zero-frequency radial amplitude $h(r)$")
    ax1.set_title(r"(a) Zero-frequency oscillation $h(r)$ ($Q=0.8, q=2, \mu=0.25, \ell=0$)")
    ax1.legend(loc="lower left", frameon=True)

    # Panel (b): Growth rates Im(omega) vs staircase count
    b_stair = [RP, roots[0], roots[0], roots[1], roots[1], roots[2], roots[2], 11.2]
    n_stair = [0, 0, 1, 1, 2, 2, 3, 3]
    ax2_r = ax2.twinx()
    ax2_r.step(b_stair, n_stair, where="post", color="#7f8c8d", lw=1.4, ls="--",
               label=r"Index $N_{\mathrm{zeros}}(h; (r_+, b))$")
    ax2_r.set_ylim(-0.2, 3.4)
    ax2_r.set_yticks([0, 1, 2, 3])
    ax2_r.set_ylabel(r"Unstable mode count $N_{\mathrm{grow}}$", color="#566573")

    ax2.plot(b_scan1, im1, color="#117864", lw=1.9, label=r"Mode 1 $\mathrm{Im}(\omega_1)$")
    ax2.plot(b_scan2, im2, color="#8e44ad", lw=1.9, label=r"Mode 2 $\mathrm{Im}(\omega_2)$")
    for rr in roots:
        ax2.axvline(rr, color="#d35400", lw=0.8, ls=":")
    ax2.set_xlim(1.5, 11.3)
    ax2.set_ylim(-0.0006, 0.0088)
    ax2.set_xlabel(r"Cavity mirror radius $b$")
    ax2.set_ylabel(r"Physical growth rate $\mathrm{Im}(\omega)$ ($t=1$)")
    ax2.set_title(r"(b) Mode onset at zeros $r_1, r_2, r_3$ of $h(r)$")
    lines1, labels1 = ax2.get_legend_handles_labels()
    lines2, labels2 = ax2_r.get_legend_handles_labels()
    ax2.legend(lines1 + lines2, labels1 + labels2, loc="upper left", frameon=True)

    for ext in ("pdf", "png"):
        fig.savefig(FIG_DIR / f"fig1_zero_frequency_oscillation.{ext}", dpi=220)
    plt.close(fig)


def make_fig2():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 4.0), constrained_layout=True)

    # Panel (a): Homotopy trajectories z_j(t) for b=6 and b=9 inside contour and |z|<A(9)
    t_vals = np.linspace(0.0, 1.0, 41)
    # b = 6 single mode
    traj_b6 = []
    zc = 0.0 + 0.3782936j
    for tv in t_vals:
        zc = find_mode_z(6.0, float(tv), zc)
        traj_b6.append(zc)
    traj_b6 = np.array(traj_b6)

    # b = 9 two modes
    traj_b9_1, traj_b9_2 = [], []
    zc1 = 0.0 + 0.6041848j
    zc2 = 0.0 + 0.3237825j
    for tv in t_vals:
        zc1 = find_mode_z(9.0, float(tv), zc1)
        zc2 = find_mode_z(9.0, float(tv), zc2)
        traj_b9_1.append(zc1)
        traj_b9_2.append(zc2)
    traj_b9_1 = np.array(traj_b9_1)
    traj_b9_2 = np.array(traj_b9_2)

    # Contour and bound disk
    B = 1.1
    A9 = A_CONST * (1.0 - RP / 9.0)
    th = np.linspace(0.0, np.pi, 200)
    ax1.plot(A9 * np.cos(th), A9 * np.sin(th), color="#7f8c8d", lw=1.1, ls="--",
             label=rf"Energy bound $|z| = A(9) \approx {A9:.3f}$")
    ax1.plot([-B, B, B, -B, -B], [0, 0, B, B, 0], color="#2c3e50", lw=1.3,
             label=r"Certified contour $\partial\Gamma$")
    ax1.axhline(0.0, color="#aaaaaa", lw=0.7)
    ax1.axvline(0.0, color="#aaaaaa", lw=0.7)

    ax1.plot(traj_b6.real, traj_b6.imag, "-o", ms=3.0, markevery=4, color="#1f618d", lw=1.6,
             label=r"$b=6$ mode $z_1(t)$ ($t \in [0, 1]$)")
    ax1.plot(traj_b9_1.real, traj_b9_1.imag, "-s", ms=3.0, markevery=4, color="#117864", lw=1.6,
             label=r"$b=9$ mode 1 $z_1(t)$")
    ax1.plot(traj_b9_2.real, traj_b9_2.imag, "-^", ms=3.0, markevery=4, color="#8e44ad", lw=1.6,
             label=r"$b=9$ mode 2 $z_2(t)$")
    # Highlight t=0 and t=1 endpoints
    for arr, col in [(traj_b6, "#1f618d"), (traj_b9_1, "#117864"), (traj_b9_2, "#8e44ad")]:
        ax1.plot(arr[0].real, arr[0].imag, "o", ms=6.0, color=col, mfc="white", mew=1.5)
        ax1.plot(arr[-1].real, arr[-1].imag, "o", ms=6.0, color=col)

    ax1.set_xlim(-1.22, 1.22)
    ax1.set_ylim(-0.08, 1.20)
    ax1.set_xlabel(r"$\mathrm{Re}(z)$")
    ax1.set_ylabel(r"$\mathrm{Im}(z)$")
    ax1.set_title(r"(a) Homotopy paths $z_j(t)$ ($t=0$ hollow, $t=1$ filled)")
    ax1.legend(loc="upper right", frameon=True, fontsize=7.2)

    # Panel (b): Argument principle unwrapped cumulative phase along boundary for b=3, 6, 9 at t=1
    Nside = 120
    corners = [-B, B, B + 1j * B, -B + 1j * B, -B]
    z_loop = np.concatenate([np.linspace(a, b, Nside, endpoint=False) for a, b in zip(corners, corners[1:])])
    s_norm = np.linspace(0.0, 1.0, len(z_loop) + 1)

    for bv, col, lbl in [(3.0, "#2e86c1", r"$b=3$ ($W=0$)"),
                         (6.0, "#117864", r"$b=6$ ($W=1$)"),
                         (9.0, "#d35400", r"$b=9$ ($W=2$)")]:
        vals = []
        for zv in z_loop:
            yv, _ = integrate_y(complex(zv), 1.0, [bv])
            vals.append(yv[-1])
        vals = np.array(vals)
        vals = np.append(vals, vals[0])
        dphi = np.angle(vals[1:] / vals[:-1])
        cum_turns = np.concatenate([[0.0], np.cumsum(dphi)]) / (2.0 * np.pi)
        ax2.plot(s_norm, cum_turns, color=col, lw=1.7, label=lbl)

    for k_side, txt in [(0.125, "Bottom"), (0.375, "Right"), (0.625, "Top"), (0.875, "Left")]:
        ax2.text(k_side, -0.22, txt, ha="center", fontsize=7.8, color="#555555")
    for x_sep in [0.25, 0.50, 0.75]:
        ax2.axvline(x_sep, color="#dddddd", lw=0.8)
    ax2.axhline(0.0, color="#aaaaaa", lw=0.7, ls=":")
    ax2.axhline(1.0, color="#aaaaaa", lw=0.7, ls=":")
    ax2.axhline(2.0, color="#aaaaaa", lw=0.7, ls=":")
    ax2.set_xlim(0.0, 1.0)
    ax2.set_ylim(-0.35, 2.65)
    ax2.set_xlabel(r"Normalized contour parameter $s \in [0, 1]$ along $\partial\Gamma$")
    ax2.set_ylabel(r"Cumulative winding $\Delta\arg D_1(z) / (2\pi)$")
    ax2.set_title(r"(b) Certified contour winding at physical coupling $t=1$")
    ax2.legend(loc="upper left", frameon=True)

    for ext in ("pdf", "png"):
        fig.savefig(FIG_DIR / f"fig2_complex_homotopy_and_winding.{ext}", dpi=220)
    plt.close(fig)


def make_intro_fig():
    r_grid = np.linspace(RP + 1e-4, 11.2, 1000)
    h_vals, _ = integrate_y(0.0, 0.0, r_grid)
    h_real = h_vals.real
    roots = [4.168307961676, 7.211597047853, 10.324906711126]

    fig, ax = plt.subplots(figsize=(7.4, 3.8), constrained_layout=True)
    ax.axhline(0.0, color="#666666", lw=0.8, ls="--")
    ax.plot(r_grid, h_real, color="#1b4f72", lw=2.0, label=r"Zero-frequency field $h(r)$")
    ax.fill_between(r_grid, -1.15, 1.25, where=(r_grid < roots[0]), color="#ebf5fb", alpha=0.55)
    ax.fill_between(r_grid, -1.15, 1.25, where=(r_grid >= roots[0]) & (r_grid < roots[1]), color="#e8f8f5", alpha=0.55)
    ax.fill_between(r_grid, -1.15, 1.25, where=(r_grid >= roots[1]) & (r_grid < roots[2]), color="#fef5e7", alpha=0.55)
    ax.fill_between(r_grid, -1.15, 1.25, where=(r_grid >= roots[2]), color="#f5eef8", alpha=0.55)

    for idx, rr in enumerate(roots, 1):
        ax.plot(rr, 0.0, "o", color="#d35400", ms=6.2, zorder=5)
        ax.axvline(rr, color="#d35400", lw=0.9, ls=":")
        ax.text(rr + 0.08, -0.95, rf"Node $r_{idx}$", fontsize=8.0, color="#a04000")

    for mid_x, txt in [(2.8, "0 unstable\nmodes"), (5.6, "1 unstable\nmode"), (8.7, "2 unstable\nmodes"), (10.75, "3")]:
        ax.text(mid_x, 1.40, txt, ha="center", va="top", fontsize=8.2, color="#2c3e50",
                bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#cccccc", alpha=0.92))

    ax.set_xlim(1.5, 11.2)
    ax.set_ylim(-1.15, 1.48)
    ax.set_xlabel(r"Cavity mirror radius $b$ (outside horizon $r_+ = 1.6$)")
    ax.set_ylabel(r"Zero-frequency profile $h(r)$")
    ax.set_title(r"Zero-frequency nodes count the exact number of growing superradiant modes")
    ax.legend(loc="lower left", frameon=True)

    for ext in ("pdf", "png"):
        fig.savefig(INTRO_FIG_DIR / f"fig1_rn_cavity_overview.{ext}", dpi=220)
    plt.close(fig)


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_intro_fig()
    print("FIGURES GENERATED SUCCESSFULLY")

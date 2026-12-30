/* cert_rn_cavity.c
 *
 * Standalone zero-libm, zero-FMA, zero-hwsqrt, zero-x87 directed-rounding C99
 * interval certifier for:
 *   Exact Superradiant Instability Mode Count for a Charged Klein-Gordon Field
 *   in a Subextremal Reissner-Nordstrom Black-Hole Cavity.
 *
 * Certifies:
 *   1. Horizon Frobenius series + exact geometric majorant remainder on [r_+, r_+ + w0]
 *      for Im(z) >= 0.
 *   2. 4D Sheared Lohner-QR Taylor integration (order 14) with 1-step Picard a priori
 *      enclosure and rigorous order-15 Taylor remainder from r_+ + w0 to cavity wall b.
 *   3. Real zero-frequency (z = 0) solution h(r): strict sign invariants on interior
 *      subintervals and unique simple zero enclosures r_1, r_2, r_3 via sign change +
 *      strictly signed derivative enclosure across each root bracket.
 *   4. Rigorous continuum complex contour winding certificate around [-B, B] + i[0, B]
 *      (with A(b) < B) using adaptive interval segmentation, open half-plane overlap,
 *      and exact integer axis-crossing winding (zero atan2, zero libm):
 *        --spot:     t in {0, 0.5, 1} for b in {3, 6, 9} + Bench 2 + 8/8 sabotages
 *        --corridor: contiguous 64-slab interval cover of t in [0, 1] for b in {3, 6, 9}
 */
#include "rn_interval.h"

#define TAYLOR_K 14
#define FROB_N 45

typedef struct {
    CI c[6]; /* degree 0..5 */
} CPoly5;

typedef struct {
    const char *name;
    int64_t Q_num, Q_den;
    int64_t q_num, q_den;
    int64_t mu_num, mu_den;
    int64_t l_val;
    I Q, q, mu, lll; /* lll = l*(l+1) */
    I rp, rm, dpm, a;
    I Q2;
} RNParams;

typedef struct {
    double m[4];
    double Q[4][4];
    I r[4];
} LohnerState4;

static void init_params(RNParams *p, const char *name,
                        int64_t Qn, int64_t Qd,
                        int64_t qn, int64_t qd,
                        int64_t mun, int64_t mud,
                        int64_t lval) {
    I one = ipt(1.0);
    I disc;
    p->name = name;
    p->Q_num = Qn; p->Q_den = Qd;
    p->q_num = qn; p->q_den = qd;
    p->mu_num = mun; p->mu_den = mud;
    p->l_val = lval;
    p->Q = irat(Qn, Qd);
    p->q = irat(qn, qd);
    p->mu = irat(mun, mud);
    p->lll = ipt((double)(lval * (lval + 1)));
    p->Q2 = isq(p->Q);
    disc = isqrt_iv(isub(one, p->Q2));
    p->rp = iadd(one, disc);
    p->rm = isub(one, disc);
    p->dpm = isub(p->rp, p->rm);
    p->a = idiv(imul(p->q, p->Q), p->rp);
}

static CPoly5 cpoly_zero(void) {
    CPoly5 p;
    int i;
    for (i = 0; i < 6; i++) p.c[i] = cipt(0.0, 0.0);
    return p;
}

static void poly_mul_real(const I *a, int da, const I *b, int db, I *out, int maxd) {
    int i, j;
    for (i = 0; i <= maxd; i++) out[i] = ipt(0.0);
    for (i = 0; i <= da; i++) {
        for (j = 0; j <= db; j++) {
            if (i + j <= maxd) {
                out[i + j] = iadd(out[i + j], imul(a[i], b[j]));
            }
        }
    }
}

static void cpoly_mul(const CI *a, int da, const CI *b, int db, CI *out, int maxd) {
    int i, j;
    for (i = 0; i <= maxd; i++) out[i] = cipt(0.0, 0.0);
    for (i = 0; i <= da; i++) {
        for (j = 0; j <= db; j++) {
            if (i + j <= maxd) {
                out[i + j] = ciadd(out[i + j], cimul(a[i], b[j]));
            }
        }
    }
}

/* Build degree-5 polynomial ODE coefficients P2(w), P1(w), P0(w) in w = r - r_+. */
static void build_ode_polys(const RNParams *par, CI z, I t,
                            CPoly5 *P2, CPoly5 *P1, CPoly5 *P0) {
    I rp[2], wd[2], r2[3], r3[4], r4[5], r5[6], wd2[3], r2wd2[6];
    I r4wd[6], r2wd[6], rwd[4], two_rQ2[2], rQ2wd[6], a2;
    CI lin1[4], r_wd_c[4], p1_tmp[7], two_iz, two_tza;
    int i;

    rp[0] = par->rp; rp[1] = ipt(1.0);
    wd[0] = par->dpm; wd[1] = ipt(1.0);
    poly_mul_real(rp, 1, rp, 1, r2, 2);
    poly_mul_real(r2, 2, rp, 1, r3, 3);
    poly_mul_real(r3, 3, rp, 1, r4, 4);
    poly_mul_real(r4, 4, rp, 1, r5, 5);
    poly_mul_real(wd, 1, wd, 1, wd2, 2);
    poly_mul_real(r2, 2, wd2, 2, r2wd2, 4);

    /* P2(w) = w * r^2 * (w + dpm)^2 (degree 5) */
    *P2 = cpoly_zero();
    for (i = 0; i <= 4; i++) {
        P2->c[i + 1] = ciiv(r2wd2[i], ipt(0.0));
    }

    /* P1(w) = r * (w + dpm) * (2*(r - Q^2) - 2*i*z*r^3) (degree 5) */
    poly_mul_real(rp, 1, wd, 1, rwd, 2);
    for (i = 0; i <= 2; i++) r_wd_c[i] = ciiv(rwd[i], ipt(0.0));
    two_rQ2[0] = imul(ipt(2.0), isub(par->rp, par->Q2));
    two_rQ2[1] = ipt(2.0);
    two_iz = cimul(cipt(0.0, 2.0), z); /* 2*i*z */
    for (i = 0; i <= 3; i++) {
        CI base = (i <= 1) ? ciiv(two_rQ2[i], ipt(0.0)) : cipt(0.0, 0.0);
        CI sub = ciscale(two_iz, r3[i]);
        lin1[i] = cisub(base, sub);
    }
    cpoly_mul(r_wd_c, 2, lin1, 3, p1_tmp, 5);
    *P1 = cpoly_zero();
    for (i = 0; i <= 5; i++) P1->c[i] = p1_tmp[i];

    /* P0(w) = a^2 * w * r^4 + 2*t*z*a * r^5 - mu^2 * r^4*(w+dpm) - l(l+1)*r^2*(w+dpm) - 2*(r-Q^2)*(w+dpm) */
    *P0 = cpoly_zero();
    a2 = isq(par->a);
    two_tza = ciscale(z, imul(ipt(2.0), imul(t, par->a)));
    poly_mul_real(r4, 4, wd, 1, r4wd, 5);
    poly_mul_real(r2, 2, wd, 1, r2wd, 3);
    poly_mul_real(two_rQ2, 1, wd, 1, rQ2wd, 2);
    {
        I mu2 = isq(par->mu);
        for (i = 0; i <= 5; i++) {
            CI term = ciscale(two_tza, r5[i]);
            if (i >= 1) {
                term = ciadd(term, ciiv(imul(a2, r4[i - 1]), ipt(0.0)));
            }
            term = cisub(term, ciiv(imul(mu2, r4wd[i]), ipt(0.0)));
            if (i <= 3) {
                term = cisub(term, ciiv(imul(par->lll, r2wd[i]), ipt(0.0)));
            }
            if (i <= 2) {
                term = cisub(term, ciiv(rQ2wd[i], ipt(0.0)));
            }
            P0->c[i] = term;
        }
    }
}

/* Shift P(w_k + tau) -> Q(tau) for degree-5 polynomial via Taylor derivatives at w_k. */
static void cpoly_shift(const CPoly5 *P, I wk, CPoly5 *Q) {
    /* Horner synthetic division 6 times for exact Taylor shift */
    CI a[6];
    int i, k;
    for (i = 0; i < 6; i++) a[i] = P->c[i];
    for (k = 0; k < 6; k++) {
        for (i = 4; i >= k; i--) {
            a[i] = ciadd(a[i], ciscale(a[i + 1], wk));
        }
    }
    for (i = 0; i < 6; i++) Q->c[i] = a[i];
}

/* Evaluate P^{(m)}(tau_iv) / m! for m = 0..5 (enclosing Taylor coeff m at any xi in tau_iv). */
static void cpoly_deriv_enclose(const CPoly5 *Q, I tau_iv, CI out[6]) {
    /* Q(xi + s) = sum_{m=0}^5 (Q^{(m)}(xi)/m!) s^m.
     * Q^{(m)}(xi)/m! = sum_{j=m}^5 C(j, m) Q[j] xi^{j-m}. */
    static const double binom[6][6] = {
        {1, 1, 1, 1, 1, 1},
        {0, 1, 2, 3, 4, 5},
        {0, 0, 1, 3, 6, 10},
        {0, 0, 0, 1, 4, 10},
        {0, 0, 0, 0, 1, 5},
        {0, 0, 0, 0, 0, 1}
    };
    I tpow[6];
    int m, j;
    tpow[0] = ipt(1.0);
    for (j = 1; j < 6; j++) tpow[j] = imul(tpow[j - 1], tau_iv);
    for (m = 0; m < 6; m++) {
        CI sum = cipt(0.0, 0.0);
        for (j = m; j < 6; j++) {
            I coeff = imul(ipt(binom[m][j]), tpow[j - m]);
            sum = ciadd(sum, ciscale(Q->c[j], coeff));
        }
        out[m] = sum;
    }
}

/* Exact self-test of cpoly_deriv_enclose on monomials Q(s) = s^d (d=0..5). */
static int test_cpoly_deriv_enclose(void) {
    static const double binom_chk[6][6] = {
        {1, 1, 1, 1, 1, 1},
        {0, 1, 2, 3, 4, 5},
        {0, 0, 1, 3, 6, 10},
        {0, 0, 0, 1, 4, 10},
        {0, 0, 0, 0, 1, 5},
        {0, 0, 0, 0, 0, 1}
    };
    I intervals[2] = { iiv(0.0, 1.0), iiv(0.25, 0.75) };
    int iv_idx, d, m;
    for (iv_idx = 0; iv_idx < 2; iv_idx++) {
        I tau = intervals[iv_idx];
        for (d = 0; d <= 5; d++) {
            CPoly5 Q;
            CI out[6];
            int j;
            for (j = 0; j < 6; j++) Q.c[j] = (j == d) ? cipt(1.0, 0.0) : cipt(0.0, 0.0);
            cpoly_deriv_enclose(&Q, tau, out);
            for (m = 0; m < 6; m++) {
                double lo_exp = 0.0, hi_exp = 0.0;
                if (d >= m) {
                    double t_lo = -tau.n, t_hi = tau.h;
                    double p_lo = 1.0, p_hi = 1.0;
                    int p;
                    for (p = 0; p < d - m; p++) { p_lo *= t_lo; p_hi *= t_hi; }
                    lo_exp = binom_chk[m][d] * p_lo;
                    hi_exp = binom_chk[m][d] * p_hi;
                }
                if (-out[m].re.n > lo_exp || out[m].re.h < hi_exp) return 0;
                if (-out[m].im.n != 0.0 || out[m].im.h != 0.0) return 0;
                if (d > m && iv_idx == 0 && !(out[m].re.h >= 1.0 && -out[m].re.n == 0.0)) return 0;
            }
        }
    }
    return !g_rn_bad;
}

typedef enum {
    FAIL_NONE = 0,
    FAIL_OOM,
    FAIL_MXCSR,
    FAIL_FROBENIUS,
    FAIL_PICARD,
    FAIL_SIGN_DEFINITE,
    FAIL_BRACKET_ENDPOINTS,
    FAIL_CONTOUR_BOUND,
    FAIL_CONTOUR_MAX_DEPTH,
    FAIL_CONTOUR_MAX_SEGS,
    FAIL_CONTOUR_CLOSURE,
    FAIL_CONTOUR_HALFPLANE,
    FAIL_CONTOUR_WINDING,
    FAIL_OTHER
} FailReason;

static void set_fail(FailReason *out, FailReason r) {
    if (out && *out == FAIL_NONE) *out = r;
}

static const char *fail_reason_str(FailReason r) {
    switch (r) {
    case FAIL_NONE: return "NONE";
    case FAIL_OOM: return "OOM";
    case FAIL_MXCSR: return "MXCSR_ROUNDING";
    case FAIL_FROBENIUS: return "FROBENIUS_MAJORANT";
    case FAIL_PICARD: return "PICARD_ENCLOSURE";
    case FAIL_SIGN_DEFINITE: return "SIGN_DEFINITENESS";
    case FAIL_BRACKET_ENDPOINTS: return "BRACKET_ENDPOINTS";
    case FAIL_CONTOUR_BOUND: return "CONTOUR_BOUND_A";
    case FAIL_CONTOUR_MAX_DEPTH: return "CONTOUR_MAX_DEPTH";
    case FAIL_CONTOUR_MAX_SEGS: return "CONTOUR_MAX_SEGS";
    case FAIL_CONTOUR_CLOSURE: return "CONTOUR_CLOSURE";
    case FAIL_CONTOUR_HALFPLANE: return "CONTOUR_HALFPLANE";
    case FAIL_CONTOUR_WINDING: return "CONTOUR_WINDING_MISMATCH";
    default: return "OTHER";
    }
}

/* Horizon Frobenius series on [0, w0] with exact geometric majorant remainder. */
static int horizon_frobenius(const RNParams *par, CI z, I t,
                             double w0, double Rf,
                             CI *y_out, CI *yp_out, double *h_min_horiz,
                             FailReason *reason) {
    CPoly5 P2, P1, P0;
    CI c[FROB_N + 1];
    double Rf_use = Rf;
    double Rf_pow[8];
    double D_min, a2, a1, a0, lhs;
    double Mf = 0.0, rho, ry, ryp;
    double w0_dn, w0_up;
    I w0_iv;
    int n, m, j;

    if (-z.im.n < 0.0) { set_fail(reason, FAIL_FROBENIUS); return 0; } /* Require Im(z) >= 0 */
    build_ode_polys(par, z, t, &P2, &P1, &P0);

    c[0] = cipt(1.0, 0.0);
    for (n = 1; n <= FROB_N; n++) {
        int k = n - 1;
        CI rhs = cipt(0.0, 0.0);
        CI denom;
        for (j = 2; j <= 5; j++) {
            m = k + 2 - j;
            if (m >= 0 && m < n) {
                double fac = (double)(m * (m - 1));
                rhs = ciadd(rhs, ciscale(cimul(P2.c[j], c[m]), ipt(fac)));
            }
        }
        for (j = 1; j <= 5; j++) {
            m = k + 1 - j;
            if (m >= 0 && m < n) {
                double fac = (double)m;
                rhs = ciadd(rhs, ciscale(cimul(P1.c[j], c[m]), ipt(fac)));
            }
        }
        for (j = 0; j <= 5; j++) {
            m = k - j;
            if (m >= 0 && m < n) {
                rhs = ciadd(rhs, cimul(P0.c[j], c[m]));
            }
        }
        denom = ciadd(ciscale(P2.c[1], ipt((double)(n * (n - 1)))),
                      ciscale(P1.c[0], ipt((double)n)));
        c[n] = cineg(cidiv(rhs, denom));
        if (g_rn_bad) { set_fail(reason, FAIL_FROBENIUS); return 0; }
    }

    /* Compute Rf^m upper bounds for m = 0..7 */
    Rf_pow[0] = 1.0;
    for (j = 1; j <= 7; j++) Rf_pow[j] = Rf_pow[j - 1] * Rf_use;

    /* Check one-step geometric majorant inequality for all n >= FROB_N + 1 */
    D_min = -P2.c[1].re.n;
    if (D_min <= 0.0) { set_fail(reason, FAIL_FROBENIUS); return 0; }
    a2 = 0.0; a1 = 0.0; a0 = 0.0;
    for (j = 2; j <= 5; j++) a2 += cimag_ub(P2.c[j]) * Rf_pow[j - 1];
    for (j = 1; j <= 5; j++) a1 += cimag_ub(P1.c[j]) * Rf_pow[j];
    for (j = 0; j <= 5; j++) a0 += cimag_ub(P0.c[j]) * Rf_pow[j + 1];
    a2 /= D_min;
    a1 /= D_min;
    a0 /= D_min;
    lhs = a2 + a1 / (double)(FROB_N + 1) + a0 / ((double)(FROB_N + 1) * (double)(FROB_N + 1));
    if (!(lhs <= 0.99)) { set_fail(reason, FAIL_FROBENIUS); return 0; }

    /* Compute M_f = max_{N-5 <= m <= N} |c_m|_ub * (Rf^m)_up */
    {
        double rpow = 1.0;
        for (m = 1; m <= FROB_N; m++) {
            rpow *= Rf_use;
            if (m >= FROB_N - 5) {
                double val = cimag_ub(c[m]) * rpow;
                if (val > Mf) Mf = val;
            }
        }
    }

    /* Rigorous remainder at w0 < Rf */
    w0_up = w0;
    w0_dn = -((-w0) / 1.0); /* w0 is exact binary64 here (0.025? wait: check!) */
    /* Represent w0 as exact rational 1/20 = 0.05 */
    (void)w0_dn;
    w0_iv = irat(1, 20);
    if (w0 != 0.05) w0_iv = ipt(w0);
    rho = w0_iv.h / Rf_use;
    if (!(rho < 0.9)) { set_fail(reason, FAIL_FROBENIUS); return 0; }
    {
        double rho_N = 1.0, rho_Np1, one_minus_rho_dn, denom1, denom2;
        for (n = 0; n < FROB_N; n++) rho_N *= rho;
        rho_Np1 = rho_N * rho;
        /* Lower bound on 1 - rho: -(rho - 1) under RC=+inf */
        one_minus_rho_dn = -(rho - 1.0);
        if (one_minus_rho_dn <= 0.0) { set_fail(reason, FAIL_FROBENIUS); return 0; }
        denom1 = one_minus_rho_dn;
        denom2 = (-((-one_minus_rho_dn) * one_minus_rho_dn));
        if (denom2 <= 0.0) { set_fail(reason, FAIL_FROBENIUS); return 0; }
        ry = (Mf * rho_Np1) / denom1;
        ryp = (Mf / Rf_use) * ((double)(FROB_N + 1) * rho_N) / denom2;
        if (!(ry >= 0.0 && ry < 1e10 && ryp >= 0.0 && ryp < 1e10)) { set_fail(reason, FAIL_FROBENIUS); return 0; }
    }
    (void)w0_up;

    /* Evaluate y(w0) and y'(w0) by Horner + add remainder */
    {
        CI y_sum = cipt(0.0, 0.0), yp_sum = cipt(0.0, 0.0);
        double abs_sum = 0.0;
        double w0p = 1.0;
        for (n = FROB_N; n >= 0; n--) {
            y_sum = ciadd(cimul(y_sum, ciiv(w0_iv, ipt(0.0))), c[n]);
        }
        for (n = FROB_N; n >= 1; n--) {
            yp_sum = ciadd(cimul(yp_sum, ciiv(w0_iv, ipt(0.0))),
                           ciscale(c[n], ipt((double)n)));
        }
        *y_out = ciadd_rad(y_sum, ry, ry);
        *yp_out = ciadd_rad(yp_sum, ryp, ryp);
        if (h_min_horiz != NULL) {
            for (n = 1; n <= FROB_N; n++) {
                w0p *= w0_iv.h;
                abs_sum += cimag_ub(c[n]) * w0p;
            }
            /* Lower bound on 1 - sum |c_n| w0^n - ry */
            *h_min_horiz = -(abs_sum + ry - 1.0);
        }
    }
    if (g_rn_bad) { set_fail(reason, FAIL_MXCSR); return 0; }
    return 1;
}

/* Compute degree-K Taylor expansion for basis vector (y0, yp0) at tau = 0. */
static int taylor_eval_step(const CPoly5 *Q2, const CPoly5 *Q1, const CPoly5 *Q0,
                            CI y0, CI y1, double h, CI *y_out, CI *yp_out) {
    CI y[TAYLOR_K + 1];
    I h_iv = ipt(h);
    int n, j;
    if (-Q2->c[0].re.n <= 0.0 && Q2->c[0].re.h >= 0.0 &&
        -Q2->c[0].im.n <= 0.0 && Q2->c[0].im.h >= 0.0) {
        return 0;
    }
    y[0] = y0;
    y[1] = y1;
    for (n = 0; n <= TAYLOR_K - 2; n++) {
        CI sum = cipt(0.0, 0.0);
        int lim = (n < 5) ? n : 5;
        CI denom;
        for (j = 1; j <= lim; j++) {
            double fac = (double)((n + 2 - j) * (n + 1 - j));
            sum = ciadd(sum, ciscale(cimul(Q2->c[j], y[n + 2 - j]), ipt(fac)));
        }
        for (j = 0; j <= lim; j++) {
            double fac = (double)(n + 1 - j);
            sum = ciadd(sum, ciscale(cimul(Q1->c[j], y[n + 1 - j]), ipt(fac)));
        }
        for (j = 0; j <= lim; j++) {
            sum = ciadd(sum, cimul(Q0->c[j], y[n - j]));
        }
        denom = ciscale(Q2->c[0], ipt((double)((n + 2) * (n + 1))));
        y[n + 2] = cineg(cidiv(sum, denom));
        if (g_rn_bad) return 0;
    }
    /* Horner evaluation of sum_{n=0}^K y[n] h^n and sum_{n=1}^K n y[n] h^{n-1} */
    {
        CI ys = cipt(0.0, 0.0), yps = cipt(0.0, 0.0);
        CI h_c = ciiv(h_iv, ipt(0.0));
        for (n = TAYLOR_K; n >= 0; n--) {
            ys = ciadd(cimul(ys, h_c), y[n]);
        }
        for (n = TAYLOR_K; n >= 1; n--) {
            yps = ciadd(cimul(yps, h_c), ciscale(y[n], ipt((double)n)));
        }
        *y_out = ys;
        *yp_out = yps;
    }
    return !g_rn_bad;
}

static int iv_strict_subset(I inner, I outer) {
    return (-inner.n > -outer.n) && (inner.h < outer.h);
}

/* One 4D Lohner-QR integration step from w_k to w_k + h, returning B0_y and B0_yp (enclosures over [0, h]). */
static int step_lohner_4d(const CPoly5 *P2, const CPoly5 *P1, const CPoly5 *P0,
                          I wk, double h, LohnerState4 *st,
                          CI *B0_y_out, CI *B0_yp_out, int inflate_picard,
                          FailReason *reason) {
    I Ybox[4];
    CPoly5 Q2, Q1, Q0;
    CI Q2_enc[6], Q1_enc[6], Q0_enc[6];
    CI B0_y, B0_yp, rem_y, rem_yp;
    CI Phi00, Phi10, Phi01, Phi11;
    I M[4][4], A[4][4], Jinv[4][4], Cmat[4][4];
    I dm[4], Erem[4], rnew[4];
    double mnew[4], Qhat[4][4], Qnew[4][4];
    I tau_iv = iiv(0.0, h);
    int i, j, k, iter, ok_picard = 0;

    /* 1. Box enclosure Ybox = m + Q * r */
    for (i = 0; i < 4; i++) {
        I acc = ipt(st->m[i]);
        for (j = 0; j < 4; j++) {
            acc = iadd(acc, imul(ipt(st->Q[i][j]), st->r[j]));
        }
        Ybox[i] = acc;
    }

    /* 2. Shift polynomials to tau = w - wk */
    cpoly_shift(P2, wk, &Q2);
    cpoly_shift(P1, wk, &Q1);
    cpoly_shift(P0, wk, &Q0);

    /* 3. Enclose polynomial Taylor coefficients on tau in [0, h] */
    cpoly_deriv_enclose(&Q2, tau_iv, Q2_enc);
    cpoly_deriv_enclose(&Q1, tau_iv, Q1_enc);
    cpoly_deriv_enclose(&Q0, tau_iv, Q0_enc);
    if (-Q2_enc[0].re.n <= 0.0) { set_fail(reason, FAIL_OTHER); return 0; } /* Must have Re(Q2) > 0 on [0, h] */

    /* 4. A priori Picard enclosure B0 on [0, h] */
    {
        CI y_init = ciiv(Ybox[0], Ybox[1]);
        CI yp_init = ciiv(Ybox[2], Ybox[3]);
        CI ypp0 = cineg(cidiv(ciadd(cimul(Q1.c[0], yp_init), cimul(Q0.c[0], y_init)), Q2.c[0]));
        I h_iv = ipt(h);
        B0_y = ciadd(y_init, cimul(ciiv(tau_iv, ipt(0.0)), ciadd(yp_init, ciscale(ypp0, h_iv))));
        B0_yp = ciadd(yp_init, ciscale(ypp0, tau_iv));
        if (!inflate_picard) {
            /* Zero initial inflation: unexpanded point/thin box fails strict Picard contraction */
            B0_y = cipt(0.0, 0.0);
            B0_yp = cipt(0.0, 0.0);
        } else {
            double rad_y = rn_dmax(iwid(B0_y.re), iwid(B0_y.im)) * 0.25 + 1e-10;
            double rad_yp = rn_dmax(iwid(B0_yp.re), iwid(B0_yp.im)) * 0.25 + 1e-10;
            B0_y = ciadd_rad(B0_y, rad_y, rad_y);
            B0_yp = ciadd_rad(B0_yp, rad_yp, rad_yp);
        }
        for (iter = 0; iter < 8; iter++) {
            CI ypp_iv = cineg(cidiv(ciadd(cimul(Q1_enc[0], B0_yp), cimul(Q0_enc[0], B0_y)), Q2_enc[0]));
            CI P_y = ciadd(y_init, ciscale(B0_yp, tau_iv));
            CI P_yp = ciadd(yp_init, ciscale(ypp_iv, tau_iv));
            if (g_rn_bad) { set_fail(reason, FAIL_MXCSR); return 0; }
            if (iv_strict_subset(P_y.re, B0_y.re) && iv_strict_subset(P_y.im, B0_y.im) &&
                iv_strict_subset(P_yp.re, B0_yp.re) && iv_strict_subset(P_yp.im, B0_yp.im)) {
                ok_picard = 1;
                break;
            }
            if (!inflate_picard) { set_fail(reason, FAIL_PICARD); return 0; }
            {
                double wy = rn_dmax(iwid(P_y.re), iwid(P_y.im)) * 0.15 + 1e-9;
                double wyp = rn_dmax(iwid(P_yp.re), iwid(P_yp.im)) * 0.15 + 1e-9;
                B0_y = ciadd_rad(P_y, wy, wy);
                B0_yp = ciadd_rad(P_yp, wyp, wyp);
            }
        }
        if (!ok_picard) { set_fail(reason, FAIL_PICARD); return 0; }
    }
    if (B0_y_out) *B0_y_out = B0_y;
    if (B0_yp_out) *B0_yp_out = B0_yp;

    /* 5. Exact order-K+1 Taylor remainder on [0, h] */
    {
        CI U[TAYLOR_K + 2];
        int n;
        U[0] = B0_y;
        U[1] = B0_yp;
        for (n = 0; n <= TAYLOR_K - 1; n++) {
            CI sum = cipt(0.0, 0.0);
            int lim = (n < 5) ? n : 5;
            CI denom;
            for (j = 1; j <= lim; j++) {
                double fac = (double)((n + 2 - j) * (n + 1 - j));
                sum = ciadd(sum, ciscale(cimul(Q2_enc[j], U[n + 2 - j]), ipt(fac)));
            }
            for (j = 0; j <= lim; j++) {
                double fac = (double)(n + 1 - j);
                sum = ciadd(sum, ciscale(cimul(Q1_enc[j], U[n + 1 - j]), ipt(fac)));
            }
            for (j = 0; j <= lim; j++) {
                sum = ciadd(sum, cimul(Q0_enc[j], U[n - j]));
            }
            denom = ciscale(Q2_enc[0], ipt((double)((n + 2) * (n + 1))));
            U[n + 2] = cineg(cidiv(sum, denom));
            if (g_rn_bad) { set_fail(reason, FAIL_MXCSR); return 0; }
        }
        {
            I h_K = ipt(1.0);
            I h_Kp1;
            for (k = 0; k < TAYLOR_K; k++) h_K = imul(h_K, ipt(h));
            h_Kp1 = imul(h_K, ipt(h));
            rem_y = ciscale(U[TAYLOR_K + 1], h_Kp1);
            rem_yp = ciscale(U[TAYLOR_K + 1], imul(ipt((double)(TAYLOR_K + 1)), h_K));
        }
    }
    Erem[0] = rem_y.re; Erem[1] = rem_y.im;
    Erem[2] = rem_yp.re; Erem[3] = rem_yp.im;

    /* 6. Linear transition matrix M over [0, h] */
    if (!taylor_eval_step(&Q2, &Q1, &Q0, cipt(1.0, 0.0), cipt(0.0, 0.0), h, &Phi00, &Phi10)) { set_fail(reason, FAIL_OTHER); return 0; }
    if (!taylor_eval_step(&Q2, &Q1, &Q0, cipt(0.0, 0.0), cipt(1.0, 0.0), h, &Phi01, &Phi11)) { set_fail(reason, FAIL_OTHER); return 0; }
    /* Embed 2x2 complex matrix Phi into 4x4 real matrix M */
    M[0][0] = Phi00.re; M[0][1] = ineg(Phi00.im); M[0][2] = Phi01.re; M[0][3] = ineg(Phi01.im);
    M[1][0] = Phi00.im; M[1][1] = Phi00.re;       M[1][2] = Phi01.im; M[1][3] = Phi01.re;
    M[2][0] = Phi10.re; M[2][1] = ineg(Phi10.im); M[2][2] = Phi11.re; M[2][3] = ineg(Phi11.im);
    M[3][0] = Phi10.im; M[3][1] = Phi10.re;       M[3][2] = Phi11.im; M[3][3] = Phi11.re;

    /* 7. Lohner-QR update */
    for (i = 0; i < 4; i++) {
        I s = ipt(0.0);
        for (j = 0; j < 4; j++) s = iadd(s, imul(M[i][j], ipt(st->m[j])));
        mnew[i] = imid(s);
        dm[i] = iadd(isub(s, ipt(mnew[i])), Erem[i]);
    }
    for (i = 0; i < 4; i++) {
        for (j = 0; j < 4; j++) {
            I s = ipt(0.0);
            for (k = 0; k < 4; k++) s = iadd(s, imul(M[i][k], ipt(st->Q[k][j])));
            A[i][j] = s;
            Qhat[i][j] = imid(s);
        }
    }

    /* Modified Gram-Schmidt with column pivoting by ||A_j||_inf * |r_j| */
    {
        int perm[4] = {0, 1, 2, 3};
        double score[4];
        double V[4][4];
        for (j = 0; j < 4; j++) {
            double coln = 0.0;
            for (i = 0; i < 4; i++) {
                double v = imag(A[i][j]);
                if (v > coln) coln = v;
            }
            score[j] = coln * imag(st->r[j]);
        }
        for (i = 0; i < 4; i++) {
            for (j = i + 1; j < 4; j++) {
                if (score[perm[j]] > score[perm[i]]) {
                    int tmp = perm[i]; perm[i] = perm[j]; perm[j] = tmp;
                }
            }
        }
        rn_set_round_near();
        for (j = 0; j < 4; j++) {
            for (i = 0; i < 4; i++) V[i][j] = Qhat[i][perm[j]];
        }
        for (j = 0; j < 4; j++) {
            double nrm2 = 0.0, nrm;
            for (k = 0; k < j; k++) {
                double dot = 0.0;
                for (i = 0; i < 4; i++) dot += V[i][j] * Qnew[i][k];
                for (i = 0; i < 4; i++) V[i][j] -= dot * Qnew[i][k];
            }
            for (i = 0; i < 4; i++) nrm2 += V[i][j] * V[i][j];
            rn_set_round_up();
            if (nrm2 > 1e-30) {
                nrm = rn_sqrt_dn(nrm2);
                rn_set_round_near();
                for (i = 0; i < 4; i++) Qnew[i][j] = V[i][j] / nrm;
            } else {
                rn_set_round_near();
                for (i = 0; i < 4; i++) Qnew[i][j] = (i == j) ? 1.0 : 0.0;
            }
        }
        rn_set_round_up();
    }

    /* Rigorous Schulz/Neumann enclosure Jinv >= Qnew^{-1} via P = Qnew^T */
    {
        double rho_orth = 0.0, pnorm = 0.0, eps_inv;
        for (i = 0; i < 4; i++) {
            double row_r = 0.0, row_p = 0.0;
            for (j = 0; j < 4; j++) {
                I s = ipt(0.0);
                I R_ij;
                for (k = 0; k < 4; k++) {
                    s = iadd(s, imul(ipt(Qnew[k][i]), ipt(Qnew[k][j])));
                }
                R_ij = isub((i == j) ? ipt(1.0) : ipt(0.0), s);
                row_r += imag(R_ij);
                row_p += rn_dabs(Qnew[j][i]);
            }
            if (row_r > rho_orth) rho_orth = row_r;
            if (row_p > pnorm) pnorm = row_p;
        }
        if (!(rho_orth < 0.01)) { set_fail(reason, FAIL_OTHER); return 0; }
        {
            double den = -(rho_orth - 1.0);
            eps_inv = (pnorm * rho_orth) / den;
        }
        for (i = 0; i < 4; i++) {
            for (j = 0; j < 4; j++) {
                Jinv[i][j] = iadd_rad(ipt(Qnew[j][i]), eps_inv);
            }
        }
    }

    /* rnew = (Jinv * A) * r + Jinv * dm */
    for (i = 0; i < 4; i++) {
        for (j = 0; j < 4; j++) {
            I s = ipt(0.0);
            for (k = 0; k < 4; k++) s = iadd(s, imul(Jinv[i][k], A[k][j]));
            Cmat[i][j] = s;
        }
    }
    for (i = 0; i < 4; i++) {
        I s = ipt(0.0);
        for (j = 0; j < 4; j++) s = iadd(s, imul(Cmat[i][j], st->r[j]));
        for (j = 0; j < 4; j++) s = iadd(s, imul(Jinv[i][j], dm[j]));
        rnew[i] = s;
    }

    for (i = 0; i < 4; i++) {
        st->m[i] = mnew[i];
        st->r[i] = rnew[i];
        for (j = 0; j < 4; j++) st->Q[i][j] = Qnew[i][j];
    }
    if (g_rn_bad) { set_fail(reason, FAIL_MXCSR); return 0; }
    return 1;
}

static void lohner_to_ci(const LohnerState4 *st, CI *y_out, CI *yp_out) {
    I Ybox[4];
    int i, j;
    for (i = 0; i < 4; i++) {
        I acc = ipt(st->m[i]);
        for (j = 0; j < 4; j++) {
            acc = iadd(acc, imul(ipt(st->Q[i][j]), st->r[j]));
        }
        Ybox[i] = acc;
    }
    *y_out = ciiv(Ybox[0], Ybox[1]);
    *yp_out = ciiv(Ybox[2], Ybox[3]);
}

/* Verify pointwise sign and derivative-sign invariants along sorted segments up to each wall. */
static int integrate_targets_ex(const RNParams *par, CI z, I t,
                                double Rf, int inflate_picard,
                                int ntgt, const double *r_targets,
                                const int *check_sign, const int *check_deriv_sign,
                                FailReason *reason) {
    double w0 = 0.05, h_min_horiz = 0.0;
    CI y0, yp0;
    CPoly5 P2, P1, P0;
    LohnerState4 st;
    I wk;
    int idx, i, j;

    if (!horizon_frobenius(par, z, t, w0, Rf, &y0, &yp0, &h_min_horiz, reason)) return 0;
    if (check_sign && check_sign[0] == 1 && !(h_min_horiz > 0.0)) {
        set_fail(reason, FAIL_SIGN_DEFINITE);
        return 0;
    }

    build_ode_polys(par, z, t, &P2, &P1, &P0);
    st.m[0] = imid(y0.re); st.m[1] = imid(y0.im);
    st.m[2] = imid(yp0.re); st.m[3] = imid(yp0.im);
    for (i = 0; i < 4; i++) for (j = 0; j < 4; j++) st.Q[i][j] = (i == j) ? 1.0 : 0.0;
    st.r[0] = isub(y0.re, ipt(st.m[0]));
    st.r[1] = isub(y0.im, ipt(st.m[1]));
    st.r[2] = isub(yp0.re, ipt(st.m[2]));
    st.r[3] = isub(yp0.im, ipt(st.m[3]));

    wk = irat(1, 20); /* w0 = 0.05 exact rational enclosure */
    for (idx = 0; idx < ntgt; idx++) {
        I w_end = isub(ipt(r_targets[idx]), par->rp);
        int max_steps = 12000, sc = 0;
        while (-wk.n < w_end.h) {
            double rem = w_end.h - (-wk.n);
            double h_cap = (-wk.n < 0.125) ? 0.00390625 : ((-wk.n < 0.25) ? 0.0078125 : 0.025);
            double h = (rem > h_cap) ? h_cap : rem;
            CI B0_y, B0_yp;
            if (rem <= 0.0) break;
            if (++sc > max_steps) { set_fail(reason, FAIL_OTHER); return 0; }
            /* Never overshoot w_end.lo when there is another segment starting at w_end */
            if (idx + 1 < ntgt && wk.h + h > -w_end.n) {
                double rem_lo = (-w_end.n) - wk.h;
                if (rem_lo > 0.000244140625) {
                    h = (rem_lo > h_cap) ? h_cap : rem_lo;
                } else {
                    break; /* Handle [wk, w_end] overlap via final Picard box below */
                }
            }
            if (!step_lohner_4d(&P2, &P1, &P0, wk, h, &st, &B0_y, &B0_yp, inflate_picard, reason)) return 0;
            if (check_sign && check_sign[idx] != 0) {
                if (check_sign[idx] > 0 && !(-B0_y.re.n > 0.0)) { set_fail(reason, FAIL_SIGN_DEFINITE); return 0; }
                if (check_sign[idx] < 0 && !(B0_y.re.h < 0.0)) { set_fail(reason, FAIL_SIGN_DEFINITE); return 0; }
            }
            if (check_deriv_sign && check_deriv_sign[idx] != 0) {
                if (check_deriv_sign[idx] > 0 && !(-B0_yp.re.n > 0.0)) { set_fail(reason, FAIL_SIGN_DEFINITE); return 0; }
                if (check_deriv_sign[idx] < 0 && !(B0_yp.re.h < 0.0)) { set_fail(reason, FAIL_SIGN_DEFINITE); return 0; }
            }
            wk = iadd(wk, ipt(h));
        }
        /* Check the exact terminal sliver [wk, w_end] via Picard enclosure without overshooting wk past w_end */
        if (-wk.n < w_end.h) {
            I tau_end = isub(w_end, wk);
            double h_cov = tau_end.h;
            I Ybox[4];
            CPoly5 Q2, Q1, Q0;
            CI Q2_enc[6], Q1_enc[6], Q0_enc[6], B0_y, B0_yp;
            CI y_init, yp_init, ypp0;
            I tau_cov = iiv(0.0, h_cov);
            int iter, ok_picard = 0;
            if (h_cov <= 0.0) { set_fail(reason, FAIL_OTHER); return 0; }
            for (i = 0; i < 4; i++) {
                I acc = ipt(st.m[i]);
                for (j = 0; j < 4; j++) acc = iadd(acc, imul(ipt(st.Q[i][j]), st.r[j]));
                Ybox[i] = acc;
            }
            cpoly_shift(&P2, wk, &Q2);
            cpoly_shift(&P1, wk, &Q1);
            cpoly_shift(&P0, wk, &Q0);
            cpoly_deriv_enclose(&Q2, tau_cov, Q2_enc);
            cpoly_deriv_enclose(&Q1, tau_cov, Q1_enc);
            cpoly_deriv_enclose(&Q0, tau_cov, Q0_enc);
            if (-Q2_enc[0].re.n <= 0.0) { set_fail(reason, FAIL_OTHER); return 0; }
            y_init = ciiv(Ybox[0], Ybox[1]);
            yp_init = ciiv(Ybox[2], Ybox[3]);
            ypp0 = cineg(cidiv(ciadd(cimul(Q1.c[0], yp_init), cimul(Q0.c[0], y_init)), Q2.c[0]));
            B0_y = ciadd(y_init, cimul(ciiv(tau_cov, ipt(0.0)), ciadd(yp_init, ciscale(ypp0, ipt(h_cov)))));
            B0_yp = ciadd(yp_init, ciscale(ypp0, tau_cov));
            if (inflate_picard) {
                double rad_y = rn_dmax(iwid(B0_y.re), iwid(B0_y.im)) * 0.25 + 1e-10;
                double rad_yp = rn_dmax(iwid(B0_yp.re), iwid(B0_yp.im)) * 0.25 + 1e-10;
                B0_y = ciadd_rad(B0_y, rad_y, rad_y);
                B0_yp = ciadd_rad(B0_yp, rad_yp, rad_yp);
            } else {
                B0_y = cipt(0.0, 0.0);
                B0_yp = cipt(0.0, 0.0);
            }
            for (iter = 0; iter < 8; iter++) {
                CI ypp_iv = cineg(cidiv(ciadd(cimul(Q1_enc[0], B0_yp), cimul(Q0_enc[0], B0_y)), Q2_enc[0]));
                CI P_y = ciadd(y_init, ciscale(B0_yp, tau_cov));
                CI P_yp = ciadd(yp_init, ciscale(ypp_iv, tau_cov));
                if (iv_strict_subset(P_y.re, B0_y.re) && iv_strict_subset(P_y.im, B0_y.im) &&
                    iv_strict_subset(P_yp.re, B0_yp.re) && iv_strict_subset(P_yp.im, B0_yp.im)) {
                    ok_picard = 1; break;
                }
                if (!inflate_picard) { set_fail(reason, FAIL_PICARD); return 0; }
                {
                    double wy = rn_dmax(iwid(P_y.re), iwid(P_y.im)) * 0.15 + 1e-9;
                    double wyp = rn_dmax(iwid(P_yp.re), iwid(P_yp.im)) * 0.15 + 1e-9;
                    B0_y = ciadd_rad(P_y, wy, wy);
                    B0_yp = ciadd_rad(P_yp, wyp, wyp);
                }
            }
            if (!ok_picard) { set_fail(reason, FAIL_PICARD); return 0; }
            if (check_sign && check_sign[idx] != 0) {
                if (check_sign[idx] > 0 && !(-B0_y.re.n > 0.0)) { set_fail(reason, FAIL_SIGN_DEFINITE); return 0; }
                if (check_sign[idx] < 0 && !(B0_y.re.h < 0.0)) { set_fail(reason, FAIL_SIGN_DEFINITE); return 0; }
            }
            if (check_deriv_sign && check_deriv_sign[idx] != 0) {
                if (check_deriv_sign[idx] > 0 && !(-B0_yp.re.n > 0.0)) { set_fail(reason, FAIL_SIGN_DEFINITE); return 0; }
                if (check_deriv_sign[idx] < 0 && !(B0_yp.re.h < 0.0)) { set_fail(reason, FAIL_SIGN_DEFINITE); return 0; }
            }
        }
    }
    if (g_rn_bad) { set_fail(reason, FAIL_MXCSR); return 0; }
    return 1;
}

static int eval_y_at_targets_ex(const RNParams *par, CI z, I t,
                                double Rf, int inflate_picard,
                                int ntgt, const double *r_targets,
                                CI *y_out, CI *yp_out, FailReason *reason) {
    double w0 = 0.05;
    CI y0, yp0;
    CPoly5 P2, P1, P0;
    LohnerState4 st;
    I wk;
    int i, j, idx, steps = 0;

    if (!horizon_frobenius(par, z, t, w0, Rf, &y0, &yp0, NULL, reason)) return 0;
    build_ode_polys(par, z, t, &P2, &P1, &P0);
    st.m[0] = imid(y0.re); st.m[1] = imid(y0.im);
    st.m[2] = imid(yp0.re); st.m[3] = imid(yp0.im);
    for (i = 0; i < 4; i++) for (j = 0; j < 4; j++) st.Q[i][j] = (i == j) ? 1.0 : 0.0;
    st.r[0] = isub(y0.re, ipt(st.m[0]));
    st.r[1] = isub(y0.im, ipt(st.m[1]));
    st.r[2] = isub(yp0.re, ipt(st.m[2]));
    st.r[3] = isub(yp0.im, ipt(st.m[3]));

    wk = irat(1, 20);
    for (idx = 0; idx < ntgt; idx++) {
        I w_end = isub(ipt(r_targets[idx]), par->rp);
        while (wk.h + 0.00390625 <= -w_end.n) {
            double wcur = -wk.n;
            double h_step = (wcur < 0.125) ? 0.00390625 : ((wcur < 0.25) ? 0.0078125 : ((wcur < 0.5) ? 0.015625 : 0.03125));
            if (wk.h + h_step > -w_end.n) h_step = 0.00390625;
            if (!step_lohner_4d(&P2, &P1, &P0, wk, h_step, &st, NULL, NULL, inflate_picard, reason)) return 0;
            wk = iadd(wk, ipt(h_step));
            if (++steps > 12000) { set_fail(reason, FAIL_OTHER); return 0; }
        }
        {
            I tau_end = isub(w_end, wk);
            double h_cov = tau_end.h;
            CI Y_final, Yp_final;
            if (-tau_end.n < 0.0) { set_fail(reason, FAIL_OTHER); return 0; }
            if (h_cov > 0.0) {
                I Ybox[4];
                CPoly5 Q2, Q1, Q0;
                CI Q2_enc[6], Q1_enc[6], Q0_enc[6], B0_y, B0_yp, rem_y, rem_yp;
                CI y_init, yp_init, ypp0, y_t[TAYLOR_K + 1], U[TAYLOR_K + 2];
                I tau_cov = iiv(0.0, h_cov);
                int n, iter, ok_picard = 0;

                for (i = 0; i < 4; i++) {
                    I acc = ipt(st.m[i]);
                    for (j = 0; j < 4; j++) acc = iadd(acc, imul(ipt(st.Q[i][j]), st.r[j]));
                    Ybox[i] = acc;
                }
                cpoly_shift(&P2, wk, &Q2);
                cpoly_shift(&P1, wk, &Q1);
                cpoly_shift(&P0, wk, &Q0);
                cpoly_deriv_enclose(&Q2, tau_cov, Q2_enc);
                cpoly_deriv_enclose(&Q1, tau_cov, Q1_enc);
                cpoly_deriv_enclose(&Q0, tau_cov, Q0_enc);
                if (-Q2_enc[0].re.n <= 0.0) { set_fail(reason, FAIL_OTHER); return 0; }
                y_init = ciiv(Ybox[0], Ybox[1]);
                yp_init = ciiv(Ybox[2], Ybox[3]);
                ypp0 = cineg(cidiv(ciadd(cimul(Q1.c[0], yp_init), cimul(Q0.c[0], y_init)), Q2.c[0]));
                B0_y = ciadd(y_init, cimul(ciiv(tau_cov, ipt(0.0)), ciadd(yp_init, ciscale(ypp0, ipt(h_cov)))));
                B0_yp = ciadd(yp_init, ciscale(ypp0, tau_cov));
                if (!inflate_picard) {
                    B0_y = cipt(0.0, 0.0);
                    B0_yp = cipt(0.0, 0.0);
                } else {
                    double rad_y = rn_dmax(iwid(B0_y.re), iwid(B0_y.im)) * 0.25 + 1e-10;
                    double rad_yp = rn_dmax(iwid(B0_yp.re), iwid(B0_yp.im)) * 0.25 + 1e-10;
                    B0_y = ciadd_rad(B0_y, rad_y, rad_y);
                    B0_yp = ciadd_rad(B0_yp, rad_yp, rad_yp);
                }
                for (iter = 0; iter < 8; iter++) {
                    CI ypp_iv = cineg(cidiv(ciadd(cimul(Q1_enc[0], B0_yp), cimul(Q0_enc[0], B0_y)), Q2_enc[0]));
                    CI P_y = ciadd(y_init, ciscale(B0_yp, tau_cov));
                    CI P_yp = ciadd(yp_init, ciscale(ypp_iv, tau_cov));
                    if (iv_strict_subset(P_y.re, B0_y.re) && iv_strict_subset(P_y.im, B0_y.im) &&
                        iv_strict_subset(P_yp.re, B0_yp.re) && iv_strict_subset(P_yp.im, B0_yp.im)) {
                        ok_picard = 1; break;
                    }
                    if (!inflate_picard) { set_fail(reason, FAIL_PICARD); return 0; }
                    {
                        double wy = rn_dmax(iwid(P_y.re), iwid(P_y.im)) * 0.15 + 1e-9;
                        double wyp = rn_dmax(iwid(P_yp.re), iwid(P_yp.im)) * 0.15 + 1e-9;
                        B0_y = ciadd_rad(P_y, wy, wy);
                        B0_yp = ciadd_rad(P_yp, wyp, wyp);
                    }
                }
                if (!ok_picard) { set_fail(reason, FAIL_PICARD); return 0; }

                U[0] = B0_y; U[1] = B0_yp;
                y_t[0] = y_init; y_t[1] = yp_init;
                for (n = 0; n <= TAYLOR_K - 2; n++) {
                    CI sum = cipt(0.0, 0.0);
                    int lim = (n < 5) ? n : 5;
                    for (j = 1; j <= lim; j++)
                        sum = ciadd(sum, ciscale(cimul(Q2.c[j], y_t[n + 2 - j]), ipt((double)((n + 2 - j) * (n + 1 - j)))));
                    for (j = 0; j <= lim; j++)
                        sum = ciadd(sum, ciscale(cimul(Q1.c[j], y_t[n + 1 - j]), ipt((double)(n + 1 - j))));
                    for (j = 0; j <= lim; j++)
                        sum = ciadd(sum, cimul(Q0.c[j], y_t[n - j]));
                    y_t[n + 2] = cineg(cidiv(sum, ciscale(Q2.c[0], ipt((double)((n + 2) * (n + 1))))));
                }
                for (n = 0; n <= TAYLOR_K - 1; n++) {
                    CI sum = cipt(0.0, 0.0);
                    int lim = (n < 5) ? n : 5;
                    for (j = 1; j <= lim; j++)
                        sum = ciadd(sum, ciscale(cimul(Q2_enc[j], U[n + 2 - j]), ipt((double)((n + 2 - j) * (n + 1 - j)))));
                    for (j = 0; j <= lim; j++)
                        sum = ciadd(sum, ciscale(cimul(Q1_enc[j], U[n + 1 - j]), ipt((double)(n + 1 - j))));
                    for (j = 0; j <= lim; j++)
                        sum = ciadd(sum, cimul(Q0_enc[j], U[n - j]));
                    U[n + 2] = cineg(cidiv(sum, ciscale(Q2_enc[0], ipt((double)((n + 2) * (n + 1))))));
                }
                {
                    I tK = ipt(1.0), tKp1;
                    int k;
                    for (k = 0; k < TAYLOR_K; k++) tK = imul(tK, tau_cov);
                    tKp1 = imul(tK, tau_cov);
                    rem_y = ciscale(U[TAYLOR_K + 1], tKp1);
                    rem_yp = ciscale(U[TAYLOR_K + 1], imul(ipt((double)(TAYLOR_K + 1)), tK));
                }
                {
                    CI ys = cipt(0.0, 0.0), yps = cipt(0.0, 0.0);
                    CI tc = ciiv(tau_end, ipt(0.0));
                    for (n = TAYLOR_K; n >= 0; n--) ys = ciadd(cimul(ys, tc), y_t[n]);
                    for (n = TAYLOR_K; n >= 1; n--) yps = ciadd(cimul(yps, tc), ciscale(y_t[n], ipt((double)n)));
                    Y_final = ciadd(ys, rem_y);
                    Yp_final = ciadd(yps, rem_yp);
                }
            } else {
                lohner_to_ci(&st, &Y_final, &Yp_final);
            }
            y_out[idx] = Y_final;
            yp_out[idx] = Yp_final;
        }
    }
    if (g_rn_bad) { set_fail(reason, FAIL_MXCSR); return 0; }
    return 1;
}

static int eval_y_at_targets(const RNParams *par, CI z, I t,
                              int ntgt, const double *r_targets,
                              CI *y_out, CI *yp_out, FailReason *reason) {
    return eval_y_at_targets_ex(par, z, t, 0.15, 1, ntgt, r_targets, y_out, yp_out, reason);
}

static int eval_y_at_r_ex(const RNParams *par, CI z, I t, double Rf, int inflate_picard,
                          double r_target, CI *y_out, CI *yp_out, FailReason *reason) {
    return eval_y_at_targets_ex(par, z, t, Rf, inflate_picard, 1, &r_target, y_out, yp_out, reason);
}

/* Certify real z=0 function h(r) across [r_+, r_end], checking sign invariants on intervals
 * and tightening unique simple root enclosures. */
static int certify_real_zeros_ex(const RNParams *par,
                                 double Rf, int inflate_picard,
                                 int nwalls, const double *walls, const int *wall_signs,
                                 int nroots, const double *root_lo_in, const double *root_hi_in,
                                 const int *root_dsign,
                                 I *root_out_lo, I *root_out_hi,
                                 double *wall_vals_lo, double *wall_vals_hi,
                                 FailReason *reason) {
    /* First certify pointwise sign across each sign-definite region via integrate_targets_ex,
     * and certify unique simple root inside [root_lo_in[k], root_hi_in[k]] via sign change +
     * monotonic derivative enclosure, then bisect each bracket to < 1e-11! */
    int k, w;
    CI y_val, yp_val;

    /* Verify walls */
    for (w = 0; w < nwalls; w++) {
        if (!eval_y_at_r_ex(par, cipt(0.0, 0.0), ipt(0.0), Rf, inflate_picard, walls[w], &y_val, &yp_val, reason)) return 0;
        wall_vals_lo[w] = -y_val.re.n;
        wall_vals_hi[w] = y_val.re.h;
        if (wall_signs[w] > 0 && !(-y_val.re.n > 0.0)) { set_fail(reason, FAIL_SIGN_DEFINITE); return 0; }
        if (wall_signs[w] < 0 && !(y_val.re.h < 0.0)) { set_fail(reason, FAIL_SIGN_DEFINITE); return 0; }
    }

    /* Verify full region sign definiteness between roots and walls using step-level Picard enclosures */
    {
        double seg_targets[16];
        int seg_signs[16];
        int seg_dsigns[16];
        int nt = 0;
        /* Interleave: root_lo_in[0] (+), root_hi_in[0] (d-), root_lo_in[1] (-), root_hi_in[1] (d+), ... */
        for (k = 0; k < nroots; k++) {
            double r_a = root_lo_in[k], r_b = root_hi_in[k];
            seg_targets[nt] = r_a;
            seg_signs[nt] = (k % 2 == 0) ? 1 : -1;
            seg_dsigns[nt] = 0;
            nt++;
            seg_targets[nt] = r_b;
            seg_signs[nt] = 0;
            seg_dsigns[nt] = root_dsign[k];
            nt++;
        }
        /* Final positive/negative tail up to last wall */
        if (walls[nwalls - 1] > seg_targets[nt - 1]) {
            seg_targets[nt] = walls[nwalls - 1];
            seg_signs[nt] = (nroots % 2 == 0) ? 1 : -1;
            seg_dsigns[nt] = 0;
            nt++;
        }
        if (!integrate_targets_ex(par, cipt(0.0, 0.0), ipt(0.0), Rf, inflate_picard, nt, seg_targets, seg_signs, seg_dsigns, reason)) {
            return 0;
        }
    }

    /* Bisect each root bracket to tighten interval width */
    for (k = 0; k < nroots; k++) {
        double a = root_lo_in[k], b = root_hi_in[k];
        CI ya, yb, ypa, ypb;
        int it;
        if (!eval_y_at_r_ex(par, cipt(0.0, 0.0), ipt(0.0), Rf, inflate_picard, a, &ya, &ypa, reason)) return 0;
        if (!eval_y_at_r_ex(par, cipt(0.0, 0.0), ipt(0.0), Rf, inflate_picard, b, &yb, &ypb, reason)) return 0;
        if (root_dsign[k] < 0) {
            if (!(-ya.re.n > 0.0 && yb.re.h < 0.0)) { set_fail(reason, FAIL_BRACKET_ENDPOINTS); return 0; }
        } else {
            if (!(ya.re.h < 0.0 && -yb.re.n > 0.0)) { set_fail(reason, FAIL_BRACKET_ENDPOINTS); return 0; }
        }
        for (it = 0; it < 34; it++) {
            double mid;
            CI ym, ypm;
            rn_set_round_near();
            mid = 0.5 * (a + b);
            rn_set_round_up();
            if (mid <= a || mid >= b) break;
            if (!eval_y_at_r_ex(par, cipt(0.0, 0.0), ipt(0.0), Rf, inflate_picard, mid, &ym, &ypm, reason)) return 0;
            if (root_dsign[k] < 0) {
                if (-ym.re.n > 0.0) a = mid;
                else if (ym.re.h < 0.0) b = mid;
                else break;
            } else {
                if (ym.re.h < 0.0) a = mid;
                else if (-ym.re.n > 0.0) b = mid;
                else break;
            }
        }
        root_out_lo[k] = ipt(a);
        root_out_hi[k] = ipt(b);
    }
    if (g_rn_bad) { set_fail(reason, FAIL_MXCSR); return 0; }
    return 1;
}

/* ==================== Continuum Contour Winding Certificate ==================== */

#define MAX_SEGS 8192

typedef struct {
    CI z;
    CI w[4]; /* evaluations at up to 4 walls */
} SegEval;

static int avoids_zero(CI w) {
    return (-w.re.n > 0.0) || (w.re.h < 0.0) || (-w.im.n > 0.0) || (w.im.h < 0.0);
}

static int share_halfplane(CI a, CI b) {
    if (-a.re.n > 0.0 && -b.re.n > 0.0) return 1;
    if (a.re.h < 0.0 && b.re.h < 0.0) return 1;
    if (-a.im.n > 0.0 && -b.im.n > 0.0) return 1;
    if (a.im.h < 0.0 && b.im.h < 0.0) return 1;
    return 0;
}

/* Exact axis-crossing winding number of midpoint polygon (zero atan2, zero libm). */
static int polygon_winding(int n, const double *u, const double *v, int *bad) {
    int wn = 0, i;
    for (i = 0; i < n; i++) {
        int j = (i + 1) % n;
        double u1 = u[i], v1 = v[i];
        double u2 = u[j], v2 = v[j];
        /* Exact cross-product determinant u1*v2 - u2*v1 computed with interval bounds */
        I det = isub(imul(ipt(u1), ipt(v2)), imul(ipt(u2), ipt(v1)));
        if (v1 <= 0.0 && v2 > 0.0) {
            if (-det.n > 0.0) wn++;
            else if (det.h >= 0.0 && -det.n <= 0.0) *bad = 1;
        } else if (v1 > 0.0 && v2 <= 0.0) {
            if (det.h < 0.0) wn--;
            else if (det.h >= 0.0 && -det.n <= 0.0) *bad = 1;
        }
    }
    return wn;
}

typedef struct {
    CI z[MAX_SEGS];
    CI w[4][MAX_SEGS];
    int side[MAX_SEGS];
    int side_counts[4];
    int nsegs;
} ContourLoop;

static void contour_seg_endpoints(CI z, int side, double B,
                                  double *en_re, double *en_im,
                                  double *ex_re, double *ex_im) {
    if (side == 0) {
        *en_re = -z.re.n; *en_im = 0.0;
        *ex_re = z.re.h;  *ex_im = 0.0;
    } else if (side == 1) {
        *en_re = B; *en_im = -z.im.n;
        *ex_re = B; *ex_im = z.im.h;
    } else if (side == 2) {
        *en_re = z.re.h;  *en_im = B;
        *ex_re = -z.re.n; *ex_im = B;
    } else {
        *en_re = -B; *en_im = z.im.h;
        *ex_re = -B; *ex_im = -z.im.n;
    }
}

static int eval_seg_recursive(const RNParams *par, I t, int nwalls, const double *walls,
                              CI z_seg, int side, int rev, int depth, int min_depth, int max_depth,
                              int refine_hp_only, ContourLoop *loop, FailReason *reason) {
    CI evals[4], evals_p[4];
    int k, ok = 1;
    double max_rad = 0.0, min_mod = 1e30;
    FailReason sub_reason = FAIL_NONE;
    if (!eval_y_at_targets(par, z_seg, t, nwalls, walls, evals, evals_p, &sub_reason)) {
        ok = 0;
    }
    if (ok) {
        for (k = 0; k < nwalls; k++) {
            CI yv = evals[k];
            if (!avoids_zero(yv)) { ok = 0; break; }
            if (!refine_hp_only) {
                double rx = 0.5 * iwid(yv.re), ry = 0.5 * iwid(yv.im);
                double rr = rn_dmax(rx, ry);
                double md = rn_dmax(
                    (-yv.re.n > 0.0) ? -yv.re.n : ((yv.re.h < 0.0) ? -yv.re.h : 0.0),
                    (-yv.im.n > 0.0) ? -yv.im.n : ((yv.im.h < 0.0) ? -yv.im.h : 0.0)
                );
                if (rr > max_rad) max_rad = rr;
                if (md < min_mod) min_mod = md;
            }
        }
    }
    /* Require box not only avoids zero, but also midpoint-to-midpoint half-plane overlap is safe
     * (either via max_rad <= 0.70 * min_mod or explicit post-pass half-plane refinement). */
    if (ok && (refine_hp_only ? (depth >= min_depth) : (max_rad <= 0.70 * min_mod))) {
        if (loop->nsegs >= MAX_SEGS) { set_fail(reason, FAIL_CONTOUR_MAX_SEGS); return 0; }
        loop->z[loop->nsegs] = z_seg;
        loop->side[loop->nsegs] = side;
        loop->side_counts[side]++;
        for (k = 0; k < nwalls; k++) loop->w[k][loop->nsegs] = evals[k];
        loop->nsegs++;
        return 1;
    }
    if (depth >= max_depth) {
        set_fail(reason, (sub_reason == FAIL_MXCSR) ? FAIL_MXCSR : FAIL_CONTOUR_MAX_DEPTH);
        return 0;
    }
    /* Bisect z_seg along whichever axis has width > 0, preserving directed boundary traversal */
    {
        CI z1 = z_seg, z2 = z_seg;
        if (iwid(z_seg.re) >= iwid(z_seg.im)) {
            double mid = imid(z_seg.re);
            z1.re = iiv(-z_seg.re.n, mid);
            z2.re = iiv(mid, z_seg.re.h);
        } else {
            double mid = imid(z_seg.im);
            z1.im = iiv(-z_seg.im.n, mid);
            z2.im = iiv(mid, z_seg.im.h);
        }
        if (rev) {
            return eval_seg_recursive(par, t, nwalls, walls, z2, side, rev, depth + 1, min_depth, max_depth, refine_hp_only, loop, reason) &&
                   eval_seg_recursive(par, t, nwalls, walls, z1, side, rev, depth + 1, min_depth, max_depth, refine_hp_only, loop, reason);
        }
        return eval_seg_recursive(par, t, nwalls, walls, z1, side, rev, depth + 1, min_depth, max_depth, refine_hp_only, loop, reason) &&
               eval_seg_recursive(par, t, nwalls, walls, z2, side, rev, depth + 1, min_depth, max_depth, refine_hp_only, loop, reason);
    }
}

static int certify_contour_ex(const RNParams *par, I t, double B_use, int max_depth,
                              int nwalls, const double *walls, const int *expected_wn,
                              int *out_nsegs, double *out_min_mod, int *out_side_counts,
                              int refine_hp_only, FailReason *reason) {
    /* Counterclockwise boundary of [-B, B] + i[0, B]:
     * 0. Bottom: [-B, B] + i*0 (left to right, rev=0)
     * 1. Right:  +B + i*[0, B] (bottom to top, rev=0)
     * 2. Top:    [B, -B] + i*B (right to left, rev=1)
     * 3. Left:   -B + i*[B, 0] (top to bottom, rev=1) */
    int n_init = 24;
    int s, k, j;
    ContourLoop *loop = (ContourLoop *)calloc(1, sizeof(ContourLoop));
    double min_mod_all = 1e30;
    if (!loop) { set_fail(reason, FAIL_OOM); return 0; }

    /* Check uniform analytic bound A(b_max) < B_use! */
    {
        I A_max = imul(par->a, isub(ipt(1.0), idiv(par->rp, ipt(walls[nwalls - 1]))));
        if (!(A_max.h < B_use)) {
            set_fail(reason, FAIL_CONTOUR_BOUND);
            free(loop);
            return 0;
        }
    }

    for (s = 0; s < 4; s++) {
        int rev = (s >= 2) ? 1 : 0;
        for (j = 0; j < n_init; j++) {
            double f0 = (double)j / (double)n_init;
            double f1 = (double)(j + 1) / (double)n_init;
            CI seg;
            if (s == 0) {
                double x0 = -B_use + 2.0 * B_use * f0;
                double x1 = -B_use + 2.0 * B_use * f1;
                seg = ciiv(iiv(x0, x1), ipt(0.0));
            } else if (s == 1) {
                double y0 = B_use * f0;
                double y1 = B_use * f1;
                seg = ciiv(ipt(B_use), iiv(y0, y1));
            } else if (s == 2) {
                double x0 = B_use - 2.0 * B_use * f0;
                double x1 = B_use - 2.0 * B_use * f1;
                seg = ciiv(iiv(x1, x0), ipt(B_use));
            } else {
                double y0 = B_use * (1.0 - f0);
                double y1 = B_use * (1.0 - f1);
                seg = ciiv(ipt(-B_use), iiv(y1, y0));
            }
            if (!eval_seg_recursive(par, t, nwalls, walls, seg, s, rev, 0, 0, max_depth, refine_hp_only, loop, reason)) {
                free(loop);
                return 0;
            }
        }
    }

    if (refine_hp_only) {
        int pass_it;
        for (pass_it = 0; pass_it < max_depth; pass_it++) {
            int need_ref = 0;
            int split_flag[MAX_SEGS];
            memset(split_flag, 0, sizeof(int) * (size_t)loop->nsegs);
            for (k = 0; k < nwalls; k++) {
                for (j = 0; j < loop->nsegs; j++) {
                    int jn = (j + 1) % loop->nsegs;
                    if (!share_halfplane(loop->w[k][j], loop->w[k][jn])) {
                        split_flag[j] = 1;
                        split_flag[jn] = 1;
                        need_ref = 1;
                    }
                }
            }
            if (!need_ref) break;
            {
                ContourLoop *next_loop = (ContourLoop *)calloc(1, sizeof(ContourLoop));
                if (!next_loop) { set_fail(reason, FAIL_OOM); free(loop); return 0; }
                for (j = 0; j < loop->nsegs; j++) {
                    if (!split_flag[j]) {
                        if (next_loop->nsegs >= MAX_SEGS) { set_fail(reason, FAIL_CONTOUR_MAX_SEGS); free(next_loop); free(loop); return 0; }
                        next_loop->z[next_loop->nsegs] = loop->z[j];
                        next_loop->side[next_loop->nsegs] = loop->side[j];
                        next_loop->side_counts[loop->side[j]]++;
                        for (k = 0; k < nwalls; k++) next_loop->w[k][next_loop->nsegs] = loop->w[k][j];
                        next_loop->nsegs++;
                    } else {
                        int s_j = loop->side[j];
                        int rev_j = (s_j >= 2) ? 1 : 0;
                        if (!eval_seg_recursive(par, t, nwalls, walls, loop->z[j], s_j, rev_j, 0, 1, max_depth, 1, next_loop, reason)) {
                            free(next_loop); free(loop); return 0;
                        }
                    }
                }
                free(loop);
                loop = next_loop;
            }
        }
    }

    /* Verify exact directed perimeter closure and all 4 corner transitions */
    if (loop->nsegs < 4 || loop->side_counts[0] <= 0 || loop->side_counts[1] <= 0 ||
        loop->side_counts[2] <= 0 || loop->side_counts[3] <= 0 || loop->side[0] != 0) {
        set_fail(reason, FAIL_CONTOUR_CLOSURE);
        free(loop);
        return 0;
    }
    for (j = 0; j < loop->nsegs; j++) {
        int jn = (j + 1) % loop->nsegs;
        double en1_re, en1_im, ex1_re, ex1_im;
        double en2_re, en2_im, ex2_re, ex2_im;
        contour_seg_endpoints(loop->z[j], loop->side[j], B_use, &en1_re, &en1_im, &ex1_re, &ex1_im);
        contour_seg_endpoints(loop->z[jn], loop->side[jn], B_use, &en2_re, &en2_im, &ex2_re, &ex2_im);
        if (ex1_re != en2_re || ex1_im != en2_im) {
            set_fail(reason, FAIL_CONTOUR_CLOSURE);
            free(loop);
            return 0;
        }
        if (loop->side[jn] != loop->side[j] && loop->side[jn] != (loop->side[j] + 1) % 4) {
            set_fail(reason, FAIL_CONTOUR_CLOSURE);
            free(loop);
            return 0;
        }
        if (j == 0 && (en1_re != -B_use || en1_im != 0.0)) {
            set_fail(reason, FAIL_CONTOUR_CLOSURE);
            free(loop);
            return 0;
        }
    }

    /* Check adjacent open half-plane sharing and compute exact polygon winding */
    for (k = 0; k < nwalls; k++) {
        double u[MAX_SEGS], v[MAX_SEGS];
        int wn, det_bad = 0;
        for (j = 0; j < loop->nsegs; j++) {
            int jn = (j + 1) % loop->nsegs;
            CI wj = loop->w[k][j], wjn = loop->w[k][jn];
            double md;
            if (!share_halfplane(wj, wjn)) {
                set_fail(reason, FAIL_CONTOUR_HALFPLANE);
                free(loop);
                return 0;
            }
            md = rn_dmax(
                (-wj.re.n > 0.0) ? -wj.re.n : ((wj.re.h < 0.0) ? -wj.re.h : 0.0),
                (-wj.im.n > 0.0) ? -wj.im.n : ((wj.im.h < 0.0) ? -wj.im.h : 0.0)
            );
            if (md < min_mod_all) min_mod_all = md;
            u[j] = imid(wj.re);
            v[j] = imid(wj.im);
        }
        wn = polygon_winding(loop->nsegs, u, v, &det_bad);
        if (det_bad || wn != expected_wn[k]) {
            set_fail(reason, FAIL_CONTOUR_WINDING);
            free(loop);
            return 0;
        }
    }
    if (out_nsegs) *out_nsegs = loop->nsegs;
    if (out_min_mod) *out_min_mod = min_mod_all;
    if (out_side_counts) {
        int s_idx;
        for (s_idx = 0; s_idx < 4; s_idx++) out_side_counts[s_idx] = loop->side_counts[s_idx];
    }
    free(loop);
    return 1;
}

static FailReason sabotage_expected_reason(int sab_id) {
    switch (sab_id) {
    case 1: return FAIL_MXCSR;
    case 2: return FAIL_FROBENIUS;
    case 3: return FAIL_PICARD;
    case 4: return FAIL_SIGN_DEFINITE;
    case 5: return FAIL_SIGN_DEFINITE;
    case 6: return FAIL_CONTOUR_BOUND;
    case 7: return FAIL_CONTOUR_WINDING;
    case 8: return FAIL_CONTOUR_MAX_DEPTH;
    default: return FAIL_OTHER;
    }
}

static int run_sabotage_test(const RNParams *par, int sab_id, FailReason *reason) {
    double walls[3] = {3.0, 6.0, 9.0};
    int wsigns[3] = {1, -1, 1};
    double rlo[3] = {4.15, 7.19, 10.30};
    double rhi[3] = {4.19, 7.23, 10.35};
    int rds[3] = {-1, 1, -1};
    I ro_lo[3], ro_hi[3];
    double wv_lo[3], wv_hi[3];
    int exp_wn[3] = {0, 1, 2};
    int nsegs = 0;
    double min_mod = 0.0;

    *reason = FAIL_NONE;
    g_rn_bad = 0;
    rn_set_round_up();
    if (sab_id == 1) {
        rn_set_round_near();
        rn_check_mxcsr_up();
        if (g_rn_bad) {
            set_fail(reason, FAIL_MXCSR);
            return 0;
        }
        return 1;
    }
    if (sab_id == 2) {
        return certify_real_zeros_ex(par, 1.5, 1, 3, walls, wsigns, 3, rlo, rhi, rds, ro_lo, ro_hi, wv_lo, wv_hi, reason);
    }
    if (sab_id == 3) {
        return certify_real_zeros_ex(par, 0.15, 0, 3, walls, wsigns, 3, rlo, rhi, rds, ro_lo, ro_hi, wv_lo, wv_hi, reason);
    }
    if (sab_id == 4) {
        rlo[0] = 3.0; rhi[0] = 3.5;
        return certify_real_zeros_ex(par, 0.15, 1, 3, walls, wsigns, 3, rlo, rhi, rds, ro_lo, ro_hi, wv_lo, wv_hi, reason);
    }
    if (sab_id == 5) {
        rlo[1] = 5.0; rhi[1] = 5.5;
        return certify_real_zeros_ex(par, 0.15, 1, 3, walls, wsigns, 3, rlo, rhi, rds, ro_lo, ro_hi, wv_lo, wv_hi, reason);
    }
    if (sab_id == 6) {
        return certify_contour_ex(par, ipt(1.0), 0.25, 10, 3, walls, exp_wn, &nsegs, &min_mod, NULL, 0, reason);
    }
    if (sab_id == 7) {
        exp_wn[1] = 99;
        return certify_contour_ex(par, ipt(1.0), 1.1, 10, 3, walls, exp_wn, &nsegs, &min_mod, NULL, 0, reason);
    }
    if (sab_id == 8) {
        return certify_contour_ex(par, ipt(1.0), 1.1, 1, 3, walls, exp_wn, &nsegs, &min_mod, NULL, 0, reason);
    }
    set_fail(reason, FAIL_OTHER);
    return 0;
}

static int certify_corridor_slab(const RNParams *par, double t0, double t1, int depth, int max_depth,
                                 const double *walls, const int *exp_wn, int *total_verified) {
    int nsegs = 0;
    int sc[4] = {0, 0, 0, 0};
    double min_mod = 0.0;
    char md_buf[64];
    FailReason reason = FAIL_NONE;
    if (certify_contour_ex(par, iiv(t0, t1), 0.90, 10, 3, walls, exp_wn, &nsegs, &min_mod, sc, 1, &reason)) {
        rn_format_outward_dec(min_mod, 0, md_buf, sizeof(md_buf));
        printf("  slab t=[%.6f, %.6f]: PASS (segs=%d, sides=[%d,%d,%d,%d], W=[0,1,2], min|D|>=%s)\n",
               t0, t1, nsegs, sc[0], sc[1], sc[2], sc[3], md_buf);
        (*total_verified)++;
        return 1;
    }
    if (depth >= max_depth) {
        fprintf(stderr, "ERROR: Corridor slab [%.6f, %.6f] failed at max_depth=%d\n", t0, t1, depth);
        return 0;
    }
    {
        double tm;
        rn_set_round_near();
        tm = 0.5 * (t0 + t1);
        rn_set_round_up();
        if (!(tm > t0 && tm < t1)) return 0;
        return certify_corridor_slab(par, t0, tm, depth + 1, max_depth, walls, exp_wn, total_verified) &&
               certify_corridor_slab(par, tm, t1, depth + 1, max_depth, walls, exp_wn, total_verified);
    }
}

int main(int argc, char **argv) {
    int mode_spot = 0, mode_corridor = 0, sab_cli = -1, slab_only = -1;
    int i;
    RNParams b1, b2;

    for (i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--spot") == 0) mode_spot = 1;
        else if (strcmp(argv[i], "--corridor") == 0) mode_corridor = 1;
        else if (strcmp(argv[i], "--slab") == 0 && i + 1 < argc) { mode_corridor = 1; slab_only = atoi(argv[++i]); }
        else if (strcmp(argv[i], "--sabotage") == 0 && i + 1 < argc) {
            sab_cli = atoi(argv[++i]);
        }
    }
    if (!mode_spot && !mode_corridor && sab_cli < 0) mode_spot = 1;

    rn_set_round_up();
    if (g_rn_bad) {
        fprintf(stderr, "ERROR: MXCSR directed rounding check failed\n");
        return 1;
    }

    init_params(&b1, "Bench1", 4, 5, 2, 1, 1, 4, 0);
    init_params(&b2, "Bench2", 3, 5, 5, 2, 1, 5, 1);

    if (sab_cli >= 1 && sab_cli <= 8) {
        FailReason reason = FAIL_NONE;
        FailReason expected = sabotage_expected_reason(sab_cli);
        int ok = run_sabotage_test(&b1, sab_cli, &reason);
        if (ok) {
            fprintf(stderr, "FAIL: sabotage S%d unexpectedly passed\n", sab_cli);
            return 0; /* Error: mutant was not caught */
        }
        if (reason != expected) {
            fprintf(stderr, "FAIL: sabotage S%d rejected for unexpected reason=%s (expected reason=%s)\n",
                    sab_cli, fail_reason_str(reason), fail_reason_str(expected));
            return 1;
        }
        printf("SABOTAGE S%d REJECTED AS EXPECTED (reason=%s)\n", sab_cli, fail_reason_str(reason));
        return 2; /* Nonzero exit on mutant rejection */
    }

    if (mode_spot) {
        double walls1[3] = {3.0, 6.0, 9.0};
        int wsigns1[3] = {1, -1, 1};
        double rlo1[3] = {4.15, 7.19, 10.30};
        double rhi1[3] = {4.19, 7.23, 10.35};
        int rds1[3] = {-1, 1, -1};
        I ro_lo1[3], ro_hi1[3];
        double wv_lo1[3], wv_hi1[3];
        int exp_wn1[3] = {0, 1, 2};
        double t_vals[3] = {0.0, 0.5, 1.0};
        FailReason reason = FAIL_NONE;
        int k;

        printf("=== RN Black-Hole Cavity Exact Instability Count (--spot) ===\n");
        if (!test_cpoly_deriv_enclose()) {
            fprintf(stderr, "ERROR: cpoly_deriv_enclose monomial self-test failed\n");
            return 1;
        }
        printf("Benchmark 1: M=1, Q=4/5, q=2, mu=1/4, l=0, rp=1.6, rm=0.4, a=1.0\n");
        if (!certify_real_zeros_ex(&b1, 0.15, 1, 3, walls1, wsigns1, 3, rlo1, rhi1, rds1,
                                   ro_lo1, ro_hi1, wv_lo1, wv_hi1, &reason)) {
            fprintf(stderr, "ERROR: Bench1 real zero certification failed (%s)\n", fail_reason_str(reason));
            return 1;
        }
        print_iv("b1_rp", b1.rp);
        print_iv("b1_rm", b1.rm);
        print_iv("b1_h_b3", iiv(wv_lo1[0], wv_hi1[0]));
        print_iv("b1_h_b6", iiv(wv_lo1[1], wv_hi1[1]));
        print_iv("b1_h_b9", iiv(wv_lo1[2], wv_hi1[2]));
        print_iv("b1_r1", iiv(-ro_lo1[0].n, ro_hi1[0].h));
        print_iv("b1_r2", iiv(-ro_lo1[1].n, ro_hi1[1].h));
        print_iv("b1_r3", iiv(-ro_lo1[2].n, ro_hi1[2].h));

        for (k = 0; k < 3; k++) {
            int nsegs = 0;
            int sc[4] = {0, 0, 0, 0};
            double min_mod = 0.0;
            char md_buf[64];
            reason = FAIL_NONE;
            if (!certify_contour_ex(&b1, ipt(t_vals[k]), 1.1, 10, 3, walls1, exp_wn1, &nsegs, &min_mod, sc, 0, &reason)) {
                fprintf(stderr, "ERROR: Bench1 contour certification failed at t=%.1f (%s)\n",
                        t_vals[k], fail_reason_str(reason));
                return 1;
            }
            rn_format_outward_dec(min_mod, 0, md_buf, sizeof(md_buf));
            printf("  Bench1 contour t=%.1f: PASS (segs=%d, sides=[%d,%d,%d,%d], W=[0,1,2], min|D|>=%s)\n",
                   t_vals[k], nsegs, sc[0], sc[1], sc[2], sc[3], md_buf);
        }

        /* Benchmark 2: Q=3/5, q=5/2, mu=1/5, l=1 (rp=1.8, rm=0.2, a=5/6) */
        {
            double walls2[2] = {4.0, 8.0};
            int wsigns2[2] = {1, -1};
            double rlo2[1] = {6.45};
            double rhi2[1] = {6.65};
            int rds2[1] = {-1};
            I ro_lo2[1], ro_hi2[1];
            double wv_lo2[2], wv_hi2[2];
            int exp_wn2[2] = {0, 1};
            int nsegs2 = 0;
            int sc2[4] = {0, 0, 0, 0};
            double min_mod2 = 0.0;
            char md_buf2[64];
            printf("Benchmark 2: M=1, Q=3/5, q=5/2, mu=1/5, l=1, rp=1.8, rm=0.2, a=5/6\n");
            reason = FAIL_NONE;
            if (!certify_real_zeros_ex(&b2, 0.15, 1, 2, walls2, wsigns2, 1, rlo2, rhi2, rds2,
                                       ro_lo2, ro_hi2, wv_lo2, wv_hi2, &reason)) {
                fprintf(stderr, "ERROR: Bench2 real zero certification failed (%s)\n", fail_reason_str(reason));
                return 1;
            }
            print_iv("b2_h_b4", iiv(wv_lo2[0], wv_hi2[0]));
            print_iv("b2_h_b8", iiv(wv_lo2[1], wv_hi2[1]));
            print_iv("b2_r1", iiv(-ro_lo2[0].n, ro_hi2[0].h));
            reason = FAIL_NONE;
            if (!certify_contour_ex(&b2, ipt(1.0), 0.85, 10, 2, walls2, exp_wn2, &nsegs2, &min_mod2, sc2, 0, &reason)) {
                fprintf(stderr, "ERROR: Bench2 contour certification failed at t=1.0 (%s)\n", fail_reason_str(reason));
                return 1;
            }
            rn_format_outward_dec(min_mod2, 0, md_buf2, sizeof(md_buf2));
            printf("  Bench2 contour t=1.0: PASS (segs=%d, sides=[%d,%d,%d,%d], W=[0,1], min|D|>=%s)\n",
                   nsegs2, sc2[0], sc2[1], sc2[2], sc2[3], md_buf2);
        }

        /* Paired sabotage negative controls S1..S8 */
        printf("Sabotage controls (positive control passed; testing S1..S8 mutants):\n");
        for (k = 1; k <= 8; k++) {
            FailReason sreason = FAIL_NONE;
            FailReason sexpected = sabotage_expected_reason(k);
            int ok = run_sabotage_test(&b1, k, &sreason);
            g_rn_bad = 0;
            rn_set_round_up();
            if (ok) {
                fprintf(stderr, "ERROR: Sabotage S%d was not rejected!\n", k);
                return 1;
            }
            if (sreason != sexpected) {
                fprintf(stderr, "ERROR: Sabotage S%d rejected for unexpected reason=%s (expected %s)!\n",
                        k, fail_reason_str(sreason), fail_reason_str(sexpected));
                return 1;
            }
            printf("  S%d: REJECTED (reason=%s)\n", k, fail_reason_str(sreason));
        }
        printf("ALL CERTIFICATIONS PASSED\n");
        return 0;
    }

    if (mode_corridor) {
        double walls1[3] = {3.0, 6.0, 9.0};
        int exp_wn1[3] = {0, 1, 2};
        int n_slabs = 64, s, total_verified = 0;
        if (slab_only >= n_slabs) {
            fprintf(stderr, "ERROR: invalid --slab %d (must be 0..%d)\n", slab_only, n_slabs - 1);
            return 1;
        }
        printf("=== RN Black-Hole Cavity Homotopy Corridor t in [0, 1] (--corridor) ===\n");
        if (!test_cpoly_deriv_enclose()) {
            fprintf(stderr, "ERROR: cpoly_deriv_enclose monomial self-test failed\n");
            return 1;
        }
        for (s = 0; s < n_slabs; s++) {
            double t0, t1;
            if (slab_only >= 0 && s != slab_only) continue;
            t0 = (double)s / (double)n_slabs;
            t1 = (double)(s + 1) / (double)n_slabs;
            if (!certify_corridor_slab(&b1, t0, t1, 0, 5, walls1, exp_wn1, &total_verified)) {
                return 1;
            }
        }
        if (slab_only >= 0) {
            printf("SLAB %d COVERED (%d sub-slabs; partial run, does not cover [0, 1])\n",
                   slab_only, total_verified);
        } else {
            printf("ALL %d CONTIGUOUS CORRIDOR SLABS COVERING [0, 1] PASSED\n", total_verified);
        }
        return 0;
    }

    return 0;
}

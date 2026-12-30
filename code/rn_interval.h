/* rn_interval.h
 *
 * Standalone zero-libm, zero-FMA, zero-hwsqrt, zero-x87 directed-rounding C99
 * interval arithmetic header for:
 *   Exact Superradiant Instability Mode Count for a Charged Klein-Gordon Field
 *   in a Subextremal Reissner-Nordstrom Black-Hole Cavity.
 *
 * All interval arithmetic runs with x86-64 SSE MXCSR rounding mode RC = +inf,
 * FTZ = 0, DAZ = 0. Under RC = +inf, an interval I { n, h } represents [-n, h].
 * Zero <math.h>, zero libm, zero FMA, zero hwsqrt, zero x87 instructions.
 */
#ifndef RN_INTERVAL_H
#define RN_INTERVAL_H

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

/* ==================== MXCSR Directed Rounding (Zero-libm) ==================== */

static inline uint32_t rn_get_mxcsr(void) {
    uint32_t m = 0u;
    __asm__ volatile ("stmxcsr %0" : "=m"(m) : : "memory");
    return m;
}

static inline void rn_set_mxcsr(uint32_t m) {
    __asm__ volatile ("ldmxcsr %0" : : "m"(m) : "memory");
}

static int g_rn_bad = 0;

static __attribute__((noinline)) void rn_check_mxcsr_up(void) {
    uint32_t m = rn_get_mxcsr();
    /* Require RC == +inf (0x4000), FTZ (0x8000) == 0, DAZ (0x0040) == 0 */
    if (((m & 0x6000u) != 0x4000u) || ((m & 0x8040u) != 0u)) {
        g_rn_bad = 1;
    }
}

static __attribute__((noinline)) void rn_set_round_up(void) {
    uint32_t m = rn_get_mxcsr();
    m = (m & ~(0x6000u | 0x8000u | 0x0040u)) | 0x4000u;
    rn_set_mxcsr(m);
    rn_check_mxcsr_up();
}

static __attribute__((noinline)) void rn_set_round_near(void) {
    uint32_t m = rn_get_mxcsr();
    m = (m & ~(0x6000u | 0x8000u | 0x0040u));
    rn_set_mxcsr(m);
}

/* ==================== Directed-Rounding Real Interval Arithmetic ==================== */
/* Under RC = +inf, I { n, h } represents [-n, h]. */

typedef struct { double n, h; } I;

static inline double rn_dmax(double a, double b) { return a > b ? a : b; }
static inline double rn_dmin(double a, double b) { return a < b ? a : b; }
static inline double rn_dabs(double a) { return a < 0.0 ? -a : a; }

static inline I ipt(double x) {
    I r;
    r.n = -x;
    r.h = x;
    if (!(x <= 1e300 && x >= -1e300)) g_rn_bad = 1;
    return r;
}

static inline I iiv(double a, double b) {
    I r;
    r.n = -a;
    r.h = b;
    if (!(a <= b && a >= -1e300 && b <= 1e300)) g_rn_bad = 1;
    return r;
}

static inline double ilo(I a) { return -a.n; }
static inline double ihi(I a) { return a.h; }
static inline double imag(I a) { return rn_dmax(rn_dabs(a.n), rn_dabs(a.h)); }
static inline double iwid(I a) { return a.h + a.n; }

static __attribute__((noinline)) double imid(I a) {
    double m;
    rn_set_round_near();
    m = 0.5 * (a.h - a.n);
    rn_set_round_up();
    return m;
}

static inline I iadd(I a, I b) {
    I r;
    r.n = a.n + b.n;
    r.h = a.h + b.h;
    if (!(r.n <= 1e300 && r.h <= 1e300)) g_rn_bad = 1;
    return r;
}

static inline I ineg(I a) { I r; r.n = a.h; r.h = a.n; return r; }
static inline I isub(I a, I b) { return iadd(a, ineg(b)); }

static inline I imul(I a, I b) {
    I r;
    double an = a.n, ah = a.h, bn = b.n, bh = b.h;
    r.h = rn_dmax(rn_dmax(an * bn, ah * bh), rn_dmax((-an) * bh, ah * (-bn)));
    r.n = rn_dmax(rn_dmax(an * (-bn), (-ah) * bh), rn_dmax(an * bh, ah * bn));
    if (!(r.n <= 1e300 && r.h <= 1e300)) g_rn_bad = 1;
    return r;
}

static inline I isq(I a) {
    I r;
    double l = -a.n, h = a.h;
    double m = rn_dmax(rn_dabs(l), rn_dabs(h));
    double s = rn_dmin(rn_dabs(l), rn_dabs(h));
    r.h = m * m;
    r.n = (l <= 0.0 && h >= 0.0) ? 0.0 : ((-s) * s);
    if (!(r.h <= 1e300)) g_rn_bad = 1;
    return r;
}

static inline I idiv(I a, I b) {
    I inv;
    double bl = -b.n, bh = b.h;
    if (bl <= 0.0 && bh >= 0.0) {
        g_rn_bad = 1;
        return iiv(-1e100, 1e100);
    }
    inv.h = 1.0 / bl;
    inv.n = (-1.0) / bh;
    return imul(a, inv);
}

static inline I irat(int64_t p, int64_t q) {
    if (q == 0) {
        g_rn_bad = 1;
        return ipt(0.0);
    }
    return idiv(ipt((double)p), ipt((double)q));
}

static inline I ihull(I a, I b) {
    I r;
    r.n = rn_dmax(a.n, b.n);
    r.h = rn_dmax(a.h, b.h);
    return r;
}

static inline I iabs_iv(I a) {
    double l = -a.n, h = a.h;
    double m = rn_dmax(rn_dabs(l), rn_dabs(h));
    double s = (l <= 0.0 && h >= 0.0) ? 0.0 : rn_dmin(rn_dabs(l), rn_dabs(h));
    return iiv(s, m);
}

static inline I iadd_rad(I a, double rad) {
    if (!(rad >= 0.0 && rad <= 1e300)) { g_rn_bad = 1; return a; }
    return iadd(a, iiv(-rad, rad));
}

/* Pure interval square root via monotone bisection (no libm, no hwsqrt). */
static __attribute__((noinline)) double rn_sqrt_dn(double x) {
    double lo, hi;
    int k;
    if (x < 0.0 || !(x <= 1e300)) { g_rn_bad = 1; return 0.0; }
    if (x == 0.0) return 0.0;
    lo = 0.0;
    hi = (x >= 1.0) ? x : 1.0;
    for (k = 0; k < 64; k++) {
        double mid;
        rn_set_round_near();
        mid = 0.5 * (lo + hi);
        rn_set_round_up();
        if (mid <= lo || mid >= hi) break;
        /* Upper bound on mid*mid under RC=+inf: if mid*mid <= x then mid <= sqrt(x). */
        if (mid * mid <= x) lo = mid;
        else hi = mid;
    }
    return lo;
}

static __attribute__((noinline)) double rn_sqrt_up(double x) {
    double lo, hi;
    int k;
    if (x < 0.0 || !(x <= 1e300)) { g_rn_bad = 1; return 1e300; }
    if (x == 0.0) return 0.0;
    lo = 0.0;
    hi = (x >= 1.0) ? x : 1.0;
    for (k = 0; k < 64; k++) {
        double mid, neg_sq;
        rn_set_round_near();
        mid = 0.5 * (lo + hi);
        rn_set_round_up();
        if (mid <= lo || mid >= hi) break;
        /* Lower bound on mid^2 via (-mid)*mid under RC=+inf: -((-mid)*mid) <= mid^2. */
        neg_sq = (-mid) * mid;
        if (-neg_sq >= x) hi = mid;
        else lo = mid;
    }
    return hi;
}

static inline I isqrt_iv(I x) {
    if (-x.n < 0.0) { g_rn_bad = 1; return iiv(0.0, 1e100); }
    return iiv(rn_sqrt_dn(-x.n), rn_sqrt_up(x.h));
}

/* ==================== Directed-Rounding Complex Interval Arithmetic ==================== */

typedef struct { I re, im; } CI;

static inline CI cipt(double x, double y) {
    CI r; r.re = ipt(x); r.im = ipt(y); return r;
}

static inline CI ciiv(I re, I im) {
    CI r; r.re = re; r.im = im; return r;
}

static inline CI ciadd(CI a, CI b) {
    CI r; r.re = iadd(a.re, b.re); r.im = iadd(a.im, b.im); return r;
}

static inline CI cisub(CI a, CI b) {
    CI r; r.re = isub(a.re, b.re); r.im = isub(a.im, b.im); return r;
}

static inline CI cineg(CI a) {
    CI r; r.re = ineg(a.re); r.im = ineg(a.im); return r;
}

static inline CI cimul(CI a, CI b) {
    CI r;
    r.re = isub(imul(a.re, b.re), imul(a.im, b.im));
    r.im = iadd(imul(a.re, b.im), imul(a.im, b.re));
    return r;
}

static inline CI ciscale(CI a, I s) {
    CI r; r.re = imul(a.re, s); r.im = imul(a.im, s); return r;
}

static inline CI cidiv(CI a, CI b) {
    I den = iadd(isq(b.re), isq(b.im));
    I num_re = iadd(imul(a.re, b.re), imul(a.im, b.im));
    I num_im = isub(imul(a.im, b.re), imul(a.re, b.im));
    CI r;
    r.re = idiv(num_re, den);
    r.im = idiv(num_im, den);
    return r;
}

static inline double cimag_ub(CI a) {
    /* Upper bound on |a| = sqrt(re^2 + im^2) under RC = +inf, zero hwsqrt. */
    I n2 = iadd(isq(a.re), isq(a.im));
    return rn_sqrt_up(n2.h);
}

static inline CI cihull(CI a, CI b) {
    CI r; r.re = ihull(a.re, b.re); r.im = ihull(a.im, b.im); return r;
}

static inline CI ciadd_rad(CI a, double r_re, double r_im) {
    CI r; r.re = iadd_rad(a.re, r_re); r.im = iadd_rad(a.im, r_im); return r;
}

/* ==================== Exact Outward Binary64-to-Decimal ==================== */
/* Converts exact IEEE-754 binary64 value to directed-rounded 17-digit decimal. */

static void rn_big_mul_u32(uint32_t *d, int *n, uint32_t mul) {
    uint64_t carry = 0u;
    int i;
    for (i = 0; i < *n; i++) {
        uint64_t v = (uint64_t)d[i] * (uint64_t)mul + carry;
        d[i] = (uint32_t)(v % 1000000000ULL);
        carry = v / 1000000000ULL;
    }
    while (carry > 0u) {
        d[(*n)++] = (uint32_t)(carry % 1000000000ULL);
        carry /= 1000000000ULL;
    }
}

static __attribute__((noinline)) void rn_format_outward_dec(double x, int want_ceil, char *buf, size_t cap) {
    uint64_t bits = 0u, exp_bits, mant;
    uint32_t d[140];
    char digs[1300];
    char sig_digs[20];
    int neg, e, nlimbs, shift10, ndigs, dec_exp, mag_ceil, has_rem, len, i, pos;
    const int SIG = 17;

    if (cap < 32u) return;
    if (x == 0.0) {
        snprintf(buf, cap, "0");
        return;
    }
    memcpy(&bits, &x, sizeof(bits));
    neg = (int)(bits >> 63);
    exp_bits = (bits >> 52) & 0x7ffu;
    mant = bits & ((1ULL << 52) - 1ULL);
    if (exp_bits == 0x7ffu) {
        g_rn_bad = 1;
        snprintf(buf, cap, "INVALID");
        return;
    }
    if (exp_bits == 0u) {
        e = 1 - 1023 - 52;
    } else {
        mant |= (1ULL << 52);
        e = (int)exp_bits - 1023 - 52;
    }

    mag_ceil = neg ? !want_ceil : want_ceil;

    d[0] = (uint32_t)(mant % 1000000000ULL);
    d[1] = (uint32_t)(mant / 1000000000ULL);
    nlimbs = (d[1] > 0u) ? 2 : 1;

    if (e >= 0) {
        int rem = e;
        while (rem >= 30) { rn_big_mul_u32(d, &nlimbs, 1073741824u); rem -= 30; }
        if (rem > 0) rn_big_mul_u32(d, &nlimbs, 1u << rem);
        shift10 = 0;
    } else {
        int rem = -e;
        while (rem >= 13) { rn_big_mul_u32(d, &nlimbs, 1220703125u); rem -= 13; }
        while (rem > 0) { rn_big_mul_u32(d, &nlimbs, 5u); rem--; }
        shift10 = e;
    }

    ndigs = 0;
    {
        char top[16];
        int k = snprintf(top, sizeof(top), "%u", d[nlimbs - 1]);
        for (i = 0; i < k; i++) digs[ndigs++] = top[i];
        for (i = nlimbs - 2; i >= 0; i--) {
            uint32_t v = d[i];
            int j;
            for (j = 8; j >= 0; j--) {
                digs[ndigs + j] = (char)('0' + (v % 10u));
                v /= 10u;
            }
            ndigs += 9;
        }
    }
    digs[ndigs] = '\0';
    dec_exp = ndigs - 1 + shift10;

    for (i = 0; i < SIG; i++) {
        sig_digs[i] = (i < ndigs) ? digs[i] : '0';
    }
    sig_digs[SIG] = '\0';

    has_rem = 0;
    for (i = SIG; i < ndigs; i++) {
        if (digs[i] != '0') { has_rem = 1; break; }
    }

    if (mag_ceil && has_rem) {
        int carry = 1;
        for (i = SIG - 1; i >= 0; i--) {
            int val = (sig_digs[i] - '0') + carry;
            if (val >= 10) {
                sig_digs[i] = (char)('0' + (val - 10));
                carry = 1;
            } else {
                sig_digs[i] = (char)('0' + val);
                carry = 0;
                break;
            }
        }
        if (carry) {
            sig_digs[0] = '1';
            for (i = 1; i < SIG; i++) sig_digs[i] = '0';
            dec_exp++;
        }
    }

    len = SIG;
    while (len > 1 && sig_digs[len - 1] == '0') len--;
    sig_digs[len] = '\0';

    pos = 0;
    if (neg && pos + 1 < (int)cap) buf[pos++] = '-';

    if (dec_exp >= -4 && dec_exp < SIG) {
        if (dec_exp < 0) {
            pos += snprintf(buf + pos, cap - (size_t)pos, "0.");
            for (i = 0; i < -dec_exp - 1 && pos + 1 < (int)cap; i++) buf[pos++] = '0';
            snprintf(buf + pos, cap - (size_t)pos, "%s", sig_digs);
        } else {
            for (i = 0; i <= dec_exp && pos + 1 < (int)cap; i++) {
                buf[pos++] = (i < len) ? sig_digs[i] : '0';
            }
            if (len > dec_exp + 1) {
                buf[pos++] = '.';
                snprintf(buf + pos, cap - (size_t)pos, "%s", sig_digs + dec_exp + 1);
            } else {
                buf[pos] = '\0';
            }
        }
    } else {
        buf[pos++] = sig_digs[0];
        if (len > 1) {
            buf[pos++] = '.';
            pos += snprintf(buf + pos, cap - (size_t)pos, "%s", sig_digs + 1);
        }
        snprintf(buf + pos, cap - (size_t)pos, "e%+03d", dec_exp);
    }
}

static void print_iv(const char *label, I v) {
    char slo[64], shi[64], hlo[64], hhi[64], srad[64];
    double lo = -v.n, hi = v.h;
    double rad;
    rn_set_round_up();
    rad = 0.5 * (v.h + v.n);
    rn_format_outward_dec(lo, 0, slo, sizeof(slo));
    rn_format_outward_dec(hi, 1, shi, sizeof(shi));
    rn_format_outward_dec(rad, 1, srad, sizeof(srad));
    rn_set_round_near();
    snprintf(hlo, sizeof(hlo), "%a", lo);
    snprintf(hhi, sizeof(hhi), "%a", hi);
    rn_set_round_up();
    printf("  %-22s = [%s, %s] ([%s, %s], rad=%s)\n", label, slo, shi, hlo, hhi, srad);
}

#endif /* RN_INTERVAL_H */

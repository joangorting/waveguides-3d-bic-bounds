#pragma once
#include "iv.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <vector>

namespace wg {

// 256-bit normalized floating-point midpoint-radius ball arithmetic (Ball256).
// Midpoint mantissa arithmetic uses exact 256-bit unsigned integer limbs (unsigned __int128);
// radius propagation, power-of-two scaling, and Iv conversions use hardware IEEE-754 double
// arithmetic under active FE_UPWARD with proved outward subnormal / underflow protection.
// Represents an exact real interval [m - r, m + r] where:
//   m = sgn * mant * 2^exp   (mant in [2^255, 2^256 - 1] if non-zero, 4 little-endian uint64_t limbs)
//   r >= 0 is a non-negative double upper bound on |x - m| (rounded UP under FE_UPWARD).
// Provides ~77 decimal digits of precision for reference basis inversion & quadrature tables.

// Guaranteed upper bound on x * 2^e for finite x >= 0 under active FE_UPWARD.
// Never underflows strictly positive values to 0.0 (floors at denorm_min() = 2^-1074).
static inline double ldexp_up(double x, int64_t e) {
    if (x == 0.0) return 0.0;
    if (!std::isfinite(x) || x < 0.0) return std::numeric_limits<double>::infinity();
    int xe = 0;
    double xf = std::frexp(x, &xe); // exact: x = xf * 2^xe, xf in [0.5, 1.0)
    int64_t te = (int64_t)xe + e;   // x * 2^e = xf * 2^te in [2^(te - 1), 2^te)
    if (te > 1024) return std::numeric_limits<double>::infinity();
    if (te <= -1074) return std::numeric_limits<double>::denorm_min();
    if (te >= -1021) return std::ldexp(xf, (int)te); // normal double: exact exponent shift
    // Subnormal range: -1073 <= te <= -1022.
    // (te + 1022) in [-51, 0], so a = xf * 2^(te + 1022) is an exact normal double.
    // Multiply by 2^-1022 in hardware under active FE_UPWARD (avoids libm subnormal ldexp rounding).
    double a = std::ldexp(xf, (int)(te + 1022));
    double r = a * 0x1p-1022;
    return (r > 0.0) ? r : std::numeric_limits<double>::denorm_min();
}

static inline double pow2_up(int64_t e) {
    return ldexp_up(1.0, e);
}

struct U256 {
    uint64_t w[4] = {0, 0, 0, 0}; // w[0] = LSB, w[3] = MSB
    inline bool is_zero() const { return (w[0] | w[1] | w[2] | w[3]) == 0; }
};

static inline int u256_cmp(const U256 &a, const U256 &b) {
    for (int i = 3; i >= 0; i--) {
        if (a.w[i] != b.w[i]) return (a.w[i] < b.w[i]) ? -1 : 1;
    }
    return 0;
}

static inline int u256_clz(const U256 &a) {
    for (int i = 3; i >= 0; i--) {
        if (a.w[i] != 0) return (3 - i) * 64 + __builtin_clzll(a.w[i]);
    }
    return 256;
}

static inline U256 u256_shl(const U256 &a, int s) {
    if (s <= 0) return a;
    if (s >= 256) return U256{};
    U256 r{};
    int ws = s / 64, bs = s % 64;
    for (int i = 3; i >= ws; i--) {
        uint64_t hi = a.w[i - ws] << bs;
        uint64_t lo = (bs > 0 && i - ws - 1 >= 0) ? (a.w[i - ws - 1] >> (64 - bs)) : 0;
        r.w[i] = hi | lo;
    }
    return r;
}

static inline U256 u256_shr(const U256 &a, int s, bool &sticky) {
    sticky = false;
    if (s <= 0) return a;
    if (s >= 256) { sticky = !a.is_zero(); return U256{}; }
    U256 r{};
    int ws = s / 64, bs = s % 64;
    for (int i = 0; i < ws; i++) if (a.w[i] != 0) sticky = true;
    if (bs > 0 && (a.w[ws] & ((uint64_t(1) << bs) - 1)) != 0) sticky = true;
    for (int i = 0; i + ws < 4; i++) {
        uint64_t lo = a.w[i + ws] >> bs;
        uint64_t hi = (bs > 0 && i + ws + 1 < 4) ? (a.w[i + ws + 1] << (64 - bs)) : 0;
        r.w[i] = lo | hi;
    }
    return r;
}

static inline uint64_t u256_add(const U256 &a, const U256 &b, U256 &out) {
    unsigned __int128 c = 0;
    for (int i = 0; i < 4; i++) {
        c += (unsigned __int128)a.w[i] + (unsigned __int128)b.w[i];
        out.w[i] = (uint64_t)c;
        c >>= 64;
    }
    return (uint64_t)c;
}

static inline void u256_sub(const U256 &a, const U256 &b, U256 &out) {
    // Assumes a >= b
    unsigned __int128 borrow = 0;
    for (int i = 0; i < 4; i++) {
        unsigned __int128 av = a.w[i];
        unsigned __int128 bv = (unsigned __int128)b.w[i] + borrow;
        if (av >= bv) { out.w[i] = (uint64_t)(av - bv); borrow = 0; }
        else { out.w[i] = (uint64_t)((((unsigned __int128)1 << 64) + av) - bv); borrow = 1; }
    }
}

struct Ball256 {
    U256 m{};
    int32_t exp = 0; // value of midpoint is sgn * m * 2^exp
    int8_t sgn = 0;  // -1, 0, +1
    double rad = 0.0; // guaranteed upper bound on |x - mid| (under FE_UPWARD!)

    static inline Ball256 zero() { return Ball256{}; }

    static inline Ball256 from_int(int64_t v) {
        if (v == 0) return zero();
        Ball256 r;
        r.sgn = (v > 0) ? 1 : -1;
        uint64_t av = (v > 0) ? (uint64_t)v : (uint64_t)(-(v + 1)) + 1;
        int lz = __builtin_clzll(av);
        r.m.w[3] = av << lz;
        r.exp = -(192 + lz);
        r.rad = 0.0;
        return r;
    }

    static inline Ball256 from_double(double d) {
        if (!std::isfinite(d)) { std::fprintf(stderr, "FATAL: Ball256::from_double non-finite\n"); std::exit(22); }
        if (d == 0.0) return zero();
        Ball256 r;
        r.sgn = (d > 0.0) ? 1 : -1;
        int e = 0;
        double f = std::frexp(std::fabs(d), &e); // f in [0.5, 1), |d| = f * 2^e
        uint64_t u = (uint64_t)(f * 18446744073709551616.0); // f * 2^64, exact since f has 53 bits!
        r.m.w[3] = u;
        r.exp = e - 256;
        r.rad = 0.0;
        return r;
    }

    inline double mag_upper() const {
        if (sgn == 0) return rad;
        // Exact |mid| = m * 2^exp < (w[3] + 1) * 2^(exp + 192).
        double top = (double)m.w[3] + 1.0; // >= m.w[3] + 1 under FE_UPWARD
        double mv = ldexp_up(top, (int64_t)exp + 192);
        return mv + rad; // rounded UP under FE_UPWARD
    }

    inline double mid_double() const {
        if (sgn == 0) return 0.0;
        double top = (double)m.w[3];
        double v = std::ldexp(top, exp + 192);
        return (sgn > 0) ? v : -v;
    }

    inline Iv to_iv() const {
        if (sgn == 0) return Iv{rad, rad};
        int64_t s_exp = (int64_t)exp + 256; // |mid| in [0.5 * 2^s_exp, 2^s_exp)
        if (s_exp > 1024) {
            double inf = std::numeric_limits<double>::infinity();
            return Iv{inf, inf};
        }
        if (s_exp < -1021) {
            // Subnormal or below-subnormal midpoint (|mid| < 2^-1022):
            // return guaranteed outward symmetric hull covering |mid| + rad.
            double u = mag_upper();
            return Iv{u, u};
        }
        // Normal range (-1021 <= s_exp <= 1024):
        // Exact decomposition m = hi53 * 2^203 + rem, hi53 in [2^52, 2^53 - 1], 0 <= rem < 2^203.
        // Both hi53 * 2^-53 and (hi53 + 1) * 2^-53 are exact 53-bit doubles in [0.5, 1.0],
        // and scaling by 2^s_exp >= 2^-1021 is an exact exponent shift in normal IEEE-754 range.
        uint64_t hi53 = m.w[3] >> 11;
        bool rem_nz = ((m.w[3] & 0x7FFULL) | m.w[2] | m.w[1] | m.w[0]) != 0;
        double lo_m = std::ldexp((double)hi53 * 0x1p-53, (int)s_exp);
        double hi_m = rem_nz ? std::ldexp((double)(hi53 + 1ULL) * 0x1p-53, (int)s_exp) : lo_m;
        Iv full_m = (sgn > 0) ? Iv::from_bounds(lo_m, hi_m) : Iv::from_bounds(-hi_m, -lo_m);
        return full_m + Iv{rad, rad};
    }
};

static inline Ball256 b256_neg(const Ball256 &a) {
    Ball256 r = a;
    r.sgn = (int8_t)(-r.sgn);
    return r;
}

static inline Ball256 b256_add(const Ball256 &a, const Ball256 &b) {
    if (a.sgn == 0) { Ball256 r = b; r.rad = r.rad + a.rad; return r; }
    if (b.sgn == 0) { Ball256 r = a; r.rad = r.rad + b.rad; return r; }
    // Order so |A| >= |B| (by exp, then m)
    const Ball256 *A = &a, *B = &b;
    if (a.exp < b.exp || (a.exp == b.exp && u256_cmp(a.m, b.m) < 0)) { A = &b; B = &a; }
    int64_t diff = (int64_t)A->exp - (int64_t)B->exp;
    double r_tot = A->rad + B->rad;
    if (diff >= 256) {
        Ball256 r = *A;
        r.rad = r_tot + B->mag_upper();
        return r;
    }
    bool sticky = false;
    U256 bm = u256_shr(B->m, (int)diff, sticky);
    double trunc_err = sticky ? pow2_up(A->exp) : 0.0;
    Ball256 res;
    res.exp = A->exp;
    res.sgn = A->sgn;
    if (A->sgn == B->sgn) {
        uint64_t carry = u256_add(A->m, bm, res.m);
        if (carry) {
            bool s2 = (res.m.w[0] & 1) != 0;
            bool dummy = false;
            res.m = u256_shr(res.m, 1, dummy);
            res.m.w[3] |= (uint64_t(1) << 63);
            res.exp += 1;
            if (s2) trunc_err = trunc_err + pow2_up((int64_t)res.exp - 1);
        }
    } else {
        u256_sub(A->m, bm, res.m);
        if (res.m.is_zero()) {
            res.sgn = 0; res.exp = 0;
        } else {
            int lz = u256_clz(res.m);
            res.m = u256_shl(res.m, lz);
            res.exp -= lz;
        }
    }
    res.rad = r_tot + trunc_err;
    return res;
}

static inline Ball256 b256_sub(const Ball256 &a, const Ball256 &b) {
    return b256_add(a, b256_neg(b));
}

static inline Ball256 b256_mul(const Ball256 &a, const Ball256 &b) {
    double r_prop = a.rad * b.mag_upper() + b.rad * a.mag_upper(); // conservative upper bound on |a*rb + b*ra + ra*rb|
    if (a.sgn == 0 || b.sgn == 0) {
        Ball256 z = Ball256::zero();
        z.rad = r_prop;
        return z;
    }
    // Full 4x4 -> 8 limb exact product
    uint64_t p[8] = {0,0,0,0,0,0,0,0};
    for (int i = 0; i < 4; i++) {
        unsigned __int128 c = 0;
        for (int j = 0; j < 4; j++) {
            c += (unsigned __int128)a.m.w[i] * (unsigned __int128)b.m.w[j] + p[i + j];
            p[i + j] = (uint64_t)c;
            c >>= 64;
        }
        p[i + 4] += (uint64_t)c;
    }
    // Product is in [2^510, 2^512 - 1], so MSB is bit 511 or 510!
    Ball256 res;
    res.sgn = (int8_t)(a.sgn * b.sgn);
    if (p[7] & (uint64_t(1) << 63)) {
        res.m.w[0] = p[4]; res.m.w[1] = p[5]; res.m.w[2] = p[6]; res.m.w[3] = p[7];
        res.exp = a.exp + b.exp + 256;
        bool lo_nz = (p[0] | p[1] | p[2] | p[3]) != 0;
        res.rad = r_prop + (lo_nz ? pow2_up(res.exp) : 0.0);
    } else {
        // Shift left by 1
        for (int i = 7; i >= 1; i--) p[i] = (p[i] << 1) | (p[i - 1] >> 63);
        p[0] <<= 1;
        res.m.w[0] = p[4]; res.m.w[1] = p[5]; res.m.w[2] = p[6]; res.m.w[3] = p[7];
        res.exp = a.exp + b.exp + 255;
        bool lo_nz = (p[0] | p[1] | p[2] | p[3]) != 0;
        res.rad = r_prop + (lo_nz ? pow2_up(res.exp) : 0.0);
    }
    return res;
}

static inline Ball256 b256_inv(const Ball256 &a) {
    if (a.sgn == 0) { std::fprintf(stderr, "FATAL: b256_inv(0)\n"); std::exit(20); }
    // Scale midpoint to [1, 2) for exponent-safe Newton-Raphson seed & refinement
    Ball256 am_unit = a;
    am_unit.rad = 0.0;
    int32_t exp_shift = am_unit.exp + 255;
    am_unit.exp = -255;
    Ball256 y = Ball256::from_double(1.0 / am_unit.mid_double());
    Ball256 two = Ball256::from_int(2);
    for (int it = 0; it < 4; it++) {
        Ball256 prod = b256_mul(am_unit, y);
        Ball256 diff = b256_sub(two, prod);
        y = b256_mul(y, diff);
        y.rad = 0.0; // midpoint refinement only
    }
    y.exp -= exp_shift;
    // Rigorously certify |1/a - y|!
    // Let e = 1 - a * y (WITH a's full radius!). If |e| < 0.5, then
    //   1/a = y / (1 - e) => |1/a - y| <= |y| * |e| / (1 - |e|)!
    Ball256 err = b256_sub(Ball256::from_int(1), b256_mul(a, y));
    double e_hi = err.mag_upper();
    if (!(e_hi < 0.5)) { std::fprintf(stderr, "FATAL: b256_inv certification failed e=%.3e\n", e_hi); std::exit(21); }
    double one_m = -((-1.0) + e_hi); // guaranteed lower bound on 1 - e_hi under FE_UPWARD
    y.rad = (y.mag_upper() * e_hi) / one_m;
    return y;
}

static inline Ball256 b256_div(const Ball256 &a, const Ball256 &b) {
    return b256_mul(a, b256_inv(b));
}

static inline Ball256 b256_pow(const Ball256 &x, int e) {
    if (e == 0) return Ball256::from_int(1);
    if (e == 1) return x;
    Ball256 r = Ball256::from_int(1), base = x;
    int k = e;
    while (k > 0) {
        if (k & 1) r = b256_mul(r, base);
        k >>= 1;
        if (k > 0) base = b256_mul(base, base);
    }
    return r;
}

// 256-bit Gauss-Legendre on [-1, 1] via Krawczyk interval Newton!
static inline void legendre_p_dp_256(int n, const Ball256 &x, Ball256 &p_out, Ball256 &dp_out) {
    Ball256 p0 = Ball256::from_int(1);
    Ball256 p1 = x;
    for (int k = 2; k <= n; k++) {
        Ball256 pk = b256_div(
            b256_sub(b256_mul(b256_mul(Ball256::from_int(2 * k - 1), x), p1),
                     b256_mul(Ball256::from_int(k - 1), p0)),
            Ball256::from_int(k));
        p0 = p1; p1 = pk;
    }
    p_out = p1;
    dp_out = b256_div(
        b256_mul(Ball256::from_int(n), b256_sub(b256_mul(x, p1), p0)),
        b256_sub(b256_mul(x, x), Ball256::from_int(1)));
}

static inline bool leggauss_256(int n, std::vector<Ball256> &xs, std::vector<Ball256> &ws) {
    if (n < 1) return false;
    xs.resize((size_t)n);
    ws.resize((size_t)n);
    Ball256 two = Ball256::from_int(2), one = Ball256::from_int(1);
    Ball256 wsum = Ball256::zero();
    for (int i = 0; i < n; i++) {
        double theta = 3.14159265358979323846 * (i + 0.75) / (n + 0.5);
        Ball256 x = Ball256::from_double(-std::cos(theta));
        for (int it = 0; it < 6; it++) {
            Ball256 p, dp;
            legendre_p_dp_256(n, x, p, dp);
            x = b256_sub(x, b256_div(p, dp));
            x.rad = 0.0;
        }
        // Interval Newton certification in ball [x - r, x + r]
        Ball256 pm, dpm;
        legendre_p_dp_256(n, x, pm, dpm);
        double r_est = b256_div(pm, dpm).mag_upper() * 8.0 + 1e-65;
        Ball256 xb = x; xb.rad = r_est;
        Ball256 pb, dpb;
        legendre_p_dp_256(n, xb, pb, dpb);
        Ball256 step = b256_div(pm, dpb);
        if (!(step.mag_upper() <= r_est)) return false;
        Ball256 x_enc = b256_sub(x, step);
        Iv xi = x_enc.to_iv();
        if (!xi.valid() || !(xi.lo() > -1.0 && xi.hi < 1.0)) return false;
        if (i > 0 && !(xs[(size_t)(i - 1)].to_iv().hi < xi.lo())) return false;
        Ball256 pe, dpe;
        legendre_p_dp_256(n, x_enc, pe, dpe);
        Ball256 w_enc = b256_div(two, b256_mul(b256_sub(one, b256_mul(x_enc, x_enc)), b256_mul(dpe, dpe)));
        Iv wi = w_enc.to_iv();
        if (!wi.valid() || !(wi.lo() > 0.0)) return false;
        xs[(size_t)i] = x_enc;
        ws[(size_t)i] = w_enc;
        wsum = b256_add(wsum, w_enc);
    }
    Iv wsum_iv = wsum.to_iv();
    if (!wsum_iv.valid() || !(wsum_iv.lo() <= 2.0 && wsum_iv.hi >= 2.0)) return false;
    return true;
}

// 256-bit Certified Matrix Inversion (Gauss-Jordan midpoint in 256-bit + Krawczyk Neumann certification!)
static inline bool invert_256_matrix(const std::vector<Ball256> &V, int n, std::vector<Ball256> &C_out) {
    // 1. Midpoint Gauss-Jordan in 256-bit (~77 digits!)
    std::vector<Ball256> A((size_t)n * (size_t)n);
    std::vector<Ball256> R((size_t)n * (size_t)n, Ball256::zero());
    for (int i = 0; i < n; i++) {
        R[(size_t)i * (size_t)n + (size_t)i] = Ball256::from_int(1);
        for (int j = 0; j < n; j++) {
            A[(size_t)i * (size_t)n + (size_t)j] = V[(size_t)i * (size_t)n + (size_t)j];
            A[(size_t)i * (size_t)n + (size_t)j].rad = 0.0;
        }
    }
    for (int col = 0; col < n; col++) {
        int piv = col;
        double best = std::fabs(A[(size_t)col * (size_t)n + (size_t)col].mid_double());
        for (int r = col + 1; r < n; r++) {
            double v = std::fabs(A[(size_t)r * (size_t)n + (size_t)col].mid_double());
            if (v > best) { best = v; piv = r; }
        }
        if (!(best > 0.0)) return false;
        if (piv != col) {
            for (int j = 0; j < n; j++) {
                std::swap(A[(size_t)col * (size_t)n + (size_t)j], A[(size_t)piv * (size_t)n + (size_t)j]);
                std::swap(R[(size_t)col * (size_t)n + (size_t)j], R[(size_t)piv * (size_t)n + (size_t)j]);
            }
        }
        Ball256 inv_p = b256_inv(A[(size_t)col * (size_t)n + (size_t)col]);
        inv_p.rad = 0.0;
        for (int j = 0; j < n; j++) {
            A[(size_t)col * (size_t)n + (size_t)j] = b256_mul(A[(size_t)col * (size_t)n + (size_t)j], inv_p);
            A[(size_t)col * (size_t)n + (size_t)j].rad = 0.0;
            R[(size_t)col * (size_t)n + (size_t)j] = b256_mul(R[(size_t)col * (size_t)n + (size_t)j], inv_p);
            R[(size_t)col * (size_t)n + (size_t)j].rad = 0.0;
        }
        for (int r = 0; r < n; r++) {
            if (r == col) continue;
            Ball256 f = A[(size_t)r * (size_t)n + (size_t)col];
            if (f.sgn == 0) continue;
            for (int j = 0; j < n; j++) {
                if (A[(size_t)col * (size_t)n + (size_t)j].sgn != 0) {
                    A[(size_t)r * (size_t)n + (size_t)j] = b256_sub(A[(size_t)r * (size_t)n + (size_t)j], b256_mul(f, A[(size_t)col * (size_t)n + (size_t)j]));
                    A[(size_t)r * (size_t)n + (size_t)j].rad = 0.0;
                }
                if (R[(size_t)col * (size_t)n + (size_t)j].sgn != 0) {
                    R[(size_t)r * (size_t)n + (size_t)j] = b256_sub(R[(size_t)r * (size_t)n + (size_t)j], b256_mul(f, R[(size_t)col * (size_t)n + (size_t)j]));
                    R[(size_t)r * (size_t)n + (size_t)j].rad = 0.0;
                }
            }
        }
    }
    // 2. Rigorously certify E = I - R * V in Ball256!
    std::vector<Ball256> E((size_t)n * (size_t)n);
    double normE = 0.0;
    for (int i = 0; i < n; i++) {
        double rsum = 0.0;
        for (int j = 0; j < n; j++) {
            Ball256 s = Ball256::zero();
            for (int k = 0; k < n; k++) {
                s = b256_add(s, b256_mul(R[(size_t)i * (size_t)n + (size_t)k], V[(size_t)k * (size_t)n + (size_t)j]));
            }
            Ball256 eij = b256_sub(i == j ? Ball256::from_int(1) : Ball256::zero(), s);
            E[(size_t)i * (size_t)n + (size_t)j] = eij;
            rsum = rsum + eij.mag_upper();
        }
        if (rsum > normE) normE = rsum;
    }
    if (!(normE < 0.25)) return false;
    double one_m = -((-1.0) + normE);
    double fac = normE / one_m;
    // Bound ||R||_inf (max row sum of |R|) -> ||V^{-1} - R||_inf <= fac * ||R||_inf!
    double normR = 0.0;
    for (int i = 0; i < n; i++) {
        double rs = 0.0;
        for (int j = 0; j < n; j++) rs = rs + R[(size_t)i * (size_t)n + (size_t)j].mag_upper();
        if (rs > normR) normR = rs;
    }
    double global_rad = fac * normR; // ~1e-55!!
    C_out.resize((size_t)n * (size_t)n);
    for (int i = 0; i < n * n; i++) {
        C_out[(size_t)i] = R[(size_t)i];
        C_out[(size_t)i].rad = C_out[(size_t)i].rad + global_rad;
    }
    return true;
}

} // namespace wg

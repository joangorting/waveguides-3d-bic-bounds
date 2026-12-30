#pragma once
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <string>

#pragma STDC FENV_ACCESS ON

namespace wg {

// Hardware FE_UPWARD interval arithmetic:
//   Iv{nlo, hi} represents the closed real interval [-nlo, hi].
//   With IEEE-754 rounding mode permanently set to FE_UPWARD (+infinity),
//   every arithmetic operation produces a guaranteed outward enclosure.
struct Iv {
    double nlo;
    double hi;

    static inline Iv exact(double x) { return Iv{-x, x}; }
    static inline Iv from_bounds(double lo, double hi) { return Iv{-lo, hi}; }
    inline double lo() const { return -nlo; }
    inline double mid() const { return 0.5 * (hi - nlo); }
    inline double rad() const { return 0.5 * (hi + nlo); }
    inline bool contains_zero() const { return (nlo >= 0.0) && (hi >= 0.0); }
    inline bool valid() const {
        return std::isfinite(nlo) && std::isfinite(hi) && ((-nlo) <= hi);
    }
};

static inline double fmax4(double a, double b, double c, double d) {
    double m1 = (a > b) ? a : b;
    double m2 = (c > d) ? c : d;
    return (m1 > m2) ? m1 : m2;
}

static inline Iv operator+(Iv x, Iv y) { return Iv{x.nlo + y.nlo, x.hi + y.hi}; }
static inline Iv operator-(Iv x, Iv y) { return Iv{x.nlo + y.hi, x.hi + y.nlo}; }
static inline Iv operator-(Iv x) { return Iv{x.hi, x.nlo}; }

static inline Iv operator*(Iv x, Iv y) {
    double a = -x.nlo, b = x.hi, c = -y.nlo, d = y.hi;
    Iv r;
    r.hi  = fmax4(x.nlo * y.nlo, a * d, b * c, b * d);
    r.nlo = fmax4(a * y.nlo, x.nlo * d, b * y.nlo, (-b) * d);
    return r;
}

static inline Iv iv_sqr(Iv x) {
    if (x.contains_zero()) {
        double m = (x.nlo > x.hi) ? x.nlo : x.hi;
        return Iv{0.0, m * m};
    }
    if (-x.nlo > 0.0) {
        double lo = -x.nlo;
        // lo^2 rounded down = -((-lo)*lo) under FE_UPWARD!
        double nlo = (-lo) * lo;
        return Iv{nlo, x.hi * x.hi};
    } else {
        // x.hi < 0
        double m_hi = -x.hi; // > 0, smallest magnitude
        double nlo = (-m_hi) * m_hi;
        return Iv{nlo, x.nlo * x.nlo};
    }
}

static inline Iv iv_inv(Iv y) {
    // Requires 0 not in y!
    if (y.contains_zero() || !y.valid()) {
        std::fprintf(stderr, "FATAL: iv_inv on interval containing zero\n");
        std::exit(10);
    }
    Iv r;
    r.hi  = 1.0 / (-y.nlo);
    r.nlo = (-1.0) / y.hi;
    return r;
}

static inline Iv operator/(Iv x, Iv y) { return x * iv_inv(y); }

static inline Iv iv_abs(Iv x) {
    if (x.contains_zero()) {
        double m = (x.nlo > x.hi) ? x.nlo : x.hi;
        return Iv{0.0, m};
    }
    if (-x.nlo > 0.0) return x;
    return Iv{x.hi, x.nlo};
}

static inline double iv_mag(Iv x) {
    return (x.nlo > x.hi) ? x.nlo : x.hi;
}

static inline Iv iv_hull(Iv x, Iv y) {
    return Iv{(x.nlo > y.nlo) ? x.nlo : y.nlo, (x.hi > y.hi) ? x.hi : y.hi};
}

// Guaranteed FE_UPWARD sqrt without assuming anything beyond monotonic IEEE sqrt
static inline Iv iv_sqrt(Iv x) {
    if (x.nlo > 0.0 || !x.valid()) {
        std::fprintf(stderr, "FATAL: iv_sqrt on negative interval [%.17e, %.17e]\n", -x.nlo, x.hi);
        std::exit(11);
    }
    double a = -x.nlo; // >= 0
    double b = x.hi;   // >= a
    // Upper bound of sqrt(b)
    double shi = std::sqrt(b);
    // Double-check shi^2 >= b (if not, bump up via nextafter)
    while ((-( (-shi) * shi )) < b) {
        shi = std::nextafter(shi, 1e300);
    }
    double nlo = 0.0;
    if (a > 0.0) {
        double sa = std::sqrt(a); // >= sqrt(a) under FE_UPWARD
        // Ensure sa >= sqrt(a)
        while ((-( (-sa) * sa )) < a) {
            sa = std::nextafter(sa, 1e300);
        }
        // Then a/sa <= sqrt(a), so (-a)/sa rounded UP >= -sqrt(a)
        double lo_cand = -((-a) / sa);
        // Verify lo_cand^2 (rounded UP) <= a
        while (lo_cand > 0.0 && (lo_cand * lo_cand) > a) {
            lo_cand = std::nextafter(lo_cand, 0.0);
        }
        nlo = -lo_cand;
    }
    return Iv{nlo, shi};
}

static inline Iv iv_pow(Iv x, int e) {
    if (e == 0) return Iv::exact(1.0);
    if (e == 1) return x;
    if (e == 2) return iv_sqr(x);
    Iv r = Iv::exact(1.0);
    Iv base = x;
    int k = e;
    while (k > 0) {
        if (k & 1) r = r * base;
        k >>= 1;
        if (k > 0) base = iv_sqr(base);
    }
    return r;
}

// Exact adjacent IEEE-754 doubles enclosing pi (verified against 169-bit arb.pi())
static inline Iv iv_pi() {
    return Iv::from_bounds(0x1.921fb54442d18p+1, 0x1.921fb54442d19p+1);
}

// Guaranteed FE_UPWARD exp(x) via argument halving + degree-14 Taylor + Lagrange remainder
static inline Iv iv_exp(Iv x) {
    if (!x.valid()) { std::fprintf(stderr, "FATAL: iv_exp invalid\n"); std::exit(12); }
    double m = iv_mag(x);
    int k = 0;
    double scale = 1.0;
    while (m > 0.25 * scale && k < 20) {
        scale *= 2.0;
        k++;
    }
    Iv t = x * Iv::exact(1.0 / scale); // |t| <= 0.25
    // Taylor sum_{j=0}^{14} t^j / j!
    // Remainder: |t|^{15} * exp(0.25) / 15! <= (0.25)^15 * 1.29 / 1.307e12 < 1e-21!
    // Compute rigorous bound for any |t| <= 0.5: e^{0.5} < 1.65, 15! = 1307674368000.0
    double tm = iv_mag(t);
    double rem_num = 1.65;
    for (int i = 0; i < 15; i++) rem_num = rem_num * tm;
    double rem = rem_num / 1307674368000.0; // rounded UP under FE_UPWARD!

    // Horner from j=14 down to 0
    Iv acc = Iv::exact(1.0);
    for (int j = 14; j >= 1; j--) {
        acc = Iv::exact(1.0) + (t * acc) / Iv::exact((double)j);
    }
    acc = acc + Iv{rem, rem};
    for (int i = 0; i < k; i++) {
        acc = iv_sqr(acc);
    }
    return acc;
}

static inline Iv iv_cosh(Iv x) {
    return (iv_exp(x) + iv_exp(-x)) * Iv::exact(0.5);
}

static inline Iv iv_sinh(Iv x) {
    return (iv_exp(x) - iv_exp(-x)) * Iv::exact(0.5);
}

// Range-reduced Taylor sin & cos (zero libm dependency!)
static inline void iv_sincos(Iv x, Iv &s_out, Iv &c_out) {
    if (!x.valid()) { std::fprintf(stderr, "FATAL: iv_sincos invalid\n"); std::exit(13); }
    Iv half_pi = iv_pi() * Iv::exact(0.5);
    double mid = x.mid();
    int64_t q = (int64_t)std::llround(mid / 1.5707963267948966);
    Iv t = x - Iv::exact((double)q) * half_pi;
    // If interval is wide (|t| > 2.0), fall back safely to [-1, 1]
    double tm = iv_mag(t);
    if (tm > 2.0) {
        s_out = Iv{1.0, 1.0};
        c_out = Iv{1.0, 1.0};
        return;
    }
    // Degree-18 Taylor for cos, degree-19 Taylor for sin
    // Remainder: |t|^{20}/20! (cos) and |t|^{21}/21! (sin); 20! = 2432902008176640000.0
    double p20 = 1.0;
    for (int i = 0; i < 20; i++) p20 = p20 * tm;
    double rem_c = p20 / 2432902008176640000.0;
    double rem_s = (p20 * tm) / 51090942171709440000.0;

    Iv t2 = iv_sqr(t);
    Iv cv = Iv::exact(1.0);
    for (int k = 9; k >= 1; k--) {
        double denom = (double)(2 * k - 1) * (double)(2 * k);
        cv = Iv::exact(1.0) - (t2 * cv) / Iv::exact(denom);
    }
    cv = cv + Iv{rem_c, rem_c};

    Iv sv = Iv::exact(1.0);
    for (int k = 9; k >= 1; k--) {
        double denom = (double)(2 * k) * (double)(2 * k + 1);
        sv = Iv::exact(1.0) - (t2 * sv) / Iv::exact(denom);
    }
    sv = t * sv + Iv{rem_s, rem_s};

    // Clamp to [-1, 1]
    auto clamp1 = [](Iv v) {
        return Iv{(v.nlo > 1.0) ? 1.0 : v.nlo, (v.hi > 1.0) ? 1.0 : v.hi};
    };
    sv = clamp1(sv);
    cv = clamp1(cv);

    int quad = (int)((q % 4 + 4) % 4);
    if (quad == 0)      { s_out =  sv; c_out =  cv; }
    else if (quad == 1) { s_out =  cv; c_out = -sv; }
    else if (quad == 2) { s_out = -sv; c_out = -cv; }
    else                { s_out = -cv; c_out =  sv; }
}

static inline Iv iv_sin(Iv x) { Iv s, c; iv_sincos(x, s, c); return s; }
static inline Iv iv_cos(Iv x) { Iv s, c; iv_sincos(x, s, c); return c; }

// Complex interval arithmetic: Civ = re + i * im
struct Civ {
    Iv re;
    Iv im;
    static inline Civ real(Iv x) { return Civ{x, Iv::exact(0.0)}; }
    static inline Civ exact(double x) { return Civ{Iv::exact(x), Iv::exact(0.0)}; }
};

static inline Civ operator+(Civ a, Civ b) { return Civ{a.re + b.re, a.im + b.im}; }
static inline Civ operator-(Civ a, Civ b) { return Civ{a.re - b.re, a.im - b.im}; }
static inline Civ operator-(Civ a) { return Civ{-a.re, -a.im}; }
static inline Civ operator*(Civ a, Civ b) {
    return Civ{a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re};
}
static inline Civ operator*(Iv s, Civ a) { return Civ{s * a.re, s * a.im}; }
static inline Civ operator*(Civ a, Iv s) { return Civ{a.re * s, a.im * s}; }

static inline Civ civ_pow(Civ z, int e) {
    if (e == 0) return Civ::exact(1.0);
    if (e == 1) return z;
    Civ r = Civ::exact(1.0);
    Civ b = z;
    int k = e;
    while (k > 0) {
        if (k & 1) r = r * b;
        k >>= 1;
        if (k > 0) b = b * b;
    }
    return r;
}

static inline double civ_abs_upper(Civ z) {
    Iv n2 = iv_sqr(z.re) + iv_sqr(z.im);
    return iv_sqrt(n2).hi;
}

static inline void civ_sincos(Civ z, Civ &s_out, Civ &c_out) {
    Iv sx, cx;
    iv_sincos(z.re, sx, cx);
    Iv shy = iv_sinh(z.im);
    Iv chy = iv_cosh(z.im);
    s_out = Civ{sx * chy,  cx * shy};
    c_out = Civ{cx * chy, -(sx * shy)};
}

// Mandatory hardware FE_UPWARD self-test!
static inline bool verify_fe_upward() {
    if (std::fesetround(FE_UPWARD) != 0) return false;
    if (std::fegetround() != FE_UPWARD) return false;
    volatile double one = 1.0, eps = 1e-17, three = 3.0;
    volatile double up1 = one + eps;
    volatile double up2 = (-one) + (-eps);
    volatile double up3 = one / three;
    volatile double up4 = (-one) / three;
    if (!(up1 > 1.0)) return false;
    if (!(up2 == -1.0)) return false;
    if (!(up3 * 3.0 > 1.0)) return false;
    if (!((-up4) * 3.0 <= 1.0)) return false;
    return true;
}

// Outward decimal formatting helpers under active FE_UPWARD (never changes rounding mode).
// Under FE_UPWARD, snprintf("%.*f", prec, x) rounds toward +inf (upper bound),
// while snprintf("%.*f", prec, -x) rounds -x toward +inf, so negating its sign gives floor (lower bound).
static inline std::string fmt_up(double x, int prec) {
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.*f", prec, x);
    return std::string(buf);
}

static inline std::string fmt_down(double x, int prec) {
    char buf[64];
    if (x == 0.0) {
        std::snprintf(buf, sizeof(buf), "%.*f", prec, 0.0);
        return std::string(buf);
    }
    std::snprintf(buf, sizeof(buf), "%.*f", prec, -x);
    if (x > 0.0) {
        return (buf[0] == '-') ? std::string(buf + 1) : std::string(buf);
    } else {
        return std::string("-") + std::string(buf);
    }
}

} // namespace wg

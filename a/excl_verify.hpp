#pragma once
#include "iv.hpp"
#include <cctype>
#include <cstdint>
#include <cstdio>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace wg {

struct ClaimExcl {
    std::string tag;
    std::string target_bic;
    std::string sector;
    std::vector<Iv> betas;
    std::vector<int> trial_k;
    Iv mu2_lb_pi2;
    Iv rq_ub_pi2;
};

struct ExclResult {
    double mu1_lo;
    double mu2_lo;
    double rq_hi;
    double margin_mu2_lo;
    double margin_rq_lo;
};

// Exact decimal-to-interval parser under FE_UPWARD:
// Parses non-negative decimal strings like "0", "1.77", "6.892554" as num / 10^frac
// using exact integer-in-double division so the resulting Iv is guaranteed outward-rounded.
static inline bool parse_decimal_iv(const std::string &s, Iv &out) {
    if (s.empty()) return false;
    uint64_t num = 0;
    int frac = 0;
    bool seen_dot = false;
    bool seen_digit = false;
    int total_digits = 0;
    for (char ch : s) {
        if (ch == '.') {
            if (seen_dot) return false;
            seen_dot = true;
        } else if (ch >= '0' && ch <= '9') {
            seen_digit = true;
            ++total_digits;
            if (total_digits > 15) return false; // keeps num < 10^15 < 2^53 exact
            num = num * 10ULL + static_cast<uint64_t>(ch - '0');
            if (seen_dot) ++frac;
        } else {
            return false;
        }
    }
    if (!seen_digit) return false;
    uint64_t den = 1;
    for (int i = 0; i < frac; ++i) den *= 10ULL;
    uint64_t a = num, b = den;
    while (b != 0ULL) {
        uint64_t t = a % b;
        a = b;
        b = t;
    }
    if (a > 1ULL) {
        num /= a;
        den /= a;
    }
    if (den == 1ULL) {
        out = Iv::exact(static_cast<double>(num));
    } else {
        out = Iv::exact(static_cast<double>(num)) / Iv::exact(static_cast<double>(den));
    }
    return out.valid() && out.lo() >= 0.0;
}

static inline bool parse_csv_decimals(const std::string &csv, int dim, std::vector<Iv> &out) {
    out.clear();
    std::istringstream ss(csv);
    std::string tok;
    while (std::getline(ss, tok, ',')) {
        Iv v{};
        if (!parse_decimal_iv(tok, v)) return false;
        out.push_back(v);
    }
    if (!csv.empty() && csv.back() == ',') return false;
    return static_cast<int>(out.size()) == dim;
}

static inline bool parse_csv_posints(const std::string &csv, int dim, std::vector<int> &out) {
    out.clear();
    std::istringstream ss(csv);
    std::string tok;
    while (std::getline(ss, tok, ',')) {
        if (tok.empty()) return false;
        int val = 0;
        for (char ch : tok) {
            if (ch < '0' || ch > '9') return false;
            if (val > 10000) return false;
            val = val * 10 + (ch - '0');
        }
        if (val <= 0) return false;
        out.push_back(val);
    }
    if (!csv.empty() && csv.back() == ',') return false;
    return static_cast<int>(out.size()) == dim;
}

// Compute the exact minimum closed transverse eigenvalue (in units of pi^2) on arm j
// for reflection sector parity string `sector` (length d in {2,3}), and verify that no
// transverse threshold falls inside [lam_lo, lam_hi].
static inline bool arm_closed_threshold_pi2(const std::string &sector, int arm_j,
                                            Iv lam_enc, int &nu_closed_out) {
    const int d = static_cast<int>(sector.size());
    std::vector<int> tr_axes;
    for (int l = 0; l < d; ++l) {
        if (l != arm_j) tr_axes.push_back(l);
    }
    auto eig1d = [&](int axis, int m) -> int {
        int k = (sector[axis] == '+') ? (2 * m - 1) : (2 * m);
        return k * k;
    };
    int best_closed = 1000000;
    if (d == 2) {
        for (int m1 = 1; m1 <= 8; ++m1) {
            int nu = eig1d(tr_axes[0], m1);
            if (static_cast<double>(nu) > lam_enc.hi) {
                if (nu < best_closed) best_closed = nu;
            } else if (!(static_cast<double>(nu) < lam_enc.lo())) {
                return false; // threshold inside or touching enclosure
            }
        }
    } else if (d == 3) {
        for (int m1 = 1; m1 <= 8; ++m1) {
            int e1 = eig1d(tr_axes[0], m1);
            for (int m2 = 1; m2 <= 8; ++m2) {
                int nu = e1 + eig1d(tr_axes[1], m2);
                if (static_cast<double>(nu) > lam_enc.hi) {
                    if (nu < best_closed) best_closed = nu;
                } else if (!(static_cast<double>(nu) < lam_enc.lo())) {
                    return false;
                }
            }
        }
    } else {
        return false;
    }
    if (best_closed >= 1000000) return false;
    nu_closed_out = best_closed;
    return true;
}

// Evaluate F(xi) = xi * tan((pi/2)*(xi - b0)) for xi in (b0, b0 + 1).
// For parity '+' with b0 = 2*mode_idx, F(xi) = xi * tan(pi/2 * xi).
// For parity '-' with b0 = 2*mode_idx + 1, F(xi) = -xi * cot(pi/2 * xi).
// In both cases F is strictly increasing from 0 to +infinity on (b0, b0 + 1).
static inline bool eval_robin_secular(double xi, int b0, Iv &out) {
    if (!(xi > static_cast<double>(b0) && xi < static_cast<double>(b0 + 1))) return false;
    Iv xi_iv = Iv::exact(xi);
    Iv delta = xi_iv - Iv::exact(static_cast<double>(b0));
    if (!(delta.lo() > 0.0 && delta.hi < 1.0)) return false;
    Iv u = (Iv::exact(0.5) * iv_pi()) * delta;
    Iv sv, cv;
    iv_sincos(u, sv, cv);
    if (!(sv.lo() > 0.0 && cv.lo() > 0.0)) return false;
    out = xi_iv * (sv / cv);
    return out.valid();
}

// Rigorous FE_UPWARD enclosure of the (mode_idx + 1)-th 1D Robin eigenvalue theta/pi^2
// on (0, 1/2) with Neumann ('+') or Dirichlet ('-') at 0 and y'(1/2) + beta*pi*y(1/2) = 0.
static inline bool robin_1d_eig_pi2(char parity, Iv beta, int mode_idx, Iv &theta_out) {
    if (!(parity == '+' || parity == '-')) return false;
    if (!(mode_idx == 0 || mode_idx == 1)) return false;
    if (!beta.valid() || beta.lo() < 0.0) return false;

    const int b0 = (parity == '+') ? (2 * mode_idx) : (2 * mode_idx + 1);
    if (beta.hi == 0.0) {
        double k = static_cast<double>(b0);
        theta_out = Iv::exact(k * k);
        return true;
    }

    // Lower bound at beta.lo() (monotonicity in beta >= 0)
    double xi_lo = static_cast<double>(b0);
    if (beta.lo() > 0.0) {
        double a = static_cast<double>(b0) + 1e-12;
        double b = static_cast<double>(b0 + 1) - 1e-12;
        for (int it = 0; it < 55; ++it) {
            double mid = 0.5 * (a + b);
            if (!(mid > a && mid < b)) break;
            Iv fmid{};
            if (!eval_robin_secular(mid, b0, fmid)) return false;
            if (fmid.hi <= beta.lo()) {
                a = mid;
            } else {
                b = mid;
            }
        }
        Iv fa{};
        if (!eval_robin_secular(a, b0, fa)) return false;
        if (!(fa.hi <= beta.lo())) return false;
        xi_lo = a;
    }

    // Upper bound at beta.hi
    double a2 = static_cast<double>(b0) + 1e-12;
    double b2 = static_cast<double>(b0 + 1) - 1e-12;
    for (int it = 0; it < 55; ++it) {
        double mid = 0.5 * (a2 + b2);
        if (!(mid > a2 && mid < b2)) break;
        Iv fmid{};
        if (!eval_robin_secular(mid, b0, fmid)) return false;
        if (fmid.lo() >= beta.hi) {
            b2 = mid;
        } else {
            a2 = mid;
        }
    }
    Iv fb{};
    if (!eval_robin_secular(b2, b0, fb)) return false;
    if (!(fb.lo() >= beta.hi)) return false;
    double xi_hi = b2;

    if (!(xi_lo <= xi_hi)) return false;
    Iv xi_iv = Iv::from_bounds(xi_lo, xi_hi);
    theta_out = iv_sqr(xi_iv);
    return theta_out.valid();
}

static inline bool verify_one_excl(const ClaimExcl &ex, Iv lam_enc, ExclResult &res) {
    const int d = static_cast<int>(ex.sector.size());
    if (!(d == 2 || d == 3)) return false;
    if (static_cast<int>(ex.betas.size()) != d || static_cast<int>(ex.trial_k.size()) != d) {
        return false;
    }
    for (char c : ex.sector) {
        if (c != '+' && c != '-') return false;
    }

    // 1. Validate closed-channel Robin parameters beta_j^2 <= nu_j^closed/pi^2 - lam_hi/pi^2
    for (int j = 0; j < d; ++j) {
        if (!ex.betas[j].valid() || ex.betas[j].lo() < 0.0) return false;
        int nu_closed = 0;
        if (!arm_closed_threshold_pi2(ex.sector, j, lam_enc, nu_closed)) return false;
        if (ex.betas[j].hi > 0.0) {
            Iv b2 = iv_sqr(ex.betas[j]);
            Iv gap = Iv::exact(static_cast<double>(nu_closed)) - Iv::exact(lam_enc.hi);
            if (!(b2.hi < gap.lo())) {
                std::fprintf(stderr, "FAIL: excl %s arm %d beta^2 >= nu_closed - lam_hi\n",
                             ex.tag.c_str(), j);
                return false;
            }
        }
    }

    // 2. Compute separable 1D Robin eigenvalues theta_{j,1}, theta_{j,2} and exact mu_1, mu_2
    Iv th1[3], th2[3];
    for (int j = 0; j < d; ++j) {
        if (!robin_1d_eig_pi2(ex.sector[j], ex.betas[j], 0, th1[j])) return false;
        if (!robin_1d_eig_pi2(ex.sector[j], ex.betas[j], 1, th2[j])) return false;
        if (!(th1[j].hi < th2[j].lo())) return false;
    }
    Iv mu1 = (d == 2) ? (th1[0] + th1[1]) : (th1[0] + th1[1] + th1[2]);
    double mu2_lo = 1e300;
    for (int r = 0; r < d; ++r) {
        Iv cand = th2[r];
        for (int j = 0; j < d; ++j) {
            if (j != r) cand = cand + th1[j];
        }
        if (cand.lo() < mu2_lo) mu2_lo = cand.lo();
    }

    // Strict check: certified mu2_lo >= claimed mu2_lb_pi2 > lam_hi
    if (!(mu2_lo >= ex.mu2_lb_pi2.hi)) {
        std::fprintf(stderr, "FAIL: excl %s mu2_lo=%s < claimed %s\n",
                     ex.tag.c_str(), fmt_down(mu2_lo, 8).c_str(),
                     fmt_up(ex.mu2_lb_pi2.hi, 8).c_str());
        return false;
    }
    Iv margin_mu2 = Iv::exact(mu2_lo) - Iv::exact(lam_enc.hi);
    if (!(ex.mu2_lb_pi2.lo() > lam_enc.hi && margin_mu2.lo() > 0.0)) {
        std::fprintf(stderr, "FAIL: excl %s mu2 does not exceed lam_hi\n", ex.tag.c_str());
        return false;
    }

    // 3. Validate explicit negative-direction trial phi(x) = prod_j f_j(x_j)
    int nonzero_face = -1;
    int nonzero_cnt = 0;
    int k_sum_sq = 0;
    for (int j = 0; j < d; ++j) {
        int kj = ex.trial_k[j];
        if (kj <= 0) return false;
        k_sum_sq += kj * kj;
        bool vanishes = (ex.sector[j] == '+') ? ((kj % 2) == 1) : ((kj % 2) == 0);
        if (!vanishes) {
            nonzero_face = j;
            ++nonzero_cnt;
        }
    }
    if (nonzero_cnt > 1) {
        std::fprintf(stderr, "FAIL: excl %s trial nonzero on %d junction faces (>1)\n",
                     ex.tag.c_str(), nonzero_cnt);
        return false;
    }
    Iv rq_iv = Iv::exact(static_cast<double>(k_sum_sq));
    if (nonzero_cnt == 1) {
        // Transverse channel on face nonzero_face must be strictly OPEN below lam_lo
        int nu_tr = k_sum_sq - ex.trial_k[nonzero_face] * ex.trial_k[nonzero_face];
        if (!(static_cast<double>(nu_tr) < lam_enc.lo())) {
            std::fprintf(stderr, "FAIL: excl %s trial trace on face %d is not open (nu_tr=%d >= lam_lo)\n",
                         ex.tag.c_str(), nonzero_face, nu_tr);
            return false;
        }
        // Add exact Robin boundary contribution 4*beta_{j*} / pi (in units of pi^2)
        if (ex.betas[nonzero_face].hi > 0.0) {
            rq_iv = rq_iv + (Iv::exact(4.0) * ex.betas[nonzero_face]) / iv_pi();
        }
    }

    // Strict check: certified rq_hi <= claimed rq_ub_pi2 < lam_lo
    if (!(rq_iv.hi <= ex.rq_ub_pi2.lo())) {
        std::fprintf(stderr, "FAIL: excl %s rq_hi=%s > claimed %s\n",
                     ex.tag.c_str(), fmt_up(rq_iv.hi, 8).c_str(),
                     fmt_down(ex.rq_ub_pi2.lo(), 8).c_str());
        return false;
    }
    Iv margin_rq = Iv::exact(lam_enc.lo()) - Iv::exact(rq_iv.hi);
    if (!(ex.rq_ub_pi2.hi < lam_enc.lo() && margin_rq.lo() > 0.0)) {
        std::fprintf(stderr, "FAIL: excl %s rq is not strictly below lam_lo\n", ex.tag.c_str());
        return false;
    }

    res.mu1_lo = mu1.lo();
    res.mu2_lo = mu2_lo;
    res.rq_hi = rq_iv.hi;
    res.margin_mu2_lo = margin_mu2.lo();
    res.margin_rq_lo = margin_rq.lo();
    return true;
}

static inline bool verify_all_excl(const std::map<std::string, ClaimExcl> &excl_claims,
                                   const std::map<std::string, Iv> &bic_enclosures,
                                   double cr_3d_mmm_lb1_lo) {
    struct Required {
        const char *tag;
        const char *target;
        const char *sector;
    };
    static const Required kReq[7] = {
        {"2d_b2_excl_pp",   "2d_b2",  "++"},
        {"2d_b2_excl_mp",   "2d_b2",  "-+"},
        {"3d_t2g_excl_ppp", "3d_t2g", "+++"},
        {"3d_t2g_excl_mpp", "3d_t2g", "-++"},
        {"3d_a2u_excl_ppp", "3d_a2u", "+++"},
        {"3d_a2u_excl_mpp", "3d_a2u", "-++"},
        {"3d_a2u_excl_pmm", "3d_a2u", "+--"},
    };
    if (excl_claims.size() != 7) {
        std::fprintf(stderr, "FAIL: expected exactly 7 excl claims, got %zu\n", excl_claims.size());
        return false;
    }
    // Check 3D --- exclusion at T_2g via CR rough lower bound 3d_mmm_lb1 > lam_hi(3d_t2g)
    auto it_t2g = bic_enclosures.find("3d_t2g");
    if (it_t2g == bic_enclosures.end() || !(cr_3d_mmm_lb1_lo > it_t2g->second.hi)) {
        std::fprintf(stderr, "FAIL: 3d_mmm_lb1 does not exclude --- at 3d_t2g\n");
        return false;
    }
    for (const auto &req : kReq) {
        auto it = excl_claims.find(req.tag);
        if (it == excl_claims.end()) {
            std::fprintf(stderr, "FAIL: missing required excl claim %s\n", req.tag);
            return false;
        }
        const auto &ex = it->second;
        if (ex.target_bic != req.target || ex.sector != req.sector) {
            std::fprintf(stderr, "FAIL: excl %s target/sector mismatch\n", req.tag);
            return false;
        }
        auto it_enc = bic_enclosures.find(ex.target_bic);
        if (it_enc == bic_enclosures.end()) {
            std::fprintf(stderr, "FAIL: missing BIC enclosure %s\n", ex.target_bic.c_str());
            return false;
        }
        ExclResult er{};
        if (!verify_one_excl(ex, it_enc->second, er)) return false;
        std::printf("EXCL_A %-16s target=%-6s sec=%-3s mu1_lo=%s mu2_lo=%s > %s (m=%s) rq_hi=%s < %s\n",
                    ex.tag.c_str(), ex.target_bic.c_str(), ex.sector.c_str(),
                    fmt_down(er.mu1_lo, 6).c_str(), fmt_down(er.mu2_lo, 6).c_str(),
                    fmt_up(it_enc->second.hi, 6).c_str(), fmt_down(er.margin_mu2_lo, 6).c_str(),
                    fmt_up(er.rq_hi, 6).c_str(), fmt_down(it_enc->second.lo(), 6).c_str());
    }
    return true;
}

} // namespace wg

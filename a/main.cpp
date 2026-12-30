#include "iv.hpp"
#include "cr_verify.hpp"
#include "hdiv_verify.hpp"
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>

struct ClaimEnc {
    double lb_pi2;
    double ub_pi2;
    double lb_raw;
    double ub_raw;
};

struct ClaimCr {
    int exp_neg;
    double lb_pi2;
};

static bool load_claims(const std::string &path,
                        std::map<std::string, ClaimCr> &cr_claims,
                        std::map<std::string, ClaimEnc> &enc_claims) {
    static const std::set<std::string> kEncKeys = {"2d_a1", "2d_b2", "3d_a1g", "3d_t2g", "3d_a2u"};
    std::ifstream in(path);
    if (!in) return false;
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream ss(line);
        std::string kind, key, extra;
        if (!(ss >> kind >> key)) return false;
        if (cr_claims.count(key) || enc_claims.count(key)) {
            std::fprintf(stderr, "FAIL: duplicate claim key %s\n", key.c_str());
            return false;
        }
        if (kind == "cr") {
            int neg = 0;
            double lb = 0.0;
            if (!(ss >> neg >> lb) || (ss >> extra)) return false;
            if (neg < 0 || !std::isfinite(lb) || !(lb > 0.0)) return false;
            cr_claims[key] = ClaimCr{neg, lb};
        } else if (kind == "enc" || kind == "lbend") {
            if (kind == "lbend" && key != "2d_lbend") return false;
            if (kind == "enc" && !kEncKeys.count(key)) return false;
            double lb_p = 0.0, ub_p = 0.0, lb_r = 0.0, ub_r = 0.0;
            if (!(ss >> lb_p >> ub_p >> lb_r >> ub_r) || (ss >> extra)) return false;
            if (!std::isfinite(lb_p) || !std::isfinite(ub_p) || !std::isfinite(lb_r) || !std::isfinite(ub_r)) return false;
            if (!(lb_p < ub_p && lb_r < ub_r)) return false;
            // Under FE_UPWARD, parsed doubles may round up by <=1 ULP:
            // lb rounds up (stricter); nudge ub down by 1 ULP so ub check is also strictly conservative.
            ub_p = std::nextafter(ub_p, -INFINITY);
            ub_r = std::nextafter(ub_r, -INFINITY);
            enc_claims[key] = ClaimEnc{lb_p, ub_p, lb_r, ub_r};
        } else {
            return false;
        }
    }
    return true;
}

int main(int argc, char **argv) {
    if (!wg::verify_fe_upward()) {
        std::fprintf(stderr, "FATAL: FE_UPWARD hardware rounding self-test failed\n");
        return 3;
    }
    if (argc < 3) {
        std::fprintf(stderr, "Usage: %s <witness_dir> <claims.tsv|--print-only> [only_enc_file]\n", argv[0]);
        return 2;
    }
    std::string wdir = argv[1];
    std::string claims_arg = argv[2];
    bool check_claims = (claims_arg != "--print-only");

    std::map<std::string, ClaimCr> cr_claims;
    std::map<std::string, ClaimEnc> enc_claims;
    if (check_claims) {
        if (!load_claims(claims_arg, cr_claims, enc_claims)) {
            std::fprintf(stderr, "FAIL: cannot parse claims file %s\n", claims_arg.c_str());
            return 2;
        }
        if (cr_claims.size() != 12 || enc_claims.size() != 6) {
            std::fprintf(stderr, "FAIL: expected 12 CR and 6 enclosure claims\n");
            return 1;
        }
    }

    std::map<std::string, wg::CrResult> cr_res;
    if (!wg::verify_all_cr(wdir + "/cr_perm.bin", cr_res)) {
        std::fprintf(stderr, "FAIL: CR sector verification failed\n");
        return 1;
    }
    if (check_claims) {
        for (const auto &[k, cl] : cr_claims) {
            auto it = cr_res.find(k);
            if (it == cr_res.end()) {
                std::fprintf(stderr, "FAIL: missing CR result for %s\n", k.c_str());
                return 1;
            }
            if (it->second.n_neg != cl.exp_neg || !(it->second.lb_pi2_lo >= cl.lb_pi2)) {
                std::fprintf(stderr, "FAIL: CR claim mismatch for %s: got neg=%d lb=%s, claimed neg=%d lb=%s\n",
                             k.c_str(), it->second.n_neg, wg::fmt_down(it->second.lb_pi2_lo, 8).c_str(),
                             cl.exp_neg, wg::fmt_down(cl.lb_pi2, 8).c_str());
                return 1;
            }
        }
    }

    if (argc == 4) {
        std::string single = argv[3];
        if (single == "cr_only") {
            if (std::fegetround() != FE_UPWARD) return 3;
            std::printf("PASS_A cr_only\n");
            return 0;
        }
        wg::EncResult er;
        if (!wg::verify_enc_file(single, cr_res, er)) {
            std::fprintf(stderr, "FAIL: single enclosure verification failed for %s\n", single.c_str());
            return 1;
        }
        const char *names[5] = {"2d_a1", "2d_b2", "3d_a1g", "3d_t2g", "3d_a2u"};
        if (check_claims) {
            const auto &cl = enc_claims.at(names[er.case_id]);
            wg::Iv pi2 = wg::iv_sqr(wg::iv_pi());
            double raw_lo = (wg::Iv::exact(er.lb_pi2) * pi2).lo();
            double raw_hi = (wg::Iv::exact(er.ub_pi2) * pi2).hi;
            if (!(cl.lb_pi2 <= er.lb_pi2 && er.ub_pi2 <= cl.ub_pi2 &&
                  cl.lb_raw <= raw_lo && raw_hi <= cl.ub_raw)) {
                std::fprintf(stderr, "FAIL: enclosure %s outside claims!\n", names[er.case_id]);
                return 1;
            }
        }
        if (std::fegetround() != FE_UPWARD) return 3;
        std::printf("PASS_A single %s [%s, %s]*pi^2 rel_w=%.3e\n",
                    names[er.case_id], wg::fmt_down(er.lb_pi2, 10).c_str(),
                    wg::fmt_up(er.ub_pi2, 10).c_str(), er.rel_w);
        return 0;
    }

    if (check_claims && (cr_claims.size() != 12 || enc_claims.size() != 6)) {
        std::fprintf(stderr, "FAIL: expected 12 CR and 6 enclosure claims\n");
        return 1;
    }
    const std::pair<std::string, std::string> cases[5] = {
        {"2d_a1",  "enc_2d_a1.bin"},
        {"2d_b2",  "enc_2d_b2.bin"},
        {"3d_a1g", "enc_3d_a1g.bin"},
        {"3d_t2g", "enc_3d_t2g.bin"},
        {"3d_a2u", "enc_3d_a2u.bin"},
    };
    wg::Iv pi2 = wg::iv_sqr(wg::iv_pi());
    wg::EncResult b2_res{};
    for (int i = 0; i < 5; i++) {
        wg::EncResult er;
        if (!wg::verify_enc_file(wdir + "/" + cases[i].second, cr_res, er)) {
            std::fprintf(stderr, "FAIL: enclosure verification failed for %s\n", cases[i].first.c_str());
            return 1;
        }
        if (er.case_id != i) {
            std::fprintf(stderr, "FAIL: unexpected case_id %d for %s\n", er.case_id, cases[i].first.c_str());
            return 1;
        }
        if (i == 1) b2_res = er;
        double raw_lo = (wg::Iv::exact(er.lb_pi2) * pi2).lo();
        double raw_hi = (wg::Iv::exact(er.ub_pi2) * pi2).hi;
        std::printf("ENC_A %-6s pi2=[%s, %s] raw=[%s, %s] rel_w=%.3e div=%.2e rem_a0=%.2e\n",
                    cases[i].first.c_str(),
                    wg::fmt_down(er.lb_pi2, 10).c_str(), wg::fmt_up(er.ub_pi2, 10).c_str(),
                    wg::fmt_down(raw_lo, 8).c_str(), wg::fmt_up(raw_hi, 8).c_str(),
                    er.rel_w, er.div_res_hi, er.rem_a0_hi);
        if (check_claims) {
            auto it = enc_claims.find(cases[i].first);
            if (it == enc_claims.end()) {
                std::fprintf(stderr, "FAIL: missing claim for %s\n", cases[i].first.c_str());
                return 1;
            }
            const auto &cl = it->second;
            if (!(cl.lb_pi2 <= er.lb_pi2 && er.ub_pi2 <= cl.ub_pi2 &&
                  cl.lb_raw <= raw_lo && raw_hi <= cl.ub_raw)) {
                std::fprintf(stderr, "FAIL: claim violation on %s: got pi2=[%s, %s] raw=[%s, %s]\n",
                             cases[i].first.c_str(),
                             wg::fmt_down(er.lb_pi2, 10).c_str(), wg::fmt_up(er.ub_pi2, 10).c_str(),
                             wg::fmt_down(raw_lo, 8).c_str(), wg::fmt_up(raw_hi, 8).c_str());
                return 1;
            }
        }
    }

    {
        wg::Iv lb_l = wg::Iv::exact(b2_res.lb_pi2) * wg::Iv::exact(0.25);
        wg::Iv ub_l = wg::Iv::exact(b2_res.ub_pi2) * wg::Iv::exact(0.25);
        double raw_lo = (lb_l * pi2).lo();
        double raw_hi = (ub_l * pi2).hi;
        std::printf("LBEND_A      pi2=[%s, %s] raw=[%s, %s]\n",
                    wg::fmt_down(lb_l.lo(), 10).c_str(), wg::fmt_up(ub_l.hi, 10).c_str(),
                    wg::fmt_down(raw_lo, 8).c_str(), wg::fmt_up(raw_hi, 8).c_str());
        if (check_claims) {
            auto it = enc_claims.find("2d_lbend");
            if (it == enc_claims.end()) return 1;
            const auto &cl = it->second;
            if (!(cl.lb_pi2 <= lb_l.lo() && ub_l.hi <= cl.ub_pi2 &&
                  cl.lb_raw <= raw_lo && raw_hi <= cl.ub_raw)) {
                std::fprintf(stderr, "FAIL: L-bend claim violation\n");
                return 1;
            }
        }
    }

    if (std::fegetround() != FE_UPWARD) {
        std::fprintf(stderr, "FATAL: FE_UPWARD mode drifted!\n");
        return 3;
    }
    std::printf("PASS_A all 12 CR checks + 5 enclosures + L-bend verified in FE_UPWARD C++20\n");
    return 0;
}

#pragma once
#include "iv.hpp"
#include "cr_verify.hpp"
#include "build_ref_256.hpp"
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <map>
#include <string>
#include <tuple>
#include <vector>
#include <algorithm>

namespace wg {

struct EncResult {
    int case_id;
    double lb_pi2; // guaranteed lower bound on lambda_1 / pi^2
    double ub_pi2; // guaranteed upper bound on lambda_1 / pi^2
    double rel_w;
    double div_res_hi;
    double rem_a0_hi;
};

// ---------------------------------------------------------------------------
// 1. Interval Gauss-Legendre on [-1, 1] via Krawczyk / interval Newton
// ---------------------------------------------------------------------------
static void legendre_p_dp(int n, Iv x, Iv &p_out, Iv &dp_out) {
    Iv p0 = Iv::exact(1.0);
    Iv p1 = x;
    for (int k = 2; k <= n; k++) {
        Iv pk = (Iv::exact((double)(2 * k - 1)) * x * p1 - Iv::exact((double)(k - 1)) * p0) / Iv::exact((double)k);
        p0 = p1;
        p1 = pk;
    }
    p_out = p1;
    dp_out = Iv::exact((double)n) * (x * p1 - p0) / (iv_sqr(x) - Iv::exact(1.0));
}

static bool leggauss_iv(int n, std::vector<Iv> &xs, std::vector<Iv> &ws) {
    if (n < 1) return false;
    xs.resize((size_t)n);
    ws.resize((size_t)n);
    Iv wsum = Iv::exact(0.0);
    for (int i = 0; i < n; i++) {
        // Initial guess: cos(pi * (i + 0.75) / (n + 0.5))
        double theta = 3.14159265358979323846 * (i + 0.75) / (n + 0.5);
        double x0 = -std::cos(theta); // ascending order [-1, 1]
        // 10 double Newton iterations (use exact midpoints)
        for (int it = 0; it < 10; it++) {
            Iv p, dp;
            legendre_p_dp(n, Iv::exact(x0), p, dp);
            double step = (p / dp).mid();
            x0 -= step;
            if (std::fabs(step) < 1e-16) break;
        }
        // Interval Newton verification in [x0 - r, x0 + r]
        Iv xm = Iv::exact(x0);
        Iv pm, dpm;
        legendre_p_dp(n, xm, pm, dpm);
        double rad = iv_mag(pm / dpm) * 8.0 + 1e-14;
        Iv xb = xm + Iv{rad, rad};
        Iv pb, dpb;
        legendre_p_dp(n, xb, pb, dpb);
        if (dpb.contains_zero()) return false;
        Iv x_enc = xm - pm / dpb;
        if (!x_enc.valid() || !(x_enc.lo() >= xb.lo() && x_enc.hi <= xb.hi)) return false;
        if (!(x_enc.lo() > -1.0 && x_enc.hi < 1.0)) return false;
        if (i > 0 && !(xs[(size_t)(i - 1)].hi < x_enc.lo())) return false;
        // Weight w_i = 2 / ((1 - x_i^2) * P_n'(x_i)^2)
        Iv pe, dpe;
        legendre_p_dp(n, x_enc, pe, dpe);
        Iv w_enc = Iv::exact(2.0) / ((Iv::exact(1.0) - iv_sqr(x_enc)) * iv_sqr(dpe));
        if (!w_enc.valid() || !(w_enc.lo() > 0.0)) return false;
        xs[(size_t)i] = x_enc;
        ws[(size_t)i] = w_enc;
        wsum = wsum + w_enc;
    }
    // Sanity check: sum of weights contains 2
    if (!wsum.valid() || !(wsum.lo() <= 2.0 && wsum.hi >= 2.0)) return false;
    return true;
}

static std::vector<std::array<int, 3>> tri_bary_lattice(int p) {
    std::vector<std::array<int, 3>> tup;
    for (int i = p; i >= 0; i--)
        for (int j = p - i; j >= 0; j--)
            tup.push_back({i, j, p - i - j});
    return tup;
}

// ---------------------------------------------------------------------------
// 4. 2D Verification (case_id 0 = A_1 ++, case_id 1 = B_2 --)
// ---------------------------------------------------------------------------
static bool verify_2d_enc(int case_id, int p, int n, int m, double L_d, double mu_d,
                          double rho_pi2_d, double lam_rough_pi2_d,
                          const std::vector<std::array<int, 3>> &mode_spec,
                          const std::vector<double> &coords_raw,
                          const std::vector<int32_t> &elems_raw,
                          const std::vector<int8_t> &arm_id,
                          const std::vector<double> &u_fe,
                          const std::vector<double> &c_tail,
                          const std::vector<double> &q_K,
                          EncResult &res) {
    int nv = (int)(coords_raw.size() / 2);
    int nt = (int)(elems_raw.size() / 3);
    int ndof_cg = (int)u_fe.size();
    int dim_rt = (int)(q_K.size() / (size_t)nt);
    int M_tail = (int)c_tail.size();
    bool is_b2 = (case_id == 1);

    // 1. Exact Kuhn mesh partition verification!
    std::vector<double> g;
    for (int i = 0; i < nv; i++) {
        g.push_back(coords_raw[(size_t)i * 2]);
        g.push_back(coords_raw[(size_t)i * 2 + 1]);
    }
    std::sort(g.begin(), g.end());
    g.erase(std::unique(g.begin(), g.end()), g.end());
    if ((int)g.size() != n + m + 1) return false;
    {
        double R_mesh = g[(size_t)(n + m)];
        Iv cut_sum = Iv::exact(0.5) + Iv::exact(L_d);
        Iv cut_diff = Iv::exact(R_mesh) - Iv::exact(0.5);
        if (g[0] != 0.0 || g[(size_t)n] != 0.5 ||
            !(cut_sum.lo() == R_mesh && cut_sum.hi == R_mesh &&
              cut_diff.lo() == L_d && cut_diff.hi == L_d)) {
            std::fprintf(stderr, "FAIL: 2D exact cut/length mismatch\n");
            return false;
        }
    }
    for (size_t i = 0; i + 1 < g.size(); i++) if (!(g[i] < g[i + 1])) return false;

    // Independently reconstruct exact 2D wedge mesh from g!
    int ny = n + m + 1;
    std::vector<std::array<int, 3>> exp_tris_g;
    std::vector<int8_t> exp_arm;
    std::vector<int> all_n;
    auto nid = [&](int ix, int iy) { return ix * ny + iy; };
    for (int ix = 0; ix < n; ix++) {
        for (int iy = ix; iy < n + m; iy++) {
            int8_t arm = (iy >= n) ? 1 : 0;
            int v00 = nid(ix, iy), v10 = nid(ix + 1, iy), v11 = nid(ix + 1, iy + 1), v01 = nid(ix, iy + 1);
            if (iy == ix) {
                exp_tris_g.push_back({v00, v11, v01}); exp_arm.push_back(arm);
                all_n.push_back(v00); all_n.push_back(v11); all_n.push_back(v01);
            } else {
                exp_tris_g.push_back({v00, v10, v11}); exp_arm.push_back(arm);
                exp_tris_g.push_back({v00, v11, v01}); exp_arm.push_back(arm);
                all_n.push_back(v00); all_n.push_back(v10); all_n.push_back(v11); all_n.push_back(v01);
            }
        }
    }
    std::sort(all_n.begin(), all_n.end());
    all_n.erase(std::unique(all_n.begin(), all_n.end()), all_n.end());
    if ((int)all_n.size() != nv || (int)exp_tris_g.size() != nt) return false;
    std::vector<std::array<int, 2>> vgrid((size_t)nv);
    for (int i = 0; i < nv; i++) {
        int ix = all_n[(size_t)i] / ny, iy = all_n[(size_t)i] % ny;
        vgrid[(size_t)i] = {ix, iy};
        if (coords_raw[(size_t)i * 2] != g[(size_t)ix] || coords_raw[(size_t)i * 2 + 1] != g[(size_t)iy]) return false;
    }
    auto find_v = [&](int u) { return (int)(std::lower_bound(all_n.begin(), all_n.end(), u) - all_n.begin()); };
    for (int t = 0; t < nt; t++) {
        if (arm_id[(size_t)t] != exp_arm[(size_t)t]) return false;
        for (int k = 0; k < 3; k++) {
            if (elems_raw[(size_t)t * 3 + (size_t)k] != find_v(exp_tris_g[(size_t)t][(size_t)k])) return false;
        }
    }

    // 2. Build CG P_p connectivity & verify Dirichlet BCs == 0.0 bit-for-bit!
    const int TRI_E[3][2] = {{0, 1}, {1, 2}, {2, 0}};
    std::vector<std::pair<int, int>> all_e((size_t)nt * 3);
    std::vector<int8_t> e_ori((size_t)nt * 3);
    for (int t = 0; t < nt; t++) {
        for (int ei = 0; ei < 3; ei++) {
            int a = elems_raw[(size_t)t * 3 + (size_t)TRI_E[ei][0]];
            int b = elems_raw[(size_t)t * 3 + (size_t)TRI_E[ei][1]];
            if (a < b) { all_e[(size_t)t * 3 + (size_t)ei] = {a, b}; e_ori[(size_t)t * 3 + (size_t)ei] = 1; }
            else       { all_e[(size_t)t * 3 + (size_t)ei] = {b, a}; e_ori[(size_t)t * 3 + (size_t)ei] = 0; }
        }
    }
    std::vector<std::pair<int, int>> uniq_e = all_e;
    std::sort(uniq_e.begin(), uniq_e.end());
    uniq_e.erase(std::unique(uniq_e.begin(), uniq_e.end()), uniq_e.end());
    int ne = (int)uniq_e.size();
    std::vector<int> e_cnt((size_t)ne, 0);
    std::vector<int> tri2e((size_t)nt * 3);
    for (size_t i = 0; i < all_e.size(); i++) {
        int id = (int)(std::lower_bound(uniq_e.begin(), uniq_e.end(), all_e[i]) - uniq_e.begin());
        tri2e[i] = id;
        e_cnt[(size_t)id]++;
    }

    int n_edge_int = p - 1;
    int n_tri_int = (p - 1) * (p - 2) / 2;
    int ndof_loc = (p + 1) * (p + 2) / 2;
    if (ndof_cg != nv + ne * n_edge_int + nt * n_tri_int) return false;

    // Exact structured grid-index boundary classification (zero coordinate tolerance!)
    int tbase = nv + ne * n_edge_int;
    auto on_dir_2d = [&](const int *vs, int cnt, bool include_cut) -> bool {
        bool wall_x = true, cut_y = include_cut, axis_x0 = is_b2;
        for (int q = 0; q < cnt; q++) {
            int ix = vgrid[(size_t)vs[q]][0], iy = vgrid[(size_t)vs[q]][1];
            if (!(ix == n && iy >= n)) wall_x = false;
            if (!(iy == n + m)) cut_y = false;
            if (!(ix == 0)) axis_x0 = false;
        }
        return wall_x || cut_y || axis_x0;
    };
    // Check Dirichlet BCs on u_fe bit-for-bit (vertices and edges; triangle interiors are strictly interior)
    for (int i = 0; i < nv; i++) {
        if (on_dir_2d(&i, 1, true) && u_fe[(size_t)i] != 0.0) {
            std::fprintf(stderr, "FAIL: 2D Dirichlet BC violated at vertex dof %d: %.17e\n", i, u_fe[(size_t)i]);
            return false;
        }
    }
    for (int e = 0; e < ne; e++) {
        int ev[2] = {uniq_e[(size_t)e].first, uniq_e[(size_t)e].second};
        if (on_dir_2d(ev, 2, true)) {
            for (int k = 0; k < n_edge_int; k++) {
                int did = nv + e * n_edge_int + k;
                if (u_fe[(size_t)did] != 0.0) {
                    std::fprintf(stderr, "FAIL: 2D Dirichlet BC violated at edge dof %d: %.17e\n", did, u_fe[(size_t)did]);
                    return false;
                }
            }
        }
    }

    std::vector<int> l2g((size_t)nt * (size_t)ndof_loc);
    for (int t = 0; t < nt; t++) {
        l2g[(size_t)t * (size_t)ndof_loc + 0] = elems_raw[(size_t)t * 3 + 0];
        l2g[(size_t)t * (size_t)ndof_loc + 1] = elems_raw[(size_t)t * 3 + 1];
        l2g[(size_t)t * (size_t)ndof_loc + 2] = elems_raw[(size_t)t * 3 + 2];
        int col = 3;
        for (int ei = 0; ei < 3; ei++) {
            int ge = tri2e[(size_t)t * 3 + (size_t)ei];
            int ori = e_ori[(size_t)t * 3 + (size_t)ei];
            for (int k = 0; k < n_edge_int; k++) {
                l2g[(size_t)t * (size_t)ndof_loc + (size_t)col] = nv + ge * n_edge_int + (ori ? k : (n_edge_int - 1 - k));
                col++;
            }
        }
        for (int k = 0; k < n_tri_int; k++) {
            l2g[(size_t)t * (size_t)ndof_loc + (size_t)col] = tbase + t * n_tri_int + k;
            col++;
        }
    }

    // 3. Bit-for-bit H(div) continuity & Neumann/Cut flux check on q_K!
    int n_edof = p + 1;
    if (dim_rt != (p + 1) * (p + 3)) return false;
    std::vector<std::vector<std::tuple<int, int, int>>> edge_occ((size_t)ne);
    for (int t = 0; t < nt; t++)
        for (int ei = 0; ei < 3; ei++)
            edge_occ[(size_t)tri2e[(size_t)t * 3 + (size_t)ei]].push_back({t, ei, (int)e_ori[(size_t)t * 3 + (size_t)ei]});

    for (int e = 0; e < ne; e++) {
        int ev[2] = {uniq_e[(size_t)e].first, uniq_e[(size_t)e].second};
        bool is_bd = (e_cnt[(size_t)e] == 1);
        bool is_dir_e = is_bd && on_dir_2d(ev, 2, false);
        if (is_bd && !is_dir_e) {
            // Neumann / cut edge: normal flux MUST be 0.0 bit-for-bit!
            auto [t0, ei0, ori0] = edge_occ[(size_t)e][0];
            for (int k = 0; k < n_edof; k++) {
                double qv = q_K[(size_t)t0 * (size_t)dim_rt + (size_t)(ei0 * n_edof + k)];
                if (qv != 0.0) {
                    std::fprintf(stderr, "FAIL: 2D Neumann/cut flux non-zero on edge %d: %.17e\n", e, qv);
                    return false;
                }
            }
        } else if (!is_bd) {
            if (edge_occ[(size_t)e].size() != 2) return false;
            auto [t1, ei1, o1] = edge_occ[(size_t)e][0];
            auto [t2, ei2, o2] = edge_occ[(size_t)e][1];
            if (o1 + o2 != 1) return false;
            for (int k = 0; k < n_edof; k++) {
                double s1 = (o1 == 1) ? 1.0 : ((k % 2 == 0) ? -1.0 : 1.0);
                double s2 = (o2 == 1) ? 1.0 : ((k % 2 == 0) ? -1.0 : 1.0);
                double q1 = q_K[(size_t)t1 * (size_t)dim_rt + (size_t)(ei1 * n_edof + k)];
                double q2 = q_K[(size_t)t2 * (size_t)dim_rt + (size_t)(ei2 * n_edof + k)];
                // Both triangles share global edge DOF g_k: q1 = s1 * g_k, q2 = s2 * g_k => s1*q1 - s2*q2 == 0!
                if ((s1 * q1 - s2 * q2) != 0.0) {
                    std::fprintf(stderr, "FAIL: 2D H(div) normal jump on edge %d k=%d: %.17e\n", e, k, s1 * q1 - s2 * q2);
                    return false;
                }
            }
        }
    }

    // 4. 256-bit certified reference P_p / RT_p tables (cached by p)
    static std::map<int, RefTables2D> ref2_cache;
    const int n1d_arm = 12;
    if (ref2_cache.find(p) == ref2_cache.end()) {
        RefTables2D T;
        if (!build_ref_tables_2d_256(p, p + 4, n1d_arm, T)) return false;
        ref2_cache[p] = std::move(T);
    }
    const RefTables2D &RT2 = ref2_cache.at(p);
    const auto &exps_pk = RT2.exps_pk;
    const auto &exps_hom = RT2.exps_hom;
    const auto &C_pk = RT2.C_pk;
    const auto &C_rt = RT2.C_rt;
    const auto &qw_poly = RT2.qw_poly;
    const auto &qp_arm = RT2.qp_arm;
    const auto &qw_arm = RT2.qw_arm;
    const auto &p_phi = RT2.p_phi; const auto &p_gx = RT2.p_gx; const auto &p_gy = RT2.p_gy;
    const auto &p_qx = RT2.p_qx; const auto &p_qy = RT2.p_qy; const auto &p_dv = RT2.p_dv;
    const auto &a_phi = RT2.a_phi; const auto &a_gx = RT2.a_gx; const auto &a_gy = RT2.a_gy;
    const auto &a_qx = RT2.a_qx; const auto &a_qy = RT2.a_qy;
    size_t nqp = qw_poly.size(), nqa = qw_arm.size();
    int n_p = ndof_loc;

    // Exact lift modes in Iv
    Iv L_iv = Iv::exact(L_d), mu_iv = Iv::exact(mu_d), pi_iv = iv_pi(), pi2_iv = iv_sqr(pi_iv);
    struct Mode2D { Iv om, nu, kap, c, alpha, coef; bool is_cos; };
    std::vector<Mode2D> modes((size_t)M_tail);
    for (int mi = 0; mi < M_tail; mi++) {
        int m_ord = mode_spec[(size_t)mi][1];
        Iv om = is_b2 ? Iv::exact((double)(2 * m_ord)) * pi_iv : Iv::exact((double)(2 * m_ord - 1)) * pi_iv;
        Iv nu = iv_sqr(om);
        Iv diff = nu - mu_iv;
        if (!(diff.lo() > 0.0)) return false;
        Iv kap = iv_sqrt(diff);
        Iv cm = -(kap * L_iv);
        Iv I_chi = L_iv * (Iv::exact(0.5) - cm / Iv::exact(12.0));
        Iv alpha = -(kap + iv_sqr(kap) * I_chi) / (mu_iv * nu * L_iv);
        modes[(size_t)mi] = {om, nu, kap, cm, alpha, Iv::exact(c_tail[(size_t)mi]), !is_b2};
    }

    // Pure-lift exact 1D arm integrals (n=6 Gauss-Legendre, exact for deg <= 11!)
    std::vector<Iv> x1d, w1d;
    if (!leggauss_iv(6, x1d, w1d)) return false;
    Iv a0_tot = Iv::exact(0.0), a1_tot = Iv::exact(0.0), q2_tot = Iv::exact(0.0), div2_tot = Iv::exact(0.0);
    for (const auto &md : modes) {
        Iv c2 = iv_sqr(md.coef);
        Iv ichi2 = Iv::exact(0.0), idchi2 = Iv::exact(0.0), ig2 = Iv::exact(0.0), if2 = Iv::exact(0.0);
        for (size_t i = 0; i < x1d.size(); i++) {
            Iv t = Iv::exact(0.5) * (x1d[i] + Iv::exact(1.0));
            Iv w = Iv::exact(0.5) * w1d[i] * L_iv;
            Iv t2 = iv_sqr(t), t3 = t2 * t, t4 = t3 * t;
            Iv chi = (Iv::exact(3.0) - md.c) * t2 + (md.c - Iv::exact(2.0)) * t3;
            Iv dchi = (Iv::exact(2.0) * (Iv::exact(3.0) - md.c) * t + Iv::exact(3.0) * (md.c - Iv::exact(2.0)) * t2) / L_iv;
            Iv int_chi = L_iv * ((Iv::exact(3.0) - md.c) / Iv::exact(3.0) * t3 + (md.c - Iv::exact(2.0)) / Iv::exact(4.0) * t4);
            Iv int_bump = L_iv * (Iv::exact(3.0) * t2 - Iv::exact(2.0) * t3);
            Iv f = (iv_sqr(md.kap) / mu_iv) * int_chi + md.nu * md.alpha * int_bump;
            Iv g_v = chi / mu_iv + md.alpha * Iv::exact(6.0) * t * (Iv::exact(1.0) - t);
            ichi2  = ichi2  + w * iv_sqr(chi);
            idchi2 = idchi2 + w * iv_sqr(dchi);
            ig2    = ig2    + w * iv_sqr(g_v);
            if2    = if2    + w * iv_sqr(f);
        }
        a1_tot = a1_tot + c2 * ichi2;
        a0_tot = a0_tot + c2 * (md.nu * ichi2 + idchi2);
        q2_tot = q2_tot + c2 * (md.nu * ig2 + if2);
        // Semi-infinite tail [R, inf)
        Iv bt = Iv::exact(1.0) / (Iv::exact(2.0) * md.kap);
        Iv at = (iv_sqr(md.kap) + md.nu) / (Iv::exact(2.0) * md.kap);
        Iv qt = at / iv_sqr(mu_iv);
        a1_tot = a1_tot + c2 * bt;
        a0_tot = a0_tot + c2 * at;
        q2_tot = q2_tot + c2 * qt;
    }

    // 2D Bernstein-ellipse telescoping boxes (rho_ell = 4, N = 12)
    Iv rho_e = Iv::exact(4.0);
    Iv ar = (rho_e + Iv::exact(1.0) / rho_e) * Iv::exact(0.5);
    Iv br = (rho_e - Iv::exact(1.0) / rho_e) * Iv::exact(0.5);
    Iv err_c1 = Iv::exact(4.0) / (iv_pow(rho_e, 2 * n1d_arm) * (Iv::exact(1.0) - Iv::exact(1.0) / rho_e));
    double ar_h = (ar * Iv::exact(0.5)).hi, br_h = (br * Iv::exact(0.5)).hi;
    Civ zc = {Iv::exact(0.5) + Iv{ar_h, ar_h}, Iv{br_h, br_h}};
    Civ zr = {Iv::from_bounds(0.0, 1.0), Iv::exact(0.0)};
    struct Box2 { Civ xh, yh, jac; };
    Box2 boxes2[2] = {
        {zc, (Civ::exact(1.0) - zc) * zr, Civ::exact(1.0) - zc},
        {zr, (Civ::exact(1.0) - zr) * zc, Civ::exact(1.0) - zr}
    };

    double sum_rem_a0 = 0.0;
    std::vector<Iv> u_loc((size_t)ndof_loc), q_loc((size_t)dim_rt);
    for (int t = 0; t < nt; t++) {
        int v0 = elems_raw[(size_t)t * 3], v1 = elems_raw[(size_t)t * 3 + 1], v2 = elems_raw[(size_t)t * 3 + 2];
        Iv p0x = Iv::exact(coords_raw[(size_t)v0 * 2]), p0y = Iv::exact(coords_raw[(size_t)v0 * 2 + 1]);
        Iv b00 = Iv::exact(coords_raw[(size_t)v1 * 2]) - p0x, b01 = Iv::exact(coords_raw[(size_t)v2 * 2]) - p0x;
        Iv b10 = Iv::exact(coords_raw[(size_t)v1 * 2 + 1]) - p0y, b11 = Iv::exact(coords_raw[(size_t)v2 * 2 + 1]) - p0y;
        Iv det = b00 * b11 - b01 * b10;
        if (!(det.lo() > 0.0)) return false;
        Iv invdet = Iv::exact(1.0) / det;
        Iv i00 = b11 * invdet, i01 = (-b01) * invdet, i10 = (-b10) * invdet, i11 = b00 * invdet;

        for (int i = 0; i < ndof_loc; i++) u_loc[(size_t)i] = Iv::exact(u_fe[(size_t)l2g[(size_t)t * (size_t)ndof_loc + (size_t)i]]);
        for (int i = 0; i < dim_rt; i++) q_loc[(size_t)i] = Iv::exact(q_K[(size_t)t * (size_t)dim_rt + (size_t)i]);

        // Pure-FE exact Gauss-Legendre sum-of-squares (zero interval wrapping!)
        Iv e_a1 = Iv::exact(0.0), e_a0 = Iv::exact(0.0), e_q2 = Iv::exact(0.0), e_div2 = Iv::exact(0.0);
        for (size_t q = 0; q < nqp; q++) {
            Iv wq = qw_poly[q] * det;
            Iv uv = Iv::exact(0.0), uhx = Iv::exact(0.0), uhy = Iv::exact(0.0);
            for (int i = 0; i < ndof_loc; i++) {
                uv  = uv  + p_phi[q][(size_t)i] * u_loc[(size_t)i];
                uhx = uhx + p_gx[q][(size_t)i]  * u_loc[(size_t)i];
                uhy = uhy + p_gy[q][(size_t)i]  * u_loc[(size_t)i];
            }
            Iv ux = i00 * uhx + i10 * uhy, uy = i01 * uhx + i11 * uhy;
            Iv qhx = Iv::exact(0.0), qhy = Iv::exact(0.0), dvh = Iv::exact(0.0);
            for (int i = 0; i < dim_rt; i++) {
                qhx = qhx + p_qx[q][(size_t)i] * q_loc[(size_t)i];
                qhy = qhy + p_qy[q][(size_t)i] * q_loc[(size_t)i];
                dvh = dvh + p_dv[q][(size_t)i] * q_loc[(size_t)i];
            }
            Iv qx = invdet * (b00 * qhx + b01 * qhy), qy = invdet * (b10 * qhx + b11 * qhy);
            Iv div_plus_u;
            if (det.lo() < 1e-3) {
                Ball256 dvh_b = Ball256::zero(), uv_b = Ball256::zero();
                for (int i = 0; i < dim_rt; i++)
                    dvh_b = b256_add(dvh_b, b256_mul(RT2.p_dv_256[q][(size_t)i], Ball256::from_double(q_K[(size_t)t * (size_t)dim_rt + (size_t)i])));
                for (int i = 0; i < ndof_loc; i++)
                    uv_b = b256_add(uv_b, b256_mul(RT2.p_phi_256[q][(size_t)i], Ball256::from_double(u_fe[(size_t)l2g[(size_t)t * (size_t)ndof_loc + (size_t)i]])));
                Ball256 b00_b = b256_sub(Ball256::from_double(coords_raw[(size_t)v1 * 2]), Ball256::from_double(coords_raw[(size_t)v0 * 2]));
                Ball256 b01_b = b256_sub(Ball256::from_double(coords_raw[(size_t)v2 * 2]), Ball256::from_double(coords_raw[(size_t)v0 * 2]));
                Ball256 b10_b = b256_sub(Ball256::from_double(coords_raw[(size_t)v1 * 2 + 1]), Ball256::from_double(coords_raw[(size_t)v0 * 2 + 1]));
                Ball256 b11_b = b256_sub(Ball256::from_double(coords_raw[(size_t)v2 * 2 + 1]), Ball256::from_double(coords_raw[(size_t)v0 * 2 + 1]));
                Ball256 det_b = b256_sub(b256_mul(b00_b, b11_b), b256_mul(b01_b, b10_b));
                div_plus_u = b256_add(b256_div(dvh_b, det_b), uv_b).to_iv();
            } else {
                div_plus_u = invdet * dvh + uv;
            }
            e_a1   = e_a1   + wq * iv_sqr(uv);
            e_a0   = e_a0   + wq * (iv_sqr(ux) + iv_sqr(uy));
            e_q2   = e_q2   + wq * (iv_sqr(qx) + iv_sqr(qy));
            e_div2 = e_div2 + wq * iv_sqr(div_plus_u);
        }

        // Arm linear cross terms + Bernstein-ellipse remainder!
        if (arm_id[(size_t)t] > 0) {
            for (size_t q = 0; q < nqa; q++) {
                Iv wq = qw_arm[q] * det;
                Iv xh = qp_arm[q][0], yh = qp_arm[q][1];
                Iv px = p0x + b00 * xh + b01 * yh;
                Iv py = p0y + b10 * xh + b11 * yh;
                Iv t_s = (py - Iv::exact(0.5)) / L_iv;
                Iv t2 = iv_sqr(t_s), t3 = t2 * t_s, t4 = t3 * t_s;
                Iv lp = Iv::exact(0.0), lpx = Iv::exact(0.0), lpy = Iv::exact(0.0), lqx = Iv::exact(0.0), lqy = Iv::exact(0.0);
                for (const auto &md : modes) {
                    Iv chi = (Iv::exact(3.0) - md.c) * t2 + (md.c - Iv::exact(2.0)) * t3;
                    Iv dchi = (Iv::exact(2.0) * (Iv::exact(3.0) - md.c) * t_s + Iv::exact(3.0) * (md.c - Iv::exact(2.0)) * t2) / L_iv;
                    Iv int_chi = L_iv * ((Iv::exact(3.0) - md.c) / Iv::exact(3.0) * t3 + (md.c - Iv::exact(2.0)) / Iv::exact(4.0) * t4);
                    Iv int_bump = L_iv * (Iv::exact(3.0) * t2 - Iv::exact(2.0) * t3);
                    Iv fv = (iv_sqr(md.kap) / mu_iv) * int_chi + md.nu * md.alpha * int_bump;
                    Iv gv = chi / mu_iv + md.alpha * Iv::exact(6.0) * t_s * (Iv::exact(1.0) - t_s);
                    Iv sv, cv;
                    iv_sincos(md.om * px, sv, cv);
                    Iv psi = md.is_cos ? (Iv::exact(2.0) * cv) : (Iv::exact(2.0) * sv);
                    Iv dpsi = md.is_cos ? (Iv::exact(-2.0) * md.om * sv) : (Iv::exact(2.0) * md.om * cv);
                    lp  = lp  + md.coef * chi * psi;
                    lpx = lpx + md.coef * chi * dpsi;
                    lpy = lpy + md.coef * dchi * psi;
                    lqx = lqx + md.coef * gv * dpsi;
                    lqy = lqy + md.coef * fv * psi;
                }
                Iv uv = Iv::exact(0.0), uhx = Iv::exact(0.0), uhy = Iv::exact(0.0);
                for (int i = 0; i < ndof_loc; i++) {
                    uv  = uv  + a_phi[q][(size_t)i] * u_loc[(size_t)i];
                    uhx = uhx + a_gx[q][(size_t)i]  * u_loc[(size_t)i];
                    uhy = uhy + a_gy[q][(size_t)i]  * u_loc[(size_t)i];
                }
                Iv ux = i00 * uhx + i10 * uhy, uy = i01 * uhx + i11 * uhy;
                Iv qhx = Iv::exact(0.0), qhy = Iv::exact(0.0);
                for (int i = 0; i < dim_rt; i++) {
                    qhx = qhx + a_qx[q][(size_t)i] * q_loc[(size_t)i];
                    qhy = qhy + a_qy[q][(size_t)i] * q_loc[(size_t)i];
                }
                Iv qx = invdet * (b00 * qhx + b01 * qhy), qy = invdet * (b10 * qhx + b11 * qhy);
                e_a1 = e_a1 + Iv::exact(2.0) * wq * (uv * lp);
                e_a0 = e_a0 + Iv::exact(2.0) * wq * (ux * lpx + uy * lpy);
                e_q2 = e_q2 + Iv::exact(2.0) * wq * (qx * lqx + qy * lqy);
            }
            // Monomial coeffs for Bernstein-ellipse complex-box remainder
            std::vector<Iv> u_mon((size_t)ndof_loc, Iv::exact(0.0)), q_mon((size_t)dim_rt, Iv::exact(0.0));
            for (int k = 0; k < ndof_loc; k++)
                for (int j = 0; j < ndof_loc; j++)
                    u_mon[(size_t)k] = u_mon[(size_t)k] + C_pk[(size_t)k * (size_t)ndof_loc + (size_t)j] * u_loc[(size_t)j];
            for (int k = 0; k < dim_rt; k++)
                for (int j = 0; j < dim_rt; j++)
                    q_mon[(size_t)k] = q_mon[(size_t)k] + C_rt[(size_t)k * (size_t)dim_rt + (size_t)j] * q_loc[(size_t)j];

            double fac = (Iv::exact(2.0) * det * err_c1).hi;
            double ra1 = 0.0, ra0 = 0.0, rq2 = 0.0;
            for (int bi = 0; bi < 2; bi++) {
                Civ zxh = boxes2[bi].xh, zyh = boxes2[bi].yh, zjac = boxes2[bi].jac;
                Civ zu = Civ::exact(0.0), zuhx = Civ::exact(0.0), zuhy = Civ::exact(0.0);
                for (int k = 0; k < ndof_loc; k++) {
                    int ea = exps_pk[(size_t)k][0], eb = exps_pk[(size_t)k][1];
                    Civ ck = Civ::real(u_mon[(size_t)k]);
                    zu = zu + ck * civ_pow(zxh, ea) * civ_pow(zyh, eb);
                    if (ea > 0) zuhx = zuhx + ck * Iv::exact((double)ea) * civ_pow(zxh, ea - 1) * civ_pow(zyh, eb);
                    if (eb > 0) zuhy = zuhy + ck * Iv::exact((double)eb) * civ_pow(zxh, ea) * civ_pow(zyh, eb - 1);
                }
                Civ zux = i00 * zuhx + i10 * zuhy, zuy = i01 * zuhx + i11 * zuhy;
                Civ zqhx = Civ::exact(0.0), zqhy = Civ::exact(0.0);
                for (int k = 0; k < n_p; k++) {
                    Civ mv = civ_pow(zxh, exps_pk[(size_t)k][0]) * civ_pow(zyh, exps_pk[(size_t)k][1]);
                    zqhx = zqhx + q_mon[(size_t)k] * mv;
                    zqhy = zqhy + q_mon[(size_t)(n_p + k)] * mv;
                }
                for (int k = 0; k <= p; k++) {
                    Civ mv = civ_pow(zxh, exps_hom[(size_t)k][0]) * civ_pow(zyh, exps_hom[(size_t)k][1]);
                    Civ ck = Civ::real(q_mon[(size_t)(2 * n_p + k)]);
                    zqhx = zqhx + ck * zxh * mv;
                    zqhy = zqhy + ck * zyh * mv;
                }
                Civ zqx = invdet * (b00 * zqhx + b01 * zqhy), zqy = invdet * (b10 * zqhx + b11 * zqhy);
                Civ zpx = Civ::real(p0x) + b00 * zxh + b01 * zyh;
                Civ zpy = Civ::real(p0y) + b10 * zxh + b11 * zyh;
                Civ zts = (zpy - Civ::exact(0.5)) * (Iv::exact(1.0) / L_iv);
                Civ zt2 = zts * zts, zt3 = zt2 * zts, zt4 = zt3 * zts;
                Civ zlp = Civ::exact(0.0), zlpx = Civ::exact(0.0), zlpy = Civ::exact(0.0), zlqx = Civ::exact(0.0), zlqy = Civ::exact(0.0);
                for (const auto &md : modes) {
                    Civ zchi = (Iv::exact(3.0) - md.c) * zt2 + (md.c - Iv::exact(2.0)) * zt3;
                    Civ zdchi = ((Iv::exact(2.0) * (Iv::exact(3.0) - md.c)) * zts + (Iv::exact(3.0) * (md.c - Iv::exact(2.0))) * zt2) * (Iv::exact(1.0) / L_iv);
                    Civ zichi = L_iv * (((Iv::exact(3.0) - md.c) / Iv::exact(3.0)) * zt3 + ((md.c - Iv::exact(2.0)) / Iv::exact(4.0)) * zt4);
                    Civ zibump = L_iv * (Iv::exact(3.0) * zt2 - Iv::exact(2.0) * zt3);
                    Civ zf = (iv_sqr(md.kap) / mu_iv) * zichi + (md.nu * md.alpha) * zibump;
                    Civ zg = (Iv::exact(1.0) / mu_iv) * zchi + (md.alpha * Iv::exact(6.0)) * zts * (Civ::exact(1.0) - zts);
                    Civ zsv, zcv;
                    civ_sincos(md.om * zpx, zsv, zcv);
                    Civ zpsi = md.is_cos ? (Iv::exact(2.0) * zcv) : (Iv::exact(2.0) * zsv);
                    Civ zdpsi = md.is_cos ? ((Iv::exact(-2.0) * md.om) * zsv) : ((Iv::exact(2.0) * md.om) * zcv);
                    zlp  = zlp  + md.coef * zchi * zpsi;
                    zlpx = zlpx + md.coef * zchi * zdpsi;
                    zlpy = zlpy + md.coef * zdchi * zpsi;
                    zlqx = zlqx + md.coef * zg * zdpsi;
                    zlqy = zlqy + md.coef * zf * zpsi;
                }
                ra1 = ra1 + fac * civ_abs_upper(zjac * zu * zlp);
                ra0 = ra0 + fac * civ_abs_upper(zjac * (zux * zlpx + zuy * zlpy));
                rq2 = rq2 + fac * civ_abs_upper(zjac * (zqx * zlqx + zqy * zlqy));
            }
            sum_rem_a0 = sum_rem_a0 + ra0;
            e_a1 = e_a1 + Iv{ra1, ra1};
            e_a0 = e_a0 + Iv{ra0, ra0};
            e_q2 = e_q2 + Iv{rq2, rq2};
        }
        a1_tot = a1_tot + e_a1;
        a0_tot = a0_tot + e_a0;
        q2_tot = q2_tot + e_q2;
        div2_tot = div2_tot + e_div2;
    }

    // Essential-spectrum validity gate & Kato-Temple / Lehmann-Goerisch!
    Iv rho = Iv::exact(rho_pi2_d) * pi2_iv;
    Iv lam_r = Iv::exact(lam_rough_pi2_d) * pi2_iv;
    if (!(a1_tot.lo() > 0.0 && a0_tot.lo() > 0.0 && q2_tot.lo() > 0.0)) return false;
    Iv ub = (a0_tot / a1_tot) / pi2_iv;
    if (!(rho.lo() > (a0_tot / a1_tot).hi)) {
        std::fprintf(stderr, "FAIL: 2D essential-spectrum validity failed\n");
        return false;
    }
    Iv a2_rig = iv_sqr(iv_sqrt(q2_tot) + iv_sqrt(div2_tot) / iv_sqrt(lam_r));
    Iv num = rho * a1_tot - a0_tot;
    Iv den = rho * a2_rig - a1_tot;
    if (!(num.lo() > 0.0 && den.lo() > 0.0)) return false;
    Iv lb = (num / den) / pi2_iv;
    if (!(lb.lo() < ub.hi)) return false;

    res.case_id = case_id;
    res.lb_pi2 = lb.lo();
    res.ub_pi2 = ub.hi;
    res.rel_w = (ub.hi - lb.lo()) / ub.hi;
    res.div_res_hi = iv_sqrt(div2_tot).hi;
    res.rem_a0_hi = sum_rem_a0;
    return true;
}

// ---------------------------------------------------------------------------
// 5. 3D Verification (case_id 2 = A_1g, 3 = T_2g, 4 = A_2u)
// ---------------------------------------------------------------------------
static bool verify_3d_enc(int case_id, int p, int n, int m, double L_d, double mu_d,
                          double rho_pi2_d, double lam_rough_pi2_d,
                          const std::vector<std::array<int, 3>> &mode_spec,
                          const std::vector<double> &coords_raw,
                          const std::vector<int32_t> &elems_raw,
                          const std::vector<int8_t> &arm_id,
                          const std::vector<double> &u_fe,
                          const std::vector<double> &c_tail,
                          const std::vector<double> &q_K,
                          EncResult &res) {
    int nv = (int)(coords_raw.size() / 3);
    int nt = (int)(elems_raw.size() / 4);
    int ndof_cg = (int)u_fe.size();
    int dim_rt = (int)(q_K.size() / (size_t)nt);
    int M_tail = (int)c_tail.size();
    bool is_t2g = (case_id == 3);
    bool is_a2u = (case_id == 4);

    // 1. Exact Kuhn mesh partition verification!
    std::vector<double> g;
    for (int i = 0; i < nv * 3; i++) g.push_back(coords_raw[(size_t)i]);
    std::sort(g.begin(), g.end());
    g.erase(std::unique(g.begin(), g.end()), g.end());
    if ((int)g.size() != n + m + 1) return false;
    {
        double R_mesh = g[(size_t)(n + m)];
        Iv cut_sum = Iv::exact(0.5) + Iv::exact(L_d);
        Iv cut_diff = Iv::exact(R_mesh) - Iv::exact(0.5);
        if (g[0] != 0.0 || g[(size_t)n] != 0.5 ||
            !(cut_sum.lo() == R_mesh && cut_sum.hi == R_mesh &&
              cut_diff.lo() == L_d && cut_diff.hi == L_d)) {
            std::fprintf(stderr, "FAIL: 3D exact cut/length mismatch\n");
            return false;
        }
    }
    for (size_t i = 0; i + 1 < g.size(); i++) if (!(g[i] < g[i + 1])) return false;

    const int KUHN[6][4] = {{0,1,3,7},{0,1,5,7},{0,2,3,7},{0,2,6,7},{0,4,5,7},{0,4,6,7}};
    const int CV[8][3] = {{0,0,0},{1,0,0},{0,1,0},{1,1,0},{0,0,1},{1,0,1},{0,1,1},{1,1,1}};
    std::vector<std::array<int, 4>> exp_tets_g;
    std::vector<int8_t> exp_arm;
    std::vector<int> all_n;
    int nx_g = is_t2g ? (n + m + 1) : (n + 1);
    int ny_g = n + 1;
    int nz_g = n + m + 1;
    int sy = nz_g, sx = ny_g * nz_g;
    auto nid = [&](int i, int j, int k) { return i * sx + j * sy + k; };
    if (!is_t2g) {
        for (int ix = 0; ix < n; ix++)
            for (int iy = ix; iy < n; iy++)
                for (int iz = iy; iz < n + m; iz++) {
                    int8_t arm = (iz >= n) ? 3 : 0;
                    int c[8];
                    for (int q = 0; q < 8; q++) c[q] = nid(ix + CV[q][0], iy + CV[q][1], iz + CV[q][2]);
                    for (int kt = 0; kt < 6; kt++) {
                        int ci = 0, cj = 0, ck = 0;
                        for (int q = 0; q < 4; q++) {
                            ci += ix + CV[KUHN[kt][q]][0];
                            cj += iy + CV[KUHN[kt][q]][1];
                            ck += iz + CV[KUHN[kt][q]][2];
                        }
                        if (ci <= cj && cj <= ck) {
                            std::array<int, 4> tv = {c[KUHN[kt][0]], c[KUHN[kt][1]], c[KUHN[kt][2]], c[KUHN[kt][3]]};
                            exp_tets_g.push_back(tv); exp_arm.push_back(arm);
                            for (int q = 0; q < 4; q++) all_n.push_back(tv[(size_t)q]);
                        }
                    }
                }
    } else {
        (void)nx_g;
        for (int ix = 0; ix < n + m; ix++)
            for (int iy = 0; iy < n; iy++)
                for (int iz = iy; iz < n + m; iz++) {
                    if (ix >= n && iz >= n) continue;
                    int8_t arm = (ix >= n) ? 1 : ((iz >= n) ? 3 : 0);
                    int c[8];
                    for (int q = 0; q < 8; q++) c[q] = nid(ix + CV[q][0], iy + CV[q][1], iz + CV[q][2]);
                    for (int kt = 0; kt < 6; kt++) {
                        int cj = 0, ck = 0;
                        for (int q = 0; q < 4; q++) {
                            cj += iy + CV[KUHN[kt][q]][1];
                            ck += iz + CV[KUHN[kt][q]][2];
                        }
                        if (cj <= ck) {
                            std::array<int, 4> tv = {c[KUHN[kt][0]], c[KUHN[kt][1]], c[KUHN[kt][2]], c[KUHN[kt][3]]};
                            exp_tets_g.push_back(tv); exp_arm.push_back(arm);
                            for (int q = 0; q < 4; q++) all_n.push_back(tv[(size_t)q]);
                        }
                    }
                }
    }
    std::sort(all_n.begin(), all_n.end());
    all_n.erase(std::unique(all_n.begin(), all_n.end()), all_n.end());
    if ((int)all_n.size() != nv || (int)exp_tets_g.size() != nt) return false;
    std::vector<std::array<int, 3>> vgrid((size_t)nv);
    for (int i = 0; i < nv; i++) {
        int u = all_n[(size_t)i];
        int ix = u / sx, rem = u % sx, iy = rem / sy, iz = rem % sy;
        vgrid[(size_t)i] = {ix, iy, iz};
        if (coords_raw[(size_t)i * 3] != g[(size_t)ix] ||
            coords_raw[(size_t)i * 3 + 1] != g[(size_t)iy] ||
            coords_raw[(size_t)i * 3 + 2] != g[(size_t)iz]) return false;
    }
    auto find_v = [&](int u) { return (int)(std::lower_bound(all_n.begin(), all_n.end(), u) - all_n.begin()); };
    for (int t = 0; t < nt; t++) {
        if (arm_id[(size_t)t] != exp_arm[(size_t)t]) return false;
        int tv[4];
        for (int q = 0; q < 4; q++) tv[q] = find_v(exp_tets_g[(size_t)t][(size_t)q]);
        // Positive orientation matches generator!
        double x0 = coords_raw[(size_t)tv[0]*3], y0 = coords_raw[(size_t)tv[0]*3+1], z0 = coords_raw[(size_t)tv[0]*3+2];
        double a0 = coords_raw[(size_t)tv[1]*3]-x0, a1 = coords_raw[(size_t)tv[1]*3+1]-y0, a2 = coords_raw[(size_t)tv[1]*3+2]-z0;
        double b0 = coords_raw[(size_t)tv[2]*3]-x0, b1 = coords_raw[(size_t)tv[2]*3+1]-y0, b2 = coords_raw[(size_t)tv[2]*3+2]-z0;
        double c0 = coords_raw[(size_t)tv[3]*3]-x0, c1 = coords_raw[(size_t)tv[3]*3+1]-y0, c2 = coords_raw[(size_t)tv[3]*3+2]-z0;
        double det = a0*(b1*c2 - b2*c1) - a1*(b0*c2 - b2*c0) + a2*(b0*c1 - b1*c0);
        if (det < 0.0) std::swap(tv[2], tv[3]);
        for (int q = 0; q < 4; q++) if (elems_raw[(size_t)t * 4 + (size_t)q] != tv[q]) return false;
    }

    // 2. Build 3D CG P_p DOFs & verify Dirichlet BCs == 0.0 bit-for-bit!
    const int TET_E[6][2] = {{0,1},{0,2},{0,3},{1,2},{1,3},{2,3}};
    const int TET_F[4][3] = {{1,2,3},{0,3,2},{0,1,3},{0,2,1}};
    std::vector<std::pair<int, int>> all_e((size_t)nt * 6);
    std::vector<int8_t> e_ori((size_t)nt * 6);
    for (int t = 0; t < nt; t++) {
        for (int ei = 0; ei < 6; ei++) {
            int a = elems_raw[(size_t)t * 4 + (size_t)TET_E[ei][0]];
            int b = elems_raw[(size_t)t * 4 + (size_t)TET_E[ei][1]];
            if (a < b) { all_e[(size_t)t * 6 + (size_t)ei] = {a, b}; e_ori[(size_t)t * 6 + (size_t)ei] = 1; }
            else       { all_e[(size_t)t * 6 + (size_t)ei] = {b, a}; e_ori[(size_t)t * 6 + (size_t)ei] = 0; }
        }
    }
    std::vector<std::pair<int, int>> uniq_e = all_e;
    std::sort(uniq_e.begin(), uniq_e.end());
    uniq_e.erase(std::unique(uniq_e.begin(), uniq_e.end()), uniq_e.end());
    int ne = (int)uniq_e.size();
    std::vector<int> tet2e((size_t)nt * 6);
    for (size_t i = 0; i < all_e.size(); i++)
        tet2e[i] = (int)(std::lower_bound(uniq_e.begin(), uniq_e.end(), all_e[i]) - uniq_e.begin());

    using Face3 = std::array<int, 3>;
    std::vector<Face3> all_f((size_t)nt * 4);
    for (int t = 0; t < nt; t++) {
        for (int fi = 0; fi < 4; fi++) {
            Face3 f = {elems_raw[(size_t)t * 4 + (size_t)TET_F[fi][0]],
                       elems_raw[(size_t)t * 4 + (size_t)TET_F[fi][1]],
                       elems_raw[(size_t)t * 4 + (size_t)TET_F[fi][2]]};
            if (f[0] > f[1]) std::swap(f[0], f[1]);
            if (f[1] > f[2]) std::swap(f[1], f[2]);
            if (f[0] > f[1]) std::swap(f[0], f[1]);
            all_f[(size_t)t * 4 + (size_t)fi] = f;
        }
    }
    std::vector<Face3> uniq_f = all_f;
    std::sort(uniq_f.begin(), uniq_f.end());
    uniq_f.erase(std::unique(uniq_f.begin(), uniq_f.end()), uniq_f.end());
    int nf = (int)uniq_f.size();
    std::vector<int> f_cnt((size_t)nf, 0);
    std::vector<int> tet2f((size_t)nt * 4);
    for (size_t i = 0; i < all_f.size(); i++) {
        int id = (int)(std::lower_bound(uniq_f.begin(), uniq_f.end(), all_f[i]) - uniq_f.begin());
        tet2f[i] = id;
        f_cnt[(size_t)id]++;
    }

    int n_edge_int = p - 1;
    std::vector<std::array<int, 3>> f_tup;
    for (int i = 1; i < p; i++)
        for (int j = 1; j < p - i; j++)
            f_tup.push_back({i, j, p - i - j});
    int n_face_int = (int)f_tup.size();
    std::vector<std::array<int, 4>> t_tup;
    for (int i = 1; i < p; i++)
        for (int j = 1; j < p - i; j++)
            for (int k = 1; k < p - i - j; k++)
                t_tup.push_back({i, j, k, p - i - j - k});
    int n_tet_int = (int)t_tup.size();
    int ndof_loc = (p + 1) * (p + 2) * (p + 3) / 6;
    if (ndof_cg != nv + ne * n_edge_int + nf * n_face_int + nt * n_tet_int) return false;

    int f_base0 = nv + ne * n_edge_int;
    int t_base0 = f_base0 + nf * n_face_int;
    // Exact structured grid-index boundary classification (zero coordinate tolerance!)
    auto on_dir_3d = [&](const int *vs, int cnt, bool include_cut) -> bool {
        if (!is_t2g) {
            bool wall_y = true, cut_z = include_cut, plane_x0 = is_a2u;
            for (int q = 0; q < cnt; q++) {
                int ix = vgrid[(size_t)vs[q]][0], iy = vgrid[(size_t)vs[q]][1], iz = vgrid[(size_t)vs[q]][2];
                if (!(iy == n && iz >= n)) wall_y = false;
                if (!(iz == n + m)) cut_z = false;
                if (!(ix == 0)) plane_x0 = false;
            }
            return wall_y || cut_z || plane_x0;
        } else {
            bool plane_y0 = true, wall_xz = true, wall_yz = true, wall_zx = true;
            bool cut_x = include_cut, cut_z = include_cut;
            for (int q = 0; q < cnt; q++) {
                int ix = vgrid[(size_t)vs[q]][0], iy = vgrid[(size_t)vs[q]][1], iz = vgrid[(size_t)vs[q]][2];
                if (!(iy == 0)) plane_y0 = false;
                if (!(ix == n && iz >= n)) wall_xz = false;
                if (!(iy == n && iz >= n)) wall_yz = false;
                if (!(iz == n && ix >= n)) wall_zx = false;
                if (!(ix == n + m)) cut_x = false;
                if (!(iz == n + m)) cut_z = false;
            }
            return plane_y0 || wall_xz || wall_yz || wall_zx || cut_x || cut_z;
        }
    };
    // Check Dirichlet BCs on u_fe bit-for-bit (vertices, edges, faces; tet interiors are strictly interior)
    for (int i = 0; i < nv; i++) {
        if (on_dir_3d(&i, 1, true) && u_fe[(size_t)i] != 0.0) {
            std::fprintf(stderr, "FAIL: 3D Dirichlet BC violated at vertex dof %d: %.17e\n", i, u_fe[(size_t)i]);
            return false;
        }
    }
    for (int e = 0; e < ne; e++) {
        int ev[2] = {uniq_e[(size_t)e].first, uniq_e[(size_t)e].second};
        if (on_dir_3d(ev, 2, true)) {
            for (int k = 0; k < n_edge_int; k++) {
                int did = nv + e * n_edge_int + k;
                if (u_fe[(size_t)did] != 0.0) {
                    std::fprintf(stderr, "FAIL: 3D Dirichlet BC violated at edge dof %d: %.17e\n", did, u_fe[(size_t)did]);
                    return false;
                }
            }
        }
    }
    for (int f = 0; f < nf; f++) {
        Face3 vg = uniq_f[(size_t)f];
        if (on_dir_3d(vg.data(), 3, true)) {
            for (int k = 0; k < n_face_int; k++) {
                int did = f_base0 + f * n_face_int + k;
                if (u_fe[(size_t)did] != 0.0) {
                    std::fprintf(stderr, "FAIL: 3D Dirichlet BC violated at face dof %d: %.17e\n", did, u_fe[(size_t)did]);
                    return false;
                }
            }
        }
    }

    std::vector<int> l2g((size_t)nt * (size_t)ndof_loc);
    for (int t = 0; t < nt; t++) {
        for (int q = 0; q < 4; q++) l2g[(size_t)t * (size_t)ndof_loc + (size_t)q] = elems_raw[(size_t)t * 4 + (size_t)q];
        int col = 4;
        for (int ei = 0; ei < 6; ei++) {
            int ge = tet2e[(size_t)t * 6 + (size_t)ei];
            int ori = e_ori[(size_t)t * 6 + (size_t)ei];
            for (int k = 0; k < n_edge_int; k++) {
                l2g[(size_t)t * (size_t)ndof_loc + (size_t)col] = nv + ge * n_edge_int + (ori ? k : (n_edge_int - 1 - k));
                col++;
            }
        }
        for (int fi = 0; fi < 4; fi++) {
            int gf = tet2f[(size_t)t * 4 + (size_t)fi];
            int vl[3] = {elems_raw[(size_t)t*4+(size_t)TET_F[fi][0]], elems_raw[(size_t)t*4+(size_t)TET_F[fi][1]], elems_raw[(size_t)t*4+(size_t)TET_F[fi][2]]};
            Face3 vg = uniq_f[(size_t)gf];
            int pos[3];
            for (int a = 0; a < 3; a++) pos[a] = (vg[0] == vl[a]) ? 0 : ((vg[1] == vl[a]) ? 1 : 2);
            for (const auto &tup : f_tup) {
                int gt[3];
                gt[pos[0]] = tup[0]; gt[pos[1]] = tup[1]; gt[pos[2]] = tup[2];
                int gd = -1;
                for (int idx = 0; idx < n_face_int; idx++)
                    if (f_tup[(size_t)idx][0] == gt[0] && f_tup[(size_t)idx][1] == gt[1] && f_tup[(size_t)idx][2] == gt[2]) { gd = idx; break; }
                if (gd < 0) return false;
                l2g[(size_t)t * (size_t)ndof_loc + (size_t)col] = f_base0 + gf * n_face_int + gd;
                col++;
            }
        }
        for (int k = 0; k < n_tet_int; k++) {
            l2g[(size_t)t * (size_t)ndof_loc + (size_t)col] = t_base0 + t * n_tet_int + k;
            col++;
        }
    }

    // 3. Bit-for-bit 3D H(div) continuity & Neumann/Cut flux check on q_K!
    auto tuples_f = tri_bary_lattice(p);
    int n_fdof = (int)tuples_f.size();
    int n_p = ndof_loc;
    int n_hom = (p + 1) * (p + 2) / 2;
    if (dim_rt != 3 * n_p + n_hom) return false;

    std::vector<std::vector<std::pair<int, int>>> face_occ((size_t)nf);
    for (int t = 0; t < nt; t++)
        for (int fi = 0; fi < 4; fi++)
            face_occ[(size_t)tet2f[(size_t)t * 4 + (size_t)fi]].push_back({t, fi});

    for (int f = 0; f < nf; f++) {
        Face3 vg = uniq_f[(size_t)f];
        bool is_bd = (f_cnt[(size_t)f] == 1);
        bool is_dir_f = is_bd && on_dir_3d(vg.data(), 3, false);
        if (is_bd && !is_dir_f) {
            auto [t0, fi0] = face_occ[(size_t)f][0];
            for (int d = 0; d < n_fdof; d++) {
                double qv = q_K[(size_t)t0 * (size_t)dim_rt + (size_t)(fi0 * n_fdof + d)];
                if (qv != 0.0) {
                    std::fprintf(stderr, "FAIL: 3D Neumann/cut flux non-zero on face %d: %.17e\n", f, qv);
                    return false;
                }
            }
        } else if (!is_bd) {
            if (face_occ[(size_t)f].size() != 2) return false;
            auto [t1, fi1] = face_occ[(size_t)f][0];
            auto [t2, fi2] = face_occ[(size_t)f][1];
            auto map_face = [&](int t, int fi, std::vector<int> &g2l) {
                g2l.assign((size_t)n_fdof, -1);
                int vl[3] = {elems_raw[(size_t)t*4+(size_t)TET_F[fi][0]], elems_raw[(size_t)t*4+(size_t)TET_F[fi][1]], elems_raw[(size_t)t*4+(size_t)TET_F[fi][2]]};
                int pos[3];
                for (int a = 0; a < 3; a++) pos[a] = (vg[0] == vl[a]) ? 0 : ((vg[1] == vl[a]) ? 1 : 2);
                for (int d = 0; d < n_fdof; d++) {
                    auto tup = tuples_f[(size_t)d];
                    int gt[3]; gt[pos[0]] = tup[0]; gt[pos[1]] = tup[1]; gt[pos[2]] = tup[2];
                    for (int gd = 0; gd < n_fdof; gd++)
                        if (tuples_f[(size_t)gd][0] == gt[0] && tuples_f[(size_t)gd][1] == gt[1] && tuples_f[(size_t)gd][2] == gt[2]) {
                            g2l[(size_t)gd] = fi * n_fdof + d; break;
                        }
                }
            };
            std::vector<int> m1, m2;
            map_face(t1, fi1, m1); map_face(t2, fi2, m2);
            for (int gd = 0; gd < n_fdof; gd++) {
                if (m1[(size_t)gd] < 0 || m2[(size_t)gd] < 0) return false;
                double q1 = q_K[(size_t)t1 * (size_t)dim_rt + (size_t)m1[(size_t)gd]];
                double q2 = q_K[(size_t)t2 * (size_t)dim_rt + (size_t)m2[(size_t)gd]];
                if ((q1 + q2) != 0.0) {
                    std::fprintf(stderr, "FAIL: 3D H(div) normal jump on face %d dof %d: %.17e\n", f, gd, q1 + q2);
                    return false;
                }
            }
        }
    }

    // 4. 256-bit certified reference 3D P_p / RT_p tables (cached by p)
    static std::map<int, RefTables3D> ref3_cache;
    const int n1d_arm = 14;
    if (ref3_cache.find(p) == ref3_cache.end()) {
        RefTables3D T;
        if (!build_ref_tables_3d_256(p, p + 3, n1d_arm, T)) return false;
        ref3_cache[p] = std::move(T);
    }
    const RefTables3D &RT3 = ref3_cache.at(p);
    const auto &exps_pk = RT3.exps_pk;
    const auto &exps_hom = RT3.exps_hom;
    const auto &C_pk = RT3.C_pk;
    const auto &C_rt = RT3.C_rt;
    const auto &qw_poly = RT3.qw_poly;
    const auto &qp_arm = RT3.qp_arm;
    const auto &qw_arm = RT3.qw_arm;
    const auto &p_phi = RT3.p_phi; const auto &p_gx = RT3.p_gx; const auto &p_gy = RT3.p_gy; const auto &p_gz = RT3.p_gz;
    const auto &p_qx = RT3.p_qx; const auto &p_qy = RT3.p_qy; const auto &p_qz = RT3.p_qz; const auto &p_dv = RT3.p_dv;
    const auto &a_phi = RT3.a_phi; const auto &a_gx = RT3.a_gx; const auto &a_gy = RT3.a_gy; const auto &a_gz = RT3.a_gz;
    const auto &a_qx = RT3.a_qx; const auto &a_qy = RT3.a_qy; const auto &a_qz = RT3.a_qz;
    size_t nqp = qw_poly.size(), nqa = qw_arm.size();

    // Exact 3D lift modes in Iv
    Iv L_iv = Iv::exact(L_d), mu_iv = Iv::exact(mu_d), pi_iv = iv_pi(), pi2_iv = iv_sqr(pi_iv), sqrt2_iv = iv_sqrt(Iv::exact(2.0));
    struct Mode3D { int arm, m1, m2; Iv om1, om2, nu, kap, c, alpha, coef; int kind; };
    // kind: 0 = cos*cos sym (A1g), 1 = sin*sin sym (A2u & T2g arm1), 2 = cos(x1)*sin(x2) (T2g arm3)
    std::vector<Mode3D> modes((size_t)M_tail);
    for (int mi = 0; mi < M_tail; mi++) {
        int arm = mode_spec[(size_t)mi][0], m1 = mode_spec[(size_t)mi][1], m2 = mode_spec[(size_t)mi][2];
        int kind = 0;
        Iv om1, om2;
        if (case_id == 2) {
            kind = 0; om1 = Iv::exact((double)(2 * m1 - 1)) * pi_iv; om2 = Iv::exact((double)(2 * m2 - 1)) * pi_iv;
        } else if (case_id == 4) {
            kind = 1; om1 = Iv::exact((double)(2 * m1)) * pi_iv; om2 = Iv::exact((double)(2 * m2)) * pi_iv;
        } else {
            if (arm == 3) { kind = 2; om1 = Iv::exact((double)(2 * m1 - 1)) * pi_iv; om2 = Iv::exact((double)(2 * m2)) * pi_iv; }
            else          { kind = 1; om1 = Iv::exact((double)(2 * m1)) * pi_iv; om2 = Iv::exact((double)(2 * m2)) * pi_iv; }
        }
        Iv nu = iv_sqr(om1) + iv_sqr(om2);
        Iv diff = nu - mu_iv;
        if (!(diff.lo() > 0.0)) return false;
        Iv kap = iv_sqrt(diff);
        Iv cm = -(kap * L_iv);
        Iv I_chi = L_iv * (Iv::exact(0.5) - cm / Iv::exact(12.0));
        Iv alpha = -(kap + iv_sqr(kap) * I_chi) / (mu_iv * nu * L_iv);
        modes[(size_t)mi] = {arm, m1, m2, om1, om2, nu, kap, cm, alpha, Iv::exact(c_tail[(size_t)mi]), kind};
    }

    // Pure-lift exact 1D arm & tail integrals
    std::vector<Iv> x1d, w1d;
    if (!leggauss_iv(6, x1d, w1d)) return false;
    Iv a0_tot = Iv::exact(0.0), a1_tot = Iv::exact(0.0), q2_tot = Iv::exact(0.0), div2_tot = Iv::exact(0.0);
    for (const auto &md : modes) {
        Iv c2 = iv_sqr(md.coef);
        Iv ichi2 = Iv::exact(0.0), idchi2 = Iv::exact(0.0), ig2 = Iv::exact(0.0), if2 = Iv::exact(0.0);
        for (size_t i = 0; i < x1d.size(); i++) {
            Iv t = Iv::exact(0.5) * (x1d[i] + Iv::exact(1.0));
            Iv w = Iv::exact(0.5) * w1d[i] * L_iv;
            Iv t2 = iv_sqr(t), t3 = t2 * t, t4 = t3 * t;
            Iv chi = (Iv::exact(3.0) - md.c) * t2 + (md.c - Iv::exact(2.0)) * t3;
            Iv dchi = (Iv::exact(2.0) * (Iv::exact(3.0) - md.c) * t + Iv::exact(3.0) * (md.c - Iv::exact(2.0)) * t2) / L_iv;
            Iv int_chi = L_iv * ((Iv::exact(3.0) - md.c) / Iv::exact(3.0) * t3 + (md.c - Iv::exact(2.0)) / Iv::exact(4.0) * t4);
            Iv int_bump = L_iv * (Iv::exact(3.0) * t2 - Iv::exact(2.0) * t3);
            Iv f = (iv_sqr(md.kap) / mu_iv) * int_chi + md.nu * md.alpha * int_bump;
            Iv g_v = chi / mu_iv + md.alpha * Iv::exact(6.0) * t * (Iv::exact(1.0) - t);
            ichi2  = ichi2  + w * iv_sqr(chi);
            idchi2 = idchi2 + w * iv_sqr(dchi);
            ig2    = ig2    + w * iv_sqr(g_v);
            if2    = if2    + w * iv_sqr(f);
        }
        a1_tot = a1_tot + c2 * ichi2;
        a0_tot = a0_tot + c2 * (md.nu * ichi2 + idchi2);
        q2_tot = q2_tot + c2 * (md.nu * ig2 + if2);
        Iv bt = Iv::exact(1.0) / (Iv::exact(2.0) * md.kap);
        Iv at = (iv_sqr(md.kap) + md.nu) / (Iv::exact(2.0) * md.kap);
        Iv qt = at / iv_sqr(mu_iv);
        a1_tot = a1_tot + c2 * bt;
        a0_tot = a0_tot + c2 * at;
        q2_tot = q2_tot + c2 * qt;
    }

    // 3D Bernstein-ellipse telescoping boxes (rho_ell = 4, N = 14)
    Iv rho_e = Iv::exact(4.0);
    Iv ar = (rho_e + Iv::exact(1.0) / rho_e) * Iv::exact(0.5);
    Iv br = (rho_e - Iv::exact(1.0) / rho_e) * Iv::exact(0.5);
    Iv err_c1 = Iv::exact(4.0) / (iv_pow(rho_e, 2 * n1d_arm) * (Iv::exact(1.0) - Iv::exact(1.0) / rho_e));
    double ar_h = (ar * Iv::exact(0.5)).hi, br_h = (br * Iv::exact(0.5)).hi;
    Civ zc = {Iv::exact(0.5) + Iv{ar_h, ar_h}, Iv{br_h, br_h}};
    Civ zr = {Iv::from_bounds(0.0, 1.0), Iv::exact(0.0)};
    struct Box3 { Civ xh, yh, zh, jac; };
    Civ tri_in[3][3] = {{zc, zr, zr}, {zr, zc, zr}, {zr, zr, zc}};
    Box3 boxes3[3];
    for (int bi = 0; bi < 3; bi++) {
        Civ u = tri_in[bi][0], v = tri_in[bi][1], w = tri_in[bi][2];
        Civ omu = Civ::exact(1.0) - u, omv = Civ::exact(1.0) - v;
        boxes3[bi] = {u, omu * v, omu * omv * w, (omu * omu) * omv};
    }

    auto eval_lift_iv = [&](int arm_t, Iv x1, Iv x2, Iv x3,
                            Iv &lp, Iv &lpx, Iv &lpy, Iv &lpz, Iv &lqx, Iv &lqy, Iv &lqz) {
        lp = lpx = lpy = lpz = lqx = lqy = lqz = Iv::exact(0.0);
        for (const auto &md : modes) {
            if (md.arm != arm_t) continue;
            Iv x_ax = (arm_t == 3) ? x3 : x1;
            Iv xa = (arm_t == 3) ? x1 : x2;
            Iv xb = (arm_t == 3) ? x2 : x3;
            Iv ts = (x_ax - Iv::exact(0.5)) / L_iv;
            Iv t2 = iv_sqr(ts), t3 = t2 * ts, t4 = t3 * ts;
            Iv chi = (Iv::exact(3.0) - md.c) * t2 + (md.c - Iv::exact(2.0)) * t3;
            Iv dchi = (Iv::exact(2.0) * (Iv::exact(3.0) - md.c) * ts + Iv::exact(3.0) * (md.c - Iv::exact(2.0)) * t2) / L_iv;
            Iv ichi = L_iv * ((Iv::exact(3.0) - md.c) / Iv::exact(3.0) * t3 + (md.c - Iv::exact(2.0)) / Iv::exact(4.0) * t4);
            Iv ibump = L_iv * (Iv::exact(3.0) * t2 - Iv::exact(2.0) * t3);
            Iv fv = (iv_sqr(md.kap) / mu_iv) * ichi + md.nu * md.alpha * ibump;
            Iv gv = chi / mu_iv + md.alpha * Iv::exact(6.0) * ts * (Iv::exact(1.0) - ts);

            Iv psi, pa, pb;
            if (md.kind == 2) {
                Iv sa, ca, sb, cb;
                iv_sincos(md.om1 * xa, sa, ca); iv_sincos(md.om2 * xb, sb, cb);
                Iv f1 = Iv::exact(2.0) * ca, df1 = Iv::exact(-2.0) * md.om1 * sa;
                Iv f2 = Iv::exact(2.0) * sb, df2 = Iv::exact(2.0) * md.om2 * cb;
                psi = f1 * f2; pa = df1 * f2; pb = f1 * df2;
            } else {
                Iv sa, ca, sb, cb;
                iv_sincos(md.om1 * xa, sa, ca); iv_sincos(md.om2 * xb, sb, cb);
                Iv f1 = (md.kind == 0) ? (Iv::exact(2.0) * ca) : (Iv::exact(2.0) * sa);
                Iv df1 = (md.kind == 0) ? (Iv::exact(-2.0) * md.om1 * sa) : (Iv::exact(2.0) * md.om1 * ca);
                Iv f2 = (md.kind == 0) ? (Iv::exact(2.0) * cb) : (Iv::exact(2.0) * sb);
                Iv df2 = (md.kind == 0) ? (Iv::exact(-2.0) * md.om2 * sb) : (Iv::exact(2.0) * md.om2 * cb);
                if (md.m1 == md.m2) {
                    psi = sqrt2_iv * f1 * f2; pa = sqrt2_iv * df1 * f2; pb = sqrt2_iv * f1 * df2;
                } else {
                    Iv s2a, c2a, s2b, c2b;
                    iv_sincos(md.om2 * xa, s2a, c2a); iv_sincos(md.om1 * xb, s2b, c2b);
                    Iv g1 = (md.kind == 0) ? (Iv::exact(2.0) * c2a) : (Iv::exact(2.0) * s2a);
                    Iv dg1 = (md.kind == 0) ? (Iv::exact(-2.0) * md.om2 * s2a) : (Iv::exact(2.0) * md.om2 * c2a);
                    Iv g2 = (md.kind == 0) ? (Iv::exact(2.0) * c2b) : (Iv::exact(2.0) * s2b);
                    Iv dg2 = (md.kind == 0) ? (Iv::exact(-2.0) * md.om1 * s2b) : (Iv::exact(2.0) * md.om1 * c2b);
                    psi = f1 * f2 + g1 * g2; pa = df1 * f2 + dg1 * g2; pb = f1 * df2 + g1 * dg2;
                }
            }
            lp = lp + md.coef * chi * psi;
            if (arm_t == 3) {
                lpx = lpx + md.coef * chi * pa; lpy = lpy + md.coef * chi * pb; lpz = lpz + md.coef * dchi * psi;
                lqx = lqx + md.coef * gv * pa;  lqy = lqy + md.coef * gv * pb;  lqz = lqz + md.coef * fv * psi;
            } else {
                lpx = lpx + md.coef * dchi * psi; lpy = lpy + md.coef * chi * pa; lpz = lpz + md.coef * chi * pb;
                lqx = lqx + md.coef * fv * psi;   lqy = lqy + md.coef * gv * pa;  lqz = lqz + md.coef * gv * pb;
            }
        }
    };

    auto eval_lift_civ = [&](int arm_t, Civ x1, Civ x2, Civ x3,
                             Civ &lp, Civ &lpx, Civ &lpy, Civ &lpz, Civ &lqx, Civ &lqy, Civ &lqz) {
        lp = lpx = lpy = lpz = lqx = lqy = lqz = Civ::exact(0.0);
        for (const auto &md : modes) {
            if (md.arm != arm_t) continue;
            Civ x_ax = (arm_t == 3) ? x3 : x1;
            Civ xa = (arm_t == 3) ? x1 : x2;
            Civ xb = (arm_t == 3) ? x2 : x3;
            Civ ts = (x_ax - Civ::exact(0.5)) * (Iv::exact(1.0) / L_iv);
            Civ t2 = ts * ts, t3 = t2 * ts, t4 = t3 * ts;
            Civ chi = (Iv::exact(3.0) - md.c) * t2 + (md.c - Iv::exact(2.0)) * t3;
            Civ dchi = ((Iv::exact(2.0) * (Iv::exact(3.0) - md.c)) * ts + (Iv::exact(3.0) * (md.c - Iv::exact(2.0))) * t2) * (Iv::exact(1.0) / L_iv);
            Civ ichi = L_iv * (((Iv::exact(3.0) - md.c) / Iv::exact(3.0)) * t3 + ((md.c - Iv::exact(2.0)) / Iv::exact(4.0)) * t4);
            Civ ibump = L_iv * (Iv::exact(3.0) * t2 - Iv::exact(2.0) * t3);
            Civ fv = (iv_sqr(md.kap) / mu_iv) * ichi + (md.nu * md.alpha) * ibump;
            Civ gv = (Iv::exact(1.0) / mu_iv) * chi + (md.alpha * Iv::exact(6.0)) * ts * (Civ::exact(1.0) - ts);

            Civ psi, pa, pb;
            if (md.kind == 2) {
                Civ sa, ca, sb, cb;
                civ_sincos(md.om1 * xa, sa, ca); civ_sincos(md.om2 * xb, sb, cb);
                Civ f1 = Iv::exact(2.0) * ca, df1 = (Iv::exact(-2.0) * md.om1) * sa;
                Civ f2 = Iv::exact(2.0) * sb, df2 = (Iv::exact(2.0) * md.om2) * cb;
                psi = f1 * f2; pa = df1 * f2; pb = f1 * df2;
            } else {
                Civ sa, ca, sb, cb;
                civ_sincos(md.om1 * xa, sa, ca); civ_sincos(md.om2 * xb, sb, cb);
                Civ f1 = (md.kind == 0) ? (Iv::exact(2.0) * ca) : (Iv::exact(2.0) * sa);
                Civ df1 = (md.kind == 0) ? ((Iv::exact(-2.0) * md.om1) * sa) : ((Iv::exact(2.0) * md.om1) * ca);
                Civ f2 = (md.kind == 0) ? (Iv::exact(2.0) * cb) : (Iv::exact(2.0) * sb);
                Civ df2 = (md.kind == 0) ? ((Iv::exact(-2.0) * md.om2) * sb) : ((Iv::exact(2.0) * md.om2) * cb);
                if (md.m1 == md.m2) {
                    psi = sqrt2_iv * (f1 * f2); pa = sqrt2_iv * (df1 * f2); pb = sqrt2_iv * (f1 * df2);
                } else {
                    Civ s2a, c2a, s2b, c2b;
                    civ_sincos(md.om2 * xa, s2a, c2a); civ_sincos(md.om1 * xb, s2b, c2b);
                    Civ g1 = (md.kind == 0) ? (Iv::exact(2.0) * c2a) : (Iv::exact(2.0) * s2a);
                    Civ dg1 = (md.kind == 0) ? ((Iv::exact(-2.0) * md.om2) * s2a) : ((Iv::exact(2.0) * md.om2) * c2a);
                    Civ g2 = (md.kind == 0) ? (Iv::exact(2.0) * c2b) : (Iv::exact(2.0) * s2b);
                    Civ dg2 = (md.kind == 0) ? ((Iv::exact(-2.0) * md.om1) * s2b) : ((Iv::exact(2.0) * md.om1) * c2b);
                    psi = f1 * f2 + g1 * g2; pa = df1 * f2 + dg1 * g2; pb = f1 * df2 + g1 * dg2;
                }
            }
            lp = lp + md.coef * chi * psi;
            if (arm_t == 3) {
                lpx = lpx + md.coef * chi * pa; lpy = lpy + md.coef * chi * pb; lpz = lpz + md.coef * dchi * psi;
                lqx = lqx + md.coef * gv * pa;  lqy = lqy + md.coef * gv * pb;  lqz = lqz + md.coef * fv * psi;
            } else {
                lpx = lpx + md.coef * dchi * psi; lpy = lpy + md.coef * chi * pa; lpz = lpz + md.coef * chi * pb;
                lqx = lqx + md.coef * fv * psi;   lqy = lqy + md.coef * gv * pa;  lqz = lqz + md.coef * gv * pb;
            }
        }
    };

    double sum_rem_a0 = 0.0;
    std::vector<Iv> u_loc((size_t)ndof_loc), q_loc((size_t)dim_rt);


    for (int t = 0; t < nt; t++) {
        int v0 = elems_raw[(size_t)t*4], v1 = elems_raw[(size_t)t*4+1], v2 = elems_raw[(size_t)t*4+2], v3i = elems_raw[(size_t)t*4+3];
        Iv p0[3] = {Iv::exact(coords_raw[(size_t)v0*3]), Iv::exact(coords_raw[(size_t)v0*3+1]), Iv::exact(coords_raw[(size_t)v0*3+2])};
        Iv B[3][3];
        int vs[3] = {v1, v2, v3i};
        for (int d = 0; d < 3; d++)
            for (int c = 0; c < 3; c++) B[d][c] = Iv::exact(coords_raw[(size_t)vs[c]*3+(size_t)d]) - p0[d];
        Iv det = B[0][0]*(B[1][1]*B[2][2]-B[1][2]*B[2][1])
               - B[0][1]*(B[1][0]*B[2][2]-B[1][2]*B[2][0])
               + B[0][2]*(B[1][0]*B[2][1]-B[1][1]*B[2][0]);
        if (!(det.lo() > 0.0)) return false;
        Iv invdet = Iv::exact(1.0) / det;
        Iv I[3][3];
        I[0][0] =  (B[1][1]*B[2][2] - B[1][2]*B[2][1]) * invdet;
        I[0][1] = -(B[0][1]*B[2][2] - B[0][2]*B[2][1]) * invdet;
        I[0][2] =  (B[0][1]*B[1][2] - B[0][2]*B[1][1]) * invdet;
        I[1][0] = -(B[1][0]*B[2][2] - B[1][2]*B[2][0]) * invdet;
        I[1][1] =  (B[0][0]*B[2][2] - B[0][2]*B[2][0]) * invdet;
        I[1][2] = -(B[0][0]*B[1][2] - B[0][2]*B[1][0]) * invdet;
        I[2][0] =  (B[1][0]*B[2][1] - B[1][1]*B[2][0]) * invdet;
        I[2][1] = -(B[0][0]*B[2][1] - B[0][1]*B[2][0]) * invdet;
        I[2][2] =  (B[0][0]*B[1][1] - B[0][1]*B[1][0]) * invdet;

        for (int i = 0; i < ndof_loc; i++) u_loc[(size_t)i] = Iv::exact(u_fe[(size_t)l2g[(size_t)t * (size_t)ndof_loc + (size_t)i]]);
        for (int i = 0; i < dim_rt; i++) q_loc[(size_t)i] = Iv::exact(q_K[(size_t)t * (size_t)dim_rt + (size_t)i]);

        // Pure-FE exact Gauss-Legendre sum-of-squares (zero interval wrapping!)
        Iv e_a1 = Iv::exact(0.0), e_a0 = Iv::exact(0.0), e_q2 = Iv::exact(0.0), e_div2 = Iv::exact(0.0);
        for (size_t q = 0; q < nqp; q++) {
            Iv wq = qw_poly[q] * det;
            Iv uv = Iv::exact(0.0), uhx = Iv::exact(0.0), uhy = Iv::exact(0.0), uhz = Iv::exact(0.0);
            for (int i = 0; i < ndof_loc; i++) {
                uv  = uv  + p_phi[q][(size_t)i] * u_loc[(size_t)i];
                uhx = uhx + p_gx[q][(size_t)i]  * u_loc[(size_t)i];
                uhy = uhy + p_gy[q][(size_t)i]  * u_loc[(size_t)i];
                uhz = uhz + p_gz[q][(size_t)i]  * u_loc[(size_t)i];
            }
            Iv ux = I[0][0]*uhx + I[1][0]*uhy + I[2][0]*uhz;
            Iv uy = I[0][1]*uhx + I[1][1]*uhy + I[2][1]*uhz;
            Iv uz = I[0][2]*uhx + I[1][2]*uhy + I[2][2]*uhz;
            Iv qhx = Iv::exact(0.0), qhy = Iv::exact(0.0), qhz = Iv::exact(0.0), dvh = Iv::exact(0.0);
            for (int i = 0; i < dim_rt; i++) {
                qhx = qhx + p_qx[q][(size_t)i] * q_loc[(size_t)i];
                qhy = qhy + p_qy[q][(size_t)i] * q_loc[(size_t)i];
                qhz = qhz + p_qz[q][(size_t)i] * q_loc[(size_t)i];
                dvh = dvh + p_dv[q][(size_t)i] * q_loc[(size_t)i];
            }
            Iv qx = invdet * (B[0][0]*qhx + B[0][1]*qhy + B[0][2]*qhz);
            Iv qy = invdet * (B[1][0]*qhx + B[1][1]*qhy + B[1][2]*qhz);
            Iv qz = invdet * (B[2][0]*qhx + B[2][1]*qhy + B[2][2]*qhz);
            Iv dv = invdet * dvh;
            e_a1   = e_a1   + wq * iv_sqr(uv);
            e_a0   = e_a0   + wq * (iv_sqr(ux) + iv_sqr(uy) + iv_sqr(uz));
            e_q2   = e_q2   + wq * (iv_sqr(qx) + iv_sqr(qy) + iv_sqr(qz));
            e_div2 = e_div2 + wq * iv_sqr(dv + uv);
        }

        int arm_t = (int)arm_id[(size_t)t];
        if (arm_t > 0) {
            for (size_t q = 0; q < nqa; q++) {
                Iv wq = qw_arm[q] * det;
                Iv xh = qp_arm[q][0], yh = qp_arm[q][1], zh = qp_arm[q][2];
                Iv px = p0[0] + B[0][0]*xh + B[0][1]*yh + B[0][2]*zh;
                Iv py = p0[1] + B[1][0]*xh + B[1][1]*yh + B[1][2]*zh;
                Iv pz = p0[2] + B[2][0]*xh + B[2][1]*yh + B[2][2]*zh;
                Iv lp, lpx, lpy, lpz, lqx, lqy, lqz;
                eval_lift_iv(arm_t, px, py, pz, lp, lpx, lpy, lpz, lqx, lqy, lqz);
                Iv uv = Iv::exact(0.0), uhx = Iv::exact(0.0), uhy = Iv::exact(0.0), uhz = Iv::exact(0.0);
                for (int i = 0; i < ndof_loc; i++) {
                    uv  = uv  + a_phi[q][(size_t)i] * u_loc[(size_t)i];
                    uhx = uhx + a_gx[q][(size_t)i]  * u_loc[(size_t)i];
                    uhy = uhy + a_gy[q][(size_t)i]  * u_loc[(size_t)i];
                    uhz = uhz + a_gz[q][(size_t)i]  * u_loc[(size_t)i];
                }
                Iv ux = I[0][0]*uhx + I[1][0]*uhy + I[2][0]*uhz;
                Iv uy = I[0][1]*uhx + I[1][1]*uhy + I[2][1]*uhz;
                Iv uz = I[0][2]*uhx + I[1][2]*uhy + I[2][2]*uhz;
                Iv qhx = Iv::exact(0.0), qhy = Iv::exact(0.0), qhz = Iv::exact(0.0);
                for (int i = 0; i < dim_rt; i++) {
                    qhx = qhx + a_qx[q][(size_t)i] * q_loc[(size_t)i];
                    qhy = qhy + a_qy[q][(size_t)i] * q_loc[(size_t)i];
                    qhz = qhz + a_qz[q][(size_t)i] * q_loc[(size_t)i];
                }
                Iv qx = invdet * (B[0][0]*qhx + B[0][1]*qhy + B[0][2]*qhz);
                Iv qy = invdet * (B[1][0]*qhx + B[1][1]*qhy + B[1][2]*qhz);
                Iv qz = invdet * (B[2][0]*qhx + B[2][1]*qhy + B[2][2]*qhz);
                e_a1 = e_a1 + Iv::exact(2.0) * wq * (uv * lp);
                e_a0 = e_a0 + Iv::exact(2.0) * wq * (ux * lpx + uy * lpy + uz * lpz);
                e_q2 = e_q2 + Iv::exact(2.0) * wq * (qx * lqx + qy * lqy + qz * lqz);
            }
            // Monomial coeffs for 3D telescoping Bernstein-ellipse complex-box remainder
            std::vector<Iv> u_mon((size_t)ndof_loc, Iv::exact(0.0)), q_mon((size_t)dim_rt, Iv::exact(0.0));
            for (int k = 0; k < ndof_loc; k++)
                for (int j = 0; j < ndof_loc; j++)
                    u_mon[(size_t)k] = u_mon[(size_t)k] + C_pk[(size_t)k * (size_t)ndof_loc + (size_t)j] * u_loc[(size_t)j];
            for (int k = 0; k < dim_rt; k++)
                for (int j = 0; j < dim_rt; j++)
                    q_mon[(size_t)k] = q_mon[(size_t)k] + C_rt[(size_t)k * (size_t)dim_rt + (size_t)j] * q_loc[(size_t)j];

            double fac = (Iv::exact(2.0) * det * err_c1).hi;
            double ra1 = 0.0, ra0 = 0.0, rq2 = 0.0;
            for (int bi = 0; bi < 3; bi++) {
                Civ zxh = boxes3[bi].xh, zyh = boxes3[bi].yh, zzh = boxes3[bi].zh, zjac = boxes3[bi].jac;
                Civ zu = Civ::exact(0.0), zuhx = Civ::exact(0.0), zuhy = Civ::exact(0.0), zuhz = Civ::exact(0.0);
                for (int k = 0; k < ndof_loc; k++) {
                    int ea = exps_pk[(size_t)k][0], eb = exps_pk[(size_t)k][1], ec = exps_pk[(size_t)k][2];
                    Civ ck = Civ::real(u_mon[(size_t)k]);
                    zu = zu + ck * civ_pow(zxh, ea) * civ_pow(zyh, eb) * civ_pow(zzh, ec);
                    if (ea > 0) zuhx = zuhx + ck * Iv::exact((double)ea) * civ_pow(zxh, ea-1) * civ_pow(zyh, eb) * civ_pow(zzh, ec);
                    if (eb > 0) zuhy = zuhy + ck * Iv::exact((double)eb) * civ_pow(zxh, ea) * civ_pow(zyh, eb-1) * civ_pow(zzh, ec);
                    if (ec > 0) zuhz = zuhz + ck * Iv::exact((double)ec) * civ_pow(zxh, ea) * civ_pow(zyh, eb) * civ_pow(zzh, ec-1);
                }
                Civ zux = I[0][0]*zuhx + I[1][0]*zuhy + I[2][0]*zuhz;
                Civ zuy = I[0][1]*zuhx + I[1][1]*zuhy + I[2][1]*zuhz;
                Civ zuz = I[0][2]*zuhx + I[1][2]*zuhy + I[2][2]*zuhz;
                Civ zqhx = Civ::exact(0.0), zqhy = Civ::exact(0.0), zqhz = Civ::exact(0.0);
                for (int k = 0; k < n_p; k++) {
                    Civ mv = civ_pow(zxh, exps_pk[(size_t)k][0]) * civ_pow(zyh, exps_pk[(size_t)k][1]) * civ_pow(zzh, exps_pk[(size_t)k][2]);
                    zqhx = zqhx + q_mon[(size_t)k] * mv;
                    zqhy = zqhy + q_mon[(size_t)(n_p + k)] * mv;
                    zqhz = zqhz + q_mon[(size_t)(2 * n_p + k)] * mv;
                }
                for (int k = 0; k < n_hom; k++) {
                    Civ mv = civ_pow(zxh, exps_hom[(size_t)k][0]) * civ_pow(zyh, exps_hom[(size_t)k][1]) * civ_pow(zzh, exps_hom[(size_t)k][2]);
                    Civ ck = Civ::real(q_mon[(size_t)(3 * n_p + k)]);
                    zqhx = zqhx + ck * zxh * mv; zqhy = zqhy + ck * zyh * mv; zqhz = zqhz + ck * zzh * mv;
                }
                Civ zqx = invdet * (B[0][0]*zqhx + B[0][1]*zqhy + B[0][2]*zqhz);
                Civ zqy = invdet * (B[1][0]*zqhx + B[1][1]*zqhy + B[1][2]*zqhz);
                Civ zqz = invdet * (B[2][0]*zqhx + B[2][1]*zqhy + B[2][2]*zqhz);
                Civ zpx = Civ::real(p0[0]) + B[0][0]*zxh + B[0][1]*zyh + B[0][2]*zzh;
                Civ zpy = Civ::real(p0[1]) + B[1][0]*zxh + B[1][1]*zyh + B[1][2]*zzh;
                Civ zpz = Civ::real(p0[2]) + B[2][0]*zxh + B[2][1]*zyh + B[2][2]*zzh;
                Civ zlp, zlpx, zlpy, zlpz, zlqx, zlqy, zlqz;
                eval_lift_civ(arm_t, zpx, zpy, zpz, zlp, zlpx, zlpy, zlpz, zlqx, zlqy, zlqz);
                ra1 = ra1 + fac * civ_abs_upper(zjac * zu * zlp);
                ra0 = ra0 + fac * civ_abs_upper(zjac * (zux*zlpx + zuy*zlpy + zuz*zlpz));
                rq2 = rq2 + fac * civ_abs_upper(zjac * (zqx*zlqx + zqy*zlqy + zqz*zlqz));
            }
            sum_rem_a0 = sum_rem_a0 + ra0;
            e_a1 = e_a1 + Iv{ra1, ra1};
            e_a0 = e_a0 + Iv{ra0, ra0};
            e_q2 = e_q2 + Iv{rq2, rq2};
        }
        a1_tot = a1_tot + e_a1;
        a0_tot = a0_tot + e_a0;
        q2_tot = q2_tot + e_q2;
        div2_tot = div2_tot + e_div2;
    }

    Iv rho = Iv::exact(rho_pi2_d) * pi2_iv;
    Iv lam_r = Iv::exact(lam_rough_pi2_d) * pi2_iv;
    if (!(a1_tot.lo() > 0.0 && a0_tot.lo() > 0.0 && q2_tot.lo() > 0.0)) return false;
    Iv ub = (a0_tot / a1_tot) / pi2_iv;
    if (!(rho.lo() > (a0_tot / a1_tot).hi)) {
        std::fprintf(stderr, "FAIL: 3D essential-spectrum validity failed\n");
        return false;
    }
    Iv a2_rig = iv_sqr(iv_sqrt(q2_tot) + iv_sqrt(div2_tot) / iv_sqrt(lam_r));
    Iv num = rho * a1_tot - a0_tot;
    Iv den = rho * a2_rig - a1_tot;
    if (!(num.lo() > 0.0 && den.lo() > 0.0)) return false;
    Iv lb = (num / den) / pi2_iv;
    if (!(lb.lo() < ub.hi)) return false;

    res.case_id = case_id;
    res.lb_pi2 = lb.lo();
    res.ub_pi2 = ub.hi;
    res.rel_w = (ub.hi - lb.lo()) / ub.hi;
    res.div_res_hi = iv_sqrt(div2_tot).hi;
    res.rem_a0_hi = sum_rem_a0;
    return true;
}

static bool verify_enc_file(const std::string &path,
                            const std::map<std::string, CrResult> &cr_res,
                            EncResult &res) {
    FILE *fp = std::fopen(path.c_str(), "rb");
    if (!fp) { std::fprintf(stderr, "FAIL: cannot open %s\n", path.c_str()); return false; }
    char magic[8];
    if (std::fread(magic, 1, 8, fp) != 8 || std::memcmp(magic, "WG3DENC1", 8) != 0) { std::fclose(fp); return false; }
    int32_t hdr[10];
    double scl[4];
    if (std::fread(hdr, 4, 10, fp) != 10 || std::fread(scl, 8, 4, fp) != 4) { std::fclose(fp); return false; }
    int dim = hdr[0], case_id = hdr[1], p = hdr[2], n = hdr[3], m = hdr[4];
    int nv = hdr[5], nt = hdr[6], ndof_cg = hdr[7], dim_rt = hdr[8], M_tail = hdr[9];
    double L = scl[0], mu = scl[1], rho_pi2 = scl[2], lam_rough_pi2 = scl[3];
    if ((dim != 2 && dim != 3) || case_id < 0 || case_id > 4 || p < 1 || p > 5 ||
        (dim == 2 && case_id != 0 && case_id != 1) ||
        (dim == 3 && (case_id < 2 || case_id > 4)) ||
        n <= 0 || m <= 0 || nv <= 0 || nt <= 0 || ndof_cg <= 0 || dim_rt <= 0 || M_tail <= 0 || M_tail > 20) {
        std::fclose(fp); return false;
    }
    if (!(std::isfinite(L) && std::isfinite(mu) && std::isfinite(rho_pi2) && std::isfinite(lam_rough_pi2) &&
          L > 0.0 && mu > 0.0 && rho_pi2 > 0.0 && lam_rough_pi2 > 0.0)) {
        std::fclose(fp); return false;
    }
    // Check rho_pi2 matches exact theoretical threshold for case_id!
    const double exp_rho[5] = {1.0, 4.0, 2.0, 5.0, 8.0};
    const char *lb1_tag[5] = {"2d_pp_lb1", "2d_mm_lb1", "3d_ppp_lb1", "3d_pmm_lb1", "3d_mmm_lb1"};
    if (rho_pi2 != exp_rho[case_id]) { std::fclose(fp); return false; }
    // Non-circularity check: lam_rough_pi2 MUST be strictly <= certified CR lb1!
    auto it = cr_res.find(lb1_tag[case_id]);
    if (it == cr_res.end() || !(lam_rough_pi2 <= it->second.lb_pi2_lo)) {
        std::fprintf(stderr, "FAIL: lam_rough_pi2=%.6f not certified by CR %s\n", lam_rough_pi2, lb1_tag[case_id]);
        std::fclose(fp); return false;
    }

    std::vector<std::array<int, 3>> mode_spec((size_t)M_tail);
    for (int i = 0; i < M_tail; i++) {
        int32_t ms[3];
        if (std::fread(ms, 4, 3, fp) != 3) { std::fclose(fp); return false; }
        mode_spec[(size_t)i] = {ms[0], ms[1], ms[2]};
    }
    // Check modes are valid and distinct!
    for (int i = 0; i < M_tail; i++) {
        int arm = mode_spec[(size_t)i][0], m1 = mode_spec[(size_t)i][1], m2 = mode_spec[(size_t)i][2];
        if (dim == 2) {
            if (arm != 2 || m1 < 1 || m2 != 0) { std::fclose(fp); return false; }
        } else {
            if (m1 < 1 || m2 < 1) { std::fclose(fp); return false; }
            if (case_id == 2 || case_id == 4) {
                if (arm != 3 || m1 > m2) { std::fclose(fp); return false; }
            } else {
                if (arm != 1 && arm != 3) { std::fclose(fp); return false; }
                if (arm == 1 && m1 > m2) { std::fclose(fp); return false; }
            }
        }
        for (int j = i + 1; j < M_tail; j++)
            if (mode_spec[(size_t)i] == mode_spec[(size_t)j]) { std::fclose(fp); return false; }
    }

    std::vector<double> coords((size_t)nv * (size_t)dim);
    std::vector<int32_t> elems((size_t)nt * (size_t)(dim + 1));
    std::vector<int8_t> arm_id((size_t)nt);
    std::vector<double> u_fe((size_t)ndof_cg);
    std::vector<double> c_tail((size_t)M_tail);
    std::vector<double> q_K((size_t)nt * (size_t)dim_rt);

    if (std::fread(coords.data(), 8, coords.size(), fp) != coords.size() ||
        std::fread(elems.data(), 4, elems.size(), fp) != elems.size() ||
        std::fread(arm_id.data(), 1, arm_id.size(), fp) != arm_id.size() ||
        std::fread(u_fe.data(), 8, u_fe.size(), fp) != u_fe.size() ||
        std::fread(c_tail.data(), 8, c_tail.size(), fp) != c_tail.size() ||
        std::fread(q_K.data(), 8, q_K.size(), fp) != q_K.size()) {
        std::fclose(fp); return false;
    }
    if (std::fgetc(fp) != EOF) { std::fclose(fp); return false; }
    std::fclose(fp);

    for (double v : coords) if (!std::isfinite(v)) return false;
    for (double v : u_fe) if (!std::isfinite(v)) return false;
    for (double v : c_tail) if (!std::isfinite(v)) return false;
    for (double v : q_K) if (!std::isfinite(v)) return false;

    if (dim == 2) {
        if (case_id != 0 && case_id != 1) return false;
        return verify_2d_enc(case_id, p, n, m, L, mu, rho_pi2, lam_rough_pi2, mode_spec,
                             coords, elems, arm_id, u_fe, c_tail, q_K, res);
    } else {
        if (case_id < 2 || case_id > 4) return false;
        return verify_3d_enc(case_id, p, n, m, L, mu, rho_pi2, lam_rough_pi2, mode_spec,
                             coords, elems, arm_id, u_fe, c_tail, q_K, res);
    }
}

} // namespace wg

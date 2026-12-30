#pragma once
#include "fp256.hpp"
#include <array>
#include <vector>

namespace wg {

static inline Ball256 legendre_shifted_256(int k, const Ball256 &t) {
    Ball256 s = b256_sub(b256_mul(Ball256::from_int(2), t), Ball256::from_int(1));
    if (k == 0) return Ball256::from_int(1);
    if (k == 1) return s;
    Ball256 p0 = Ball256::from_int(1), p1 = s;
    for (int j = 2; j <= k; j++) {
        Ball256 pk = b256_div(
            b256_sub(b256_mul(b256_mul(Ball256::from_int(2 * j - 1), s), p1),
                     b256_mul(Ball256::from_int(j - 1), p0)),
            Ball256::from_int(j));
        p0 = p1; p1 = pk;
    }
    return p1;
}

struct RefTables2D {
    std::vector<std::array<int, 2>> exps_pk, exps_hom;
    std::vector<Iv> C_pk, C_rt;
    std::vector<std::array<Iv, 2>> qp_poly, qp_arm;
    std::vector<Iv> qw_poly, qw_arm;
    std::vector<std::vector<Iv>> p_phi, p_gx, p_gy, p_qx, p_qy, p_dv;
    std::vector<std::vector<Ball256>> p_phi_256, p_dv_256;
    std::vector<std::vector<Iv>> a_phi, a_gx, a_gy, a_qx, a_qy;
};

static inline bool build_ref_tables_2d_256(int p, int n1d_poly, int n1d_arm, RefTables2D &T) {
    const int TRI_E[3][2] = {{0, 1}, {1, 2}, {2, 0}};
    T.exps_pk.clear();
    for (int deg = 0; deg <= p; deg++)
        for (int a = deg; a >= 0; a--)
            T.exps_pk.push_back({a, deg - a});
    int ndof_loc = (int)T.exps_pk.size();
    T.exps_hom.clear();
    for (int b = 0; b <= p; b++) T.exps_hom.push_back({p - b, b});
    int dim_rt = 2 * ndof_loc + (p + 1);

    Ball256 v2[3][2] = {{Ball256::from_int(0), Ball256::from_int(0)},
                        {Ball256::from_int(1), Ball256::from_int(0)},
                        {Ball256::from_int(0), Ball256::from_int(1)}};
    std::vector<std::array<Ball256, 2>> nodes;
    for (int i = 0; i < 3; i++) nodes.push_back({v2[i][0], v2[i][1]});
    Ball256 bp = Ball256::from_int(p), one = Ball256::from_int(1), half = Ball256::from_double(0.5);
    for (int ei = 0; ei < 3; ei++) {
        int a = TRI_E[ei][0], b = TRI_E[ei][1];
        for (int k = 1; k < p; k++) {
            Ball256 s = b256_div(Ball256::from_int(k), bp), oms = b256_sub(one, s);
            nodes.push_back({b256_add(b256_mul(oms, v2[a][0]), b256_mul(s, v2[b][0])),
                             b256_add(b256_mul(oms, v2[a][1]), b256_mul(s, v2[b][1]))});
        }
    }
    for (int i = 1; i < p; i++)
        for (int j = 1; j < p - i; j++)
            nodes.push_back({b256_div(Ball256::from_int(i), bp), b256_div(Ball256::from_int(j), bp)});

    std::vector<Ball256> V_pk((size_t)ndof_loc * (size_t)ndof_loc);
    for (int r = 0; r < ndof_loc; r++)
        for (int c = 0; c < ndof_loc; c++)
            V_pk[(size_t)r * (size_t)ndof_loc + (size_t)c] = b256_mul(b256_pow(nodes[(size_t)r][0], T.exps_pk[(size_t)c][0]),
                                                                       b256_pow(nodes[(size_t)r][1], T.exps_pk[(size_t)c][1]));
    std::vector<Ball256> C_pk_256;
    if (!invert_256_matrix(V_pk, ndof_loc, C_pk_256)) return false;

    auto eval_raw = [&](const Ball256 &x, const Ball256 &y,
                        std::vector<Ball256> &qx, std::vector<Ball256> &qy, std::vector<Ball256> &dv) {
        qx.assign((size_t)dim_rt, Ball256::zero());
        qy.assign((size_t)dim_rt, Ball256::zero());
        dv.assign((size_t)dim_rt, Ball256::zero());
        for (int k = 0; k < ndof_loc; k++) {
            int a = T.exps_pk[(size_t)k][0], b = T.exps_pk[(size_t)k][1];
            Ball256 mv = b256_mul(b256_pow(x, a), b256_pow(y, b));
            qx[(size_t)k] = mv; qy[(size_t)(ndof_loc + k)] = mv;
            if (a > 0) dv[(size_t)k] = b256_mul(Ball256::from_int(a), b256_mul(b256_pow(x, a - 1), b256_pow(y, b)));
            if (b > 0) dv[(size_t)(ndof_loc + k)] = b256_mul(Ball256::from_int(b), b256_mul(b256_pow(x, a), b256_pow(y, b - 1)));
        }
        for (int k = 0; k <= p; k++) {
            int a = T.exps_hom[(size_t)k][0], b = T.exps_hom[(size_t)k][1];
            Ball256 mv = b256_mul(b256_pow(x, a), b256_pow(y, b));
            qx[(size_t)(2 * ndof_loc + k)] = b256_mul(x, mv);
            qy[(size_t)(2 * ndof_loc + k)] = b256_mul(y, mv);
            dv[(size_t)(2 * ndof_loc + k)] = b256_mul(Ball256::from_int(p + 2), mv);
        }
    };

    auto tri_q256 = [&](int n1d, std::vector<std::array<Ball256, 2>> &qpts, std::vector<Ball256> &qw) -> bool {
        std::vector<Ball256> xs, ws;
        if (!leggauss_256(n1d, xs, ws)) return false;
        qpts.clear(); qw.clear();
        for (int i = 0; i < n1d; i++) {
            Ball256 u = b256_mul(half, b256_add(xs[(size_t)i], one)), wu = b256_mul(half, ws[(size_t)i]), omu = b256_sub(one, u);
            for (int j = 0; j < n1d; j++) {
                Ball256 v = b256_mul(half, b256_add(xs[(size_t)j], one)), wv = b256_mul(half, ws[(size_t)j]);
                qpts.push_back({u, b256_mul(omu, v)});
                qw.push_back(b256_mul(b256_mul(wu, wv), omu));
            }
        }
        return true;
    };

    std::vector<Ball256> gxe, gwe;
    if (!leggauss_256(p + 3, gxe, gwe)) return false;
    std::vector<Ball256> D_rt((size_t)dim_rt * (size_t)dim_rt, Ball256::zero());
    int row = 0;
    const int64_t enx[3] = {0, 1, -1}, eny[3] = {-1, 1, 0};
    for (int ei = 0; ei < 3; ei++) {
        int a = TRI_E[ei][0], b = TRI_E[ei][1];
        for (int k = 0; k <= p; k++) {
            for (size_t q = 0; q < gxe.size(); q++) {
                Ball256 t = b256_mul(half, b256_add(gxe[q], one)), wt = b256_mul(half, gwe[q]);
                Ball256 lk = legendre_shifted_256(k, t), omt = b256_sub(one, t);
                Ball256 px = b256_add(b256_mul(omt, v2[a][0]), b256_mul(t, v2[b][0]));
                Ball256 py = b256_add(b256_mul(omt, v2[a][1]), b256_mul(t, v2[b][1]));
                std::vector<Ball256> qx, qy, dv;
                eval_raw(px, py, qx, qy, dv);
                for (int j = 0; j < dim_rt; j++) {
                    Ball256 fl = b256_add(b256_mul(qx[(size_t)j], Ball256::from_int(enx[ei])),
                                          b256_mul(qy[(size_t)j], Ball256::from_int(eny[ei])));
                    D_rt[(size_t)row * (size_t)dim_rt + (size_t)j] = b256_add(D_rt[(size_t)row * (size_t)dim_rt + (size_t)j], b256_mul(b256_mul(wt, fl), lk));
                }
            }
            row++;
        }
    }
    std::vector<std::array<Ball256, 2>> qpp, qpa;
    std::vector<Ball256> qwp, qwa;
    if (!tri_q256(n1d_poly, qpp, qwp)) return false;
    if (!tri_q256(n1d_arm, qpa, qwa)) return false;

    for (int deg = 0; deg <= p - 1; deg++) {
        for (int ea = deg; ea >= 0; ea--) {
            int eb = deg - ea;
            for (int comp = 0; comp < 2; comp++) {
                for (size_t q = 0; q < qpp.size(); q++) {
                    Ball256 mv = b256_mul(qwp[q], b256_mul(b256_pow(qpp[q][0], ea), b256_pow(qpp[q][1], eb)));
                    std::vector<Ball256> qx, qy, dv;
                    eval_raw(qpp[q][0], qpp[q][1], qx, qy, dv);
                    const auto &qc = (comp == 0) ? qx : qy;
                    for (int j = 0; j < dim_rt; j++)
                        D_rt[(size_t)row * (size_t)dim_rt + (size_t)j] = b256_add(D_rt[(size_t)row * (size_t)dim_rt + (size_t)j], b256_mul(mv, qc[(size_t)j]));
                }
                row++;
            }
        }
    }
    if (row != dim_rt) return false;
    std::vector<Ball256> C_rt_256;
    if (!invert_256_matrix(D_rt, dim_rt, C_rt_256)) return false;

    T.C_pk.resize(C_pk_256.size());
    for (size_t i = 0; i < C_pk_256.size(); i++) T.C_pk[i] = C_pk_256[i].to_iv();
    T.C_rt.resize(C_rt_256.size());
    for (size_t i = 0; i < C_rt_256.size(); i++) T.C_rt[i] = C_rt_256[i].to_iv();

    auto fill_table = [&](const std::vector<std::array<Ball256, 2>> &qpts, const std::vector<Ball256> &qw,
                          std::vector<std::array<Iv, 2>> &qp_iv, std::vector<Iv> &qw_iv,
                          std::vector<std::vector<Iv>> &o_phi, std::vector<std::vector<Iv>> &o_gx, std::vector<std::vector<Iv>> &o_gy,
                          std::vector<std::vector<Iv>> &o_qx, std::vector<std::vector<Iv>> &o_qy, std::vector<std::vector<Iv>> *o_dv, std::vector<std::vector<Ball256>> *o_phi256 = nullptr, std::vector<std::vector<Ball256>> *o_dv256 = nullptr) {
        size_t nq = qpts.size();
        qp_iv.resize(nq); qw_iv.resize(nq);
        o_phi.assign(nq, std::vector<Iv>((size_t)ndof_loc));
        o_gx.assign(nq, std::vector<Iv>((size_t)ndof_loc));
        o_gy.assign(nq, std::vector<Iv>((size_t)ndof_loc));
        o_qx.assign(nq, std::vector<Iv>((size_t)dim_rt));
        o_qy.assign(nq, std::vector<Iv>((size_t)dim_rt));
        if (o_dv) o_dv->assign(nq, std::vector<Iv>((size_t)dim_rt));
        if (o_phi256) o_phi256->assign(nq, std::vector<Ball256>((size_t)ndof_loc));
        if (o_dv256) o_dv256->assign(nq, std::vector<Ball256>((size_t)dim_rt));
        for (size_t q = 0; q < nq; q++) {
            qp_iv[q] = {qpts[q][0].to_iv(), qpts[q][1].to_iv()};
            qw_iv[q] = qw[q].to_iv();
            Ball256 x = qpts[q][0], y = qpts[q][1];
            std::vector<Ball256> mv((size_t)ndof_loc), mvx((size_t)ndof_loc, Ball256::zero()), mvy((size_t)ndof_loc, Ball256::zero());
            for (int k = 0; k < ndof_loc; k++) {
                int a = T.exps_pk[(size_t)k][0], b = T.exps_pk[(size_t)k][1];
                mv[(size_t)k] = b256_mul(b256_pow(x, a), b256_pow(y, b));
                if (a > 0) mvx[(size_t)k] = b256_mul(Ball256::from_int(a), b256_mul(b256_pow(x, a - 1), b256_pow(y, b)));
                if (b > 0) mvy[(size_t)k] = b256_mul(Ball256::from_int(b), b256_mul(b256_pow(x, a), b256_pow(y, b - 1)));
            }
            for (int j = 0; j < ndof_loc; j++) {
                Ball256 sp = Ball256::zero(), sx = Ball256::zero(), sy = Ball256::zero();
                for (int k = 0; k < ndof_loc; k++) {
                    const auto &c = C_pk_256[(size_t)k * (size_t)ndof_loc + (size_t)j];
                    sp = b256_add(sp, b256_mul(mv[(size_t)k], c));
                    sx = b256_add(sx, b256_mul(mvx[(size_t)k], c));
                    sy = b256_add(sy, b256_mul(mvy[(size_t)k], c));
                }
                o_phi[q][(size_t)j] = sp.to_iv(); o_gx[q][(size_t)j] = sx.to_iv(); o_gy[q][(size_t)j] = sy.to_iv();
                if (o_phi256) (*o_phi256)[q][(size_t)j] = sp;
            }
            std::vector<Ball256> rqx, rqy, rdv;
            eval_raw(x, y, rqx, rqy, rdv);
            for (int j = 0; j < dim_rt; j++) {
                Ball256 sqx = Ball256::zero(), sqy = Ball256::zero(), sdv = Ball256::zero();
                for (int k = 0; k < dim_rt; k++) {
                    const auto &c = C_rt_256[(size_t)k * (size_t)dim_rt + (size_t)j];
                    sqx = b256_add(sqx, b256_mul(rqx[(size_t)k], c));
                    sqy = b256_add(sqy, b256_mul(rqy[(size_t)k], c));
                    if (o_dv) sdv = b256_add(sdv, b256_mul(rdv[(size_t)k], c));
                }
                o_qx[q][(size_t)j] = sqx.to_iv(); o_qy[q][(size_t)j] = sqy.to_iv();
                if (o_dv) (*o_dv)[q][(size_t)j] = sdv.to_iv();
                if (o_dv256) (*o_dv256)[q][(size_t)j] = sdv;
            }
        }
    };
    fill_table(qpp, qwp, T.qp_poly, T.qw_poly, T.p_phi, T.p_gx, T.p_gy, T.p_qx, T.p_qy, &T.p_dv, &T.p_phi_256, &T.p_dv_256);
    fill_table(qpa, qwa, T.qp_arm, T.qw_arm, T.a_phi, T.a_gx, T.a_gy, T.a_qx, T.a_qy, nullptr);
    return true;
}

struct RefTables3D {
    std::vector<std::array<int, 3>> exps_pk, exps_hom;
    std::vector<Iv> C_pk, C_rt;
    std::vector<std::array<Iv, 3>> qp_poly, qp_arm;
    std::vector<Iv> qw_poly, qw_arm;
    std::vector<std::vector<Iv>> p_phi, p_gx, p_gy, p_gz, p_qx, p_qy, p_qz, p_dv;
    std::vector<std::vector<Iv>> a_phi, a_gx, a_gy, a_gz, a_qx, a_qy, a_qz;
};

static inline bool build_ref_tables_3d_256(int p, int n1d_poly, int n1d_arm, RefTables3D &T) {
    const int TET_E[6][2] = {{0,1},{0,2},{0,3},{1,2},{1,3},{2,3}};
    const int TET_F[4][3] = {{1,2,3},{0,3,2},{0,1,3},{0,2,1}};
    T.exps_pk.clear();
    for (int deg = 0; deg <= p; deg++)
        for (int a = deg; a >= 0; a--)
            for (int b = deg - a; b >= 0; b--)
                T.exps_pk.push_back({a, b, deg - a - b});
    int ndof_loc = (int)T.exps_pk.size();
    T.exps_hom.clear();
    for (int a = p; a >= 0; a--)
        for (int b = p - a; b >= 0; b--)
            T.exps_hom.push_back({a, b, p - a - b});
    int n_hom = (int)T.exps_hom.size();
    int dim_rt = 3 * ndof_loc + n_hom;

    Ball256 v3[4][3] = {
        {Ball256::from_int(0), Ball256::from_int(0), Ball256::from_int(0)},
        {Ball256::from_int(1), Ball256::from_int(0), Ball256::from_int(0)},
        {Ball256::from_int(0), Ball256::from_int(1), Ball256::from_int(0)},
        {Ball256::from_int(0), Ball256::from_int(0), Ball256::from_int(1)}
    };
    Ball256 bp = Ball256::from_int(p), one = Ball256::from_int(1), half = Ball256::from_double(0.5);
    std::vector<std::array<Ball256, 3>> nodes;
    for (int i = 0; i < 4; i++) nodes.push_back({v3[i][0], v3[i][1], v3[i][2]});
    for (int ei = 0; ei < 6; ei++) {
        int a = TET_E[ei][0], b = TET_E[ei][1];
        for (int k = 1; k < p; k++) {
            Ball256 s = b256_div(Ball256::from_int(k), bp), oms = b256_sub(one, s);
            nodes.push_back({b256_add(b256_mul(oms, v3[a][0]), b256_mul(s, v3[b][0])),
                             b256_add(b256_mul(oms, v3[a][1]), b256_mul(s, v3[b][1])),
                             b256_add(b256_mul(oms, v3[a][2]), b256_mul(s, v3[b][2]))});
        }
    }
    for (int fi = 0; fi < 4; fi++) {
        int a = TET_F[fi][0], b = TET_F[fi][1], c = TET_F[fi][2];
        for (int i = 1; i < p; i++)
            for (int j = 1; j < p - i; j++) {
                int k = p - i - j;
                Ball256 c0 = b256_div(Ball256::from_int(i), bp), c1 = b256_div(Ball256::from_int(j), bp), c2 = b256_div(Ball256::from_int(k), bp);
                nodes.push_back({b256_add(b256_add(b256_mul(c0, v3[a][0]), b256_mul(c1, v3[b][0])), b256_mul(c2, v3[c][0])),
                                 b256_add(b256_add(b256_mul(c0, v3[a][1]), b256_mul(c1, v3[b][1])), b256_mul(c2, v3[c][1])),
                                 b256_add(b256_add(b256_mul(c0, v3[a][2]), b256_mul(c1, v3[b][2])), b256_mul(c2, v3[c][2]))});
            }
    }
    for (int i = 1; i < p; i++)
        for (int j = 1; j < p - i; j++)
            for (int k = 1; k < p - i - j; k++)
                nodes.push_back({b256_div(Ball256::from_int(j), bp), b256_div(Ball256::from_int(k), bp), b256_div(Ball256::from_int(p - i - j - k), bp)});

    std::vector<Ball256> V_pk((size_t)ndof_loc * (size_t)ndof_loc);
    for (int r = 0; r < ndof_loc; r++)
        for (int c = 0; c < ndof_loc; c++)
            V_pk[(size_t)r * (size_t)ndof_loc + (size_t)c] = b256_mul(
                b256_mul(b256_pow(nodes[(size_t)r][0], T.exps_pk[(size_t)c][0]),
                         b256_pow(nodes[(size_t)r][1], T.exps_pk[(size_t)c][1])),
                b256_pow(nodes[(size_t)r][2], T.exps_pk[(size_t)c][2]));
    std::vector<Ball256> C_pk_256;
    if (!invert_256_matrix(V_pk, ndof_loc, C_pk_256)) return false;

    auto eval_raw = [&](const Ball256 &x, const Ball256 &y, const Ball256 &z,
                        std::vector<Ball256> &qx, std::vector<Ball256> &qy, std::vector<Ball256> &qz, std::vector<Ball256> &dv) {
        qx.assign((size_t)dim_rt, Ball256::zero()); qy.assign((size_t)dim_rt, Ball256::zero());
        qz.assign((size_t)dim_rt, Ball256::zero()); dv.assign((size_t)dim_rt, Ball256::zero());
        for (int k = 0; k < ndof_loc; k++) {
            int a = T.exps_pk[(size_t)k][0], b = T.exps_pk[(size_t)k][1], c = T.exps_pk[(size_t)k][2];
            Ball256 xa = b256_pow(x, a), yb = b256_pow(y, b), zc = b256_pow(z, c);
            Ball256 mv = b256_mul(b256_mul(xa, yb), zc);
            qx[(size_t)k] = mv; qy[(size_t)(ndof_loc + k)] = mv; qz[(size_t)(2 * ndof_loc + k)] = mv;
            if (a > 0) dv[(size_t)k] = b256_mul(Ball256::from_int(a), b256_mul(b256_mul(b256_pow(x, a - 1), yb), zc));
            if (b > 0) dv[(size_t)(ndof_loc + k)] = b256_mul(Ball256::from_int(b), b256_mul(b256_mul(xa, b256_pow(y, b - 1)), zc));
            if (c > 0) dv[(size_t)(2 * ndof_loc + k)] = b256_mul(Ball256::from_int(c), b256_mul(b256_mul(xa, yb), b256_pow(z, c - 1)));
        }
        for (int k = 0; k < n_hom; k++) {
            int a = T.exps_hom[(size_t)k][0], b = T.exps_hom[(size_t)k][1], c = T.exps_hom[(size_t)k][2];
            Ball256 mv = b256_mul(b256_mul(b256_pow(x, a), b256_pow(y, b)), b256_pow(z, c));
            qx[(size_t)(3 * ndof_loc + k)] = b256_mul(x, mv);
            qy[(size_t)(3 * ndof_loc + k)] = b256_mul(y, mv);
            qz[(size_t)(3 * ndof_loc + k)] = b256_mul(z, mv);
            dv[(size_t)(3 * ndof_loc + k)] = b256_mul(Ball256::from_int(p + 3), mv);
        }
    };

    // Exact simplex monomial integral: int_{Khat} x^a y^b z^c = a! b! c! / (a+b+c+3)!
    auto simplex_int_256 = [&](int a, int b, int c) {
        // Compute in Ball256 via exact integer factorial ratios
        Ball256 num = Ball256::from_int(1), den = Ball256::from_int(1);
        for (int i = 2; i <= a; i++) num = b256_mul(num, Ball256::from_int(i));
        for (int i = 2; i <= b; i++) num = b256_mul(num, Ball256::from_int(i));
        for (int i = 2; i <= c; i++) num = b256_mul(num, Ball256::from_int(i));
        for (int i = 2; i <= a + b + c + 3; i++) den = b256_mul(den, Ball256::from_int(i));
        return b256_div(num, den);
    };

    std::vector<Ball256> D_rt((size_t)dim_rt * (size_t)dim_rt, Ball256::zero());
    int row = 0;
    const int64_t fN[4][3] = {{1, 1, 1}, {-1, 0, 0}, {0, -1, 0}, {0, 0, -1}};
    for (int fi = 0; fi < 4; fi++) {
        int a = TET_F[fi][0], b = TET_F[fi][1], c = TET_F[fi][2];
        for (int i = p; i >= 0; i--) {
            for (int j = p - i; j >= 0; j--) {
                int k = p - i - j;
                Ball256 b0 = b256_div(Ball256::from_int(i), bp), b1 = b256_div(Ball256::from_int(j), bp), b2 = b256_div(Ball256::from_int(k), bp);
                Ball256 fx = b256_add(b256_add(b256_mul(b0, v3[a][0]), b256_mul(b1, v3[b][0])), b256_mul(b2, v3[c][0]));
                Ball256 fy = b256_add(b256_add(b256_mul(b0, v3[a][1]), b256_mul(b1, v3[b][1])), b256_mul(b2, v3[c][1]));
                Ball256 fz = b256_add(b256_add(b256_mul(b0, v3[a][2]), b256_mul(b1, v3[b][2])), b256_mul(b2, v3[c][2]));
                std::vector<Ball256> qx, qy, qz, dv;
                eval_raw(fx, fy, fz, qx, qy, qz, dv);
                for (int col = 0; col < dim_rt; col++) {
                    Ball256 v = b256_add(b256_add(b256_mul(qx[(size_t)col], Ball256::from_int(fN[fi][0])),
                                                  b256_mul(qy[(size_t)col], Ball256::from_int(fN[fi][1]))),
                                         b256_mul(qz[(size_t)col], Ball256::from_int(fN[fi][2])));
                    D_rt[(size_t)row * (size_t)dim_rt + (size_t)col] = v;
                }
                row++;
            }
        }
    }
    // Interior RT moments using EXACT factorial simplex formula (instant, 77-digit exact!)
    for (int deg = 0; deg <= p - 1; deg++) {
        for (int ea = deg; ea >= 0; ea--) {
            for (int eb = deg - ea; eb >= 0; eb--) {
                int ec = deg - ea - eb;
                for (int comp = 0; comp < 3; comp++) {
                    for (int k = 0; k < ndof_loc; k++) {
                        int ma = T.exps_pk[(size_t)k][0], mb = T.exps_pk[(size_t)k][1], mc = T.exps_pk[(size_t)k][2];
                        D_rt[(size_t)row * (size_t)dim_rt + (size_t)(comp * ndof_loc + k)] = simplex_int_256(ea + ma, eb + mb, ec + mc);
                    }
                    for (int k = 0; k < n_hom; k++) {
                        int ma = T.exps_hom[(size_t)k][0] + (comp == 0 ? 1 : 0);
                        int mb = T.exps_hom[(size_t)k][1] + (comp == 1 ? 1 : 0);
                        int mc = T.exps_hom[(size_t)k][2] + (comp == 2 ? 1 : 0);
                        D_rt[(size_t)row * (size_t)dim_rt + (size_t)(3 * ndof_loc + k)] = simplex_int_256(ea + ma, eb + mb, ec + mc);
                    }
                    row++;
                }
            }
        }
    }
    if (row != dim_rt) return false;
    std::vector<Ball256> C_rt_256;
    if (!invert_256_matrix(D_rt, dim_rt, C_rt_256)) return false;

    T.C_pk.resize(C_pk_256.size());
    for (size_t i = 0; i < C_pk_256.size(); i++) T.C_pk[i] = C_pk_256[i].to_iv();
    T.C_rt.resize(C_rt_256.size());
    for (size_t i = 0; i < C_rt_256.size(); i++) T.C_rt[i] = C_rt_256[i].to_iv();

    auto tet_q256 = [&](int n1d, std::vector<std::array<Ball256, 3>> &qpts, std::vector<Ball256> &qw) -> bool {
        std::vector<Ball256> xs, ws;
        if (!leggauss_256(n1d, xs, ws)) return false;
        qpts.clear(); qw.clear();
        for (int i = 0; i < n1d; i++) {
            Ball256 u = b256_mul(half, b256_add(xs[(size_t)i], one)), wu = b256_mul(half, ws[(size_t)i]);
            Ball256 omu = b256_sub(one, u), omu2 = b256_mul(omu, omu);
            for (int j = 0; j < n1d; j++) {
                Ball256 v = b256_mul(half, b256_add(xs[(size_t)j], one)), wv = b256_mul(half, ws[(size_t)j]);
                Ball256 omv = b256_sub(one, v), y = b256_mul(omu, v), bw = b256_mul(b256_mul(b256_mul(wu, wv), omu2), omv), omuv = b256_mul(omu, omv);
                for (int k = 0; k < n1d; k++) {
                    Ball256 w = b256_mul(half, b256_add(xs[(size_t)k], one)), ww = b256_mul(half, ws[(size_t)k]);
                    qpts.push_back({u, y, b256_mul(omuv, w)});
                    qw.push_back(b256_mul(bw, ww));
                }
            }
        }
        return true;
    };

    std::vector<std::array<Ball256, 3>> qpp, qpa;
    std::vector<Ball256> qwp, qwa;
    if (!tet_q256(n1d_poly, qpp, qwp)) return false;
    if (!tet_q256(n1d_arm, qpa, qwa)) return false;

    auto fill_table = [&](const std::vector<std::array<Ball256, 3>> &qpts, const std::vector<Ball256> &qw,
                          std::vector<std::array<Iv, 3>> &qp_iv, std::vector<Iv> &qw_iv,
                          std::vector<std::vector<Iv>> &o_phi, std::vector<std::vector<Iv>> &o_gx, std::vector<std::vector<Iv>> &o_gy, std::vector<std::vector<Iv>> &o_gz,
                          std::vector<std::vector<Iv>> &o_qx, std::vector<std::vector<Iv>> &o_qy, std::vector<std::vector<Iv>> &o_qz, std::vector<std::vector<Iv>> *o_dv, std::vector<std::vector<Ball256>> *o_phi256 = nullptr, std::vector<std::vector<Ball256>> *o_dv256 = nullptr) {
        size_t nq = qpts.size();
        qp_iv.resize(nq); qw_iv.resize(nq);
        o_phi.assign(nq, std::vector<Iv>((size_t)ndof_loc));
        o_gx.assign(nq, std::vector<Iv>((size_t)ndof_loc));
        o_gy.assign(nq, std::vector<Iv>((size_t)ndof_loc));
        o_gz.assign(nq, std::vector<Iv>((size_t)ndof_loc));
        o_qx.assign(nq, std::vector<Iv>((size_t)dim_rt));
        o_qy.assign(nq, std::vector<Iv>((size_t)dim_rt));
        o_qz.assign(nq, std::vector<Iv>((size_t)dim_rt));
        if (o_dv) o_dv->assign(nq, std::vector<Iv>((size_t)dim_rt));
        if (o_phi256) o_phi256->assign(nq, std::vector<Ball256>((size_t)ndof_loc));
        if (o_dv256) o_dv256->assign(nq, std::vector<Ball256>((size_t)dim_rt));
        for (size_t q = 0; q < nq; q++) {
            qp_iv[q] = {qpts[q][0].to_iv(), qpts[q][1].to_iv(), qpts[q][2].to_iv()};
            qw_iv[q] = qw[q].to_iv();
            Ball256 x = qpts[q][0], y = qpts[q][1], z = qpts[q][2];
            std::vector<Ball256> mv((size_t)ndof_loc), mvx((size_t)ndof_loc, Ball256::zero()), mvy((size_t)ndof_loc, Ball256::zero()), mvz((size_t)ndof_loc, Ball256::zero());
            for (int k = 0; k < ndof_loc; k++) {
                int a = T.exps_pk[(size_t)k][0], b = T.exps_pk[(size_t)k][1], c = T.exps_pk[(size_t)k][2];
                Ball256 xa = b256_pow(x, a), yb = b256_pow(y, b), zc = b256_pow(z, c);
                mv[(size_t)k] = b256_mul(b256_mul(xa, yb), zc);
                if (a > 0) mvx[(size_t)k] = b256_mul(Ball256::from_int(a), b256_mul(b256_mul(b256_pow(x, a - 1), yb), zc));
                if (b > 0) mvy[(size_t)k] = b256_mul(Ball256::from_int(b), b256_mul(b256_mul(xa, b256_pow(y, b - 1)), zc));
                if (c > 0) mvz[(size_t)k] = b256_mul(Ball256::from_int(c), b256_mul(b256_mul(xa, yb), b256_pow(z, c - 1)));
            }
            for (int j = 0; j < ndof_loc; j++) {
                Ball256 sp = Ball256::zero(), sx = Ball256::zero(), sy = Ball256::zero(), sz = Ball256::zero();
                for (int k = 0; k < ndof_loc; k++) {
                    const auto &c = C_pk_256[(size_t)k * (size_t)ndof_loc + (size_t)j];
                    sp = b256_add(sp, b256_mul(mv[(size_t)k], c));
                    sx = b256_add(sx, b256_mul(mvx[(size_t)k], c));
                    sy = b256_add(sy, b256_mul(mvy[(size_t)k], c));
                    sz = b256_add(sz, b256_mul(mvz[(size_t)k], c));
                }
                o_phi[q][(size_t)j] = sp.to_iv(); o_gx[q][(size_t)j] = sx.to_iv(); o_gy[q][(size_t)j] = sy.to_iv();
                if (o_phi256) (*o_phi256)[q][(size_t)j] = sp; o_gz[q][(size_t)j] = sz.to_iv();
            }
            std::vector<Ball256> rqx, rqy, rqz, rdv;
            eval_raw(x, y, z, rqx, rqy, rqz, rdv);
            for (int j = 0; j < dim_rt; j++) {
                Ball256 sqx = Ball256::zero(), sqy = Ball256::zero(), sqz = Ball256::zero(), sdv = Ball256::zero();
                for (int k = 0; k < dim_rt; k++) {
                    const auto &c = C_rt_256[(size_t)k * (size_t)dim_rt + (size_t)j];
                    sqx = b256_add(sqx, b256_mul(rqx[(size_t)k], c));
                    sqy = b256_add(sqy, b256_mul(rqy[(size_t)k], c));
                    sqz = b256_add(sqz, b256_mul(rqz[(size_t)k], c));
                    if (o_dv) sdv = b256_add(sdv, b256_mul(rdv[(size_t)k], c));
                }
                o_qx[q][(size_t)j] = sqx.to_iv(); o_qy[q][(size_t)j] = sqy.to_iv(); o_qz[q][(size_t)j] = sqz.to_iv();
                if (o_dv) (*o_dv)[q][(size_t)j] = sdv.to_iv();
                if (o_dv256) (*o_dv256)[q][(size_t)j] = sdv;
            }
        }
    };
    fill_table(qpp, qwp, T.qp_poly, T.qw_poly, T.p_phi, T.p_gx, T.p_gy, T.p_gz, T.p_qx, T.p_qy, T.p_qz, &T.p_dv);
    fill_table(qpa, qwa, T.qp_arm, T.qw_arm, T.a_phi, T.a_gx, T.a_gy, T.a_gz, T.a_qx, T.a_qy, T.a_qz, nullptr);
    return true;
}

} // namespace wg

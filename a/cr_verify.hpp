#pragma once
#include "iv.hpp"
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <map>
#include <string>
#include <tuple>
#include <vector>
#include <algorithm>

namespace wg {

struct CrSparseInt {
    int n = 0;
    std::vector<int64_t> Ap; // size n+1, upper triangle (i <= k) CSC
    std::vector<int32_t> Ai;
    std::vector<int64_t> Aval;
    std::vector<int64_t> Mval;
};

struct CrRecord {
    std::string tag;
    std::string par;
    int32_t dim, n, exp_neg, pid, N;
    double target_pi2, tau_cert;
};

struct CrResult {
    std::string tag;
    int n_neg, n_pos;
    double lb_pi2_lo; // certified lower bound / pi^2
};

// Assemble exact-integer 2D CR matrices on Omega^+_{2D, R}, L=0.5 (R=1.0), a = 1/(2n), permuted by perm!
static bool assemble_cr2d_permuted(int n, const std::string &par,
                                   const std::vector<int32_t> &perm,
                                   CrSparseInt &out) {
    if (par.size() != 2 || n <= 0) return false;
    int m = 2 * n;
    int nh = n;
    int stride = m + 1;

    struct Tri { int v[3]; };
    std::vector<Tri> tris_g;
    std::vector<int> all_nodes;
    for (int ix = 0; ix < m; ix++) {
        for (int iy = 0; iy < m; iy++) {
            int over = (ix >= nh ? 1 : 0) + (iy >= nh ? 1 : 0);
            if (over > 1) continue;
            int v00 = ix * stride + iy;
            int v10 = (ix + 1) * stride + iy;
            int v11 = (ix + 1) * stride + (iy + 1);
            int v01 = ix * stride + (iy + 1);
            tris_g.push_back({{v00, v10, v01}});
            tris_g.push_back({{v11, v01, v10}});
            all_nodes.push_back(v00); all_nodes.push_back(v10);
            all_nodes.push_back(v11); all_nodes.push_back(v01);
        }
    }
    std::sort(all_nodes.begin(), all_nodes.end());
    all_nodes.erase(std::unique(all_nodes.begin(), all_nodes.end()), all_nodes.end());
    int nv = (int)all_nodes.size();
    std::vector<std::array<int, 2>> icoords((size_t)nv);
    for (int i = 0; i < nv; i++) {
        icoords[(size_t)i] = {all_nodes[(size_t)i] / stride, all_nodes[(size_t)i] % stride};
    }
    auto find_v = [&](int g) {
        return (int)(std::lower_bound(all_nodes.begin(), all_nodes.end(), g) - all_nodes.begin());
    };

    size_t nt = tris_g.size();
    std::vector<std::array<int, 3>> tris(nt);
    for (size_t t = 0; t < nt; t++) {
        for (int k = 0; k < 3; k++) tris[t][(size_t)k] = find_v(tris_g[t].v[k]);
    }

    const int e_opp[3][2] = {{1, 2}, {0, 2}, {0, 1}};
    std::vector<std::pair<int, int>> all_e;
    all_e.reserve(nt * 3);
    for (size_t t = 0; t < nt; t++) {
        for (int k = 0; k < 3; k++) {
            int a = tris[t][(size_t)e_opp[k][0]];
            int b = tris[t][(size_t)e_opp[k][1]];
            if (a > b) std::swap(a, b);
            all_e.push_back({a, b});
        }
    }
    std::vector<std::pair<int, int>> uniq_e = all_e;
    std::sort(uniq_e.begin(), uniq_e.end());
    uniq_e.erase(std::unique(uniq_e.begin(), uniq_e.end()), uniq_e.end());
    size_t ne = uniq_e.size();

    std::vector<int> counts(ne, 0);
    std::vector<std::array<int, 3>> tri2e(nt);
    for (size_t t = 0; t < nt; t++) {
        for (int k = 0; k < 3; k++) {
            auto e = all_e[t * 3 + (size_t)k];
            int id = (int)(std::lower_bound(uniq_e.begin(), uniq_e.end(), e) - uniq_e.begin());
            tri2e[t][(size_t)k] = id;
            counts[(size_t)id]++;
        }
    }

    std::vector<int> e2r(ne, -1);
    int N = 0;
    for (size_t e = 0; e < ne; e++) {
        int a = uniq_e[e].first, b = uniq_e[e].second;
        int sx = icoords[(size_t)a][0] + icoords[(size_t)b][0];
        int sy = icoords[(size_t)a][1] + icoords[(size_t)b][1];
        bool is_bd = (counts[e] == 1);
        bool free_bd = false;
        if (is_bd) {
            if (par[0] == '+' && sx == 0) free_bd = true;
            if (par[1] == '+' && sy == 0) free_bd = true;
            if (sx == 2 * m || sy == 2 * m) free_bd = true;
        }
        bool dir_bd = is_bd && !free_bd;
        if (!dir_bd) e2r[e] = N++;
    }
    if ((int)perm.size() != N) return false;
    std::vector<int> inv_perm((size_t)N, -1);
    for (int new_i = 0; new_i < N; new_i++) {
        int old_i = perm[(size_t)new_i];
        if (old_i < 0 || old_i >= N || inv_perm[(size_t)old_i] != -1) return false;
        inv_perm[(size_t)old_i] = new_i;
    }

    const int64_t A_ref[3][3] = {{4, -2, -2}, {-2, 2, 0}, {-2, 0, 2}};
    const int64_t M_ref[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};

    std::vector<std::vector<std::tuple<int32_t, int64_t, int64_t>>> cols((size_t)N);
    for (size_t t = 0; t < nt; t++) {
        int r[3];
        for (int k = 0; k < 3; k++) {
            int old_id = e2r[(size_t)tri2e[t][(size_t)k]];
            r[k] = (old_id >= 0) ? inv_perm[(size_t)old_id] : -1;
        }
        for (int a = 0; a < 3; a++) {
            if (r[a] < 0) continue;
            for (int b = 0; b < 3; b++) {
                if (r[b] < 0 || r[a] > r[b]) continue;
                cols[(size_t)r[b]].push_back({(int32_t)r[a], A_ref[a][b], M_ref[a][b]});
            }
        }
    }

    out.n = N;
    out.Ap.assign((size_t)N + 1, 0);
    out.Ai.clear(); out.Aval.clear(); out.Mval.clear();
    for (int k = 0; k < N; k++) {
        auto &v = cols[(size_t)k];
        std::sort(v.begin(), v.end(), [](const auto &x, const auto &y) {
            return std::get<0>(x) < std::get<0>(y);
        });
        size_t i = 0;
        while (i < v.size()) {
            int32_t row = std::get<0>(v[i]);
            int64_t sa = 0, sm = 0;
            while (i < v.size() && std::get<0>(v[i]) == row) {
                sa += std::get<1>(v[i]);
                sm += std::get<2>(v[i]);
                i++;
            }
            if (sa != 0 || sm != 0 || row == k) {
                out.Ai.push_back(row);
                out.Aval.push_back(sa);
                out.Mval.push_back(sm);
            }
        }
        out.Ap[(size_t)k + 1] = (int64_t)out.Ai.size();
    }
    return true;
}

// Assemble exact-integer 3D CR matrices on Omega^+_{3D, R}, L=0.5 (R=1.0), a = 1/(2n), permuted by perm!
static bool assemble_cr3d_permuted(int n, const std::string &par,
                                   const std::vector<int32_t> &perm,
                                   CrSparseInt &out) {
    if (par.size() != 3 || n <= 0) return false;
    int m = 2 * n;
    int nh = n;
    int stride_y = m + 1;
    int stride_x = (m + 1) * (m + 1);
    const int KUHN[6][4] = {
        {0, 1, 3, 7}, {0, 1, 5, 7}, {0, 2, 3, 7},
        {0, 2, 6, 7}, {0, 4, 5, 7}, {0, 4, 6, 7}
    };
    const int CV[8][3] = {
        {0,0,0},{1,0,0},{0,1,0},{1,1,0},
        {0,0,1},{1,0,1},{0,1,1},{1,1,1}
    };
    int64_t Gs[6][4][4];
    for (int kt = 0; kt < 6; kt++) {
        int p[4][3];
        for (int i = 0; i < 4; i++)
            for (int d = 0; d < 3; d++) p[i][d] = CV[KUHN[kt][i]][d];
        int J[3][3];
        for (int d = 0; d < 3; d++)
            for (int c = 0; c < 3; c++) J[d][c] = p[c + 1][d] - p[0][d];
        int det = J[0][0]*(J[1][1]*J[2][2]-J[1][2]*J[2][1])
                - J[0][1]*(J[1][0]*J[2][2]-J[1][2]*J[2][0])
                + J[0][2]*(J[1][0]*J[2][1]-J[1][1]*J[2][0]);
        if (det != 1 && det != -1) return false;
        int Jinv[3][3];
        Jinv[0][0] =  (J[1][1]*J[2][2] - J[1][2]*J[2][1]) * det;
        Jinv[0][1] = -(J[0][1]*J[2][2] - J[0][2]*J[2][1]) * det;
        Jinv[0][2] =  (J[0][1]*J[1][2] - J[0][2]*J[1][1]) * det;
        Jinv[1][0] = -(J[1][0]*J[2][2] - J[1][2]*J[2][0]) * det;
        Jinv[1][1] =  (J[0][0]*J[2][2] - J[0][2]*J[2][0]) * det;
        Jinv[1][2] = -(J[0][0]*J[1][2] - J[0][2]*J[1][0]) * det;
        Jinv[2][0] =  (J[1][0]*J[2][1] - J[1][1]*J[2][0]) * det;
        Jinv[2][1] = -(J[0][0]*J[2][1] - J[0][1]*J[2][0]) * det;
        Jinv[2][2] =  (J[0][0]*J[1][1] - J[0][1]*J[1][0]) * det;
        int g[4][3];
        for (int d = 0; d < 3; d++) {
            g[1][d] = Jinv[0][d]; g[2][d] = Jinv[1][d]; g[3][d] = Jinv[2][d];
            g[0][d] = -(g[1][d] + g[2][d] + g[3][d]);
        }
        for (int i = 0; i < 4; i++)
            for (int j = 0; j < 4; j++)
                Gs[kt][i][j] = (int64_t)(g[i][0]*g[j][0] + g[i][1]*g[j][1] + g[i][2]*g[j][2]);
    }

    std::vector<std::array<int, 4>> tets_g;
    std::vector<int8_t> ktype;
    std::vector<int> all_nodes;
    for (int ix = 0; ix < m; ix++) {
        for (int iy = 0; iy < m; iy++) {
            for (int iz = 0; iz < m; iz++) {
                int over = (ix >= nh ? 1 : 0) + (iy >= nh ? 1 : 0) + (iz >= nh ? 1 : 0);
                if (over > 1) continue;
                int c[8];
                for (int q = 0; q < 8; q++) {
                    c[q] = (ix + CV[q][0]) * stride_x + (iy + CV[q][1]) * stride_y + (iz + CV[q][2]);
                    all_nodes.push_back(c[q]);
                }
                for (int kt = 0; kt < 6; kt++) {
                    tets_g.push_back({c[KUHN[kt][0]], c[KUHN[kt][1]], c[KUHN[kt][2]], c[KUHN[kt][3]]});
                    ktype.push_back((int8_t)kt);
                }
            }
        }
    }
    std::sort(all_nodes.begin(), all_nodes.end());
    all_nodes.erase(std::unique(all_nodes.begin(), all_nodes.end()), all_nodes.end());
    int nv = (int)all_nodes.size();
    std::vector<std::array<int, 3>> icoords((size_t)nv);
    for (int i = 0; i < nv; i++) {
        int u = all_nodes[(size_t)i];
        int nx = u / stride_x;
        int rem = u % stride_x;
        icoords[(size_t)i] = {nx, rem / stride_y, rem % stride_y};
    }
    auto find_v = [&](int g) {
        return (int)(std::lower_bound(all_nodes.begin(), all_nodes.end(), g) - all_nodes.begin());
    };
    size_t nt = tets_g.size();
    std::vector<std::array<int, 4>> tets(nt);
    for (size_t t = 0; t < nt; t++)
        for (int k = 0; k < 4; k++) tets[t][(size_t)k] = find_v(tets_g[t][(size_t)k]);

    const int f_opp[4][3] = {{1,2,3}, {0,2,3}, {0,1,3}, {0,1,2}};
    using Face3 = std::array<int, 3>;
    std::vector<Face3> all_f(nt * 4);
    for (size_t t = 0; t < nt; t++) {
        for (int k = 0; k < 4; k++) {
            Face3 f = {tets[t][(size_t)f_opp[k][0]], tets[t][(size_t)f_opp[k][1]], tets[t][(size_t)f_opp[k][2]]};
            if (f[0] > f[1]) std::swap(f[0], f[1]);
            if (f[1] > f[2]) std::swap(f[1], f[2]);
            if (f[0] > f[1]) std::swap(f[0], f[1]);
            all_f[t * 4 + (size_t)k] = f;
        }
    }
    std::vector<Face3> uniq_f = all_f;
    std::sort(uniq_f.begin(), uniq_f.end());
    uniq_f.erase(std::unique(uniq_f.begin(), uniq_f.end()), uniq_f.end());
    size_t nf = uniq_f.size();
    std::vector<int> counts(nf, 0);
    std::vector<std::array<int, 4>> tet2f(nt);
    for (size_t t = 0; t < nt; t++) {
        for (int k = 0; k < 4; k++) {
            int id = (int)(std::lower_bound(uniq_f.begin(), uniq_f.end(), all_f[t * 4 + (size_t)k]) - uniq_f.begin());
            tet2f[t][(size_t)k] = id;
            counts[(size_t)id]++;
        }
    }

    std::vector<int> f2r(nf, -1);
    int N = 0;
    for (size_t f = 0; f < nf; f++) {
        int a = uniq_f[f][0], b = uniq_f[f][1], c = uniq_f[f][2];
        int s[3] = {
            icoords[(size_t)a][0] + icoords[(size_t)b][0] + icoords[(size_t)c][0],
            icoords[(size_t)a][1] + icoords[(size_t)b][1] + icoords[(size_t)c][1],
            icoords[(size_t)a][2] + icoords[(size_t)b][2] + icoords[(size_t)c][2]
        };
        bool is_bd = (counts[f] == 1);
        bool free_bd = false;
        if (is_bd) {
            for (int d = 0; d < 3; d++) {
                if (par[(size_t)d] == '+' && s[d] == 0) free_bd = true;
                if (s[d] == 3 * m) free_bd = true;
            }
        }
        bool dir_bd = is_bd && !free_bd;
        if (!dir_bd) f2r[f] = N++;
    }
    if ((int)perm.size() != N) return false;
    std::vector<int> inv_perm((size_t)N, -1);
    for (int new_i = 0; new_i < N; new_i++) {
        int old_i = perm[(size_t)new_i];
        if (old_i < 0 || old_i >= N || inv_perm[(size_t)old_i] != -1) return false;
        inv_perm[(size_t)old_i] = new_i;
    }

    std::vector<std::vector<std::tuple<int32_t, int64_t, int64_t>>> cols((size_t)N);
    for (size_t t = 0; t < nt; t++) {
        int r[4];
        for (int k = 0; k < 4; k++) {
            int old_id = f2r[(size_t)tet2f[t][(size_t)k]];
            r[k] = (old_id >= 0) ? inv_perm[(size_t)old_id] : -1;
        }
        int kt = ktype[t];
        for (int a = 0; a < 4; a++) {
            if (r[a] < 0) continue;
            for (int b = 0; b < 4; b++) {
                if (r[b] < 0 || r[a] > r[b]) continue;
                int64_t mv = (a == b) ? 8 : -1;
                cols[(size_t)r[b]].push_back({(int32_t)r[a], Gs[kt][a][b], mv});
            }
        }
    }

    out.n = N;
    out.Ap.assign((size_t)N + 1, 0);
    out.Ai.clear(); out.Aval.clear(); out.Mval.clear();
    for (int k = 0; k < N; k++) {
        auto &v = cols[(size_t)k];
        std::sort(v.begin(), v.end(), [](const auto &x, const auto &y) {
            return std::get<0>(x) < std::get<0>(y);
        });
        size_t i = 0;
        while (i < v.size()) {
            int32_t row = std::get<0>(v[i]);
            int64_t sa = 0, sm = 0;
            while (i < v.size() && std::get<0>(v[i]) == row) {
                sa += std::get<1>(v[i]);
                sm += std::get<2>(v[i]);
                i++;
            }
            if (sa != 0 || sm != 0 || row == k) {
                out.Ai.push_back(row);
                out.Aval.push_back(sa);
                out.Mval.push_back(sm);
            }
        }
        out.Ap[(size_t)k + 1] = (int64_t)out.Ai.size();
    }
    return true;
}

// Tim Davis up-looking sparse interval LDL^T under FE_UPWARD!
static bool interval_ldl_inertia(const CrSparseInt &mat, Iv tau, int &n_neg, int &n_pos) {
    int n = mat.n;
    std::vector<int> Parent((size_t)n, -1), Flag((size_t)n, -1), Lnz((size_t)n, 0);
    for (int k = 0; k < n; k++) {
        Parent[(size_t)k] = -1;
        Flag[(size_t)k] = k;
        Lnz[(size_t)k] = 0;
        for (int64_t p = mat.Ap[(size_t)k]; p < mat.Ap[(size_t)k + 1]; p++) {
            int i = mat.Ai[(size_t)p];
            if (i < k) {
                for (; Flag[(size_t)i] != k; i = Parent[(size_t)i]) {
                    if (Parent[(size_t)i] == -1) Parent[(size_t)i] = k;
                    Lnz[(size_t)i]++;
                    Flag[(size_t)i] = k;
                }
            }
        }
    }
    std::vector<int64_t> Lp((size_t)n + 1, 0);
    for (int k = 0; k < n; k++) Lp[(size_t)k + 1] = Lp[(size_t)k] + Lnz[(size_t)k];
    int64_t lnz = Lp[(size_t)n];
    std::vector<int32_t> Li((size_t)lnz);
    std::vector<Iv> Lx((size_t)lnz, Iv::exact(0.0));
    std::vector<Iv> D((size_t)n, Iv::exact(0.0));
    std::vector<Iv> Y((size_t)n, Iv::exact(0.0));
    std::vector<int> Pattern((size_t)n);
    std::fill(Lnz.begin(), Lnz.end(), 0);
    std::fill(Flag.begin(), Flag.end(), -1);

    n_neg = 0; n_pos = 0;
    for (int k = 0; k < n; k++) {
        Y[(size_t)k] = Iv::exact(0.0);
        int top = n;
        Flag[(size_t)k] = k;
        Lnz[(size_t)k] = 0;
        for (int64_t p = mat.Ap[(size_t)k]; p < mat.Ap[(size_t)k + 1]; p++) {
            int i = mat.Ai[(size_t)p];
            double av = (double)mat.Aval[(size_t)p];
            double mv = (double)mat.Mval[(size_t)p];
            if ((int64_t)av != mat.Aval[(size_t)p] || (int64_t)mv != mat.Mval[(size_t)p]) return false;
            Iv val = Iv::exact(av) - tau * Iv::exact(mv);
            if (i <= k) {
                Y[(size_t)i] = Y[(size_t)i] + val;
                int len;
                for (len = 0; Flag[(size_t)i] != k; i = Parent[(size_t)i]) {
                    Pattern[(size_t)(len++)] = i;
                    Flag[(size_t)i] = k;
                }
                while (len > 0) Pattern[(size_t)(--top)] = Pattern[(size_t)(--len)];
            }
        }
        D[(size_t)k] = Y[(size_t)k];
        Y[(size_t)k] = Iv::exact(0.0);
        for (; top < n; top++) {
            int i = Pattern[(size_t)top];
            Iv yi = Y[(size_t)i];
            Y[(size_t)i] = Iv::exact(0.0);
            int64_t p2 = Lp[(size_t)i] + Lnz[(size_t)i];
            Iv l_ki = yi * iv_inv(D[(size_t)i]);
            for (int64_t p = Lp[(size_t)i]; p < p2; p++) {
                Y[(size_t)Li[(size_t)p]] = Y[(size_t)Li[(size_t)p]] - (Lx[(size_t)p] * yi);
            }
            D[(size_t)k] = D[(size_t)k] - (l_ki * yi);
            Li[(size_t)p2] = k;
            Lx[(size_t)p2] = l_ki;
            Lnz[(size_t)i]++;
        }
        Iv dk = D[(size_t)k];
        if (!dk.valid() || dk.contains_zero()) return false;
        if (dk.lo() > 0.0) n_pos++;
        else n_neg++;
    }
    return true;
}

static bool verify_all_cr(const std::string &perm_path,
                          std::map<std::string, CrResult> &results) {
    FILE *fp = std::fopen(perm_path.c_str(), "rb");
    if (!fp) { std::fprintf(stderr, "FAIL: cannot open %s\n", perm_path.c_str()); return false; }
    char magic[8];
    if (std::fread(magic, 1, 8, fp) != 8 || std::memcmp(magic, "WGCRPRM1", 8) != 0) {
        std::fclose(fp); return false;
    }
    int32_t n_rec = 0, n_perm = 0;
    if (std::fread(&n_rec, 4, 1, fp) != 1 || std::fread(&n_perm, 4, 1, fp) != 1) {
        std::fclose(fp); return false;
    }
    if (n_rec != 12 || n_perm < 1 || n_perm > 20) { std::fclose(fp); return false; }

    std::vector<CrRecord> recs((size_t)n_rec);
    for (int i = 0; i < n_rec; i++) {
        char tb[16], pb[4];
        if (std::fread(tb, 1, 16, fp) != 16 || std::fread(pb, 1, 4, fp) != 4) { std::fclose(fp); return false; }
        recs[(size_t)i].tag = std::string(tb, strnlen(tb, 16));
        recs[(size_t)i].par = std::string(pb, strnlen(pb, 4));
        int32_t hdr[5];
        double dbl[2];
        if (std::fread(hdr, 4, 5, fp) != 5 || std::fread(dbl, 8, 2, fp) != 2) { std::fclose(fp); return false; }
        recs[(size_t)i].dim = hdr[0];
        recs[(size_t)i].n = hdr[1];
        recs[(size_t)i].exp_neg = hdr[2];
        recs[(size_t)i].pid = hdr[3];
        recs[(size_t)i].N = hdr[4];
        recs[(size_t)i].target_pi2 = dbl[0];
        recs[(size_t)i].tau_cert = dbl[1];
        if (recs[(size_t)i].pid < 0 || recs[(size_t)i].pid >= n_perm) { std::fclose(fp); return false; }
    }
    std::vector<std::vector<int32_t>> perms((size_t)n_perm);
    for (int p = 0; p < n_perm; p++) {
        int32_t Np = 0;
        if (std::fread(&Np, 4, 1, fp) != 1 || Np <= 0 || Np > 500000) { std::fclose(fp); return false; }
        perms[(size_t)p].resize((size_t)Np);
        if (std::fread(perms[(size_t)p].data(), 4, (size_t)Np, fp) != (size_t)Np) { std::fclose(fp); return false; }
    }
    if (std::fgetc(fp) != EOF) { std::fclose(fp); return false; }
    std::fclose(fp);

    struct ExpectedCrSchema { int dim; const char *par; int exp_neg; double target_pi2; };
    const std::map<std::string, ExpectedCrSchema> cr_schema = {
        {"2d_pp_cnt",  {2, "++",  1, 1.0}},
        {"2d_mp_cnt",  {2, "-+",  0, 1.0}},
        {"2d_mm_cnt",  {2, "--",  1, 4.0}},
        {"3d_ppp_cnt", {3, "+++", 1, 2.0}},
        {"3d_mpp_cnt", {3, "-++", 0, 2.0}},
        {"3d_pmm_cnt", {3, "+--", 1, 5.0}},
        {"3d_mmm_cnt", {3, "---", 1, 8.0}},
        {"2d_pp_lb1",  {2, "++",  0, 0.5}},
        {"2d_mm_lb1",  {2, "--",  0, 3.2}},
        {"3d_ppp_lb1", {3, "+++", 0, 1.0}},
        {"3d_pmm_lb1", {3, "+--", 0, 4.0}},
        {"3d_mmm_lb1", {3, "---", 0, 5.5}},
    };
    struct PidSchema { int dim; int n; std::string par; };
    std::map<int, PidSchema> pid_schema;

    std::vector<bool> built((size_t)n_perm, false);
    std::vector<CrSparseInt> mats((size_t)n_perm);

    Iv pi2 = iv_sqr(iv_pi());
    for (const auto &r : recs) {
        auto sit = cr_schema.find(r.tag);
        if (sit == cr_schema.end() || results.find(r.tag) != results.end()) {
            std::fprintf(stderr, "FAIL: unexpected or duplicate CR tag %s\n", r.tag.c_str());
            return false;
        }
        const auto &exp = sit->second;
        if (r.dim != exp.dim || r.par != exp.par || r.exp_neg != exp.exp_neg ||
            r.target_pi2 != exp.target_pi2 || r.n <= 0) {
            std::fprintf(stderr, "FAIL: CR schema mismatch on %s\n", r.tag.c_str());
            return false;
        }
        auto pit = pid_schema.find(r.pid);
        if (pit == pid_schema.end()) {
            pid_schema[r.pid] = PidSchema{r.dim, r.n, r.par};
        } else if (pit->second.dim != r.dim || pit->second.n != r.n || pit->second.par != r.par) {
            std::fprintf(stderr, "FAIL: pid %d shared across mismatched (dim, n, par) on %s\n", r.pid, r.tag.c_str());
            return false;
        }
        if (!std::isfinite(r.tau_cert) || r.tau_cert <= 0.0) return false;
        if (!built[(size_t)r.pid]) {
            bool ok = (r.dim == 2)
                ? assemble_cr2d_permuted(r.n, r.par, perms[(size_t)r.pid], mats[(size_t)r.pid])
                : assemble_cr3d_permuted(r.n, r.par, perms[(size_t)r.pid], mats[(size_t)r.pid]);
            if (!ok || mats[(size_t)r.pid].n != r.N) return false;
            built[(size_t)r.pid] = true;
        }
        int n_neg = 0, n_pos = 0;
        if (!interval_ldl_inertia(mats[(size_t)r.pid], Iv::exact(r.tau_cert), n_neg, n_pos)) {
            std::fprintf(stderr, "FAIL: LDL failed on %s\n", r.tag.c_str());
            return false;
        }
        if (n_neg != r.exp_neg || n_neg + n_pos != r.N) {
            std::fprintf(stderr, "FAIL: inertia mismatch on %s: got (%d,%d), expected n_neg=%d\n",
                         r.tag.c_str(), n_neg, n_pos, r.exp_neg);
            return false;
        }
        Iv a = Iv::exact(1.0) / Iv::exact((double)(2 * r.n));
        Iv a2 = iv_sqr(a);
        Iv scale = Iv::exact(r.dim == 2 ? 6.0 : 180.0);
        Iv sigma = scale * Iv::exact(r.tau_cert) / a2;
        Iv C2 = (r.dim == 2)
            ? (Iv::exact(2.0) / pi2 + Iv::exact(1.0) / Iv::exact(36.0)) * a2
            : (Iv::exact(3.0) / pi2 + Iv::exact(1.0) / Iv::exact(72.0)) * a2;
        Iv lb = (sigma / (Iv::exact(1.0) + C2 * sigma)) / pi2;
        if (!(lb.lo() > r.target_pi2)) {
            std::fprintf(stderr, "FAIL: CR LB %.8f <= target %.8f on %s\n", lb.lo(), r.target_pi2, r.tag.c_str());
            return false;
        }
        results[r.tag] = CrResult{r.tag, n_neg, n_pos, lb.lo()};
        std::printf("CR_A %-10s dim=%d par=%-3s n=%2d N=%5d neg=%d lb=%s*pi^2 > %s*pi^2\n",
                    r.tag.c_str(), r.dim, r.par.c_str(), r.n, r.N, n_neg,
                    fmt_down(lb.lo(), 6).c_str(), fmt_down(r.target_pi2, 2).c_str());
    }
    if (results.size() != 12) return false;
    return true;
}

} // namespace wg

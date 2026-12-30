#include <cfenv>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <algorithm>

#pragma STDC FENV_ACCESS ON

// Independent Verifier B sparse interval LDL^T:
// Uses left-looking (column-by-column) supernodal-free sparse LDL^T via
// column-linked active list (completely distinct from Tim Davis up-looking DFS!).
struct Interval {
    double nlo;
    double hi;
};

static inline double max4(double a, double b, double c, double d) {
    double u = a > b ? a : b;
    double v = c > d ? c : d;
    return u > v ? u : v;
}

static inline Interval isub(Interval x, Interval y) { return {x.nlo + y.hi, x.hi + y.nlo}; }
static inline Interval imul(Interval x, Interval y) {
    double a = -x.nlo, b = x.hi, c = -y.nlo, d = y.hi;
    return {max4(a * y.nlo, x.nlo * d, b * y.nlo, (-b) * d),
            max4(x.nlo * y.nlo, a * d, b * c, b * d)};
}
static inline Interval iinv(Interval y) { return {(-1.0) / y.hi, 1.0 / (-y.nlo)}; }

static bool check_upward() {
    if (std::fesetround(FE_UPWARD) != 0) return false;
    if (std::fegetround() != FE_UPWARD) return false;
    volatile double a = 1.0, e = 1e-17, t = 3.0;
    if (!((a + e) > 1.0)) return false;
    if (!(((-a) + (-e)) == -1.0)) return false;
    if (!(((a / t) * 3.0) > 1.0)) return false;
    if (!((-((-a) / t)) * 3.0 <= 1.0)) return false;
    return true;
}

int main(int argc, char **argv) {
    if (argc != 4) {
        std::fprintf(stderr, "Usage: %s <csc_int.bin> <tau_lo> <tau_hi>\n", argv[0]);
        return 2;
    }
    if (!check_upward()) {
        std::fprintf(stderr, "FATAL: FE_UPWARD check failed\n");
        return 3;
    }
    char *e1 = nullptr, *e2 = nullptr;
    double tau_lo = std::strtod(argv[2], &e1);
    double tau_hi = std::strtod(argv[3], &e2);
    if (!argv[2][0] || !e1 || *e1 != '\0' || !argv[3][0] || !e2 || *e2 != '\0') return 2;
    if (!(std::isfinite(tau_lo) && std::isfinite(tau_hi) && tau_lo <= tau_hi)) return 2;
    Interval tau = {-tau_lo, tau_hi};

    FILE *fp = std::fopen(argv[1], "rb");
    if (!fp) { std::perror("fopen"); return 2; }
    int64_t n64 = 0, nnz64 = 0;
    if (std::fread(&n64, sizeof(int64_t), 1, fp) != 1 ||
        std::fread(&nnz64, sizeof(int64_t), 1, fp) != 1) {
        std::fclose(fp); return 2;
    }
    if (n64 <= 0 || n64 > 500000 || nnz64 < n64 || nnz64 > 50000000) {
        std::fclose(fp); return 2;
    }
    int n = (int)n64;
    size_t nnz = (size_t)nnz64;

    std::vector<int64_t> Ap((size_t)n + 1);
    std::vector<int32_t> Ai(nnz);
    std::vector<int64_t> Aval(nnz), Mval(nnz);
    if (std::fread(Ap.data(), sizeof(int64_t), (size_t)n + 1, fp) != (size_t)n + 1 ||
        std::fread(Ai.data(), sizeof(int32_t), nnz, fp) != nnz ||
        std::fread(Aval.data(), sizeof(int64_t), nnz, fp) != nnz ||
        std::fread(Mval.data(), sizeof(int64_t), nnz, fp) != nnz ||
        std::fgetc(fp) != EOF) {
        std::fclose(fp); return 2;
    }
    std::fclose(fp);
    if (Ap[0] != 0 || Ap[(size_t)n] != nnz64) return 2;

    // Build LOWER-triangular CSC of A - tau*M from input UPPER-triangular CSC!
    std::vector<int64_t> col_cnt((size_t)n, 0);
    for (int k = 0; k < n; k++) {
        if (Ap[(size_t)k] > Ap[(size_t)k + 1]) return 2;
        int prev_i = -1;
        for (int64_t p = Ap[(size_t)k]; p < Ap[(size_t)k + 1]; p++) {
            int i = Ai[(size_t)p];
            if (i < 0 || i > k || i <= prev_i) return 2; // strictly sorted upper triangle
            prev_i = i;
            col_cnt[(size_t)i]++; // entry (k, i) in lower triangle
        }
    }
    std::vector<int64_t> Cp((size_t)n + 1, 0);
    for (int j = 0; j < n; j++) Cp[(size_t)j + 1] = Cp[(size_t)j] + col_cnt[(size_t)j];
    std::vector<int32_t> Ci(nnz);
    std::vector<Interval> Cx(nnz);
    std::vector<int64_t> cur = Cp;
    for (int k = 0; k < n; k++) {
        for (int64_t p = Ap[(size_t)k]; p < Ap[(size_t)k + 1]; p++) {
            int i = Ai[(size_t)p];
            double av = (double)Aval[(size_t)p];
            double mv = (double)Mval[(size_t)p];
            // Ensure exact int64 -> double conversion
            if ((int64_t)av != Aval[(size_t)p] || (int64_t)mv != Mval[(size_t)p]) return 2;
            Interval val = isub({-av, av}, imul(tau, {-mv, mv}));
            int64_t dst = cur[(size_t)i]++;
            Ci[(size_t)dst] = k;
            Cx[(size_t)dst] = val;
        }
    }

    // Left-looking sparse LDL^T storing L by columns (strictly lower entries L[i, j], i > j)
    // Linked list head[k] holds all columns j < k whose next unprocessed row in L(:,j) is k!
    std::vector<int> head((size_t)n, -1);
    std::vector<int> next_col((size_t)n, -1);
    std::vector<std::vector<int32_t>> L_idx((size_t)n);
    std::vector<std::vector<Interval>> L_val((size_t)n), LD_val((size_t)n);
    std::vector<size_t> L_pos((size_t)n, 0);
    std::vector<Interval> D((size_t)n, {0.0, 0.0});

    // Sparse accumulator for column k
    std::vector<Interval> acc((size_t)n, {0.0, 0.0});
    std::vector<int> mark((size_t)n, -1);
    std::vector<int> pat;
    pat.reserve(4096);

    int n_neg = 0, n_pos = 0;
    double min_abs_d = 1e300;
    int64_t total_lnz = 0;

    for (int k = 0; k < n; k++) {
        pat.clear();
        // Load original lower column k: rows i >= k
        for (int64_t p = Cp[(size_t)k]; p < Cp[(size_t)k + 1]; p++) {
            int i = Ci[(size_t)p];
            acc[(size_t)i] = Cx[(size_t)p];
            mark[(size_t)i] = k;
            if (i > k) pat.push_back(i);
        }
        if (mark[(size_t)k] != k) {
            acc[(size_t)k] = {0.0, 0.0};
            mark[(size_t)k] = k;
        }

        // Subtract contributions from all columns j in head[k]
        int j = head[(size_t)k];
        head[(size_t)k] = -1;
        while (j != -1) {
            int nxt = next_col[(size_t)j];
            size_t pos = L_pos[(size_t)j];
            // L_idx[j][pos] == k guaranteed
            Interval lkj = L_val[(size_t)j][pos];
            Interval mult = LD_val[(size_t)j][pos]; // exact D_j * L_{k,j} without re-multiplying!
            // Diagonal update: acc[k] -= L_{k,j} * (D_j * L_{k,j})
            acc[(size_t)k] = isub(acc[(size_t)k], imul(lkj, mult));
            // Strictly lower updates for rows i > k in L(:, j)
            const auto &idx_j = L_idx[(size_t)j];
            const auto &val_j = L_val[(size_t)j];
            size_t sz_j = idx_j.size();
            for (size_t q = pos + 1; q < sz_j; q++) {
                int i = idx_j[q];
                Interval prod = imul(val_j[q], mult);
                if (mark[(size_t)i] != k) {
                    mark[(size_t)i] = k;
                    acc[(size_t)i] = {prod.hi, prod.nlo}; // -prod
                    pat.push_back(i);
                } else {
                    acc[(size_t)i] = isub(acc[(size_t)i], prod);
                }
            }
            // Advance pointer for column j and re-link into head[next_row]
            L_pos[(size_t)j] = pos + 1;
            if (pos + 1 < sz_j) {
                int next_row = idx_j[pos + 1];
                next_col[(size_t)j] = head[(size_t)next_row];
                head[(size_t)next_row] = j;
            }
            j = nxt;
        }

        Interval dk = acc[(size_t)k];
        if (!std::isfinite(dk.nlo) || !std::isfinite(dk.hi)) {
            std::fprintf(stderr, "FAIL: non-finite pivot at col %d\n", k);
            return 1;
        }
        if (dk.nlo >= 0.0 && dk.hi >= 0.0) {
            std::fprintf(stderr, "FAIL: pivot contains zero at col %d: [%.17e, %.17e]\n", k, -dk.nlo, dk.hi);
            return 1;
        }
        if (-dk.nlo > 0.0) {
            n_pos++;
            if (-dk.nlo < min_abs_d) min_abs_d = -dk.nlo;
        } else {
            n_neg++;
            if (-dk.hi < min_abs_d) min_abs_d = -dk.hi;
        }
        D[(size_t)k] = dk;
        Interval inv_dk = iinv(dk);

        std::sort(pat.begin(), pat.end());
        auto &li = L_idx[(size_t)k];
        auto &lv = L_val[(size_t)k];
        auto &ldv = LD_val[(size_t)k];
        li.reserve(pat.size());
        lv.reserve(pat.size());
        ldv.reserve(pat.size());
        for (int i : pat) {
            Interval v = imul(acc[(size_t)i], inv_dk);
            if (!std::isfinite(v.nlo) || !std::isfinite(v.hi)) return 1;
            li.push_back(i);
            lv.push_back(v);
            ldv.push_back(acc[(size_t)i]);
        }
        total_lnz += (int64_t)li.size();
        if (!li.empty()) {
            L_pos[(size_t)k] = 0;
            int first_row = li[0];
            next_col[(size_t)k] = head[(size_t)first_row];
            head[(size_t)first_row] = k;
        }
    }

    if (std::fegetround() != FE_UPWARD) return 3;
    std::printf("OK_B n=%d n_neg=%d n_pos=%d lnz=%lld min_abs_d=%.6e\n",
                n, n_neg, n_pos, (long long)total_lnz, min_abs_d);
    return 0;
}

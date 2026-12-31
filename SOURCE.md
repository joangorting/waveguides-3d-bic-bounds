# Witness Provenance and Solver/Verifier Separation

## Strict Separation of Untrusted Generation from Trusted Verification

No solver, mesh optimizer, fill-reducing ordering heuristic, or finite-element generator is trusted by this release. All numerical claims are established strictly post-hoc from six frozen binary witness files (`witness/*.bin`, total 10.2 MiB / 10,668,956 bytes) checked independently by Verifier A (`a/`) and Verifier B (`b/`). Any mathematically invalid mutation of a witness file (violating schema, exact cut matching, mesh partition, boundary conditions, $H(\operatorname{div})$ continuity, or non-circular bounds) is rejected immediately, while perturbations that preserve admissibility either remain valid witnesses inside `data/claims.tsv` or widen the interval outside the claim gates; exact byte identity of every frozen file is enforced by `MANIFEST.sha256` and `audit/guard.py`.

## Frozen Witness Files (`witness/`)

1. **`witness/cr_perm.bin` (743,376 bytes):**
   Contains 12 records (`7` reflection-sector threshold counts + `5` non-circular $\lambda_1$ rough lower bounds). Each record stores only `(tag, dim, n, parity_bits, tau_exact_f64, expected_n_neg, target_pi2, perm[N])`.
   - Offline generation: sparse symmetric matrix sparsity patterns were ordered using AMD / nested-dissection fill-reducing heuristics (`scipy.sparse.csgraph` / METIS-style orderings) and binary shift values $\tau$ were chosen to leave a clear safety margin above each threshold.
   - Verification: both verifiers reconstruct the exact integer matrices $(A_{\mathrm{int}}, M_{\mathrm{int}})$ directly from `(dim, n, parity_bits)`, verify that `perm` is a bijection on `{0, ..., N-1}`, perform independent hardware `FE_UPWARD` interval sparse $LDL^\top$ factorizations, and certify the exact inertia and resulting CR lower bound.

2. **`witness/enc_2d_a1.bin` (440,584 bytes) and `witness/enc_2d_b2.bin` (633,784 bytes):**
   - Geometry: 2D fundamental wedge $0 < x_1 < x_2$ of $\Omega_{2D}^+$, $L = 3/4$ ($R = 5/4$), Apel--Nicaise grading exponent $\beta = 4$, $n = 20$ (`1,200` triangles) for $A_1$ (`++`) and $n = 24$ (`1,728` triangles) for $B_2$ (`--`), $M = 4$ exact-tail transverse modes.
   - Offline generation: fourth-order conforming $P_4$ + exact-tail Ritz eigenproblem solved in Python/SciPy; dual flux $q_{\mathrm{FE}} \in \mathbf{RT}_4$ solved via diagonally equilibrated global conforming $\mathbf{RT}_4 \times P_4^{\mathrm{DG}}$ saddle system using 169-bit `flint.arb` (`dps = 50`)-inverted reference basis matrices plus two steps of iterative refinement ($r_{\operatorname{div}} \le 3.3\times 10^{-10}$).

3. **`witness/enc_3d_a1g.bin` (2,209,612 bytes) and `witness/enc_3d_a2u.bin` (2,209,612 bytes):**
   - Geometry: 3D $1/6$ fundamental wedge $0 < x_1 < x_2 < x_3$ of $\Omega_{3D}^+$, $L = 3/4$, $\beta = 4$, $n = 8$ (`2,048` Kuhn tetrahedra), $M = 3$ exact-tail modes for $A_{1g}$ (`+++`) and $A_{2u}$ (`---`).
   - Offline generation: $P_4$ + exact-tail Ritz eigensolve followed by hybridized $\mathbf{RT}_4$ dual solve (local diagonally equilibrated tetrahedral saddle blocks condensed to an SPD face-multiplier Schur complement solved via face-block-preconditioned CG) and exact bit-for-bit $H(\operatorname{div})$ boundary/interior normal-flux projection (`jmp == 0.0`).

4. **`witness/enc_3d_t2g.bin` (4,431,988 bytes):**
   - Geometry: 3D $1/2$ fundamental wedge $0 < x_2 < x_3$ (Neumann on $x_2 = x_3$, selecting $T_{2g}$ over $T_{1g}$) of the `+--` sector of $\Omega_{3D}^+$, $L = 3/4$, $\beta = 4$, $n = 7$ (`4,116` Kuhn tetrahedra), $M = 6$ exact-tail modes (4 Arm-3 modes plus 2 $x_2 \leftrightarrow x_3$-symmetrized Arm-1 modes).
   - Offline generation: same $P_4$ + exact-tail Ritz eigensolve, hybridized $\mathbf{RT}_4$ Schur-complement CG, and exact bit-for-bit $H(\operatorname{div})$ flux projection (`jmp == 0.0`).

## Binary Formats

- **`cr_perm.bin`:** Magic `WGCRPRM1` (8 bytes), `<ii` (`n_rec = 12`, `n_perm`), followed by `n_rec` record headers (`tag[16]`, `par[4]`, `<iiiiidd` = `dim, n, exp_neg, pid, N, target_pi2, tau_cert`), and `n_perm` permutation arrays (`<i` length `Np` + `int32[Np]`).
- **`enc_*.bin`:** Magic `WG3DENC1` (8 bytes), `<10i` (`dim, case_id, p, n, m, nv, nt, ndof_cg, dim_rt, M_tail`), `<4d` (`L, mu, rho_pi2, lam_rough_pi2`), `M_tail` mode specs `<3i`, followed by `coords[nv, dim]` (`<f8`), `elems[nt, dim+1]` (`<i4`), `arm_id[nt]` (`<i1`), `u_fe[ndof_cg]` (`<f8`), `c_tail[M_tail]` (`<f8`), and `q_K[nt, dim_rt]` (`<f8`).

## Exact Full-Space Multiplicity Exclusions (`data/claims.tsv`)

The seven competing-sector central-core Robin exclusions (`excl` rows in `data/claims.tsv`) require **zero** additional finite-element witnesses: all six frozen `witness/*.bin` files remain bit-for-bit identical to v1.0.0, while both verifiers independently certify all closed-channel thresholds, 1D Robin secular bounds, and explicit negative-direction trials directly from the certified BIC enclosures and `3d_mmm_lb1`.

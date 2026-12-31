# waveguides-3d-bic-bounds v2.0.0

Guaranteed two-sided eigenvalue enclosures, exact reflection-sector eigenvalue counts below each reflection sector's essential-spectrum threshold, and **exact full-space operator eigenspace multiplicities (`1`, `3`, `1`)** at all three certified embedded bound states in the continuum (BICs) for the Dirichlet Laplacian on the unbounded 2D planar cross $\Omega_{2D}$ and 3D spatial cross $\Omega_{3D}$ of unit arm width.

## Main Certified Results

All enclosures are outward-rounded and independently verified from six frozen binary witnesses (`witness/*.bin`, 10.2 MiB / 10,668,956 bytes total) by two separate verifiers (**Verifier A**, standalone C++20 with hardware `FE_UPWARD` + 256-bit midpoint-radius balls with proved outward subnormal scaling; **Verifier B**, independent left-looking C++20 sparse interval `LDL^T` with exact hexadecimal shift transport + 169-bit `flint.arb`/`acb` (`dps = 50`) exact simplex Gram matrices). Both verifiers also independently certify all seven competing-sector central-core Robin exclusions that upgrade the embedded BIC multiplicities from reflection-sector counts ($\ge 1$, $\ge 3$, $\ge 1$) to **exact full-space eigenspace dimensions (`1`, `3`, `1`)**. All numbers match `data/claims.tsv` verbatim, achieving 7 guaranteed significant digits in 2D (relative width `2.43e-08` to `4.09e-08`). See `PRIOR_ART.md` for positioning against bounded-domain two-stage frameworks (including Vejchodský, `10.1002/num.22251`, and Liu and Plum, `arXiv:2512.23182` / `xfliu/LG-Method`, extended here via zero-truncation exact-tail lifts, central-core open-channel annihilation, and crossed-waveguide/BIC enclosures).

| Mode | Sector / Irrep | Threshold $\Lambda_\dagger$ | Full-space mult. | Certified $\lambda_1 / \pi^2$ | Certified $\lambda_1$ | Rel. width |
|---|---|---|---|---|---|---|
| 2D ground | `++` / $A_1$ | $\pi^2$ | **1** | `[0.659606362, 0.659606378]` | `[6.5100538, 6.5100541]` | `2.43e-08` |
| 2D BIC | `--` / $B_2$ | $4\pi^2$ | **1** | `[3.716481571, 3.716481718]` | `[36.6802028, 36.6802044]` | `3.96e-08` |
| 2D L-bend | $B_2/4$ (width 1) | $\pi^2$ | **1** | `[0.929120392, 0.929120430]` | `[9.1700507, 9.1700511]` | `4.09e-08` |
| 3D ground | `+++` / $A_{1g}$ | $2\pi^2$ | **1** | `[1.2801789, 1.2801833]` | `[12.634859, 12.634903]` | `3.44e-06` |
| 3D BIC | `+--` / $T_{2g}$ | $5\pi^2$ | **3** | `[4.575072, 4.575266]` | `[45.15415, 45.15607]` | `4.24e-05` |
| 3D BIC | `---` / $A_{2u}$ | $8\pi^2$ | **1** | `[6.861057, 6.861243]` | `[67.71592, 67.71776]` | `2.71e-05` |

### Exact Full-Space BIC Multiplicities via Central-Core Open-Channel Annihilation

Any $L^2(\Omega_{dD}^+)$ eigenfunction $u$ of reflection sector $\varepsilon$ at energy $\lambda$ has identically vanishing Fourier projection in every propagating (open) transverse arm channel $\nu_{j,m} \le \lambda$, while every closed channel $\nu_{j,m} > \lambda$ decays exponentially and contributes exact arm energy $\kappa_{j,m}|c_{j,m}(1/2)|^2 \ge \alpha_j |c_{j,m}(1/2)|^2$ for any $0 \le \alpha_j \le \sqrt{\nu_j^{\mathrm{closed}} - \lambda}$. Restricting to the central orthant core $Q = (0,1/2)^d$ yields a separable Robin quadratic form $q_\alpha$ with $q_\alpha(u|_Q, u|_Q) \le \lambda\|u|_Q\|_Q^2$. Pairing $u|_Q$ with an explicit trigonometric trial $\phi \in V_\varepsilon(Q)$ whose junction-face traces vanish or lie strictly in annihilated open channels gives exact cross-term cancellation $q_\alpha(\phi, u|_Q) = \lambda\langle\phi, u|_Q\rangle_Q$ (via smooth compactly supported arm extension in the weak $H^1$ formulation, requiring zero corner regularity) and strict negativity $q_\alpha(\phi,\phi) < \lambda\|\phi\|_Q^2$. This forces linear independence and makes $q_\alpha - \lambda\|\cdot\|_Q^2 \le 0$ on the 2D subspace $\operatorname{span}\{\phi, u|_Q\}$, contradicting $\mu_2(H_{\varepsilon,\alpha}) > \lambda_{\mathrm{hi}}$.

Together with the CR exclusion of `---` at $\lambda(T_{2g})$ (`3d_mmm_lb1`: $\lambda_1 \ge 5.833582\,\pi^2 > 4.575266\,\pi^2$), the seven certified exclusions below cover every competing reflection-sector orbit across all $2^2 = 4$ (2D) and $2^3 = 8$ (3D) sectors:

| Tag | Target BIC | Competing sector (orbit) | Robin $\beta = (\beta_1,\dots,\beta_d)$ | Certified $\mu_2 / \pi^2$ LB | BIC $\lambda_{\mathrm{hi}}/\pi^2$ | Trial $k$ | Trial $\mathrm{RQ}/\pi^2$ UB |
|---|---|---|---|---|---|---|---|
| `2d_b2_excl_pp` | `2d_b2` | `++` ($\times 1$) | `0,0` | `>= 4.000000` | `3.716481718` | `1,1` | `<= 2.000000` |
| `2d_b2_excl_mp` | `2d_b2` | `-+` ($\times 2$) | `0,0` | `>= 5.000000` | `3.716481718` | `1,1` | `<= 2.000000` |
| `3d_t2g_excl_ppp` | `3d_t2g` | `+++` ($\times 1$) | `2.32,2.32,2.32` | `>= 7.395958` | `4.575266` | `1,1,1` | `<= 3.000000` |
| `3d_t2g_excl_mpp` | `3d_t2g` | `-++` ($\times 3$) | `0,0,0` | `>= 5.000000` | `4.575266` | `1,1,1` | `<= 3.000000` |
| `3d_a2u_excl_ppp` | `3d_a2u` | `+++` ($\times 1$) | `1.77,1.77,1.77` | `>= 6.892554` | `6.861243` | `1,1,1` | `<= 3.000000` |
| `3d_a2u_excl_mpp` | `3d_a2u` | `-++` ($\times 3$) | `1.77,2.47,2.47` | `>= 9.256004` | `6.861243` | `2,1,1` | `<= 6.000000` |
| `3d_a2u_excl_pmm` | `3d_a2u` | `+--` ($\times 3$) | `1.06,0,2.47` | `>= 8.839412` | `6.861243` | `1,1,2` | `<= 6.000000` |

### Exact Reflection-Sector Counts Below Threshold $\Lambda_\dagger(\varepsilon)$

- **2D ($D_4$, order 8):**
  - `++` ($A_1 \oplus B_1$, $\Lambda_\dagger = \pi^2$): exact count **1** (`2d_pp_cnt`: $\mu_2^N \ge 1.256323\,\pi^2 > \pi^2$; $A_1$: 1, $B_1$: 0).
  - `-+` / `+-` ($E$, $\Lambda_\dagger = \pi^2$): exact count **0** (`2d_mp_cnt`: $\mu_1^N \ge 1.112100\,\pi^2 > \pi^2$; $E$: 0).
  - `--` ($B_2 \oplus A_2$, $\Lambda_\dagger = 4\pi^2$): exact count **1** (`2d_mm_cnt`: $\mu_2^N \ge 4.297163\,\pi^2 > 4\pi^2$; $B_2$: 1, $A_2$: 0).
- **3D ($O_h$, order 48, all 10 irreps accounted for):**
  - `+++` ($A_{1g} \oplus A_{2g} \oplus E_g$, $\Lambda_\dagger = 2\pi^2$): exact count **1** (`3d_ppp_cnt`: $\mu_2^N \ge 2.206719\,\pi^2 > 2\pi^2$; $A_{1g}$: 1, $A_{2g}$: 0, $E_g$: 0).
  - `-++` / `+-+` / `++-` ($T_{1u} \oplus T_{2u}$, $\Lambda_\dagger = 2\pi^2$): exact count **0** (`3d_mpp_cnt`: $\mu_1^N \ge 2.031159\,\pi^2 > 2\pi^2$; $T_{1u}$: 0, $T_{2u}$: 0).
  - `+--` / `-+-` / `--+` ($T_{2g} \oplus T_{1g}$, $\Lambda_\dagger = 5\pi^2$): exact count **1** per sector (`3d_pmm_cnt`: $\mu_2^N \ge 5.095134\,\pi^2 > 5\pi^2$; $T_{2g}$: exact multiplicity **3** across this sector orbit by $O_h$ cyclic permutation, $T_{1g}$: 0).
  - `---` ($A_{2u} \oplus A_{1u} \oplus E_u$, $\Lambda_\dagger = 8\pi^2$): exact count **1** (`3d_mmm_cnt`: $\mu_2^N \ge 8.058761\,\pi^2 > 8\pi^2$; $A_{2u}$: 1, $A_{1u}$: 0, $E_u$: 0).
- **Non-circular $\lambda_1$ rough lower bounds (`n_neg = 0` CR certificates):**
  - `2d_pp_lb1`: $\ge 0.546780\,\pi^2 > 0.50\,\pi^2$
  - `2d_mm_lb1`: $\ge 3.384898\,\pi^2 > 3.20\,\pi^2$
  - `3d_ppp_lb1`: $\ge 1.098162\,\pi^2 > 1.00\,\pi^2$
  - `3d_pmm_lb1`: $\ge 4.093978\,\pi^2 > 4.00\,\pi^2$
  - `3d_mmm_lb1`: $\ge 5.833582\,\pi^2 > 5.50\,\pi^2$

## Offline Cold Reproduction

From the root of the unpacked archive (no GPU, no internet access during replay, 2--4 CPU threads, Peak RSS $< 1.5$ GiB; requires locally provisioned Apple clang, pinned Lean 4.36.0 toolchain + `leanchecker`/`leanexport`/`nanoda_bin`/`con-ron`, populated `uv` cache for Python 3.12 with `python-flint==0.9.0` and `numpy==2.6.0`, Tectonic 0.17.0 with cached TeX resources, and Swift/PDFKit or Poppler `pdftotext`):

```bash
shasum -a 256 -c MANIFEST.sha256
UV_OFFLINE=1 ./verify_all.sh
```

A fast smoke pass (inventory, 3-kernel Lean replay, C++20/ASan builds, 2x Tectonic PDF reproduction, all 7 competing-sector exclusions on `A`/`SA`/`B`, all 12 CR checks on `A`/`SA`/`B`/`SB`, and exclusion/guard/Ball256 tampers) is also available:

```bash
UV_OFFLINE=1 ./verify_all.sh --quick
```

`verify_all.sh` executes six independent stages:
1. Inventory, file-hygiene, SHA-256 manifest, complete keyed cross-file claim/count/width/exclusion parity, and offline Python 3.12 + `python-flint==0.9.0` + `numpy==2.6.0` setup.
2. Pure Lean 4.36.0 (`import Init` only, zero `sorry`, zero `Classical.choice`, strictly `{propext}` axioms, 19 theorems) verified across **3 independent proof kernels (4 checker invocations)**: `lake --wfail build`, `lake env leanchecker --fresh`, `nanoda_bin`, and `con-ron --verified`.
3. C++20 `-Wall -Wextra -Werror -fno-fast-math -ffp-contract=off` builds of Verifier A (`A`, `-O3 -ftrapv`), Sanitized Verifier A (`SA`, fatal ASan/UBSan), Verifier B's independent left-looking sparse interval $LDL^\top$ engine (`B`), and Sanitized `SB`.
4. Twice-reproduced byte-identical `paper/main.pdf` via Tectonic 0.17.0 (`SOURCE_DATE_EPOCH=1798675200 TZ=UTC`, zero warnings/overfulls/bad boxes) plus PDFKit / Poppler `pdftotext -layout` text & page verification.
5. Hostile fail-closed tamper suite (`audit/tamper.py`) run in both standard and `-O` modes against `A`, `SA`, `B`, `SB`, `b/verify_b.py`, compiled `Ball256` regressions, all 7 competing-sector Robin exclusions, and `audit/guard.py`.
6. Full numerical verification of all 12 CR inertia certificates, all 5 two-sided enclosures, the 2D L-bend bound, and all 7 competing-sector Robin exclusions by `A`, `SA` (byte-identical to `A`), `B`, and `SB` (CR-identical to `B`).

## Verification Scope and Trust Boundary

- **Machine-checked in Lean 4.36.0 (3 independent kernels, 19 theorems, `{propext}` only):** Exact finite group order of $O_h$ (`48`) and $D_4$/$O_h$ irrep dimension-square sums, cyclic orbit of the 3D $T_{2g}$ reflection sectors, exact algebraic cores of CR Cauchy--Schwarz, CR monotonicity, Kuhn simplex second-moment rational denominator identities, exact $C^1$ Hermite and $H(\operatorname{div})$ flux-lift divergence/cut matching, Kato--Temple essential-spectrum monotonicity, 3D quadrature telescoping, the 2D-subspace orthogonality and min--max exclusion theorem (`core_2d_subspace_exclusion`), the Robin closed-channel arm-energy lower bound (`robin_arm_energy_lower_bound`), full-space reflection-orbit multiplicity accounting (`full_space_multiplicity_accounting`), and exact integer-scaled endpoint/margin inequalities linked to `data/claims.tsv` (`cert_cr_counts`, `cert_enclosures_2d`, `cert_enclosures_3d`, `cert_exclusions_full_space`).
- **Machine-checked by dual independent verifiers (`A/SA` and `B/SB`):** Exact integer Kuhn CR assembly, bijective permutations, outward-rounded sparse $LDL^\top$ inertia, exact mesh partition and Dirichlet/normal-flux continuity (`0.0` jump), exact polynomial/rational and closed-form pure-lift integrals, Bernstein-ellipse complex-interval quadrature remainders, non-circular $\lambda_{\mathrm{rough}}$ bounds, all 7 competing-sector closed-channel Robin thresholds, 1D Robin secular eigenvalues, and negative-direction trial admissibility/Rayleigh quotients.
- **Outside Lean (subject to human mathematical review):** Continuous functional-analytic foundations (self-adjointness of $-\Delta$ on $H^1_0(\Omega_{dD})$, unitary reflection/dilation equivalences, Dirichlet--Neumann bracketing, Payne--Weinberger convex Poincaré inequality, Kato--Temple spectral theorem integration, weak $H^1$ arm-extension and Sturm--Liouville Robin monotonicity, and Chebyshev Bernstein-ellipse theory), the compiler/runtime/FLINT/hardware stack, and transcription between the paper and verifier code. Exact full-space multiplicities are proved at all five certified eigenvalues; hypothetical embedded eigenvalues at other energies above individual sector thresholds remain outside the scope of this release.

## Author and AI-Use Disclosure

**Anders Houlberg** (Ainders Math Lab, Copenhagen; ORCID `0009-0001-5943-3957`; `anders@ainders.dk`) is the sole author and research lead. AI tools assisted with witness generation, mathematical analysis, implementation, testing, and drafting. The author takes full responsibility for all mathematical claims and verification artifacts.
EOF'

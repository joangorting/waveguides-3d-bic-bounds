# waveguides-3d-bic-bounds v1.0.0

Guaranteed two-sided eigenvalue enclosures and exact reflection-sector eigenvalue counts below each reflection sector's essential-spectrum threshold for the Dirichlet Laplacian on the unbounded 2D planar cross $\Omega_{2D}$ and 3D spatial cross $\Omega_{3D}$ of unit arm width.

## Main Certified Results

All enclosures are outward-rounded and independently verified from six frozen binary witnesses (`witness/*.bin`, 10.2 MiB / 10,668,956 bytes total) by two separate verifiers (**Verifier A**, standalone C++20 with hardware `FE_UPWARD` + 256-bit midpoint-radius balls with proved outward subnormal scaling; **Verifier B**, independent left-looking C++20 sparse interval `LDL^T` with exact hexadecimal shift transport + 169-bit `flint.arb`/`acb` (`dps = 50`) exact simplex Gram matrices). All numbers match `data/claims.tsv` verbatim, achieving 7 guaranteed significant digits in 2D (relative width `2.43e-8` to `4.09e-8`). See `PRIOR_ART.md` for positioning against bounded-domain two-stage frameworks (including Vejchodský, `10.1002/num.22251`, and Liu and Plum, `arXiv:2512.23182` / `xfliu/LG-Method`, extended here via zero-truncation exact-tail lifts, reflection-sector counts, and crossed-waveguide/BIC enclosures).

| Mode | Sector / Irrep | Threshold $\Lambda_\dagger$ | Certified $\lambda_1 / \pi^2$ | Certified $\lambda_1$ | Rel. width |
|---|---|---|---|---|---|
| 2D ground | `++` / $A_1$ | $\pi^2$ | `[0.659606362, 0.659606378]` | `[6.5100538, 6.5100541]` | `2.43e-08` |
| 2D BIC | `--` / $B_2$ | $4\pi^2$ | `[3.716481571, 3.716481718]` | `[36.6802028, 36.6802044]` | `3.96e-08` |
| 2D L-bend | $B_2/4$ (width 1) | $\pi^2$ | `[0.929120392, 0.929120430]` | `[9.1700507, 9.1700511]` | `4.09e-08` |
| 3D ground | `+++` / $A_{1g}$ | $2\pi^2$ | `[1.2801789, 1.2801833]` | `[12.634859, 12.634903]` | `3.44e-06` |
| 3D BIC ($\times 3$ in sector orbit) | `+--` / $T_{2g}$ | $5\pi^2$ | `[4.575072, 4.575266]` | `[45.15415, 45.15607]` | `4.24e-05` |
| 3D BIC ($\times 1$ in `---`) | `---` / $A_{2u}$ | $8\pi^2$ | `[6.861057, 6.861243]` | `[67.71592, 67.71776]` | `2.71e-05` |

### Exact Reflection-Sector Counts Below Threshold $\Lambda_\dagger(\varepsilon)$

Counts and multiplicities apply strictly within each reflection sector below its own essential-spectrum threshold $\Lambda_\dagger(\varepsilon)$; the full operator therefore has *at least* these BIC eigenspace dimensions, and no claim excludes accidental eigenvalue coincidences in other sectors above their lower thresholds.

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

From the root of the unpacked archive (no GPU, no internet access during replay, 4 CPU threads, Peak RSS $< 1.5$ GiB; requires locally provisioned Apple clang, pinned Lean 4.36.0 toolchain + `leanchecker`/`leanexport`/`nanoda_bin`/`con-ron`, populated `uv` cache for Python 3.12 with `python-flint==0.9.0` and `numpy==2.6.0`, Tectonic 0.17.0 with cached TeX resources, and Swift/PDFKit):

```bash
shasum -a 256 -c MANIFEST.sha256
UV_OFFLINE=1 ./verify_all.sh
```

`verify_all.sh` executes six independent stages:
1. Inventory, file-hygiene, SHA-256 manifest, complete keyed cross-file claim/count/width parity, and offline Python 3.12 (`python-flint==0.9.0`, `numpy==2.6.0`) check.
2. Pure Lean 4.36.0 (`import Init`, axiom set `{propext}`, algebraic lemmas over `Int`) replay across three independent proof kernels (four checker invocations): `lake --wfail build` and `leanchecker --fresh` (official Lean kernel), `nanoda_bin`, and `con-ron --verified`.
3. Clean C++20 `-Wall -Wextra -Werror -fno-fast-math -ffp-contract=off` builds of optimized (`A`, `B`) and fatal ASan/UBSan (`SA`, `SB`) binaries.
4. Reproducible double-build of `paper/main.pdf` via Tectonic 0.17.0 with zero warnings/bad boxes and PDFKit page/text verification.
5. Hostile tamper suite (`audit/tamper.py`, 312 live fail-closed negative runs + 13 positive controls including compiled `Ball256` subnormal/underflow regressions and unmodified 2D/3D `verify_b` controls, run in both standard and `-O` Python modes with explicit exception-type and message assertions).
6. Full numerical replay on `A`, `SA`, `B`, and `SB` verifying every row of `data/claims.tsv` and confirming identical output between optimized and sanitized binaries.

## Package Layout

- `a/`: Standalone C++20 Verifier A (`iv.hpp`, `fp256.hpp`, `build_ref_256.hpp`, `cr_verify.hpp`, `hdiv_verify.hpp`, `main.cpp`).
- `b/`: Independent Verifier B (`ldl_b.cpp` left-looking sparse interval `LDL^T`, `verify_b.py` 169-bit `flint.arb`/`acb` (`dps = 50`) exact-simplex-Gram engine).
- `lean/`: Pure Lean 4.36.0 formalization (`Waveguides.lean`, `lakefile.toml`, `lean-toolchain`, `lake-manifest.json`, `nanoda.json`, `tools.tsv`).
- `witness/`: Six frozen binary witness files (`cr_perm.bin`, `enc_2d_a1.bin`, `enc_2d_b2.bin`, `enc_3d_a1g.bin`, `enc_3d_t2g.bin`, `enc_3d_a2u.bin`).
- `data/claims.tsv`: Canonical machine-checked claims table.
- `paper/`: Reproducible manuscript source (`main.tex`) and frozen 10-page PDF (`main.pdf`).
- `audit/`: Build, kernel, PDF, inventory/parity guard, and hostile tamper scripts.
- `ARITHMETIC.md`, `PRIOR_ART.md`, `SOURCE.md`, `CITATION.cff`, `LICENSE`, `MANIFEST.sha256`.

## Author and AI-Use Disclosure

Anders Houlberg (Ainders Math Lab, Copenhagen, `anders@ainders.dk`, ORCID `0009-0001-5943-3957`) is the sole author and research lead. AI tools assisted with witness generation, mathematical analysis, implementation, testing and drafting. The author takes responsibility for all claims. See Section 09 of `paper/main.pdf` for the exact machine-checked vs. human-review verification boundary.

# Arithmetic and Rigorous Rounding Contract

This document specifies every numerical enclosure, rounding mode, arbitrary-precision primitive, and analytic remainder bound used by Verifier A (`a/`) and Verifier B (`b/`).

## 1. Compiler and Hardware Floating-Point Discipline

All C++20 code (`a/main.cpp` and `b/ldl_b.cpp`) is compiled with:

```
-std=c++20 -Wall -Wextra -Werror -fno-fast-math -ffp-contract=off
```

- Optimized binaries (`A`, `B`) add `-O3 -ftrapv`.
- Sanitized binaries (`SA`, `SB`) add `-O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer`, executed with `ASAN_OPTIONS=halt_on_error=1:abort_on_error=1:quarantine_size_mb=12:detect_leaks=0` and `UBSAN_OPTIONS=halt_on_error=1:abort_on_error=1`.
- Fused multiply-add contraction is disabled (`-ffp-contract=off`) and fast-math transformations are forbidden (`-fno-fast-math`). Both `a/iv.hpp` and `b/ldl_b.cpp` enable `#pragma STDC FENV_ACCESS ON`.

## 2. Verifier A: Hardware `FE_UPWARD` Intervals (`a/iv.hpp`)

Verifier A calls `wg::verify_fe_upward()` at startup (`a/main.cpp`) to set `std::fesetround(FE_UPWARD)` and verify via four `volatile` double checks (`1.0 + 1e-17 > 1.0`, `(-1.0) + (-1e-17) == -1.0`, `(1.0 / 3.0) * 3.0 > 1.0`, and `-((-1.0) / 3.0) * 3.0 <= 1.0`) that upward rounding is active. After verification completes, `a/main.cpp` re-reads `std::fegetround() == FE_UPWARD` (aborting with exit code `3` on drift).

### Real intervals `Iv` and outward display
An interval $[l, u]$ is stored as `Iv{nlo, hi}` representing `[-nlo, hi]` so that addition, subtraction, negation, multiplication, division, and square root use only upward rounding without switching hardware rounding modes:
- `[l1, u1] + [l2, u2]` stores `Iv{x.nlo + y.nlo, x.hi + y.hi}`.
- `iv_sqrt([a, b])` checks `a >= 0` and `valid()`, takes `shi = std::sqrt(b)` and increments `shi` with `std::nextafter(shi, 1e300)` until `-((-shi) * shi) >= b`; for `a > 0`, it similarly ensures `sa >= sqrt(a)` via `-((-sa) * sa) >= a`, forms `lo_cand = -((-a) / sa)`, and decrements `lo_cand` with `std::nextafter(lo_cand, 0.0)` until `lo_cand * lo_cand <= a`.
- Finiteness and interval ordering (`Iv::valid()`) are enforced on all witness inputs at load time (`verify_all_cr`, `verify_enc_file`), inside `iv_inv` (exit `10`), `iv_sqrt` (exit `11`), `iv_exp` (exit `12`), `iv_sincos` (exit `13`), and on every sparse $LDL^\top$ pivot `dk.valid()` in `interval_ldl_inertia`.
- Printed diagnostic bounds (`CR_A`, `ENC_A`, `LBEND_A`) are formatted strictly outward without changing `FE_UPWARD`: `fmt_up` formats upper endpoints upward, while `fmt_down` formats `-x` upward and flips the sign to obtain exact downward (floor) lower endpoints.

### Zero `libm` Transcendental Trust
Verifier A does **not** trust `libm` for `pi`, `sin`, `cos`, `exp`, `cosh`, or `sinh`:
- `iv_pi()` uses the verified adjacent IEEE-754 double bracket `[0x1.921fb54442d18p+1, 0x1.921fb54442d19p+1]`.
- `iv_sincos(x, s_out, c_out)` (wrapped by `iv_sin` and `iv_cos`) reduces `x` by `q * (iv_pi() * 0.5)` with `q = llround(x.mid() / (pi/2))` (falling back safely to `[-1, 1]` whenever `iv_mag(t) > 2.0`), evaluates degree-18 (`cos`, `k = 9..1`) and degree-19 (`sin`, `k = 9..1`) Taylor polynomials in `Iv` with Lagrange remainders `|t|^20 / 20!` and `|t|^21 / 21!`, clamps to `[-1, 1]`, and rotates by `q mod 4`.
- `iv_exp(x)` halves `x` by `2^k` (`k <= 20`) until `iv_mag(t) <= 0.25`, evaluates the degree-14 Taylor polynomial $\sum_{j=0}^{14} t^j/j!$ with Lagrange remainder `1.65 * |t|^15 / 15!` (valid since $|t| \le 0.5$ and $e^{0.5} < 1.65$), and squares `k` times via `iv_sqr`; `iv_cosh` and `iv_sinh` are evaluated directly from `(iv_exp(x) +/- iv_exp(-x)) * 0.5`.
- Complex intervals `Civ` (`re: Iv, im: Iv`) implement `civ_pow`, `civ_abs_upper`, and `civ_sincos` from `iv_sincos`, `iv_cosh`, and `iv_sinh` using $\cos(a+ib) = \cos a\cosh b - i\sin a\sinh b$ and $\sin(a+ib) = \sin a\cosh b + i\cos a\sinh b$.

### 256-Bit Midpoint-Radius Ball Arithmetic (`a/fp256.hpp`, `a/build_ref_256.hpp`)
For fourth-order elements ($P_4 / \mathbf{RT}_4$), the reference dual Vandermonde matrix $D_{\mathrm{RT}}$ has condition number $\approx 5.2\times 10^{7}$ in 2D and $\approx 7.1\times 10^{9}$ in 3D. Verifier A constructs and inverts the reference $P_4$ and $\mathbf{RT}_4$ basis matrices using a self-contained 256-bit normalized floating-point midpoint-radius ball type (`Ball256`):
- **Representation:** Midpoint $m = \mathrm{sgn} \cdot \mathrm{mant} \cdot 2^{\mathrm{exp}}$ stored as 4 little-endian 64-bit unsigned limbs (`mant` normalized in $[2^{255}, 2^{256}-1]$) manipulated via exact `unsigned __int128` arithmetic, paired with a non-negative IEEE-754 `double` radius `rad` propagated under active `FE_UPWARD`.
- **Outward subnormal / power-of-two scaling (`ldexp_up`, `pow2_up`):** Scaling $x \cdot 2^e$ for $x > 0$ decomposes $x = x_f \cdot 2^{x_e}$ via `frexp`, floors any total exponent $x_e + e \le -1074$ at `std::numeric_limits<double>::denorm_min()` ($2^{-1074}$) so strictly positive truncation radii and magnitude bounds never underflow to `0.0`, uses exact normal exponent shifts for $x_e + e \ge -1021$, and performs subnormal scaling ($-1073 \le x_e + e \le -1022$) via hardware `FE_UPWARD` multiplication by `0x1p-1022`.
- **Outward `to_iv()` conversion:** In the normal range ($\mathrm{exp}+256 \ge -1021$), `to_iv()` extracts the exact top 53 bits of `m.w[3]` and a sticky bit from the lower 203 bits to form an exact adjacent normal double bracket $[l_m, u_m]$ before adding `Iv{rad, rad}`. Below $2^{-1022}$ ($\mathrm{exp}+256 < -1021$), `to_iv()` returns a guaranteed outward symmetric hull `[-u, +u]` with `u = mag_upper() >= |mid| + rad`. Both subnormal edge cases are regression-tested in `audit/tamper.py` under optimized (`A`) and sanitized (`SA`) compiler flags.
- **Reference table widths:** The resulting basis evaluation matrices at Gauss--Legendre quadrature nodes are converted from `Ball256` to `Iv`. Relative precision of the underlying 256-bit coefficients is $\sim 10^{-55}$ before rounding to binary64 `Iv`; on the 2D reference polynomial quadrature grid, the maximum absolute `Iv` interval widths are approximately $8.9\times 10^{-16}$ (scalar values), $7.1\times 10^{-15}$ (reference gradients), $1.8\times 10^{-12}$ ($\mathbf{RT}_4$ flux components), and $2.9\times 10^{-11}$ (reference divergence), all propagated rigorously into every enclosure. On small 2D corner triangles (`det.lo() < 1e-3`), Verifier A evaluates $\operatorname{div} q_{\mathrm{FE}} + u_{\mathrm{FE}}$ directly in `Ball256` (`RT2.p_dv_256`, `RT2.p_phi_256`) before converting to `Iv`.
- **Complete Gauss--Legendre root certification:** Both `leggauss_256` and `leggauss_iv` verify interval Newton contraction, strict containment of every node enclosure in $(-1, 1)$, strict ascending disjointness (`xs[i-1].hi < xs[i].lo`), strictly positive weights, and enclosure of $2$ in the weight sum.

## 3. Verifier B: Independent Left-Looking `LDL^T` + 169-Bit `flint.arb`/`acb` (`b/`)

Verifier B shares zero assembly, quadrature, or linear-algebra code with Verifier A:
- **Exact-integer CR inertia (`b/ldl_b.cpp`):** Reads the CSC upper-triangular integer matrices $(A_{\mathrm{int}}, M_{\mathrm{int}})$ assembled independently in Python, verifies `check_upward()` (`FE_UPWARD`), receives exact IEEE-754 hexadecimal shifts `tau_cert.hex()` (parsed bit-exactly by `std::strtod` with full `endptr` validation and zero decimal-rounding drift), forms $P(A_{\mathrm{int}} - \tau M_{\mathrm{int}})P^\top$ in hardware `FE_UPWARD` intervals, and runs a **left-looking column-linked** sparse interval $LDL^\top$ factorization storing both $L_{kj}$ and $(LD)_{kj}$ separately. Every pivot interval $\mathbf{d}_k$ must exclude $0$ strictly (`lo > 0` or `hi < 0`). The final CR lower bound $\sigma / (1 + C_h^2 \sigma)$ is evaluated in 169-bit `flint.arb` (`flint.ctx.dps = 50`, `flint.ctx.prec == 169`).
- **Pure-FE integrals (zero quadrature):** On each simplex $K$, Verifier B computes exact rational reference monomial Gram matrices $\int_{\hat K} x^a y^b z^c = \frac{a!b!c!}{(a+b+c+d)!}$ in 169-bit `flint.arb`, transforms them to physical coordinates via exact Jacobian factors, and contracts them with the witness vectors $(u_K, q_K)$.
- **Pure-lift and semi-infinite tail integrals (zero 1D quadrature):** Verifier B evaluates every degree-$\le 8$ polynomial integral on $[0, L]$ via exact closed-form rational integration $\sum c_k L^{k+1}/(k+1)$ in `flint.arb` and adds the closed-form tail integrals on $[R, \infty)$.
- **Arm cross-terms:** Evaluated via `arb_mat` Gauss--Legendre quadrature (`leggauss_arb`, verifying interval Newton inclusion, `0 not in dpb`, strict node containment in $(-1, 1)$, strict ascending disjointness, strictly positive weights, and weight sum containing $2$) plus `flint.acb` Bernstein-ellipse remainder bounds across 4 forked worker processes (`man_exp()` exact dyadic transfer for all form sums and diagnostic energy remainders).
- **Outward display formatting:** All printed bounds (`CR_B`, `ENC_B`, `LBEND_B`) convert exact dyadic `arf` endpoints (`man_exp()`) to `fractions.Fraction` and round strictly outward using exact integer floor/ceiling division.

## 4. Exact-Integer CR Matrix Scaling and Self-Contained Interpolation Constants

On a uniform Kuhn grid of step $a = 1/(2n)$:
- **2D ($d=2$):** $A = A_{\mathrm{int}}$, $M = (a^2/6) M_{\mathrm{int}}$, $\sigma(\tau) = 6\tau/a^2$, and $C_h^2 = (2/\pi^2 + 1/36) a^2$.
- **3D ($d=3$):** $A = (3a/2) A_{\mathrm{int}}$, $M = (a^3/120) M_{\mathrm{int}}$, $\sigma(\tau) = 180\tau/a^2$, and $C_h^2 = (3/\pi^2 + 1/72) a^2$.

Both $A_{\mathrm{int}}$ and $M_{\mathrm{int}}$ have exact small integer entries with zero assembly rounding error. Every shift $\tau$ is an exact binary IEEE-754 double stored verbatim in `witness/cr_perm.bin`.

## 5. Telescoping Bernstein-Ellipse Quadrature Remainder

For arm elements where polynomial FE fields multiply analytic trigonometric transverse modes $\psi_m(x_\perp)$, each integral over the reference simplex $\hat K$ is mapped to $[0,1]^d$ via the polynomial Duffy map. For an analytic integrand $F(z)$ bounded on the Bernstein ellipse $E_\rho^{[0,1]}$ of half-sum of semi-axes $\rho > 1$ mapped to $[0,1]$, $N$-point Gauss--Legendre quadrature satisfies the Chebyshev-series remainder bound (Trefethen, SIAM Rev. 2008):

$$|I_{[0,1]}(F) - Q_N(F)| \le \frac{4\, M(E_\rho^{[0,1]})}{\rho^{2N} (1 - \rho^{-1})}.$$

In 3D, the exact telescoping decomposition
$$I_1 I_2 I_3 - Q_1 Q_2 Q_3 = (I_1 - Q_1) I_2 I_3 + Q_1 (I_2 - Q_2) I_3 + Q_1 Q_2 (I_3 - Q_3)$$
(proved over `Int` in `lean/Waveguides.lean`) ensures that each remainder term complexifies only **one** Duffy variable into $E_\rho^{[0,1]}$ while holding the other two strictly real in $[0,1]$. Both verifiers cover the enclosing complex box of $E_\rho^{[0,1]}$ (`Civ` in Verifier A with $n_{\mathrm{arm}}=12, \rho=4$ in 2D and $n_{\mathrm{arm}}=14, \rho=4$ in 3D; `flint.acb` in Verifier B with $n_{\mathrm{arm}}=12, \rho=6$ in 2D and $n_{\mathrm{arm}}=13, \rho=4.5$ in 3D) to obtain a guaranteed upper bound $M$ and add the total remainder symmetrically to the enclosure interval.

## 6. Witness Schema, Continuity, and Non-Circularity Gates

Before computing any eigenvalue enclosure, both verifiers enforce:
1. Bound CR schema validation in `cr_perm.bin`: every one of the 12 CR tags is checked against its hard-coded `(dim, parity, exp_neg, target_pi2)`, and records sharing a permutation ID `pid` must share `(dim, n, parity)`.
2. Strict `claims.tsv` parsing across Verifier A, Verifier B, and `audit/guard.py`: duplicate claim keys are rejected immediately, exact field counts and row types are enforced, and all 12 CR + 6 enclosure rows must be present.
3. Exact dyadic cut/length matching: the mesh cut coordinate $R = g_{n+m}$ and nominal stub length $L$ must satisfy $R - 1/2 = L$ **exactly** in real/dyadic arithmetic with zero rounding tolerance (`Iv::exact(0.5) + Iv::exact(L)` point-equal to $R$ and `Iv::exact(R) - Iv::exact(0.5)` point-equal to $L$ in Verifier A; exact `Fraction(R) - Fraction(1, 2) == Fraction(L)` in Verifier B), rejecting any 1-ULP mismatch.
4. Strict tail-mode index validation in every `enc_*.bin`: indices must satisfy `m >= 1`, valid arm IDs (`arm == 2, m2 == 0` in 2D; `arm == 3, m1 <= m2` for 3D $A_{1g}/A_{2u}$; `arm in {1, 3}` with `m1 <= m2` on `arm == 1` for 3D $T_{2g}$), and strict uniqueness.
5. Exact Kuhn mesh partition of the fundamental symmetry wedge (zero gaps, zero overlaps, positive Jacobian determinants on every simplex) and **exact structured grid-index boundary classification** (zero floating-point coordinate tolerance) for both Dirichlet scalar DOFs and boundary normal-flux facets.
6. Exact bit-for-bit Dirichlet zero on $\Gamma_D \cup \Gamma_R$ for $u_{\mathrm{FE}}$ (`== 0.0`), Neumann/cut zero flux on $\Gamma_N \cup \Gamma_R$ for $q_{\mathrm{FE}} \cdot n$ (`== 0.0`), and interior normal flux continuity (`jmp == 0.0`).
7. Non-circular rough lower bound check ($\lambda_{\mathrm{rough}} \le \lambda_1^{\mathrm{CR}}$ from the same run's `n_neg = 0` CR certificate), exact threshold $\rho = \Lambda_\dagger$, and essential-spectrum Kato--Temple validity ($a_0 / a_1 < \rho$ and $\rho a_2^{\mathrm{rig}} > a_1$).

## 7. Lean 4.36.0 Formalization Scope (`lean/Waveguides.lean`)

`lean/Waveguides.lean` uses only `import Init` and axiom set `{propext}` and is checked across **three independent proof kernels (four checker invocations)**: `lake --wfail build` and `leanchecker --fresh` (both official Lean 4.36.0 kernel), `nanoda_bin`, and `con-ron --verified`. Specifically:
- `oh_order_48` checks the list length (48) of the enumerated signed-permutation list; `oh_irrep_dim_squares` and `d4_order_8_and_irreps` check the prescribed dimension-square sums; `t2g_cyclic_multiplicity_3` checks the cyclic shift action on the three two-minus Boolean triples.
- All algebraic lemmas (`cr_cauchy_schwarz_core`, `cr_lower_bound_monotone`, `tail_lift_hermite_exact`, `tail_flux_div_exact`, `tail_flux_cut_matching`, `kato_temple_essential_spectrum`, `quad_telescoping_3d`) are proved over `Int`.
- `kuhn_simplex_moment_exact` verifies the rational denominator identities `(3*3*4*4*5 = 10*72)` and `(2*2*3*3*4 = 4*36)` bridging the simplex constants `1/72` and `1/36` (not symbolic calculus integration).
- `cert_cr_counts`, `cert_enclosures_2d`, and `cert_enclosures_3d` check integer-scaled endpoint/margin inequalities matching `data/claims.tsv`, including the scaled endpoint bracketing `4 * 929120392 <= 3716481571` and `3716481718 <= 4 * 929120430` for the L-bend scaling.

## 6. Central-Core Open-Channel Annihilation & Robin Exclusion Arithmetic (`a/excl_verify.hpp`, `b/verify_b.py`)

Both verifiers independently certify all seven competing-sector Robin exclusions (`excl` rows in `data/claims.tsv`) that upgrade the embedded BIC multiplicities to exact full-space operator eigenspace dimensions (`1`, `3`, `1`):

- **Exact decimal parsing:** Verifier A (`wg::parse_decimal_iv`) parses every non-negative decimal string `num / 10^frac` after exact GCD reduction into an outward-rounded hardware `FE_UPWARD` interval `Iv`, so exact integers (`0`, `2`, `3`, `4`, `5`, `6`) have zero ULP width and non-dyadic decimals (`1.77`, `2.32`, `2.47`, `1.06`) enclose their exact rational values outwardly. Verifier B parses each decimal directly in 169-bit `flint.arb` (`dps = 50`).
- **Closed-channel threshold & Robin parameter gate:** Both verifiers independently enumerate transverse eigenvalues $\nu_{\mathrm{tr}}/\pi^2$ on each arm $A_j$ from the reflection parity string $\varepsilon$, verify that no transverse threshold intersects $[\lambda_{\mathrm{lo}}, \lambda_{\mathrm{hi}}]$, identify the minimum closed threshold $\nu_j^{\mathrm{closed}}/\pi^2 > \lambda_{\mathrm{hi}}/\pi^2$, and certify $\beta_j^2 < \nu_j^{\mathrm{closed}}/\pi^2 - \lambda_{\mathrm{hi}}/\pi^2$ for every $\beta_j > 0$ using outward-rounded upper/lower endpoints.
- **1D Robin secular equations:** For parity `$+$` ($b_0 = 2m$) and parity `$-$` ($b_0 = 2m+1$), both secular equations reduce identically to $F(\xi) = \xi \tan(\frac{\pi}{2}(\xi - b_0)) = \beta$ on $\xi \in (b_0, b_0+1)$, which is strictly increasing from $0$ to $+\infty$. Verifier A brackets $\xi(\beta)$ using `wg::iv_sincos` (`FE_UPWARD` Taylor + Lagrange remainder, zero `libm` trust) and explicitly checks $F(\xi_{\mathrm{lo}})^{\mathrm{hi}} \le \beta_{\mathrm{lo}}$ and $F(\xi_{\mathrm{hi}})^{\mathrm{lo}} \ge \beta_{\mathrm{hi}}$; Verifier B independently brackets the same roots in 169-bit `flint.arb` via `arb.tan`/`arb.cot`. Both compute $\mu_2 = \min_r (\theta_{r,2} + \sum_{j\ne r}\theta_{j,1})$ and certify $\mu_2^{\mathrm{lo}} \ge \mu_{2,\mathrm{claim}} > \lambda_{\mathrm{hi}}$.
- **Negative-direction trial verification:** Both verifiers independently check from the trial mode tuple $(k_1,\dots,k_d)$ that at most one junction face $\Gamma_{j^*}$ has non-vanishing trace, that its transverse channel $\nu_{\mathrm{tr}}/\pi^2 = \sum_{l\ne j^*} k_l^2$ is strictly open ($< \lambda_{\mathrm{lo}}/\pi^2$), and that the exact Rayleigh quotient $\sum_j k_j^2 + (4\beta_{j^*}/\pi)\mathbf{1}_{\text{open}}$ satisfies $\mathrm{RQ}^{\mathrm{hi}} \le \mathrm{rq}_{\mathrm{claim}} < \lambda_{\mathrm{lo}}/\pi^2$.

"""
Verifier B — Completely independent 169-bit flint.arb + flint.acb verifier
for waveguides-3d-bic-bounds v2.0.0.

Independence from Verifier A (standalone C++20 FE_UPWARD):
  1. CR sector inertia: independently assembles exact-integer 2D/3D Kuhn CR
     matrices in Python, delegates sparse interval LDL^T to the independent
     left-looking C++20 binary (b/ldl_b.cpp), and certifies CR lower bounds
     in 169-bit flint.arb.
  2. Pure-FE integrals (u^2, |grad u|^2, |q|^2, (div q + u)^2): computed via
     EXACT RATIONAL SIMPLEX FACTORIAL GRAM MATRICES (a!b!c!/(a+b+c+d)!) in
     169-bit flint.arb (ZERO quadrature on pure-FE terms!).
  3. Pure-lift arm integrals: computed via exact closed-form rational moments
     of chi(t), dchi(t), f(t), g(t) on [0, 1] (ZERO 1D quadrature!).
  4. Arm linear cross-terms: 169-bit flint.arb Gauss-Legendre + 169-bit
     flint.acb telescoping Bernstein-ellipse complex-box remainder.
"""
from fractions import Fraction
import math
import multiprocessing as mp
import os
import struct
import subprocess
import sys
import tempfile

import flint
import numpy as np
from flint import acb, arb, arb_mat

flint.ctx.dps = 50  # 169-bit rigorous ball arithmetic (flint.ctx.prec == 169)

ENC_CLAIM_KEYS = frozenset({"2d_a1", "2d_b2", "3d_a1g", "3d_t2g", "3d_a2u"})
BIC_CLAIM_KEYS = frozenset({"2d_b2", "3d_t2g", "3d_a2u"})
EXCL_REQUIRED = (
    ("2d_b2_excl_pp", "2d_b2", "++"),
    ("2d_b2_excl_mp", "2d_b2", "-+"),
    ("3d_t2g_excl_ppp", "3d_t2g", "+++"),
    ("3d_t2g_excl_mpp", "3d_t2g", "-++"),
    ("3d_a2u_excl_ppp", "3d_a2u", "+++"),
    ("3d_a2u_excl_mpp", "3d_a2u", "-++"),
    ("3d_a2u_excl_pmm", "3d_a2u", "+--"),
)


def _arf_to_fraction(x):
    m, e = x.man_exp()
    m, e = int(m), int(e)
    if m == 0:
        return Fraction(0, 1)
    return Fraction(m, 1) * (Fraction(2, 1) ** e) if e >= 0 else Fraction(m, 1 << (-e))


def fmt_arb_floor(a, digits):
    f = _arf_to_fraction(a.lower())
    scale = 10 ** digits
    q = (f.numerator * scale) // f.denominator
    sign = "-" if q < 0 else ""
    q = abs(q)
    return f"{sign}{q // scale}.{q % scale:0{digits}d}"


def fmt_arb_ceil(a, digits):
    f = _arf_to_fraction(a.upper())
    scale = 10 ** digits
    q = -((-f.numerator * scale) // f.denominator)
    sign = "-" if q < 0 else ""
    q = abs(q)
    return f"{sign}{q // scale}.{q % scale:0{digits}d}"


def fmt_arb_ceil_sci(a, digits):
    f = _arf_to_fraction(a.upper())
    if f <= 0:
        return f"0.{'0' * digits}e+00"
    k = int(math.floor(math.log10(float(f))))
    ten = Fraction(10, 1)
    while f >= (ten ** (k + 1)):
        k += 1
    while f < (ten ** k):
        k -= 1
    scaled = f / (ten ** k)
    scale = 10 ** digits
    q = -((-scaled.numerator * scale) // scaled.denominator)
    if q >= 10 * scale:
        q //= 10
        k += 1
    return f"{q // scale}.{q % scale:0{digits}d}e{k:+03d}"


def _parse_exact_nonneg_decimal_arb(tok):
    if not tok or any(ch not in "0123456789." for ch in tok) or tok.count(".") > 1:
        raise ValueError(f"Invalid non-negative decimal: {tok}")
    if tok == ".":
        raise ValueError(f"Invalid non-negative decimal: {tok}")
    val = arb(tok)
    if not (val >= arb(0)):
        raise ValueError(f"Negative decimal: {tok}")
    return val


def load_claims(path):
    cr_claims, enc_claims, excl_claims = {}, {}, {}
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            parts = s.split()
            if len(parts) < 2:
                raise ValueError(f"Malformed claim row: {line}")
            kind, key = parts[0], parts[1]
            if key in cr_claims or key in enc_claims or key in excl_claims:
                raise ValueError(f"Duplicate claim key: {key}")
            if kind == "cr":
                if len(parts) != 4:
                    raise ValueError(f"Malformed cr claim row: {line}")
                neg = int(parts[2])
                lb = arb(parts[3])
                if neg < 0 or not (lb > arb(0)):
                    raise ValueError(f"Invalid cr claim values: {line}")
                cr_claims[key] = (neg, lb)
            elif kind in ("enc", "lbend"):
                if len(parts) != 6:
                    raise ValueError(f"Malformed {kind} claim row: {line}")
                if kind == "lbend" and key != "2d_lbend":
                    raise ValueError(f"Invalid lbend key: {key}")
                if kind == "enc" and key not in ENC_CLAIM_KEYS:
                    raise ValueError(f"Invalid enc key: {key}")
                lp, up, lr, ur = arb(parts[2]), arb(parts[3]), arb(parts[4]), arb(parts[5])
                if not (lp < up and lr < ur):
                    raise ValueError(f"Invalid enclosure ordering: {line}")
                enc_claims[key] = (lp, up, lr, ur)
            elif kind == "excl":
                if len(parts) != 8:
                    raise ValueError(f"Malformed excl claim row: {line}")
                target, sector, betas_s, tk_s, mu2_s, rq_s = parts[2:8]
                if target not in BIC_CLAIM_KEYS:
                    raise ValueError(f"Invalid excl target: {target}")
                dim = 2 if target == "2d_b2" else 3
                if len(sector) != dim or any(c not in "+-" for c in sector):
                    raise ValueError(f"Invalid excl sector: {sector}")
                beta_toks = betas_s.split(",")
                tk_toks = tk_s.split(",")
                if len(beta_toks) != dim or len(tk_toks) != dim:
                    raise ValueError(f"Invalid excl arity: {line}")
                betas = [_parse_exact_nonneg_decimal_arb(t) for t in beta_toks]
                trial_k = []
                for t in tk_toks:
                    if not t.isdigit():
                        raise ValueError(f"Invalid trial_k: {t}")
                    kv = int(t)
                    if kv <= 0:
                        raise ValueError(f"Non-positive trial_k: {kv}")
                    trial_k.append(kv)
                mu2_lb = _parse_exact_nonneg_decimal_arb(mu2_s)
                rq_ub = _parse_exact_nonneg_decimal_arb(rq_s)
                excl_claims[key] = {
                    "tag": key,
                    "target_bic": target,
                    "sector": sector,
                    "betas": betas,
                    "trial_k": trial_k,
                    "mu2_lb_pi2": mu2_lb,
                    "rq_ub_pi2": rq_ub,
                }
            else:
                raise ValueError(f"Unknown claim kind: {kind}")
    return cr_claims, enc_claims, excl_claims


KUHN_TETS = np.array(
    [[0, 1, 3, 7], [0, 1, 5, 7], [0, 2, 3, 7], [0, 2, 6, 7], [0, 4, 5, 7], [0, 4, 6, 7]],
    dtype=np.int64,
)
CUBE_VERTS = np.array([[i & 1, (i >> 1) & 1, (i >> 2) & 1] for i in range(8)], dtype=np.int64)


def assemble_cr_upper_csc(dim, n, par, perm):
    m = 2 * n
    nh = n
    if dim == 2:
        ix, iy = np.meshgrid(np.arange(m), np.arange(m), indexing="ij")
        mask = ((ix >= nh).astype(np.int32) + (iy >= nh).astype(np.int32)) <= 1
        cx, cy = ix[mask], iy[mask]
        stride = m + 1
        v00 = cx * stride + cy
        v10 = (cx + 1) * stride + cy
        v11 = (cx + 1) * stride + (cy + 1)
        v01 = cx * stride + (cy + 1)
        tris_g = np.vstack([np.stack([v00, v10, v01], axis=1), np.stack([v11, v01, v10], axis=1)])
        uniq_n, inv = np.unique(tris_g, return_inverse=True)
        tris = inv.reshape(-1, 3)
        icoords = np.stack([uniq_n // stride, uniq_n % stride], axis=1)
        nt = len(tris)
        all_e = np.sort(tris[:, [[1, 2], [0, 2], [0, 1]]].reshape(-1, 2), axis=1)
        dt = np.dtype([("a", np.int64), ("b", np.int64)])
        ue, inv_e, cnt = np.unique(
            np.ascontiguousarray(all_e).view(dt).ravel(), return_inverse=True, return_counts=True
        )
        uniq_e = ue.view(np.int64).reshape(-1, 2)
        t2f = inv_e.reshape(nt, 3)
        esum = icoords[uniq_e].sum(axis=1)
        is_bd = cnt == 1
        free_bd = np.zeros(len(uniq_e), dtype=bool)
        for ax in range(2):
            if par[ax] == "+":
                free_bd |= is_bd & (esum[:, ax] == 0)
            free_bd |= is_bd & (esum[:, ax] == 2 * m)
        keep = np.nonzero(~(is_bd & (~free_bd)))[0]
        N = len(keep)
        f2r = -np.ones(len(uniq_e), dtype=np.int64)
        f2r[keep] = np.arange(N, dtype=np.int64)
        t2r = f2r[t2f]
        A_loc = np.broadcast_to(np.array([[4, -2, -2], [-2, 2, 0], [-2, 0, 2]], dtype=np.int64), (nt, 3, 3))
        M_loc = np.broadcast_to(np.eye(3, dtype=np.int64), (nt, 3, 3))
        k_sz = 3
    else:
        ix, iy, iz = np.meshgrid(np.arange(m), np.arange(m), np.arange(m), indexing="ij")
        mask = (
            (ix >= nh).astype(np.int32) + (iy >= nh).astype(np.int32) + (iz >= nh).astype(np.int32)
        ) <= 1
        cx, cy, cz = ix[mask], iy[mask], iz[mask]
        nc = len(cx)
        sy = m + 1
        sx = sy * sy
        dx, dy, dz = CUBE_VERTS[:, 0], CUBE_VERTS[:, 1], CUBE_VERTS[:, 2]
        corners = (
            (cx[:, None] + dx[None, :]) * sx
            + (cy[:, None] + dy[None, :]) * sy
            + (cz[:, None] + dz[None, :])
        )
        tets_g = corners[:, KUHN_TETS].reshape(-1, 4)
        ktype = np.tile(np.arange(6, dtype=np.int64), nc)
        uniq_n, inv = np.unique(tets_g, return_inverse=True)
        tets = inv.reshape(-1, 4)
        icoords = np.stack([uniq_n // sx, (uniq_n % sx) // sy, uniq_n % sy], axis=1)
        nt = len(tets)
        all_f = np.sort(tets[:, [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]]].reshape(-1, 3), axis=1)
        dt = np.dtype([("a", np.int64), ("b", np.int64), ("c", np.int64)])
        uf, inv_f, cnt = np.unique(
            np.ascontiguousarray(all_f).view(dt).ravel(), return_inverse=True, return_counts=True
        )
        uniq_f = uf.view(np.int64).reshape(-1, 3)
        t2f = inv_f.reshape(nt, 4)
        fsum = icoords[uniq_f].sum(axis=1)
        is_bd = cnt == 1
        free_bd = np.zeros(len(uniq_f), dtype=bool)
        for ax in range(3):
            if par[ax] == "+":
                free_bd |= is_bd & (fsum[:, ax] == 0)
            free_bd |= is_bd & (fsum[:, ax] == 3 * m)
        keep = np.nonzero(~(is_bd & (~free_bd)))[0]
        N = len(keep)
        f2r = -np.ones(len(uniq_f), dtype=np.int64)
        f2r[keep] = np.arange(N, dtype=np.int64)
        t2r = f2r[t2f]
        Gs = []
        for kt in KUHN_TETS:
            p = CUBE_VERTS[kt]
            J = np.stack([p[1] - p[0], p[2] - p[0], p[3] - p[0]], axis=1).astype(np.float64)
            Jinv = np.round(np.linalg.inv(J)).astype(np.int64)
            if not np.array_equal(Jinv @ J.astype(np.int64), np.eye(3, dtype=np.int64)):
                raise RuntimeError("Kuhn inverse failed")
            g = np.vstack([-(Jinv[0] + Jinv[1] + Jinv[2]), Jinv[0], Jinv[1], Jinv[2]])
            Gs.append(g @ g.T)
        Gs = np.array(Gs, dtype=np.int64)
        A_loc = Gs[ktype]
        M_ref = np.full((4, 4), -1, dtype=np.int64)
        np.fill_diagonal(M_ref, 8)
        M_loc = np.broadcast_to(M_ref, (nt, 4, 4))
        k_sz = 4

    if len(perm) != N:
        raise ValueError("Permutation length mismatch")
    inv_perm = np.full(N, -1, dtype=np.int64)
    if np.any((perm < 0) | (perm >= N)):
        raise ValueError("Invalid permutation range")
    inv_perm[perm] = np.arange(N, dtype=np.int64)
    if np.any(inv_perm < 0):
        raise ValueError("Permutation is not a bijection")

    p_t2r = np.where(t2r >= 0, inv_perm[np.maximum(t2r, 0)], -1)
    rows = np.repeat(p_t2r, k_sz, axis=1).ravel()
    cols = np.tile(p_t2r, (1, k_sz)).ravel()
    av = A_loc.ravel()
    mv = M_loc.ravel()
    valid = (rows >= 0) & (cols >= 0) & (rows <= cols)
    rows, cols, av, mv = rows[valid], cols[valid], av[valid], mv[valid]

    keys = cols * np.int64(N) + rows
    order = np.argsort(keys, kind="mergesort")
    keys_s, av_s, mv_s = keys[order], av[order], mv[order]
    uniq_mask = np.empty(len(keys_s), dtype=bool)
    uniq_mask[0] = True
    uniq_mask[1:] = keys_s[1:] != keys_s[:-1]
    starts = np.nonzero(uniq_mask)[0]
    u_keys = keys_s[starts]
    u_av = np.add.reduceat(av_s, starts)
    u_mv = np.add.reduceat(mv_s, starts)
    u_cols = u_keys // np.int64(N)
    u_rows = (u_keys % np.int64(N)).astype(np.int32)
    keep_nz = (u_av != 0) | (u_mv != 0) | (u_rows == u_cols)
    u_cols, u_rows, u_av, u_mv = u_cols[keep_nz], u_rows[keep_nz], u_av[keep_nz], u_mv[keep_nz]

    Ap = np.zeros(N + 1, dtype=np.int64)
    np.add.at(Ap[1:], u_cols, 1)
    np.cumsum(Ap, out=Ap)
    return N, Ap, u_rows, u_av, u_mv


def verify_all_cr_b(perm_path, ldl_bin, tmp_dir):
    with open(perm_path, "rb") as f:
        data = f.read()
    pos = 0
    if data[:8] != b"WGCRPRM1":
        raise ValueError("Bad cr_perm.bin magic")
    pos += 8
    n_rec, n_perm = struct.unpack_from("<ii", data, pos)
    pos += 8
    if n_rec != 12 or not (1 <= n_perm <= 20):
        raise ValueError(f"Invalid CR header counts: n_rec={n_rec}, n_perm={n_perm}")
    if len(data) < pos + n_rec * 56:
        raise ValueError("Truncated CR records")
    recs = []
    for _ in range(n_rec):
        tag = data[pos : pos + 16].split(b"\x00", 1)[0].decode("ascii")
        pos += 16
        par = data[pos : pos + 4].split(b"\x00", 1)[0].decode("ascii")
        pos += 4
        dim, n, exp_neg, pid, N, target_pi2, tau_cert = struct.unpack_from("<iiiiidd", data, pos)
        pos += 36
        if not (0 <= pid < n_perm):
            raise ValueError(f"Invalid pid {pid} on {tag}")
        recs.append((tag, dim, par, n, exp_neg, pid, N, target_pi2, tau_cert))
    perms = []
    for _ in range(n_perm):
        if len(data) < pos + 4:
            raise ValueError("Truncated permutation header")
        (Np,) = struct.unpack_from("<i", data, pos)
        pos += 4
        if not (0 < Np <= 500000) or len(data) < pos + 4 * Np:
            raise ValueError(f"Invalid permutation size Np={Np}")
        arr = np.frombuffer(data, dtype="<i4", count=Np, offset=pos).copy()
        pos += 4 * Np
        perms.append(arr)
    if pos != len(data):
        raise ValueError("Trailing bytes in cr_perm.bin")

    cr_schema = {
        "2d_pp_cnt":  (2, "++",  1, 1.0),
        "2d_mp_cnt":  (2, "-+",  0, 1.0),
        "2d_mm_cnt":  (2, "--",  1, 4.0),
        "3d_ppp_cnt": (3, "+++", 1, 2.0),
        "3d_mpp_cnt": (3, "-++", 0, 2.0),
        "3d_pmm_cnt": (3, "+--", 1, 5.0),
        "3d_mmm_cnt": (3, "---", 1, 8.0),
        "2d_pp_lb1":  (2, "++",  0, 0.5),
        "2d_mm_lb1":  (2, "--",  0, 3.2),
        "3d_ppp_lb1": (3, "+++", 0, 1.0),
        "3d_pmm_lb1": (3, "+--", 0, 4.0),
        "3d_mmm_lb1": (3, "---", 0, 5.5),
    }
    pid_schema = {}

    mat_files = {}
    pi2 = arb.pi() ** 2
    results = {}
    for (tag, dim, par, n, exp_neg, pid, N, target_pi2, tau_cert) in recs:
        if tag not in cr_schema or tag in results:
            raise ValueError(f"Unexpected or duplicate CR tag: {tag}")
        if (dim, par, exp_neg, target_pi2) != cr_schema[tag] or n <= 0:
            raise ValueError(f"CR schema mismatch on {tag}")
        if pid not in pid_schema:
            pid_schema[pid] = (dim, n, par)
        elif pid_schema[pid] != (dim, n, par):
            raise ValueError(f"pid {pid} shared across mismatched (dim, n, par) on {tag}")
        if not (math.isfinite(tau_cert) and tau_cert > 0.0):
            raise ValueError(f"Invalid tau_cert on {tag}")
        if pid not in mat_files:
            N_chk, Ap, Ai, Aval, Mval = assemble_cr_upper_csc(dim, n, par, perms[pid])
            if N_chk != N:
                raise ValueError(f"CR DOF count mismatch on {tag}")
            mpath = os.path.join(tmp_dir, f"cr_b_{pid}.bin")
            with open(mpath, "wb") as mf:
                mf.write(struct.pack("<qq", N, len(Ai)))
                Ap.astype("<i8").tofile(mf)
                Ai.astype("<i4").tofile(mf)
                Aval.astype("<i8").tofile(mf)
                Mval.astype("<i8").tofile(mf)
            mat_files[pid] = mpath
        tau_hex = float(tau_cert).hex()
        cmd = [ldl_bin, mat_files[pid], tau_hex, tau_hex]
        proc = subprocess.run(cmd, capture_output=True, text=True)
        if proc.returncode != 0:
            raise RuntimeError(f"B-LDL failed on {tag}: {proc.stderr} {proc.stdout}")
        out = proc.stdout.strip()
        if f"n_neg={exp_neg} n_pos={N - exp_neg} " not in out:
            raise RuntimeError(f"B-LDL inertia mismatch on {tag}: {out}")
        a_a = arb(1) / arb(2 * n)
        tau_a = arb(tau_cert)
        scale_a = arb(6) if dim == 2 else arb(180)
        sigma_a = scale_a * tau_a / (a_a * a_a)
        C2_a = (
            (arb(2) / pi2 + arb(1) / arb(36)) * (a_a * a_a)
            if dim == 2
            else (arb(3) / pi2 + arb(1) / arb(72)) * (a_a * a_a)
        )
        lb_pi2 = (sigma_a / (arb(1) + C2_a * sigma_a)) / pi2
        if not (lb_pi2 > arb(target_pi2)):
            raise RuntimeError(f"CR arb LB {lb_pi2} <= {target_pi2} on {tag}")
        results[tag] = (exp_neg, lb_pi2)
        print(
            f"CR_B {tag:10s} dim={dim} par={par:3s} n={n:2d} N={N:5d} neg={exp_neg} "
            f"lb={fmt_arb_floor(lb_pi2, 6)}*pi^2 > {target_pi2:.2f}*pi^2",
            flush=True,
        )
    if len(results) != 12:
        raise ValueError("Missing CR records")
    return results


def legendre_p_dp_arb(n, x):
    p0 = arb(1)
    p1 = x
    for k in range(2, n + 1):
        pk = ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
        p0, p1 = p1, pk
    return p1, n * (x * p1 - p0) / (x * x - 1)


def leggauss_arb(n):
    if n < 1:
        raise ValueError("leggauss_arb requires n >= 1")
    gx_f, _ = np.polynomial.legendre.leggauss(n)
    xs, ws = [], []
    for x0 in gx_f:
        x = arb(float(x0))
        for _ in range(5):
            p, dp = legendre_p_dp_arb(n, x)
            x = arb(x.mid()) - p / dp
        xm = arb(x.mid())
        pm, dpm = legendre_p_dp_arb(n, xm)
        rad = abs(pm / dpm) * 4 + arb("1e-35")
        xb = (xm - rad).union(xm + rad)
        _, dpb = legendre_p_dp_arb(n, xb)
        if dpb.contains(arb(0)):
            raise RuntimeError("Zero derivative in leggauss_arb")
        xe = xm - pm / dpb
        if not xb.contains(xe):
            raise RuntimeError("Gauss-Legendre root enclosure failed")
        if not (xe > arb(-1) and xe < arb(1)):
            raise RuntimeError("Gauss-Legendre node outside (-1, 1)")
        if xs and not (xs[-1] < xe):
            raise RuntimeError("Gauss-Legendre nodes not strictly ordered/disjoint")
        _, dpe = legendre_p_dp_arb(n, xe)
        we = arb(2) / ((arb(1) - xe * xe) * dpe * dpe)
        if not (we > arb(0)):
            raise RuntimeError("Gauss-Legendre weight not strictly positive")
        xs.append(xe)
        ws.append(we)
    if not sum(ws, arb(0)).contains(arb(2)):
        raise RuntimeError("Gauss-Legendre weight sum failed")
    return xs, ws


def fact_arb(n):
    r = 1
    for i in range(2, n + 1):
        r *= i
    return arb(r)


def simplex_int_2d_arb(a, b):
    return fact_arb(a) * fact_arb(b) / fact_arb(a + b + 2)


def simplex_int_3d_arb(a, b, c):
    return fact_arb(a) * fact_arb(b) * fact_arb(c) / fact_arb(a + b + c + 3)


def poly_int_01_arb(coeffs):
    s = arb(0)
    for k, c in enumerate(coeffs):
        s += c / arb(k + 1)
    return s


def poly_sqr_coeffs(c):
    n = len(c)
    out = [arb(0)] * (2 * n - 1)
    for i in range(n):
        for j in range(n):
            out[i + j] += c[i] * c[j]
    return out


def exact_pure_lift_integrals_arb(L_a, mu_a, nu, kap, cm, alpha):
    c_chi = [arb(0), arb(0), arb(3) - cm, cm - arb(2)]
    c_dchi = [arb(0), arb(2) * (arb(3) - cm) / L_a, arb(3) * (cm - arb(2)) / L_a]
    k2m = kap * kap / mu_a
    na = nu * alpha
    c_f = [
        arb(0), arb(0), na * L_a * arb(3),
        k2m * L_a * (arb(3) - cm) / arb(3) - na * L_a * arb(2),
        k2m * L_a * (cm - arb(2)) / arb(4),
    ]
    c_g = [arb(0), arb(6) * alpha, (arb(3) - cm) / mu_a - arb(6) * alpha, (cm - arb(2)) / mu_a]
    ichi2 = L_a * poly_int_01_arb(poly_sqr_coeffs(c_chi))
    idchi2 = L_a * poly_int_01_arb(poly_sqr_coeffs(c_dchi))
    if2 = L_a * poly_int_01_arb(poly_sqr_coeffs(c_f))
    ig2 = L_a * poly_int_01_arb(poly_sqr_coeffs(c_g))
    b_t = arb(1) / (arb(2) * kap)
    a_t = (kap * kap + nu) / (arb(2) * kap)
    q_t = a_t / (mu_a * mu_a)
    return ichi2 + b_t, nu * ichi2 + idchi2 + a_t, nu * ig2 + if2 + q_t


def build_ref_2d_exact_arb(p, n1d_arm):
    exps_pk = [(a, deg - a) for deg in range(p + 1) for a in range(deg, -1, -1)]
    n_p = len(exps_pk)
    exps_hom = [(p - b, b) for b in range(p + 1)]
    dim_rt = 2 * n_p + (p + 1)

    v2 = [(arb(0), arb(0)), (arb(1), arb(0)), (arb(0), arb(1))]
    nodes = list(v2)
    for a, b in [(0, 1), (1, 2), (2, 0)]:
        for k in range(1, p):
            s = arb(k) / arb(p)
            nodes.append(((1 - s) * v2[a][0] + s * v2[b][0], (1 - s) * v2[a][1] + s * v2[b][1]))
    for i in range(1, p):
        for j in range(1, p - i):
            nodes.append((arb(i) / arb(p), arb(j) / arb(p)))
    V_pk = arb_mat(n_p, n_p)
    for r, (x, y) in enumerate(nodes):
        for c, (ea, eb) in enumerate(exps_pk):
            V_pk[r, c] = (x ** ea) * (y ** eb)
    C_pk = V_pk.inv()

    def leg_coeffs_01(k):
        if k == 0:
            return [arb(1)]
        if k == 1:
            return [arb(-1), arb(2)]
        p0, p1 = [arb(1)], [arb(-1), arb(2)]
        for j in range(2, k + 1):
            pn = [arb(0)] * (j + 1)
            for idx, v in enumerate(p1):
                pn[idx] += arb(-(2 * j - 1)) * v / arb(j)
                pn[idx + 1] += arb(2 * (2 * j - 1)) * v / arb(j)
            for idx, v in enumerate(p0):
                pn[idx] -= arb(j - 1) * v / arb(j)
            p0, p1 = p1, pn
        return p1

    def eval_raw_mon_2d(x, y):
        qx = [arb(0)] * dim_rt
        qy = [arb(0)] * dim_rt
        dv = [arb(0)] * dim_rt
        for k, (a, b) in enumerate(exps_pk):
            m = (x ** a) * (y ** b)
            qx[k] = m
            qy[n_p + k] = m
            if a > 0:
                dv[k] = arb(a) * (x ** (a - 1)) * (y ** b)
            if b > 0:
                dv[n_p + k] = arb(b) * (x ** a) * (y ** (b - 1))
        for k, (a, b) in enumerate(exps_hom):
            m = (x ** a) * (y ** b)
            qx[2 * n_p + k] = x * m
            qy[2 * n_p + k] = y * m
            dv[2 * n_p + k] = arb(p + 2) * m
        return qx, qy, dv

    xs_e, ws_e = leggauss_arb(p + 3)
    D_rt = arb_mat(dim_rt, dim_rt)
    row = 0
    for (va, vb, nx, ny) in [(0, 1, 0, -1), (1, 2, 1, 1), (2, 0, -1, 0)]:
        for k in range(p + 1):
            lc = leg_coeffs_01(k)
            for q in range(len(xs_e)):
                t = arb("0.5") * (xs_e[q] + 1)
                wt = arb("0.5") * ws_e[q]
                lk = sum((lc[d] * (t ** d) for d in range(len(lc))), arb(0))
                px = (1 - t) * v2[va][0] + t * v2[vb][0]
                py = (1 - t) * v2[va][1] + t * v2[vb][1]
                qx, qy, _ = eval_raw_mon_2d(px, py)
                for j in range(dim_rt):
                    D_rt[row, j] += wt * (qx[j] * arb(nx) + qy[j] * arb(ny)) * lk
            row += 1
    for deg in range(p):
        for ea in range(deg, -1, -1):
            eb = deg - ea
            for comp in range(2):
                for k, (ma, mb) in enumerate(exps_pk):
                    D_rt[row, comp * n_p + k] = simplex_int_2d_arb(ea + ma, eb + mb)
                for k, (ma, mb) in enumerate(exps_hom):
                    D_rt[row, 2 * n_p + k] = simplex_int_2d_arb(
                        ea + ma + (1 if comp == 0 else 0), eb + mb + (1 if comp == 1 else 0)
                    )
                row += 1
    C_rt = D_rt.inv()

    M_u_m = arb_mat(n_p, n_p)
    M_gx_m = arb_mat(n_p, n_p)
    M_gxy_m = arb_mat(n_p, n_p)
    M_gy_m = arb_mat(n_p, n_p)
    for i, (a1, b1) in enumerate(exps_pk):
        for j, (a2, b2) in enumerate(exps_pk):
            M_u_m[i, j] = simplex_int_2d_arb(a1 + a2, b1 + b2)
            if a1 > 0 and a2 > 0:
                M_gx_m[i, j] = arb(a1 * a2) * simplex_int_2d_arb(a1 + a2 - 2, b1 + b2)
            if b1 > 0 and b2 > 0:
                M_gy_m[i, j] = arb(b1 * b2) * simplex_int_2d_arb(a1 + a2, b1 + b2 - 2)
            v_xy = arb(0)
            if a1 > 0 and b2 > 0:
                v_xy += arb(a1 * b2) * simplex_int_2d_arb(a1 + a2 - 1, b1 + b2 - 1)
            if b1 > 0 and a2 > 0:
                v_xy += arb(b1 * a2) * simplex_int_2d_arb(a1 + a2 - 1, b1 + b2 - 1)
            M_gxy_m[i, j] = v_xy

    Ct_pk = C_pk.transpose()
    G_u = Ct_pk * M_u_m * C_pk
    G_g = [Ct_pk * M_gx_m * C_pk, Ct_pk * M_gxy_m * C_pk, Ct_pk * M_gy_m * C_pk]

    raw_qx = [None] * dim_rt
    raw_qy = [None] * dim_rt
    raw_dv = [None] * dim_rt
    for k, (a, b) in enumerate(exps_pk):
        raw_qx[k] = (arb(1), a, b)
        raw_qy[n_p + k] = (arb(1), a, b)
        if a > 0:
            raw_dv[k] = (arb(a), a - 1, b)
        if b > 0:
            raw_dv[n_p + k] = (arb(b), a, b - 1)
    for k, (a, b) in enumerate(exps_hom):
        raw_qx[2 * n_p + k] = (arb(1), a + 1, b)
        raw_qy[2 * n_p + k] = (arb(1), a, b + 1)
        raw_dv[2 * n_p + k] = (arb(p + 2), a, b)

    def pair_int(t1, t2):
        if t1 is None or t2 is None:
            return arb(0)
        return t1[0] * t2[0] * simplex_int_2d_arb(t1[1] + t2[1], t1[2] + t2[2])

    M_qx_m = arb_mat(dim_rt, dim_rt)
    M_qxy_m = arb_mat(dim_rt, dim_rt)
    M_qy_m = arb_mat(dim_rt, dim_rt)
    M_div_m = arb_mat(dim_rt, dim_rt)
    M_divu_m = arb_mat(dim_rt, n_p)
    for i in range(dim_rt):
        for j in range(dim_rt):
            M_qx_m[i, j] = pair_int(raw_qx[i], raw_qx[j])
            M_qy_m[i, j] = pair_int(raw_qy[i], raw_qy[j])
            M_qxy_m[i, j] = pair_int(raw_qx[i], raw_qy[j]) + pair_int(raw_qy[i], raw_qx[j])
            M_div_m[i, j] = pair_int(raw_dv[i], raw_dv[j])
        if raw_dv[i] is not None:
            c1, a1, b1 = raw_dv[i]
            for j, (a2, b2) in enumerate(exps_pk):
                M_divu_m[i, j] = c1 * simplex_int_2d_arb(a1 + a2, b1 + b2)

    Ct_rt = C_rt.transpose()
    G_q = [Ct_rt * M_qx_m * C_rt, Ct_rt * M_qxy_m * C_rt, Ct_rt * M_qy_m * C_rt]
    G_div = Ct_rt * M_div_m * C_rt
    G_divu = Ct_rt * M_divu_m * C_pk

    xs_a, ws_a = leggauss_arb(n1d_arm)
    qp_a, qw_a = [], []
    for i in range(n1d_arm):
        u = arb("0.5") * (xs_a[i] + 1)
        wu = arb("0.5") * ws_a[i]
        omu = arb(1) - u
        for j in range(n1d_arm):
            v = arb("0.5") * (xs_a[j] + 1)
            wv = arb("0.5") * ws_a[j]
            qp_a.append((u, omu * v))
            qw_a.append(wu * wv * omu)
    nqa = len(qp_a)
    M_phi = arb_mat(nqa, n_p)
    M_gx = arb_mat(nqa, n_p)
    M_gy = arb_mat(nqa, n_p)
    M_qx = arb_mat(nqa, dim_rt)
    M_qy = arb_mat(nqa, dim_rt)
    for q, (x, y) in enumerate(qp_a):
        for k, (a, b) in enumerate(exps_pk):
            M_phi[q, k] = (x ** a) * (y ** b)
            if a > 0:
                M_gx[q, k] = arb(a) * (x ** (a - 1)) * (y ** b)
            if b > 0:
                M_gy[q, k] = arb(b) * (x ** a) * (y ** (b - 1))
        rqx, rqy, _ = eval_raw_mon_2d(x, y)
        for k in range(dim_rt):
            M_qx[q, k] = rqx[k]
            M_qy[q, k] = rqy[k]
    return dict(
        exps_pk=exps_pk, exps_hom=exps_hom, C_pk=C_pk, C_rt=C_rt,
        G_u=G_u, G_g=G_g, G_q=G_q, G_div=G_div, G_divu=G_divu,
        qp_a=qp_a, qw_a=qw_a,
        T_phi=M_phi * C_pk, T_gx=M_gx * C_pk, T_gy=M_gy * C_pk,
        T_qx=M_qx * C_rt, T_qy=M_qy * C_rt,
    )


def build_ref_3d_exact_arb(p, n1d_arm):
    exps_pk = [
        (a, b, deg - a - b)
        for deg in range(p + 1)
        for a in range(deg, -1, -1)
        for b in range(deg - a, -1, -1)
    ]
    n_p = len(exps_pk)
    exps_hom = [(a, b, p - a - b) for a in range(p, -1, -1) for b in range(p - a, -1, -1)]
    n_hom = len(exps_hom)
    dim_rt = 3 * n_p + n_hom

    TET_E = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    TET_F = [(1, 2, 3), (0, 3, 2), (0, 1, 3), (0, 2, 1)]
    v3 = [(arb(0), arb(0), arb(0)), (arb(1), arb(0), arb(0)), (arb(0), arb(1), arb(0)), (arb(0), arb(0), arb(1))]
    nodes = list(v3)
    for a, b in TET_E:
        for k in range(1, p):
            s = arb(k) / arb(p)
            nodes.append(tuple((1 - s) * v3[a][d] + s * v3[b][d] for d in range(3)))
    for f in TET_F:
        for i in range(1, p):
            for j in range(1, p - i):
                k = p - i - j
                nodes.append(
                    tuple((arb(i) * v3[f[0]][d] + arb(j) * v3[f[1]][d] + arb(k) * v3[f[2]][d]) / arb(p) for d in range(3))
                )
    for i in range(1, p):
        for j in range(1, p - i):
            for k in range(1, p - i - j):
                nodes.append((arb(j) / arb(p), arb(k) / arb(p), arb(p - i - j - k) / arb(p)))

    V_pk = arb_mat(n_p, n_p)
    for r, (x, y, z) in enumerate(nodes):
        for c, (ea, eb, ec) in enumerate(exps_pk):
            V_pk[r, c] = (x ** ea) * (y ** eb) * (z ** ec)
    C_pk = V_pk.inv()

    def eval_raw_mon_3d(x, y, z):
        qx = [arb(0)] * dim_rt
        qy = [arb(0)] * dim_rt
        qz = [arb(0)] * dim_rt
        for k, (a, b, c) in enumerate(exps_pk):
            m = (x ** a) * (y ** b) * (z ** c)
            qx[k] = m
            qy[n_p + k] = m
            qz[2 * n_p + k] = m
        for k, (a, b, c) in enumerate(exps_hom):
            m = (x ** a) * (y ** b) * (z ** c)
            qx[3 * n_p + k] = x * m
            qy[3 * n_p + k] = y * m
            qz[3 * n_p + k] = z * m
        return qx, qy, qz

    D_rt = arb_mat(dim_rt, dim_rt)
    row = 0
    fN = [(1, 1, 1), (-1, 0, 0), (0, -1, 0), (0, 0, -1)]
    for fi, f in enumerate(TET_F):
        for i in range(p, -1, -1):
            for j in range(p - i, -1, -1):
                k = p - i - j
                fx = (arb(i) * v3[f[0]][0] + arb(j) * v3[f[1]][0] + arb(k) * v3[f[2]][0]) / arb(p)
                fy = (arb(i) * v3[f[0]][1] + arb(j) * v3[f[1]][1] + arb(k) * v3[f[2]][1]) / arb(p)
                fz = (arb(i) * v3[f[0]][2] + arb(j) * v3[f[1]][2] + arb(k) * v3[f[2]][2]) / arb(p)
                qx, qy, qz = eval_raw_mon_3d(fx, fy, fz)
                nx, ny, nz = arb(fN[fi][0]), arb(fN[fi][1]), arb(fN[fi][2])
                for col in range(dim_rt):
                    D_rt[row, col] = qx[col] * nx + qy[col] * ny + qz[col] * nz
                row += 1
    for deg in range(p):
        for ea in range(deg, -1, -1):
            for eb in range(deg - ea, -1, -1):
                ec = deg - ea - eb
                for comp in range(3):
                    for k, (ma, mb, mc) in enumerate(exps_pk):
                        D_rt[row, comp * n_p + k] = simplex_int_3d_arb(ea + ma, eb + mb, ec + mc)
                    for k, (ma, mb, mc) in enumerate(exps_hom):
                        D_rt[row, 3 * n_p + k] = simplex_int_3d_arb(
                            ea + ma + (1 if comp == 0 else 0),
                            eb + mb + (1 if comp == 1 else 0),
                            ec + mc + (1 if comp == 2 else 0),
                        )
                    row += 1
    C_rt = D_rt.inv()

    M_u_m = arb_mat(n_p, n_p)
    M_g_m = [arb_mat(n_p, n_p) for _ in range(6)]
    for i, (a1, b1, c1) in enumerate(exps_pk):
        for j, (a2, b2, c2) in enumerate(exps_pk):
            M_u_m[i, j] = simplex_int_3d_arb(a1 + a2, b1 + b2, c1 + c2)
            if a1 > 0 and a2 > 0:
                M_g_m[0][i, j] = arb(a1 * a2) * simplex_int_3d_arb(a1 + a2 - 2, b1 + b2, c1 + c2)
            v01 = arb(0)
            if a1 > 0 and b2 > 0: v01 += arb(a1 * b2) * simplex_int_3d_arb(a1 + a2 - 1, b1 + b2 - 1, c1 + c2)
            if b1 > 0 and a2 > 0: v01 += arb(b1 * a2) * simplex_int_3d_arb(a1 + a2 - 1, b1 + b2 - 1, c1 + c2)
            M_g_m[1][i, j] = v01
            v02 = arb(0)
            if a1 > 0 and c2 > 0: v02 += arb(a1 * c2) * simplex_int_3d_arb(a1 + a2 - 1, b1 + b2, c1 + c2 - 1)
            if c1 > 0 and a2 > 0: v02 += arb(c1 * a2) * simplex_int_3d_arb(a1 + a2 - 1, b1 + b2, c1 + c2 - 1)
            M_g_m[2][i, j] = v02
            if b1 > 0 and b2 > 0:
                M_g_m[3][i, j] = arb(b1 * b2) * simplex_int_3d_arb(a1 + a2, b1 + b2 - 2, c1 + c2)
            v12 = arb(0)
            if b1 > 0 and c2 > 0: v12 += arb(b1 * c2) * simplex_int_3d_arb(a1 + a2, b1 + b2 - 1, c1 + c2 - 1)
            if c1 > 0 and b2 > 0: v12 += arb(c1 * b2) * simplex_int_3d_arb(a1 + a2, b1 + b2 - 1, c1 + c2 - 1)
            M_g_m[4][i, j] = v12
            if c1 > 0 and c2 > 0:
                M_g_m[5][i, j] = arb(c1 * c2) * simplex_int_3d_arb(a1 + a2, b1 + b2, c1 + c2 - 2)

    Ct_pk = C_pk.transpose()
    G_u = Ct_pk * M_u_m * C_pk
    G_g = [Ct_pk * M * C_pk for M in M_g_m]

    raw_q = [[None] * dim_rt for _ in range(3)]
    raw_dv = [None] * dim_rt
    for k, (a, b, c) in enumerate(exps_pk):
        raw_q[0][k] = (arb(1), a, b, c)
        raw_q[1][n_p + k] = (arb(1), a, b, c)
        raw_q[2][2 * n_p + k] = (arb(1), a, b, c)
        if a > 0: raw_dv[k] = (arb(a), a - 1, b, c)
        if b > 0: raw_dv[n_p + k] = (arb(b), a, b - 1, c)
        if c > 0: raw_dv[2 * n_p + k] = (arb(c), a, b, c - 1)
    for k, (a, b, c) in enumerate(exps_hom):
        raw_q[0][3 * n_p + k] = (arb(1), a + 1, b, c)
        raw_q[1][3 * n_p + k] = (arb(1), a, b + 1, c)
        raw_q[2][3 * n_p + k] = (arb(1), a, b, c + 1)
        raw_dv[3 * n_p + k] = (arb(p + 3), a, b, c)

    def pi3(t1, t2):
        if t1 is None or t2 is None:
            return arb(0)
        return t1[0] * t2[0] * simplex_int_3d_arb(t1[1] + t2[1], t1[2] + t2[2], t1[3] + t2[3])

    pairs = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]
    M_q_m = [arb_mat(dim_rt, dim_rt) for _ in range(6)]
    M_div_m = arb_mat(dim_rt, dim_rt)
    M_divu_m = arb_mat(dim_rt, n_p)
    for i in range(dim_rt):
        for j in range(dim_rt):
            for s, (c1, c2) in enumerate(pairs):
                if c1 == c2:
                    M_q_m[s][i, j] = pi3(raw_q[c1][i], raw_q[c2][j])
                else:
                    M_q_m[s][i, j] = pi3(raw_q[c1][i], raw_q[c2][j]) + pi3(raw_q[c2][i], raw_q[c1][j])
            M_div_m[i, j] = pi3(raw_dv[i], raw_dv[j])
        if raw_dv[i] is not None:
            cf, a1, b1, c1 = raw_dv[i]
            for j, (a2, b2, c2) in enumerate(exps_pk):
                M_divu_m[i, j] = cf * simplex_int_3d_arb(a1 + a2, b1 + b2, c1 + c2)

    Ct_rt = C_rt.transpose()
    G_q = [Ct_rt * M * C_rt for M in M_q_m]
    G_div = Ct_rt * M_div_m * C_rt
    G_divu = Ct_rt * M_divu_m * C_pk

    xs_a, ws_a = leggauss_arb(n1d_arm)
    qp_a, qw_a = [], []
    for i in range(n1d_arm):
        u = arb("0.5") * (xs_a[i] + 1); wu = arb("0.5") * ws_a[i]; omu = arb(1) - u; omu2 = omu * omu
        for j in range(n1d_arm):
            v = arb("0.5") * (xs_a[j] + 1); wv = arb("0.5") * ws_a[j]; omv = arb(1) - v
            y = omu * v; bw = wu * wv * omu2 * omv; omuv = omu * omv
            for k in range(n1d_arm):
                w = arb("0.5") * (xs_a[k] + 1); ww = arb("0.5") * ws_a[k]
                qp_a.append((u, y, omuv * w)); qw_a.append(bw * ww)
    nqa = len(qp_a)
    M_phi = arb_mat(nqa, n_p); M_gx = arb_mat(nqa, n_p); M_gy = arb_mat(nqa, n_p); M_gz = arb_mat(nqa, n_p)
    M_qx = arb_mat(nqa, dim_rt); M_qy = arb_mat(nqa, dim_rt); M_qz = arb_mat(nqa, dim_rt)
    for q, (x, y, z) in enumerate(qp_a):
        for k, (a, b, c) in enumerate(exps_pk):
            M_phi[q, k] = (x ** a) * (y ** b) * (z ** c)
            if a > 0: M_gx[q, k] = arb(a) * (x ** (a - 1)) * (y ** b) * (z ** c)
            if b > 0: M_gy[q, k] = arb(b) * (x ** a) * (y ** (b - 1)) * (z ** c)
            if c > 0: M_gz[q, k] = arb(c) * (x ** a) * (y ** b) * (z ** (c - 1))
        rqx, rqy, rqz = eval_raw_mon_3d(x, y, z)
        for k in range(dim_rt):
            M_qx[q, k] = rqx[k]; M_qy[q, k] = rqy[k]; M_qz[q, k] = rqz[k]
    return dict(
        exps_pk=exps_pk, exps_hom=exps_hom, C_pk=C_pk, C_rt=C_rt,
        G_u=G_u, G_g=G_g, G_q=G_q, G_div=G_div, G_divu=G_divu,
        qp_a=qp_a, qw_a=qw_a,
        T_phi=M_phi * C_pk, T_gx=M_gx * C_pk, T_gy=M_gy * C_pk, T_gz=M_gz * C_pk,
        T_qx=M_qx * C_rt, T_qy=M_qy * C_rt, T_qz=M_qz * C_rt,
    )


def load_enc_file(path):
    with open(path, "rb") as f:
        buf = f.read()
    if buf[:8] != b"WG3DENC1":
        raise ValueError("Bad WG3DENC1 magic")
    pos = 8
    if len(buf) < 80:
        raise ValueError("Truncated enc header")
    dim, case_id, p, n, m, nv, nt, ndof_cg, dim_rt, M_tail = struct.unpack_from("<10i", buf, pos)
    pos += 40
    if (dim not in (2, 3) or not (0 <= case_id <= 4) or not (1 <= p <= 5) or
            (dim == 2 and case_id not in (0, 1)) or (dim == 3 and case_id not in (2, 3, 4)) or
            n <= 0 or m <= 0 or nv <= 0 or nt <= 0 or ndof_cg <= 0 or dim_rt <= 0 or
            not (1 <= M_tail <= 20)):
        raise ValueError("Invalid enc header dimensions")
    L, mu, rho_pi2, lam_rough_pi2 = struct.unpack_from("<4d", buf, pos)
    pos += 32
    if not (math.isfinite(L) and L > 0.0 and math.isfinite(mu) and mu > 0.0 and
            math.isfinite(rho_pi2) and rho_pi2 > 0.0 and math.isfinite(lam_rough_pi2) and lam_rough_pi2 > 0.0):
        raise ValueError("Invalid header float parameter")
    exp_len = pos + 12 * M_tail + (nv * dim + ndof_cg + M_tail + nt * dim_rt) * 8 + nt * (dim + 1) * 4 + nt
    if len(buf) != exp_len:
        raise ValueError(f"Invalid enc buffer length {len(buf)} != {exp_len}")
    mode_spec = []
    for _ in range(M_tail):
        arm, m1, m2 = struct.unpack_from("<3i", buf, pos)
        if dim == 2:
            if arm != 2 or m1 < 1 or m2 != 0:
                raise ValueError(f"Invalid 2D tail mode {(arm, m1, m2)}")
        else:
            if m1 < 1 or m2 < 1:
                raise ValueError(f"Invalid 3D tail mode {(arm, m1, m2)}")
            if case_id in (2, 4):
                if arm != 3 or m1 > m2:
                    raise ValueError(f"Invalid symmetrized 3D tail mode {(arm, m1, m2)}")
            else:
                if arm not in (1, 3) or (arm == 1 and m1 > m2):
                    raise ValueError(f"Invalid T2g 3D tail mode {(arm, m1, m2)}")
        mode_spec.append((arm, m1, m2))
        pos += 12
    if len(set(mode_spec)) != M_tail:
        raise ValueError("Duplicate tail modes")

    def take(dtype, count):
        nonlocal pos
        arr = np.frombuffer(buf, dtype=dtype, count=count, offset=pos).copy()
        pos += arr.nbytes
        return arr

    coords = take("<f8", nv * dim).reshape(nv, dim)
    elems = take("<i4", nt * (dim + 1)).reshape(nt, dim + 1)
    arm_id = take("<i1", nt)
    u_fe = take("<f8", ndof_cg)
    c_tail = take("<f8", M_tail)
    q_K = take("<f8", nt * dim_rt).reshape(nt, dim_rt)
    if pos != len(buf):
        raise ValueError("Trailing bytes in enc witness")
    if not (np.all(np.isfinite(coords)) and np.all(np.isfinite(u_fe)) and np.all(np.isfinite(c_tail)) and np.all(np.isfinite(q_K))):
        raise ValueError("Non-finite float in witness")
    return dict(
        dim=dim, case_id=case_id, p=p, n=n, m=m, nv=nv, nt=nt, ndof_cg=ndof_cg, dim_rt=dim_rt,
        M_tail=M_tail, L=L, mu=mu, rho_pi2=rho_pi2, lam_rough_pi2=lam_rough_pi2,
        mode_spec=mode_spec, coords=coords, elems=elems, arm_id=arm_id, u_fe=u_fe, c_tail=c_tail, q_K=q_K,
    )


def verify_2d_enc_b(w, ref):
    case_id, p, n, m = w["case_id"], w["p"], w["n"], w["m"]
    L, mu, rho_pi2, lam_rough_pi2 = w["L"], w["mu"], w["rho_pi2"], w["lam_rough_pi2"]
    if rho_pi2 != (1.0 if case_id == 0 else 4.0):
        raise ValueError("2D rho_pi2 mismatch")
    coords, tris, arm_id, u_fe, c_tail, q_K = w["coords"], w["elems"], w["arm_id"], w["u_fe"], w["c_tail"], w["q_K"]
    nt, dim_rt = len(tris), w["dim_rt"]
    is_b2 = case_id == 1

    g = np.unique(coords.ravel())
    if not (
        len(g) == n + m + 1
        and g[0] == 0.0
        and g[n] == 0.5
        and Fraction(float(g[n + m])) - Fraction(1, 2) == Fraction(float(L))
        and np.all(np.diff(g) > 0)
    ):
        raise ValueError("2D grid/cut exact check failed")
    ny = n + m + 1
    nid = np.full((n + 1, ny), -1, dtype=np.int64)
    exp_pts = []
    vgrid = []
    for i in range(n + 1):
        for j in range(i, ny):
            nid[i, j] = len(exp_pts)
            exp_pts.append((g[i], g[j]))
            vgrid.append((i, j))
    vgrid = np.array(vgrid, dtype=np.int64)
    if not np.array_equal(coords, np.array(exp_pts, dtype=np.float64)):
        raise ValueError("2D coords mismatch")
    exp_tris, exp_arm = [], []
    for i in range(n):
        exp_tris.append([nid[i, i], nid[i + 1, i + 1], nid[i, i + 1]])
        exp_arm.append(0)
        for j in range(i + 1, n + m):
            arm = 1 if j >= n else 0
            exp_tris.append([nid[i, j], nid[i + 1, j], nid[i + 1, j + 1]])
            exp_arm.append(arm)
            exp_tris.append([nid[i, j], nid[i + 1, j + 1], nid[i, j + 1]])
            exp_arm.append(arm)
    if not (np.array_equal(tris, np.array(exp_tris, dtype=np.int32)) and np.array_equal(arm_id, np.array(exp_arm, dtype=np.int8))):
        raise ValueError("2D topology mismatch")

    TRI_E = [(0, 1), (1, 2), (2, 0)]
    e_raw = np.stack([tris[:, [a, b]] for a, b in TRI_E], axis=1)
    e_ori = (e_raw[:, :, 0] < e_raw[:, :, 1]).astype(np.int8)
    e_sort = np.sort(e_raw, axis=2)
    dt2 = np.dtype([("a", np.int32), ("b", np.int32)])
    ue, inv_e, ecnt = np.unique(np.ascontiguousarray(e_sort.reshape(-1, 2)).view(dt2).ravel(), return_inverse=True, return_counts=True)
    edges = ue.view(np.int32).reshape(-1, 2)
    tri2e = inv_e.reshape(nt, 3)
    nv, ne = len(coords), len(edges)
    n_ei = p - 1; n_ti = (p - 1) * (p - 2) // 2; ndof_loc = (p + 1) * (p + 2) // 2
    if len(u_fe) != nv + ne * n_ei + nt * n_ti:
        raise ValueError("2D ndof_cg mismatch")

    # Exact structured grid-index boundary classification (zero coordinate tolerance!)
    vx, vy = vgrid[:, 0], vgrid[:, 1]
    v_dir = ((vx == n) & (vy >= n)) | (vy == n + m)
    if is_b2:
        v_dir |= vx == 0
    if not np.all(u_fe[:nv][v_dir] == 0.0):
        raise ValueError("2D Dirichlet BC violation")
    ea, eb = edges[:, 0], edges[:, 1]
    e_wall = (vx[ea] == n) & (vx[eb] == n) & (vy[ea] >= n) & (vy[eb] >= n)
    e_cut = (vy[ea] == n + m) & (vy[eb] == n + m)
    e_ax0 = (vx[ea] == 0) & (vx[eb] == 0) if is_b2 else np.zeros(ne, dtype=bool)
    e_dir_u = e_wall | e_cut | e_ax0
    if n_ei > 0:
        edge_dofs = u_fe[nv : nv + ne * n_ei].reshape(ne, n_ei)
        if not np.all(edge_dofs[e_dir_u] == 0.0):
            raise ValueError("2D Dirichlet BC violation")

    l2g = np.empty((nt, ndof_loc), dtype=np.int64)
    l2g[:, :3] = tris; col = 3
    for ei in range(3):
        base = nv + tri2e[:, ei] * n_ei
        for k in range(n_ei):
            l2g[:, col] = np.where(e_ori[:, ei] == 1, base + k, base + (n_ei - 1 - k)); col += 1
    tbase = nv + ne * n_ei
    for k in range(n_ti):
        l2g[:, col] = tbase + np.arange(nt) * n_ti + k; col += 1

    n_edof = p + 1
    is_bd = ecnt == 1
    is_dir_e = is_bd & (e_wall | e_ax0)
    edge_occ = [[] for _ in range(ne)]
    for t in range(nt):
        for ei in range(3):
            edge_occ[tri2e[t, ei]].append((t, ei, int(e_ori[t, ei])))
    for e in range(ne):
        if is_bd[e] and not is_dir_e[e]:
            t0, ei0, _ = edge_occ[e][0]
            if not np.all(q_K[t0, ei0 * n_edof : (ei0 + 1) * n_edof] == 0.0):
                raise ValueError("2D Neumann/cut flux non-zero")
        elif not is_bd[e]:
            if len(edge_occ[e]) != 2:
                raise ValueError("2D non-manifold edge")
            (t1, ei1, o1), (t2, ei2, o2) = edge_occ[e]
            if o1 + o2 != 1:
                raise ValueError("2D edge orientation mismatch")
            for k in range(n_edof):
                s1 = 1.0 if o1 == 1 else (-1.0 if k % 2 == 0 else 1.0)
                s2 = 1.0 if o2 == 1 else (-1.0 if k % 2 == 0 else 1.0)
                if s1 * q_K[t1, ei1 * n_edof + k] - s2 * q_K[t2, ei2 * n_edof + k] != 0.0:
                    raise ValueError("2D H(div) normal jump non-zero")

    U_all = arb_mat(nt, ndof_loc, [arb(float(u_fe[l2g[t, j]])) for t in range(nt) for j in range(ndof_loc)])
    Q_all = arb_mat(nt, dim_rt, [arb(float(q_K[t, j])) for t in range(nt) for j in range(dim_rt)])
    UG_u = U_all * ref["G_u"]
    UG_g = [U_all * G for G in ref["G_g"]]
    QG_q = [Q_all * G for G in ref["G_q"]]
    QG_div = Q_all * ref["G_div"]
    QG_divu = Q_all * ref["G_divu"]

    def row_dot(A, B, t, cols):
        s = arb(0)
        for j in range(cols):
            s += A[t, j] * B[t, j]
        return s

    L_a, mu_a, pi_a = arb(L), arb(mu), arb.pi()
    pi2_a = pi_a * pi_a
    modes = []
    a1_tot = arb(0); a0_tot = arb(0); q2_tot = arb(0); div2_tot = arb(0)
    for mi, (_, m_ord, _) in enumerate(w["mode_spec"]):
        om = arb(2 * m_ord) * pi_a if is_b2 else arb(2 * m_ord - 1) * pi_a
        nu = om * om
        if not (nu > mu_a):
            raise ValueError("nu <= mu")
        kap = (nu - mu_a).sqrt()
        cm = -kap * L_a
        I_chi = L_a * (arb("0.5") - cm / arb(12))
        alpha = -(kap + kap * kap * I_chi) / (mu_a * nu * L_a)
        coef = arb(float(c_tail[mi]))
        modes.append(dict(om=om, nu=nu, kap=kap, c=cm, alpha=alpha, coef=coef, is_cos=not is_b2))
        b_pl, a_pl, q_pl = exact_pure_lift_integrals_arb(L_a, mu_a, nu, kap, cm, alpha)
        c2 = coef * coef
        a1_tot += c2 * b_pl; a0_tot += c2 * a_pl; q2_tot += c2 * q_pl

    n1d_arm = int(round(math.sqrt(len(ref["qp_a"]))))
    rho_e = arb(6)
    ar = (rho_e + arb(1) / rho_e) / arb(2)
    br = (rho_e - arb(1) / rho_e) / arb(2)
    err_c1 = arb(4) / ((rho_e ** (2 * n1d_arm)) * (arb(1) - arb(1) / rho_e))
    zc = acb((arb("0.5") - ar / arb(2)).union(arb("0.5") + ar / arb(2)), (-br / arb(2)).union(br / arb(2)))
    zr = acb(arb("0.5", 0.5), arb(0))
    boxes2 = [(zc, (acb(1) - zc) * zr, acb(1) - zc), (zr, (acb(1) - zr) * zc, acb(1) - zr)]

    arm_idx = [t for t in range(nt) if arm_id[t] > 0]
    n_arm = len(arm_idx)
    U_arm = arb_mat(n_arm, ndof_loc, [U_all[t, j] for t in arm_idx for j in range(ndof_loc)])
    Q_arm = arb_mat(n_arm, dim_rt, [Q_all[t, j] for t in arm_idx for j in range(dim_rt)])
    AU_phi = U_arm * ref["T_phi"].transpose()
    AU_gx = U_arm * ref["T_gx"].transpose()
    AU_gy = U_arm * ref["T_gy"].transpose()
    AQ_qx = Q_arm * ref["T_qx"].transpose()
    AQ_qy = Q_arm * ref["T_qy"].transpose()
    AU_mon = U_arm * ref["C_pk"].transpose()
    AQ_mon = Q_arm * ref["C_rt"].transpose()
    arm_pos = {t: i for i, t in enumerate(arm_idx)}

    exps_pk, exps_hom = ref["exps_pk"], ref["exps_hom"]
    n_p = len(exps_pk)
    sum_rem_a0 = arb(0)
    for t in range(nt):
        v0, v1, v2 = tris[t]
        p0x, p0y = arb(float(coords[v0, 0])), arb(float(coords[v0, 1]))
        b00, b01 = arb(float(coords[v1, 0])) - p0x, arb(float(coords[v2, 0])) - p0x
        b10, b11 = arb(float(coords[v1, 1])) - p0y, arb(float(coords[v2, 1])) - p0y
        det = b00 * b11 - b01 * b10
        if not (det > arb(0)):
            raise ValueError("Non-positive 2D det")
        invdet = arb(1) / det
        i00, i01, i10, i11 = b11 * invdet, -b01 * invdet, -b10 * invdet, b00 * invdet

        u2_h = row_dot(U_all, UG_u, t, ndof_loc)
        g00, g01, g11 = i00 * i00 + i01 * i01, i00 * i10 + i01 * i11, i10 * i10 + i11 * i11
        e_a1 = det * u2_h
        e_a0 = det * (g00 * row_dot(U_all, UG_g[0], t, ndof_loc) + g01 * row_dot(U_all, UG_g[1], t, ndof_loc) + g11 * row_dot(U_all, UG_g[2], t, ndof_loc))
        h00, h01, h11 = b00 * b00 + b10 * b10, b00 * b01 + b10 * b11, b01 * b01 + b11 * b11
        e_q2 = invdet * (h00 * row_dot(Q_all, QG_q[0], t, dim_rt) + h01 * row_dot(Q_all, QG_q[1], t, dim_rt) + h11 * row_dot(Q_all, QG_q[2], t, dim_rt))
        e_div2 = invdet * row_dot(Q_all, QG_div, t, dim_rt) + arb(2) * sum((QG_divu[t, j] * U_all[t, j] for j in range(ndof_loc)), arb(0)) + e_a1
        if e_div2.lower() < arb(0):
            e_div2 = arb(0).union(e_div2.upper())

        if arm_id[t] > 0:
            ai = arm_pos[t]
            for q, (xh, yh) in enumerate(ref["qp_a"]):
                wq = ref["qw_a"][q] * det
                px = p0x + b00 * xh + b01 * yh
                py = p0y + b10 * xh + b11 * yh
                ts_a = (py - arb("0.5")) / L_a
                t2 = ts_a * ts_a; t3 = t2 * ts_a; t4 = t3 * ts_a
                lp = lpx = lpy = lqx = lqy = arb(0)
                for md in modes:
                    chi = (arb(3) - md["c"]) * t2 + (md["c"] - arb(2)) * t3
                    dchi = (arb(2) * (arb(3) - md["c"]) * ts_a + arb(3) * (md["c"] - arb(2)) * t2) / L_a
                    ichi = L_a * ((arb(3) - md["c"]) / arb(3) * t3 + (md["c"] - arb(2)) / arb(4) * t4)
                    ib = L_a * (arb(3) * t2 - arb(2) * t3)
                    fv = ((md["kap"] * md["kap"]) / mu_a) * ichi + md["nu"] * md["alpha"] * ib
                    gv = chi / mu_a + md["alpha"] * arb(6) * ts_a * (arb(1) - ts_a)
                    ox = md["om"] * px
                    if md["is_cos"]:
                        psi = arb(2) * ox.cos(); dpsi = arb(-2) * md["om"] * ox.sin()
                    else:
                        psi = arb(2) * ox.sin(); dpsi = arb(2) * md["om"] * ox.cos()
                    c_ = md["coef"]
                    lp += c_ * chi * psi; lpx += c_ * chi * dpsi; lpy += c_ * dchi * psi
                    lqx += c_ * gv * dpsi; lqy += c_ * fv * psi
                uv = AU_phi[ai, q]; uhx = AU_gx[ai, q]; uhy = AU_gy[ai, q]
                ux = i00 * uhx + i10 * uhy; uy = i01 * uhx + i11 * uhy
                qhx = AQ_qx[ai, q]; qhy = AQ_qy[ai, q]
                qx = invdet * (b00 * qhx + b01 * qhy); qy = invdet * (b10 * qhx + b11 * qhy)
                e_a1 += arb(2) * wq * (uv * lp)
                e_a0 += arb(2) * wq * (ux * lpx + uy * lpy)
                e_q2 += arb(2) * wq * (qx * lqx + qy * lqy)

            fac = arb(2) * det * err_c1
            ra1 = ra0 = rq2 = arb(0)
            for (zxh, zyh, zjac) in boxes2:
                zu = zuhx = zuhy = acb(0)
                for k, (ea, eb) in enumerate(exps_pk):
                    ck = acb(AU_mon[ai, k])
                    zu += ck * (zxh ** ea) * (zyh ** eb)
                    if ea > 0: zuhx += ck * acb(ea) * (zxh ** (ea - 1)) * (zyh ** eb)
                    if eb > 0: zuhy += ck * acb(eb) * (zxh ** ea) * (zyh ** (eb - 1))
                zux = acb(i00) * zuhx + acb(i10) * zuhy; zuy = acb(i01) * zuhx + acb(i11) * zuhy
                zqhx = zqhy = acb(0)
                for k, (ea, eb) in enumerate(exps_pk):
                    mv = (zxh ** ea) * (zyh ** eb)
                    zqhx += acb(AQ_mon[ai, k]) * mv; zqhy += acb(AQ_mon[ai, n_p + k]) * mv
                for k, (ea, eb) in enumerate(exps_hom):
                    mv = (zxh ** ea) * (zyh ** eb)
                    ck = acb(AQ_mon[ai, 2 * n_p + k])
                    zqhx += ck * zxh * mv; zqhy += ck * zyh * mv
                zqx = acb(invdet) * (acb(b00) * zqhx + acb(b01) * zqhy)
                zqy = acb(invdet) * (acb(b10) * zqhx + acb(b11) * zqhy)
                zpx = acb(p0x) + acb(b00) * zxh + acb(b01) * zyh
                zpy = acb(p0y) + acb(b10) * zxh + acb(b11) * zyh
                zts = (zpy - acb("0.5")) / acb(L_a)
                zt2 = zts * zts; zt3 = zt2 * zts; zt4 = zt3 * zts
                zlp = zlpx = zlpy = zlqx = zlqy = acb(0)
                for md in modes:
                    cm_c = acb(md["c"]); om_c = acb(md["om"]); c_c = acb(md["coef"])
                    zchi = (acb(3) - cm_c) * zt2 + (cm_c - acb(2)) * zt3
                    zdchi = (acb(2) * (acb(3) - cm_c) * zts + acb(3) * (cm_c - acb(2)) * zt2) / acb(L_a)
                    zichi = acb(L_a) * ((acb(3) - cm_c) / acb(3) * zt3 + (cm_c - acb(2)) / acb(4) * zt4)
                    zib = acb(L_a) * (acb(3) * zt2 - acb(2) * zt3)
                    zf = acb((md["kap"] * md["kap"]) / mu_a) * zichi + acb(md["nu"] * md["alpha"]) * zib
                    zg = zchi / acb(mu_a) + acb(md["alpha"] * arb(6)) * zts * (acb(1) - zts)
                    zox = om_c * zpx
                    if md["is_cos"]:
                        zpsi = acb(2) * zox.cos(); zdpsi = acb(-2) * om_c * zox.sin()
                    else:
                        zpsi = acb(2) * zox.sin(); zdpsi = acb(2) * om_c * zox.cos()
                    zlp += c_c * zchi * zpsi; zlpx += c_c * zchi * zdpsi; zlpy += c_c * zdchi * zpsi
                    zlqx += c_c * zg * zdpsi; zlqy += c_c * zf * zpsi
                ra1 += fac * abs(zjac * zu * zlp)
                ra0 += fac * abs(zjac * (zux * zlpx + zuy * zlpy))
                rq2 += fac * abs(zjac * (zqx * zlqx + zqy * zlqy))
            sum_rem_a0 += ra0
            e_a1 += (-ra1).union(ra1)
            e_a0 += (-ra0).union(ra0)
            e_q2 += (-rq2).union(rq2)

        a1_tot += e_a1; a0_tot += e_a0; q2_tot += e_q2; div2_tot += e_div2

    rho_a = arb(rho_pi2) * pi2_a
    lam_r = arb(lam_rough_pi2) * pi2_a
    if not (a1_tot > arb(0) and a0_tot > arb(0) and q2_tot > arb(0)):
        raise ValueError("Non-positive 2D quadratic forms")
    ub_a = (a0_tot / a1_tot) / pi2_a
    if not (rho_a > (a0_tot / a1_tot)):
        raise ValueError("2D essential-spectrum validity failed")
    div2_hi = div2_tot.upper()
    if not (div2_hi >= arb(0)):
        raise ValueError("negative div2_hi")
    a2_rig = (q2_tot.sqrt() + div2_hi.sqrt() / lam_r.sqrt()) ** 2
    num = rho_a * a1_tot - a0_tot
    den = rho_a * a2_rig - a1_tot
    if not (num > arb(0) and den > arb(0)):
        raise ValueError("2D Kato-Temple positivity failed")
    lb_a = (num / den) / pi2_a
    if not (lb_a.lower() < ub_a.upper()):
        raise ValueError("2D lb >= ub")
    return lb_a, ub_a, div2_hi.sqrt(), sum_rem_a0


_G_REF3 = None


def _arm3d_worker(args):
    flint.ctx.dps = 50
    (chunk, case_id, L, mu, mode_spec, c_tail, coords, tets, arm_id, u_fe_loc_rows, q_K_rows,
     p, n1d_arm, rho_ell_val) = args
    ref = _G_REF3
    L_a, mu_a, pi_a = arb(L), arb(mu), arb.pi()
    sqrt2_a = arb(2).sqrt(); sqrt2_c = acb(sqrt2_a)
    modes = []
    for mi, (arm, m1, m2) in enumerate(mode_spec):
        if case_id == 2:
            kind = 0; om1, om2 = arb(2 * m1 - 1) * pi_a, arb(2 * m2 - 1) * pi_a
        elif case_id == 4:
            kind = 1; om1, om2 = arb(2 * m1) * pi_a, arb(2 * m2) * pi_a
        else:
            if arm == 3:
                kind = 2; om1, om2 = arb(2 * m1 - 1) * pi_a, arb(2 * m2) * pi_a
            else:
                kind = 1; om1, om2 = arb(2 * m1) * pi_a, arb(2 * m2) * pi_a
        nu = om1 * om1 + om2 * om2
        kap = (nu - mu_a).sqrt()
        cm = -kap * L_a
        I_chi = L_a * (arb("0.5") - cm / arb(12))
        alpha = -(kap + kap * kap * I_chi) / (mu_a * nu * L_a)
        modes.append(dict(arm=arm, m1=m1, m2=m2, kind=kind, om1=om1, om2=om2, nu=nu, kap=kap, c=cm, alpha=alpha, coef=arb(float(c_tail[mi]))))

    rho_e = arb(rho_ell_val)
    ar = (rho_e + arb(1) / rho_e) / arb(2)
    br = (rho_e - arb(1) / rho_e) / arb(2)
    err_c1 = arb(4) / ((rho_e ** (2 * n1d_arm)) * (arb(1) - arb(1) / rho_e))
    zc = acb((arb("0.5") - ar / arb(2)).union(arb("0.5") + ar / arb(2)), (-br / arb(2)).union(br / arb(2)))
    zr = acb(arb("0.5", 0.5), arb(0))
    boxes3 = []
    for (uu, vv, ww) in [(zc, zr, zr), (zr, zc, zr), (zr, zr, zc)]:
        omu = acb(1) - uu; omv = acb(1) - vv
        boxes3.append((uu, omu * vv, omu * omv * ww, (omu * omu) * omv))

    def eval_lift(arm_t, x1, x2, x3, is_c):
        T = acb if is_c else arb
        s2 = sqrt2_c if is_c else sqrt2_a
        lp = lpx = lpy = lpz = lqx = lqy = lqz = T(0)
        for md in modes:
            if md["arm"] != arm_t:
                continue
            x_ax, xa, xb = (x3, x1, x2) if arm_t == 3 else (x1, x2, x3)
            ts_a = (x_ax - T(arb("0.5"))) / T(L_a)
            t2 = ts_a * ts_a; t3 = t2 * ts_a; t4 = t3 * ts_a
            cm = T(md["c"]); om1 = T(md["om1"]); om2 = T(md["om2"]); cf = T(md["coef"])
            chi = (T(3) - cm) * t2 + (cm - T(2)) * t3
            dchi = (T(2) * (T(3) - cm) * ts_a + T(3) * (cm - T(2)) * t2) / T(L_a)
            ichi = T(L_a) * ((T(3) - cm) / T(3) * t3 + (cm - T(2)) / T(4) * t4)
            ib = T(L_a) * (T(3) * t2 - T(2) * t3)
            fv = T((md["kap"] * md["kap"]) / mu_a) * ichi + T(md["nu"] * md["alpha"]) * ib
            gv = chi / T(mu_a) + T(md["alpha"] * arb(6)) * ts_a * (T(1) - ts_a)
            if md["kind"] == 2:
                f1 = T(2) * (om1 * xa).cos(); df1 = T(-2) * om1 * (om1 * xa).sin()
                f2 = T(2) * (om2 * xb).sin(); df2 = T(2) * om2 * (om2 * xb).cos()
                psi = f1 * f2; pa = df1 * f2; pb = f1 * df2
            else:
                if md["kind"] == 0:
                    f1 = T(2) * (om1 * xa).cos(); df1 = T(-2) * om1 * (om1 * xa).sin()
                    f2 = T(2) * (om2 * xb).cos(); df2 = T(-2) * om2 * (om2 * xb).sin()
                else:
                    f1 = T(2) * (om1 * xa).sin(); df1 = T(2) * om1 * (om1 * xa).cos()
                    f2 = T(2) * (om2 * xb).sin(); df2 = T(2) * om2 * (om2 * xb).cos()
                if md["m1"] == md["m2"]:
                    psi = s2 * f1 * f2; pa = s2 * df1 * f2; pb = s2 * f1 * df2
                else:
                    if md["kind"] == 0:
                        g1 = T(2) * (om2 * xa).cos(); dg1 = T(-2) * om2 * (om2 * xa).sin()
                        g2 = T(2) * (om1 * xb).cos(); dg2 = T(-2) * om1 * (om1 * xb).sin()
                    else:
                        g1 = T(2) * (om2 * xa).sin(); dg1 = T(2) * om2 * (om2 * xa).cos()
                        g2 = T(2) * (om1 * xb).sin(); dg2 = T(2) * om1 * (om1 * xb).cos()
                    psi = f1 * f2 + g1 * g2; pa = df1 * f2 + dg1 * g2; pb = f1 * df2 + g1 * dg2
            lp += cf * chi * psi
            if arm_t == 3:
                lpx += cf * chi * pa; lpy += cf * chi * pb; lpz += cf * dchi * psi
                lqx += cf * gv * pa;  lqy += cf * gv * pb;  lqz += cf * fv * psi
            else:
                lpx += cf * dchi * psi; lpy += cf * chi * pa; lpz += cf * chi * pb
                lqx += cf * fv * psi;   lqy += cf * gv * pa;  lqz += cf * gv * pb
        return lp, lpx, lpy, lpz, lqx, lqy, lqz

    nc = len(chunk)
    ndof_loc = len(ref["exps_pk"])
    dim_rt = ref["C_rt"].nrows()
    U_c = arb_mat(nc, ndof_loc, [arb(float(v)) for row in u_fe_loc_rows for v in row])
    Q_c = arb_mat(nc, dim_rt, [arb(float(v)) for row in q_K_rows for v in row])
    AU_phi = U_c * ref["T_phi"].transpose()
    AU_gx = U_c * ref["T_gx"].transpose()
    AU_gy = U_c * ref["T_gy"].transpose()
    AU_gz = U_c * ref["T_gz"].transpose()
    AQ_qx = Q_c * ref["T_qx"].transpose()
    AQ_qy = Q_c * ref["T_qy"].transpose()
    AQ_qz = Q_c * ref["T_qz"].transpose()
    AU_mon = U_c * ref["C_pk"].transpose()
    AQ_mon = Q_c * ref["C_rt"].transpose()

    exps_pk, exps_hom = ref["exps_pk"], ref["exps_hom"]
    n_p = len(exps_pk)
    a1_s = arb(0); a0_s = arb(0); q2_s = arb(0); rem_a0_s = arb(0)
    qp_a, qw_a = ref["qp_a"], ref["qw_a"]
    for idx_c, t in enumerate(chunk):
        v0, v1, v2, v3 = tets[t]
        p0 = [arb(float(coords[v0, d])) for d in range(3)]
        Bm = arb_mat(3, 3)
        for ci, vi in enumerate([v1, v2, v3]):
            for d in range(3):
                Bm[d, ci] = arb(float(coords[vi, d])) - p0[d]
        det = Bm.det(); invdet = arb(1) / det; Bi = Bm.inv()
        b00, b01, b02 = Bm[0, 0], Bm[0, 1], Bm[0, 2]
        b10, b11, b12 = Bm[1, 0], Bm[1, 1], Bm[1, 2]
        b20, b21, b22 = Bm[2, 0], Bm[2, 1], Bm[2, 2]
        i00, i01, i02 = Bi[0, 0], Bi[0, 1], Bi[0, 2]
        i10, i11, i12 = Bi[1, 0], Bi[1, 1], Bi[1, 2]
        i20, i21, i22 = Bi[2, 0], Bi[2, 1], Bi[2, 2]
        arm_t = int(arm_id[t])
        e_a1 = arb(0); e_a0 = arb(0); e_q2 = arb(0)
        for q, (xh, yh, zh) in enumerate(qp_a):
            wq = qw_a[q] * det
            px = p0[0] + b00 * xh + b01 * yh + b02 * zh
            py = p0[1] + b10 * xh + b11 * yh + b12 * zh
            pz = p0[2] + b20 * xh + b21 * yh + b22 * zh
            lp, lpx, lpy, lpz, lqx, lqy, lqz = eval_lift(arm_t, px, py, pz, False)
            uv = AU_phi[idx_c, q]; uhx = AU_gx[idx_c, q]; uhy = AU_gy[idx_c, q]; uhz = AU_gz[idx_c, q]
            ux = i00 * uhx + i10 * uhy + i20 * uhz
            uy = i01 * uhx + i11 * uhy + i21 * uhz
            uz = i02 * uhx + i12 * uhy + i22 * uhz
            qhx = AQ_qx[idx_c, q]; qhy = AQ_qy[idx_c, q]; qhz = AQ_qz[idx_c, q]
            qx = invdet * (b00 * qhx + b01 * qhy + b02 * qhz)
            qy = invdet * (b10 * qhx + b11 * qhy + b12 * qhz)
            qz = invdet * (b20 * qhx + b21 * qhy + b22 * qhz)
            e_a1 += arb(2) * wq * (uv * lp)
            e_a0 += arb(2) * wq * (ux * lpx + uy * lpy + uz * lpz)
            e_q2 += arb(2) * wq * (qx * lqx + qy * lqy + qz * lqz)
        fac = arb(2) * det * err_c1
        ra1 = ra0 = rq2 = arb(0)
        for (zxh, zyh, zzh, zjac) in boxes3:
            zu = zuhx = zuhy = zuhz = acb(0)
            for k, (ea, eb, ec) in enumerate(exps_pk):
                ck = acb(AU_mon[idx_c, k])
                zu += ck * (zxh ** ea) * (zyh ** eb) * (zzh ** ec)
                if ea > 0: zuhx += ck * acb(ea) * (zxh ** (ea - 1)) * (zyh ** eb) * (zzh ** ec)
                if eb > 0: zuhy += ck * acb(eb) * (zxh ** ea) * (zyh ** (eb - 1)) * (zzh ** ec)
                if ec > 0: zuhz += ck * acb(ec) * (zxh ** ea) * (zyh ** eb) * (zzh ** (ec - 1))
            zux = acb(i00) * zuhx + acb(i10) * zuhy + acb(i20) * zuhz
            zuy = acb(i01) * zuhx + acb(i11) * zuhy + acb(i21) * zuhz
            zuz = acb(i02) * zuhx + acb(i12) * zuhy + acb(i22) * zuhz
            zqhx = zqhy = zqhz = acb(0)
            for k, (ea, eb, ec) in enumerate(exps_pk):
                mv = (zxh ** ea) * (zyh ** eb) * (zzh ** ec)
                zqhx += acb(AQ_mon[idx_c, k]) * mv
                zqhy += acb(AQ_mon[idx_c, n_p + k]) * mv
                zqhz += acb(AQ_mon[idx_c, 2 * n_p + k]) * mv
            for k, (ea, eb, ec) in enumerate(exps_hom):
                mv = (zxh ** ea) * (zyh ** eb) * (zzh ** ec)
                ck = acb(AQ_mon[idx_c, 3 * n_p + k])
                zqhx += ck * zxh * mv; zqhy += ck * zyh * mv; zqhz += ck * zzh * mv
            zqx = acb(invdet) * (acb(b00) * zqhx + acb(b01) * zqhy + acb(b02) * zqhz)
            zqy = acb(invdet) * (acb(b10) * zqhx + acb(b11) * zqhy + acb(b12) * zqhz)
            zqz = acb(invdet) * (acb(b20) * zqhx + acb(b21) * zqhy + acb(b22) * zqhz)
            zpx = acb(p0[0]) + acb(b00) * zxh + acb(b01) * zyh + acb(b02) * zzh
            zpy = acb(p0[1]) + acb(b10) * zxh + acb(b11) * zyh + acb(b12) * zzh
            zpz = acb(p0[2]) + acb(b20) * zxh + acb(b21) * zyh + acb(b22) * zzh
            zlp, zlpx, zlpy, zlpz, zlqx, zlqy, zlqz = eval_lift(arm_t, zpx, zpy, zpz, True)
            ra1 += fac * abs(zjac * zu * zlp)
            ra0 += fac * abs(zjac * (zux * zlpx + zuy * zlpy + zuz * zlpz))
            rq2 += fac * abs(zjac * (zqx * zlqx + zqy * zlqy + zqz * zlqz))
        rem_a0_s += ra0
        a1_s += e_a1 + (-ra1).union(ra1)
        a0_s += e_a0 + (-ra0).union(ra0)
        q2_s += e_q2 + (-rq2).union(rq2)

    def pack(a):
        lm, le = a.lower().man_exp()
        hm, he = a.upper().man_exp()
        return (int(lm), int(le), int(hm), int(he))
    return pack(a1_s), pack(a0_s), pack(q2_s), pack(rem_a0_s)


def verify_3d_enc_b(w, ref, n1d_arm=13, rho_ell_val=4.5):
    global _G_REF3
    _G_REF3 = ref
    case_id, p, n, m = w["case_id"], w["p"], w["n"], w["m"]
    L, mu, rho_pi2, lam_rough_pi2 = w["L"], w["mu"], w["rho_pi2"], w["lam_rough_pi2"]
    exp_rho_3d = {2: 2.0, 3: 5.0, 4: 8.0}
    if rho_pi2 != exp_rho_3d.get(case_id):
        raise ValueError("3D rho_pi2 mismatch")
    coords, tets, arm_id, u_fe, c_tail, q_K = w["coords"], w["elems"], w["arm_id"], w["u_fe"], w["c_tail"], w["q_K"]
    nt, dim_rt = len(tets), w["dim_rt"]
    is_t2g = case_id == 3
    is_a2u = case_id == 4

    g = np.unique(coords.ravel())
    if not (
        len(g) == n + m + 1
        and g[0] == 0.0
        and g[n] == 0.5
        and Fraction(float(g[n + m])) - Fraction(1, 2) == Fraction(float(L))
        and np.all(np.diff(g) > 0)
    ):
        raise ValueError("3D grid/cut exact check failed")
    sy = n + m + 1; sx = (n + 1) * sy
    tets_raw, exp_arm = [], []
    if not is_t2g:
        for ix in range(n):
            for iy in range(ix, n):
                for iz in range(iy, n + m):
                    arm = 3 if iz >= n else 0
                    c = [(ix + dx) * sx + (iy + dy) * sy + (iz + dz) for dx, dy, dz in CUBE_VERTS]
                    for kt in KUHN_TETS:
                        ci = sum(ix + int(CUBE_VERTS[q, 0]) for q in kt)
                        cj = sum(iy + int(CUBE_VERTS[q, 1]) for q in kt)
                        ck = sum(iz + int(CUBE_VERTS[q, 2]) for q in kt)
                        if ci <= cj <= ck:
                            tets_raw.append([c[q] for q in kt]); exp_arm.append(arm)
    else:
        for ix in range(n + m):
            for iy in range(n):
                for iz in range(iy, n + m):
                    if ix >= n and iz >= n:
                        continue
                    arm = 1 if ix >= n else (3 if iz >= n else 0)
                    c = [(ix + dx) * sx + (iy + dy) * sy + (iz + dz) for dx, dy, dz in CUBE_VERTS]
                    for kt in KUHN_TETS:
                        cj = sum(iy + int(CUBE_VERTS[q, 1]) for q in kt)
                        ck = sum(iz + int(CUBE_VERTS[q, 2]) for q in kt)
                        if cj <= ck:
                            tets_raw.append([c[q] for q in kt]); exp_arm.append(arm)
    uniq_n, inv = np.unique(np.array(tets_raw, dtype=np.int64), return_inverse=True)
    exp_tets = inv.reshape(-1, 4).astype(np.int32)
    exp_coords = np.stack([g[uniq_n // sx], g[(uniq_n % sx) // sy], g[uniq_n % sy]], axis=1)
    p0, p1, p2, p3 = exp_coords[exp_tets[:, 0]], exp_coords[exp_tets[:, 1]], exp_coords[exp_tets[:, 2]], exp_coords[exp_tets[:, 3]]
    det_f = np.linalg.det(np.stack([p1 - p0, p2 - p0, p3 - p0], axis=2))
    neg = det_f < 0
    if np.any(neg):
        exp_tets[neg, 2], exp_tets[neg, 3] = exp_tets[neg, 3].copy(), exp_tets[neg, 2].copy()
    if not (np.array_equal(coords, exp_coords) and np.array_equal(tets, exp_tets) and np.array_equal(arm_id, np.array(exp_arm, dtype=np.int8))):
        raise ValueError("3D mesh partition mismatch")

    TET_E = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    TET_F = [(1, 2, 3), (0, 3, 2), (0, 1, 3), (0, 2, 1)]
    e_raw = np.stack([tets[:, [a, b]] for a, b in TET_E], axis=1)
    e_ori = (e_raw[:, :, 0] < e_raw[:, :, 1]).astype(np.int8)
    dt2 = np.dtype([("a", np.int32), ("b", np.int32)])
    ue, inv_e = np.unique(np.ascontiguousarray(np.sort(e_raw, axis=2).reshape(-1, 2)).view(dt2).ravel(), return_inverse=True)
    edges = ue.view(np.int32).reshape(-1, 2); tet2e = inv_e.reshape(nt, 6)
    f_raw = np.stack([tets[:, list(f)] for f in TET_F], axis=1)
    dt3 = np.dtype([("a", np.int32), ("b", np.int32), ("c", np.int32)])
    uf, inv_f, fcnt = np.unique(np.ascontiguousarray(np.sort(f_raw, axis=2).reshape(-1, 3)).view(dt3).ravel(), return_inverse=True, return_counts=True)
    faces = uf.view(np.int32).reshape(-1, 3); tet2f = inv_f.reshape(nt, 4)

    nv, ne, nf = len(coords), len(edges), len(faces)
    n_ei = p - 1
    f_tup = [(i, j, p - i - j) for i in range(1, p) for j in range(1, p - i)]; n_fi = len(f_tup)
    t_tup = [(i, j, k, p - i - j - k) for i in range(1, p) for j in range(1, p - i) for k in range(1, p - i - j)]; n_ti = len(t_tup)
    ndof_loc = (p + 1) * (p + 2) * (p + 3) // 6
    if len(u_fe) != nv + ne * n_ei + nf * n_fi + nt * n_ti:
        raise ValueError("3D ndof_cg mismatch")

    # Exact structured grid-index boundary classification (zero coordinate tolerance!)
    vx = uniq_n // sx
    vy = (uniq_n % sx) // sy
    vz = uniq_n % sy

    def on_dir_3d_idx(idx_arr, include_cut):
        ax, ay, az = vx[idx_arr], vy[idx_arr], vz[idx_arr]
        if not is_t2g:
            res = np.all((ay == n) & (az >= n), axis=1)
            if is_a2u:
                res |= np.all(ax == 0, axis=1)
            if include_cut:
                res |= np.all(az == n + m, axis=1)
            return res
        res = (
            np.all(ay == 0, axis=1)
            | np.all((ax == n) & (az >= n), axis=1)
            | np.all((ay == n) & (az >= n), axis=1)
            | np.all((az == n) & (ax >= n), axis=1)
        )
        if include_cut:
            res |= np.all(ax == n + m, axis=1) | np.all(az == n + m, axis=1)
        return res

    v_dir = on_dir_3d_idx(np.arange(nv, dtype=np.int64)[:, None], True)
    if not np.all(u_fe[:nv][v_dir] == 0.0):
        raise ValueError("3D Dirichlet BC violation")
    if n_ei > 0:
        e_dir_u = on_dir_3d_idx(edges, True)
        if not np.all(u_fe[nv : nv + ne * n_ei].reshape(ne, n_ei)[e_dir_u] == 0.0):
            raise ValueError("3D Dirichlet BC violation")
    f_base0_chk = nv + ne * n_ei
    if n_fi > 0:
        f_dir_u = on_dir_3d_idx(faces, True)
        if not np.all(u_fe[f_base0_chk : f_base0_chk + nf * n_fi].reshape(nf, n_fi)[f_dir_u] == 0.0):
            raise ValueError("3D Dirichlet BC violation")

    l2g = np.empty((nt, ndof_loc), dtype=np.int64)
    l2g[:, :4] = tets; col = 4
    for ei in range(6):
        base = nv + tet2e[:, ei] * n_ei
        for k in range(n_ei):
            l2g[:, col] = np.where(e_ori[:, ei] == 1, base + k, base + (n_ei - 1 - k)); col += 1
    f_base0 = nv + ne * n_ei
    for fi, fv in enumerate(TET_F):
        gf = tet2f[:, fi]; vl = tets[:, list(fv)]; vg = faces[gf]
        pos0 = np.argmax(vg == vl[:, 0:1], axis=1); pos1 = np.argmax(vg == vl[:, 1:2], axis=1); pos2 = 3 - pos0 - pos1
        for (ti0, ti1, ti2) in f_tup:
            gt0 = np.where(pos0 == 0, ti0, np.where(pos1 == 0, ti1, ti2))
            gt1 = np.where(pos0 == 1, ti0, np.where(pos1 == 1, ti1, ti2))
            gt2 = np.where(pos0 == 2, ti0, np.where(pos1 == 2, ti1, ti2))
            gd = np.empty(nt, dtype=np.int64)
            for idx_t, (a0, a1, a2) in enumerate(f_tup):
                gd[(gt0 == a0) & (gt1 == a1) & (gt2 == a2)] = idx_t
            l2g[:, col] = f_base0 + gf * n_fi + gd; col += 1
    t_base0 = f_base0 + nf * n_fi
    for k in range(n_ti):
        l2g[:, col] = t_base0 + np.arange(nt) * n_ti + k; col += 1

    tuples_f = [(i, j, p - i - j) for i in range(p, -1, -1) for j in range(p - i, -1, -1)]
    n_fdof = len(tuples_f)
    is_bd = fcnt == 1
    is_dir_f = is_bd & on_dir_3d_idx(faces, False)
    f_occ = [[] for _ in range(nf)]
    for t in range(nt):
        for fi in range(4):
            f_occ[tet2f[t, fi]].append((t, fi))
    tup_map = {tup: idx for idx, tup in enumerate(tuples_f)}
    for f in range(nf):
        if is_bd[f] and not is_dir_f[f]:
            t0, fi0 = f_occ[f][0]
            if not np.all(q_K[t0, fi0 * n_fdof : (fi0 + 1) * n_fdof] == 0.0):
                raise ValueError("3D Neumann/cut flux non-zero")
        elif not is_bd[f]:
            if len(f_occ[f]) != 2:
                raise ValueError("3D non-manifold face")
            (t1, fi1), (t2, fi2) = f_occ[f]
            vg = tuple(faces[f])
            def g2l_map(t, fi):
                vl = [tets[t, v] for v in TET_F[fi]]
                pos_m = [vg.index(v) for v in vl]
                out_m = [0] * n_fdof
                for d, tup in enumerate(tuples_f):
                    gt = [0, 0, 0]
                    gt[pos_m[0]] = tup[0]; gt[pos_m[1]] = tup[1]; gt[pos_m[2]] = tup[2]
                    out_m[tup_map[tuple(gt)]] = fi * n_fdof + d
                return out_m
            m1, m2 = g2l_map(t1, fi1), g2l_map(t2, fi2)
            for gd in range(n_fdof):
                if q_K[t1, m1[gd]] + q_K[t2, m2[gd]] != 0.0:
                    raise ValueError("3D H(div) normal jump non-zero")

    U_all = arb_mat(nt, ndof_loc, [arb(float(u_fe[l2g[t, j]])) for t in range(nt) for j in range(ndof_loc)])
    Q_all = arb_mat(nt, dim_rt, [arb(float(q_K[t, j])) for t in range(nt) for j in range(dim_rt)])
    UG_u = U_all * ref["G_u"]
    UG_g = [U_all * G for G in ref["G_g"]]
    QG_q = [Q_all * G for G in ref["G_q"]]
    QG_div = Q_all * ref["G_div"]
    QG_divu = Q_all * ref["G_divu"]

    L_a, mu_a, pi_a = arb(L), arb(mu), arb.pi()
    pi2_a = pi_a * pi_a
    a1_tot = arb(0); a0_tot = arb(0); q2_tot = arb(0); div2_tot = arb(0)
    for mi, (arm, m1, m2) in enumerate(w["mode_spec"]):
        if case_id == 2:
            om1, om2 = arb(2 * m1 - 1) * pi_a, arb(2 * m2 - 1) * pi_a
        elif case_id == 4:
            om1, om2 = arb(2 * m1) * pi_a, arb(2 * m2) * pi_a
        else:
            om1, om2 = (arb(2 * m1 - 1) * pi_a, arb(2 * m2) * pi_a) if arm == 3 else (arb(2 * m1) * pi_a, arb(2 * m2) * pi_a)
        nu = om1 * om1 + om2 * om2
        if not (nu > mu_a):
            raise ValueError("nu <= mu")
        kap = (nu - mu_a).sqrt()
        cm = -kap * L_a
        I_chi = L_a * (arb("0.5") - cm / arb(12))
        alpha = -(kap + kap * kap * I_chi) / (mu_a * nu * L_a)
        c2 = arb(float(c_tail[mi])) * arb(float(c_tail[mi]))
        b_pl, a_pl, q_pl = exact_pure_lift_integrals_arb(L_a, mu_a, nu, kap, cm, alpha)
        a1_tot += c2 * b_pl; a0_tot += c2 * a_pl; q2_tot += c2 * q_pl

    for t in range(nt):
        v0, v1, v2, v3 = tets[t]
        p0a = [arb(float(coords[v0, d])) for d in range(3)]
        Bm = arb_mat(3, 3)
        for ci, vi in enumerate([v1, v2, v3]):
            for d in range(3):
                Bm[d, ci] = arb(float(coords[vi, d])) - p0a[d]
        det = Bm.det()
        if not (det > arb(0)):
            raise ValueError("Non-positive 3D det")
        invdet = arb(1) / det; Bi = Bm.inv()
        Mg = [
            Bi[0, 0]*Bi[0, 0] + Bi[0, 1]*Bi[0, 1] + Bi[0, 2]*Bi[0, 2],
            Bi[0, 0]*Bi[1, 0] + Bi[0, 1]*Bi[1, 1] + Bi[0, 2]*Bi[1, 2],
            Bi[0, 0]*Bi[2, 0] + Bi[0, 1]*Bi[2, 1] + Bi[0, 2]*Bi[2, 2],
            Bi[1, 0]*Bi[1, 0] + Bi[1, 1]*Bi[1, 1] + Bi[1, 2]*Bi[1, 2],
            Bi[1, 0]*Bi[2, 0] + Bi[1, 1]*Bi[2, 1] + Bi[1, 2]*Bi[2, 2],
            Bi[2, 0]*Bi[2, 0] + Bi[2, 1]*Bi[2, 1] + Bi[2, 2]*Bi[2, 2],
        ]
        Mq = [
            Bm[0, 0]*Bm[0, 0] + Bm[1, 0]*Bm[1, 0] + Bm[2, 0]*Bm[2, 0],
            Bm[0, 0]*Bm[0, 1] + Bm[1, 0]*Bm[1, 1] + Bm[2, 0]*Bm[2, 1],
            Bm[0, 0]*Bm[0, 2] + Bm[1, 0]*Bm[1, 2] + Bm[2, 0]*Bm[2, 2],
            Bm[0, 1]*Bm[0, 1] + Bm[1, 1]*Bm[1, 1] + Bm[2, 1]*Bm[2, 1],
            Bm[0, 1]*Bm[0, 2] + Bm[1, 1]*Bm[1, 2] + Bm[2, 1]*Bm[2, 2],
            Bm[0, 2]*Bm[0, 2] + Bm[1, 2]*Bm[1, 2] + Bm[2, 2]*Bm[2, 2],
        ]
        e_a1 = det * sum((U_all[t, j] * UG_u[t, j] for j in range(ndof_loc)), arb(0))
        e_a0 = det * sum((Mg[s] * sum((U_all[t, j] * UG_g[s][t, j] for j in range(ndof_loc)), arb(0)) for s in range(6)), arb(0))
        e_q2 = invdet * sum((Mq[s] * sum((Q_all[t, j] * QG_q[s][t, j] for j in range(dim_rt)), arb(0)) for s in range(6)), arb(0))
        e_div2 = (
            invdet * sum((Q_all[t, j] * QG_div[t, j] for j in range(dim_rt)), arb(0))
            + arb(2) * sum((QG_divu[t, j] * U_all[t, j] for j in range(ndof_loc)), arb(0))
            + e_a1
        )
        if e_div2.lower() < arb(0):
            e_div2 = arb(0).union(e_div2.upper())
        a1_tot += e_a1; a0_tot += e_a0; q2_tot += e_q2; div2_tot += e_div2

    arm_idx = [t for t in range(nt) if arm_id[t] > 0]
    n_workers = 4
    chunks = [arm_idx[i::n_workers] for i in range(n_workers)]
    tasks = [
        (
            ch, case_id, L, mu, w["mode_spec"], c_tail, coords, tets, arm_id,
            [u_fe[l2g[t]] for t in ch], [q_K[t] for t in ch], p, n1d_arm, rho_ell_val,
        )
        for ch in chunks if ch
    ]
    ctx = mp.get_context("fork")
    with ctx.Pool(len(tasks)) as pool:
        outs = pool.map(_arm3d_worker, tasks)
    sum_rem_a0 = arb(0)
    def unpack(pk):
        lm, le, hm, he = pk
        return (arb(lm) * (arb(2) ** le)).union(arb(hm) * (arb(2) ** he))

    for (p1, p0_, pq, rem0) in outs:
        a1_tot += unpack(p1)
        a0_tot += unpack(p0_)
        q2_tot += unpack(pq)
        sum_rem_a0 += unpack(rem0)

    rho_a = arb(rho_pi2) * pi2_a
    lam_r = arb(lam_rough_pi2) * pi2_a
    if not (a1_tot > arb(0) and a0_tot > arb(0) and q2_tot > arb(0)):
        raise ValueError("Non-positive 3D quadratic forms")
    ub_a = (a0_tot / a1_tot) / pi2_a
    if not (rho_a > (a0_tot / a1_tot)):
        raise ValueError("3D essential-spectrum validity failed")
    div2_hi = div2_tot.upper()
    if not (div2_hi >= arb(0)):
        raise ValueError("negative div2_hi")
    a2_rig = (q2_tot.sqrt() + div2_hi.sqrt() / lam_r.sqrt()) ** 2
    num = rho_a * a1_tot - a0_tot
    den = rho_a * a2_rig - a1_tot
    if not (num > arb(0) and den > arb(0)):
        raise ValueError("3D Kato-Temple positivity failed")
    lb_a = (num / den) / pi2_a
    if not (lb_a.lower() < ub_a.upper()):
        raise ValueError("3D lb >= ub")
    return lb_a, ub_a, div2_hi.sqrt(), sum_rem_a0



def _arm_closed_threshold_pi2_b(sector, arm_j, lam_lo, lam_hi):
    d = len(sector)
    tr_axes = [l for l in range(d) if l != arm_j]

    def eig1d(axis, m):
        k = (2 * m - 1) if sector[axis] == "+" else (2 * m)
        return k * k

    best_closed = None
    if d == 2:
        for m1 in range(1, 9):
            nu = eig1d(tr_axes[0], m1)
            nu_a = arb(nu)
            if nu_a > lam_hi:
                if best_closed is None or nu < best_closed:
                    best_closed = nu
            elif not (nu_a < lam_lo):
                raise ValueError(f"Transverse threshold {nu} intersects BIC enclosure")
    elif d == 3:
        for m1 in range(1, 9):
            e1 = eig1d(tr_axes[0], m1)
            for m2 in range(1, 9):
                nu = e1 + eig1d(tr_axes[1], m2)
                nu_a = arb(nu)
                if nu_a > lam_hi:
                    if best_closed is None or nu < best_closed:
                        best_closed = nu
                elif not (nu_a < lam_lo):
                    raise ValueError(f"Transverse threshold {nu} intersects BIC enclosure")
    else:
        raise ValueError(f"Invalid dimension {d}")
    if best_closed is None:
        raise ValueError("Failed to find closed transverse threshold")
    return best_closed


def _robin_secular_b(parity, xi):
    half_pi = arb.pi() / 2
    if parity == "+":
        return xi * (half_pi * xi).tan()
    return -xi * (half_pi * xi).cot()


def _robin_1d_eig_pi2_b(parity, beta, mode_idx):
    if parity not in ("+", "-") or mode_idx not in (0, 1):
        raise ValueError("Invalid Robin 1D specification")
    if not (beta >= arb(0)):
        raise ValueError("Negative Robin parameter")
    b0 = (2 * mode_idx) if parity == "+" else (2 * mode_idx + 1)
    if beta == arb(0):
        return arb(b0 * b0)
    lo = arb(b0) + arb("1e-20")
    hi = arb(b0 + 1) - arb("1e-20")
    for _ in range(120):
        mid = arb((lo.mid() + hi.mid()) / 2)
        val = _robin_secular_b(parity, mid)
        if val < beta:
            lo = mid
        elif val > beta:
            hi = mid
        else:
            break
    if not (_robin_secular_b(parity, lo) <= beta):
        raise ValueError(f"Robin lower secular check failed for parity={parity} mode={mode_idx}")
    if not (_robin_secular_b(parity, hi) >= beta):
        raise ValueError(f"Robin upper secular check failed for parity={parity} mode={mode_idx}")
    return arb.union(lo, hi) ** 2


def verify_all_excl_b(excl_claims, bic_bounds, cr_3d_mmm_lb1):
    if len(excl_claims) != 7:
        raise ValueError(f"Expected 7 excl claims, got {len(excl_claims)}")
    if "3d_t2g" not in bic_bounds or not (cr_3d_mmm_lb1 > bic_bounds["3d_t2g"][1]):
        raise RuntimeError("3d_mmm_lb1 does not exclude --- at 3d_t2g")
    pi = arb.pi()
    for tag, exp_target, exp_sector in EXCL_REQUIRED:
        if tag not in excl_claims:
            raise ValueError(f"Missing required excl claim {tag}")
        ex = excl_claims[tag]
        if ex["target_bic"] != exp_target or ex["sector"] != exp_sector:
            raise ValueError(f"Excl target/sector mismatch on {tag}")
        lam_lo, lam_hi = bic_bounds[exp_target]
        sector = ex["sector"]
        d = len(sector)
        betas = ex["betas"]
        trial_k = ex["trial_k"]

        for j in range(d):
            nu_cl = _arm_closed_threshold_pi2_b(sector, j, lam_lo, lam_hi)
            if betas[j] > arb(0):
                if not (betas[j] ** 2 < arb(nu_cl) - lam_hi):
                    raise RuntimeError(f"EXCL_B {tag} arm {j} beta^2 >= nu_closed - lam_hi")

        th1 = [_robin_1d_eig_pi2_b(sector[j], betas[j], 0) for j in range(d)]
        th2 = [_robin_1d_eig_pi2_b(sector[j], betas[j], 1) for j in range(d)]
        for j in range(d):
            if not (th1[j] < th2[j]):
                raise RuntimeError(f"EXCL_B {tag} 1D eigenvalue ordering failed")
        mu1 = sum(th1[1:], th1[0])
        mu2_cands = []
        for r in range(d):
            s_val = th2[r]
            for j in range(d):
                if j != r:
                    s_val = s_val + th1[j]
            mu2_cands.append(s_val)
        mu2 = min(mu2_cands, key=lambda x: x.lower())
        for cand in mu2_cands:
            if cand.lower() < mu2.lower():
                mu2 = cand
        if not (mu2 >= ex["mu2_lb_pi2"] and ex["mu2_lb_pi2"] > lam_hi):
            raise RuntimeError(f"EXCL_B {tag} mu2 lower bound check failed")

        nonzero_faces = []
        k_sum_sq = 0
        for j in range(d):
            kj = trial_k[j]
            k_sum_sq += kj * kj
            vanishes = (kj % 2 == 1) if sector[j] == "+" else (kj % 2 == 0)
            if not vanishes:
                nonzero_faces.append(j)
        if len(nonzero_faces) > 1:
            raise RuntimeError(f"EXCL_B {tag} trial nonzero on {len(nonzero_faces)} faces")
        rq = arb(k_sum_sq)
        if len(nonzero_faces) == 1:
            jf = nonzero_faces[0]
            nu_tr = k_sum_sq - trial_k[jf] * trial_k[jf]
            if not (arb(nu_tr) < lam_lo):
                raise RuntimeError(f"EXCL_B {tag} trial trace on face {jf} is not open")
            if betas[jf] > arb(0):
                rq = rq + (arb(4) * betas[jf]) / pi
        if not (rq <= ex["rq_ub_pi2"] and ex["rq_ub_pi2"] < lam_lo):
            raise RuntimeError(f"EXCL_B {tag} trial Rayleigh quotient check failed")

        margin_mu2 = mu2 - lam_hi
        print(
            f"EXCL_B {tag:16s} target={exp_target:6s} sec={sector:3s} "
            f"mu1_lo={fmt_arb_floor(mu1, 6)} mu2_lo={fmt_arb_floor(mu2, 6)} "
            f"> {fmt_arb_ceil(lam_hi, 6)} (m={fmt_arb_floor(margin_mu2, 6)}) "
            f"rq_hi={fmt_arb_ceil(rq, 6)} < {fmt_arb_floor(lam_lo, 6)}",
            flush=True,
        )


def check_enc_claims_b(nm, lb_a, ub_a, enc_claims):
    cl_lp, cl_up, cl_lr, cl_ur = enc_claims[nm]
    pi2 = arb.pi() ** 2
    if not (cl_lp <= lb_a and ub_a <= cl_up and cl_lr <= lb_a * pi2 and ub_a * pi2 <= cl_ur):
        raise RuntimeError(f"ENC_B claim mismatch on {nm}")


def main():
    if len(sys.argv) < 4:
        sys.exit("Usage: verify_b.py <witness_dir> <claims.tsv|--print-only> <ldl_b_bin> [only_enc_file|cr_only|excl_only]")
    wdir, claims_arg, ldl_bin = sys.argv[1], sys.argv[2], sys.argv[3]
    check_claims = claims_arg != "--print-only"
    cr_claims, enc_claims, excl_claims = load_claims(claims_arg) if check_claims else ({}, {}, {})
    if check_claims and (len(cr_claims) != 12 or len(enc_claims) != 6 or len(excl_claims) != 7):
        raise ValueError(
            f"Unexpected claim counts: cr={len(cr_claims)}, enc={len(enc_claims)}, excl={len(excl_claims)}"
        )

    if len(sys.argv) == 5 and sys.argv[4] == "excl_only":
        if not check_claims:
            raise ValueError("excl_only requires a claims file")
        bic_bounds = {k: (enc_claims[k][0], enc_claims[k][1]) for k in ("2d_b2", "3d_t2g", "3d_a2u")}
        verify_all_excl_b(excl_claims, bic_bounds, cr_claims["3d_mmm_lb1"][1])
        print("PASS_B excl_only (7/7 competing-sector exclusions verified in 169-bit flint.arb)")
        return

    with tempfile.TemporaryDirectory(prefix="wg_b_") as tmp:
        cr_res = verify_all_cr_b(os.path.join(wdir, "cr_perm.bin"), ldl_bin, tmp)
        if check_claims:
            for k, (exp_neg, cl_lb) in cr_claims.items():
                got_neg, got_lb = cr_res[k]
                if got_neg != exp_neg or not (got_lb >= cl_lb):
                    raise RuntimeError(f"CR_B claim mismatch on {k}")

        if len(sys.argv) == 5:
            single = sys.argv[4]
            if single == "cr_only":
                print("PASS_B cr_only")
                return
            w = load_enc_file(single)
            exp_rho = [1.0, 4.0, 2.0, 5.0, 8.0]
            lb1_tag = ["2d_pp_lb1", "2d_mm_lb1", "3d_ppp_lb1", "3d_pmm_lb1", "3d_mmm_lb1"]
            if w["rho_pi2"] != exp_rho[w["case_id"]]:
                raise ValueError("rho_pi2 mismatch")
            if not (arb(w["lam_rough_pi2"]) <= cr_res[lb1_tag[w["case_id"]]][1]):
                raise ValueError("lam_rough not certified by CR")
            if w["dim"] == 2:
                ref2 = build_ref_2d_exact_arb(w["p"], 12)
                lb_a, ub_a, div_h, rem_h = verify_2d_enc_b(w, ref2)
            else:
                ref3 = build_ref_3d_exact_arb(w["p"], 13)
                lb_a, ub_a, div_h, rem_h = verify_3d_enc_b(w, ref3, n1d_arm=13, rho_ell_val=4.5)
            names = ["2d_a1", "2d_b2", "3d_a1g", "3d_t2g", "3d_a2u"]
            nm = names[w["case_id"]]
            if check_claims:
                check_enc_claims_b(nm, lb_a, ub_a, enc_claims)
            print(f"PASS_B single {nm} [{fmt_arb_floor(lb_a, 10)}, {fmt_arb_ceil(ub_a, 10)}]*pi^2")
            return

        ref2 = build_ref_2d_exact_arb(4, 12)
        ref3 = build_ref_3d_exact_arb(4, 13)
        cases = [
            ("2d_a1", "enc_2d_a1.bin", 2),
            ("2d_b2", "enc_2d_b2.bin", 2),
            ("3d_a1g", "enc_3d_a1g.bin", 3),
            ("3d_t2g", "enc_3d_t2g.bin", 3),
            ("3d_a2u", "enc_3d_a2u.bin", 3),
        ]
        exp_rho = [1.0, 4.0, 2.0, 5.0, 8.0]
        lb1_tag = ["2d_pp_lb1", "2d_mm_lb1", "3d_ppp_lb1", "3d_pmm_lb1", "3d_mmm_lb1"]
        pi2 = arb.pi() ** 2
        b2_bounds = None
        bic_bounds = {}
        for idx, (nm, fn, dim) in enumerate(cases):
            w = load_enc_file(os.path.join(wdir, fn))
            if not (w["dim"] == dim and w["case_id"] == idx and w["rho_pi2"] == exp_rho[idx]):
                raise ValueError(f"Header mismatch on {nm}")
            if not (arb(w["lam_rough_pi2"]) <= cr_res[lb1_tag[idx]][1]):
                raise ValueError(f"lam_rough not certified on {nm}")
            if dim == 2:
                lb_a, ub_a, div_h, rem_h = verify_2d_enc_b(w, ref2)
            else:
                lb_a, ub_a, div_h, rem_h = verify_3d_enc_b(w, ref3, n1d_arm=13, rho_ell_val=4.5)
            if idx == 1:
                b2_bounds = (lb_a, ub_a)
            raw_l, raw_u = lb_a * pi2, ub_a * pi2
            rel_w = (ub_a - lb_a) / ub_a
            print(
                f"ENC_B {nm:6s} pi2=[{fmt_arb_floor(lb_a, 10)}, {fmt_arb_ceil(ub_a, 10)}] "
                f"raw=[{fmt_arb_floor(raw_l, 8)}, {fmt_arb_ceil(raw_u, 8)}] "
                f"rel_w={fmt_arb_ceil_sci(rel_w, 3)} div={fmt_arb_ceil_sci(div_h, 2)} rem_a0={fmt_arb_ceil_sci(rem_h, 2)}",
                flush=True,
            )
            if check_claims:
                check_enc_claims_b(nm, lb_a, ub_a, enc_claims)
                if nm in BIC_CLAIM_KEYS:
                    cl_lp, cl_up = enc_claims[nm][0], enc_claims[nm][1]
                    bic_bounds[nm] = (
                        cl_lp if cl_lp.lower() < lb_a.lower() else lb_a,
                        cl_up if cl_up.upper() > ub_a.upper() else ub_a,
                    )
            elif nm in BIC_CLAIM_KEYS:
                bic_bounds[nm] = (lb_a, ub_a)

        lb_l, ub_l = b2_bounds[0] / arb(4), b2_bounds[1] / arb(4)
        rl_l, ru_l = lb_l * pi2, ub_l * pi2
        print(
            f"LBEND_B      pi2=[{fmt_arb_floor(lb_l, 10)}, {fmt_arb_ceil(ub_l, 10)}] "
            f"raw=[{fmt_arb_floor(rl_l, 8)}, {fmt_arb_ceil(ru_l, 8)}]",
            flush=True,
        )
        if check_claims:
            check_enc_claims_b("2d_lbend", lb_l, ub_l, enc_claims)
            mmm_lb = cr_res["3d_mmm_lb1"][1]
            if cr_claims["3d_mmm_lb1"][1].lower() < mmm_lb.lower():
                mmm_lb = cr_claims["3d_mmm_lb1"][1]
            verify_all_excl_b(excl_claims, bic_bounds, mmm_lb)
        print("PASS_B all 12 CR checks + 5 enclosures + L-bend + 7 competing-sector exclusions verified in 169-bit flint.arb/acb")


if __name__ == "__main__":
    main()

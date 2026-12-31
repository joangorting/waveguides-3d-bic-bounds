"""Hostile fail-closed tamper suite across A, SA, B, SB, verify_b, Ball256, and guard."""

from concurrent.futures import ThreadPoolExecutor
import importlib.util
import json
import math
import os
from pathlib import Path
import shutil
import stat
import struct
import subprocess
import sys
import tempfile

import numpy as np

ROOT = Path(__file__).resolve().parent.parent


def fail(msg):
    raise RuntimeError(f"TAMPER ESCAPED (MUST FAIL CLOSED): {msg}")


def run_cmd(cmd, cwd=ROOT):
    return subprocess.run(cmd, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)


def expect_fail(cmd, label, expected_msg=None, cwd=ROOT):
    p = run_cmd(cmd, cwd=cwd)
    if p.returncode <= 0:
        fail(
            f"{label}: expected positive non-zero exit, got rc={p.returncode}! "
            f"stdout={p.stdout[:200]!r} stderr={p.stderr[:200]!r}"
        )
    if expected_msg is not None:
        combined = (p.stderr + p.stdout).decode(errors="replace")
        subs = (expected_msg,) if isinstance(expected_msg, str) else expected_msg
        if not any(sub in combined for sub in subs):
            fail(f"{label}: rc={p.returncode} missing expected {subs!r} in output={combined[:300]!r}")


def must_raise(fn, label, exc_type, msg_sub):
    subs = (msg_sub,) if isinstance(msg_sub, str) else msg_sub
    try:
        fn()
    except exc_type as e:
        s = str(e)
        if not any(sub in s for sub in subs):
            fail(f"{label}: raised {type(e).__name__}({s!r}), expected substring in {subs!r}")
        return
    except BaseException as e:
        fail(f"{label}: raised unexpected {type(e).__name__}({e!r}), expected {exc_type}")
    fail(f"{label}: did NOT raise {exc_type}")


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def parse_enc_raw(path):
    buf = bytearray(Path(path).read_bytes())
    pos = 8
    hdr = list(struct.unpack_from("<10i", buf, pos))
    dim, case_id, p, n, m, nv, nt, ndof_cg, dim_rt, M_tail = hdr
    pos += 40
    floats_off = pos
    pos += 32
    modes_off = pos
    pos += 12 * M_tail
    coords_off = pos
    pos += nv * dim * 8
    elems_off = pos
    pos += nt * (dim + 1) * 4
    arm_off = pos
    pos += nt
    ufe_off = pos
    pos += ndof_cg * 8
    ctail_off = pos
    pos += M_tail * 8
    qk_off = pos

    # Precompute the last element and local facet index that is an INTERIOR facet (shared by 2 elements)
    elems = np.frombuffer(buf, dtype="<i4", count=nt * (dim + 1), offset=elems_off).reshape(nt, dim + 1)
    if dim == 2:
        loc_facets = [(0, 1), (1, 2), (2, 0)]
        n_fdof = p + 1
    else:
        loc_facets = [(1, 2, 3), (0, 3, 2), (0, 1, 3), (0, 2, 1)]
        n_fdof = (p + 1) * (p + 2) // 2
    f_counts = {}
    for t in range(nt):
        for lf in loc_facets:
            key = tuple(sorted(int(elems[t, idx]) for idx in lf))
            f_counts[key] = f_counts.get(key, 0) + 1
    last_int_t, last_int_fi = -1, -1
    for t in range(nt - 1, -1, -1):
        for fi, lf in enumerate(loc_facets):
            key = tuple(sorted(int(elems[t, idx]) for idx in lf))
            if f_counts[key] == 2:
                last_int_t, last_int_fi = t, fi
                break
        if last_int_t >= 0:
            break
    if last_int_t < 0:
        raise RuntimeError(f"No interior facet found in {path}")

    return dict(
        buf=buf, hdr=hdr, dim=dim, case_id=case_id, p=p, n=n, m=m, nv=nv, nt=nt,
        ndof_cg=ndof_cg, dim_rt=dim_rt, M_tail=M_tail,
        floats_off=floats_off, modes_off=modes_off, coords_off=coords_off,
        elems_off=elems_off, arm_off=arm_off, ufe_off=ufe_off,
        ctail_off=ctail_off, qk_off=qk_off,
        last_int_t=last_int_t, last_int_fi=last_int_fi, n_fdof=n_fdof,
    )


def mutate_enc(info, kind):
    b = bytearray(info["buf"])
    dim, nt, dim_rt, ndof_cg = info["dim"], info["nt"], info["dim_rt"], info["ndof_cg"]
    if kind == "bad_magic":
        b[0:4] = b"XXXX"
    elif kind == "trunc_hdr":
        b = b[:24]
    elif kind == "trunc_end":
        b = b[:-8]
    elif kind == "pad_1":
        b.extend(b"\x00")
    elif kind == "pad_8":
        b.extend(b"\x00" * 8)
    elif kind == "bad_dim":
        struct.pack_into("<i", b, 8, 4)
    elif kind == "bad_case":
        struct.pack_into("<i", b, 12, 9)
    elif kind == "bad_p":
        struct.pack_into("<i", b, 16, 3)
    elif kind == "dup_mode":
        m0 = b[info["modes_off"] : info["modes_off"] + 12]
        b[info["modes_off"] + 12 : info["modes_off"] + 24] = m0
    elif kind == "mu_neg":
        struct.pack_into("<d", b, info["floats_off"] + 8, -1.0)
    elif kind == "mu_huge":
        struct.pack_into("<d", b, info["floats_off"] + 8, 999.0)
    elif kind == "rho_bad":
        struct.pack_into("<d", b, info["floats_off"] + 16, 99.0)
    elif kind == "lam_rough_high":
        struct.pack_into("<d", b, info["floats_off"] + 24, 9.99)
    elif kind == "L_bad":
        struct.pack_into("<d", b, info["floats_off"], 0.80)
    elif kind == "L_1ulp_short":
        # Exact 1-ULP below 3/4 while mesh cut stays at 5/4 (exact dyadic cut mismatch!)
        struct.pack_into("<d", b, info["floats_off"], float.fromhex("0x1.7ffffffffffffp-1"))
    elif kind == "coord_pert_1e12":
        x = struct.unpack_from("<d", b, info["coords_off"] + 8 * dim)[0]
        struct.pack_into("<d", b, info["coords_off"] + 8 * dim, x + 1e-12)
    elif kind == "coord_nan":
        struct.pack_into("<d", b, info["coords_off"], float("nan"))
    elif kind == "elem_swap":
        v0, v1 = struct.unpack_from("<2i", b, info["elems_off"])
        struct.pack_into("<2i", b, info["elems_off"], v1, v0)
    elif kind == "arm_flip":
        b[info["arm_off"]] = 1 if b[info["arm_off"]] == 0 else 0
    elif kind == "ufe_nan":
        struct.pack_into("<d", b, info["ufe_off"], float("nan"))
    elif kind == "ufe_inf":
        struct.pack_into("<d", b, info["ufe_off"] + 8, float("inf"))
    elif kind == "ctail_nan":
        struct.pack_into("<d", b, info["ctail_off"], float("nan"))
    elif kind == "qk_nan":
        struct.pack_into("<d", b, info["qk_off"], float("nan"))
    elif kind == "bc_dirichlet_1e15":
        u = np.frombuffer(b, dtype="<f8", count=ndof_cg, offset=info["ufe_off"])
        zeros = np.where(u == 0.0)[0]
        idx = int(zeros[-1])
        struct.pack_into("<d", b, info["ufe_off"] + 8 * idx, 1e-15)
    elif kind == "bc_dirichlet_1e6":
        u = np.frombuffer(b, dtype="<f8", count=ndof_cg, offset=info["ufe_off"])
        zeros = np.where(u == 0.0)[0]
        idx = int(zeros[0])
        struct.pack_into("<d", b, info["ufe_off"] + 8 * idx, 1e-6)
    elif kind == "q_jump_1e14":
        q0 = struct.unpack_from("<d", b, info["qk_off"])[0]
        struct.pack_into("<d", b, info["qk_off"], q0 + 1e-14)
    elif kind == "q_jump_1e6":
        q0 = struct.unpack_from("<d", b, info["qk_off"] + 8 * (dim_rt * (nt // 2)))[0]
        struct.pack_into("<d", b, info["qk_off"] + 8 * (dim_rt * (nt // 2)), q0 + 1e-6)
    elif kind == "q_jump_last":
        # Perturb an interior facet normal flux DOF on the last element carrying an interior facet
        off = info["qk_off"] + 8 * (dim_rt * info["last_int_t"] + info["last_int_fi"] * info["n_fdof"])
        q0 = struct.unpack_from("<d", b, off)[0]
        struct.pack_into("<d", b, off, q0 + 1e-12)
    elif kind == "ess_spec_viol":
        # Perturb the last strictly-interior scalar bubble DOF so a0/a1 >= rho while rho, BCs, and H(div) stay valid
        off = info["ufe_off"] + 8 * (ndof_cg - 1)
        struct.pack_into("<d", b, off, 1e3)
    elif kind == "ctail_pert_big":
        c0 = struct.unpack_from("<d", b, info["ctail_off"])[0]
        struct.pack_into("<d", b, info["ctail_off"], c0 + 0.5)
    elif kind == "m0_split":
        struct.pack_into("<3i", b, info["modes_off"] + 12, 2, 0, 0)
        c0 = struct.unpack_from("<d", b, info["ctail_off"])[0]
        struct.pack_into("<d", b, info["ctail_off"], c0 * (1.0 - 1e-8))
        struct.pack_into("<d", b, info["ctail_off"] + 8, c0 * 1e-8)
    elif kind == "bad_arm_2d":
        struct.pack_into("<i", b, info["modes_off"], 1)
    elif kind == "bad_arm_3d":
        struct.pack_into("<i", b, info["modes_off"], 2)
    elif kind == "unsorted_m1m2_a1g":
        struct.pack_into("<3i", b, info["modes_off"] + 12, 3, 2, 1)
    elif kind == "unsorted_m1m2_t2g_arm1":
        struct.pack_into("<3i", b, info["modes_off"] + 5 * 12, 1, 2, 1)
    else:
        raise ValueError(kind)
    return bytes(b)


def test_ball256_regressions(work):
    """Compiled unit regressions for Ball256 subnormal/underflow scaling & leggauss_256 under A and SA flags."""
    src = work / "ball256_reg.cpp"
    src.write_text(
        r"""#include "a/fp256.hpp"
#include <cstdio>
#include <limits>
#include <vector>

int main() {
    if (!wg::verify_fe_upward()) return 10;
    const double dmin = std::numeric_limits<double>::denorm_min();

    // 1. Outward power-of-two scaling never underflows positive powers to 0
    if (wg::pow2_up(-1074) != dmin) return 11;
    if (wg::pow2_up(-1075) != dmin) return 12;
    if (wg::pow2_up(-1138) != dmin) return 13;
    if (wg::pow2_up(-3603) != dmin) return 14;
    if (wg::pow2_up(-1022) != 0x1p-1022) return 15;

    // 2. Regression: x = 2^-500 + 2^-700; x^2 = 2^-1000 + 2^-1199 + 2^-1400
    // The 2^-1400 term lies beyond 256 bits and MUST produce a strictly positive radius >= denorm_min()
    wg::Ball256 x = wg::b256_add(wg::Ball256::from_double(0x1p-500), wg::Ball256::from_double(0x1p-700));
    wg::Ball256 x2 = wg::b256_mul(x, x);
    if (!(x2.rad > 0.0 && x2.rad >= dmin)) return 20;
    wg::Iv x2_iv = x2.to_iv();
    if (!x2_iv.valid() || !(x2_iv.lo() <= 0x1p-1000 && x2_iv.hi > 0x1p-1000)) return 21;

    // 3. Regression: Ball256::from_double(0x1p-1022).to_iv() MUST contain 2^-1022 exactly
    wg::Iv iv_min_norm = wg::Ball256::from_double(0x1p-1022).to_iv();
    if (!iv_min_norm.valid() || !(iv_min_norm.lo() <= 0x1p-1022 && iv_min_norm.hi >= 0x1p-1022)) return 30;
    if (!(iv_min_norm.lo() == 0x1p-1022 && iv_min_norm.hi == 0x1p-1022)) return 31;

    // 4. Subnormal and below-subnormal to_iv() outward hulls
    wg::Iv iv_sub = wg::Ball256::from_double(dmin).to_iv();
    if (!iv_sub.valid() || !(iv_sub.lo() <= dmin && iv_sub.hi >= dmin)) return 40;
    wg::Ball256 tiny = wg::b256_mul(wg::Ball256::from_double(0x1p-1000), wg::Ball256::from_double(0x1p-1000));
    wg::Iv iv_tiny = tiny.to_iv();
    if (!iv_tiny.valid() || !(iv_tiny.lo() <= 0.0 && iv_tiny.hi >= dmin)) return 41;

    // 5. Complete leggauss_256 root/weight verification on all used orders
    for (int n : {6, 7, 8, 12, 14}) {
        std::vector<wg::Ball256> xs, ws;
        if (!wg::leggauss_256(n, xs, ws)) return 50 + n;
    }

    if (std::fegetround() != FE_UPWARD) return 99;
    std::printf("PASS_BALL256_REG\n");
    return 0;
}
"""
    )
    common = ["-std=c++20", "-Wall", "-Wextra", "-Werror", "-fno-fast-math", "-ffp-contract=off", f"-I{ROOT}"]
    builds = [
        ("A_reg", common + ["-O3", "-ftrapv"]),
        (
            "SA_reg",
            common + ["-O1", "-g", "-fsanitize=address,undefined", "-fno-sanitize-recover=all", "-fno-omit-frame-pointer"],
        ),
    ]
    pos_count = 0
    for name, flags in builds:
        bin_path = work / name
        p_cc = run_cmd(["clang++"] + flags + [str(src), "-o", str(bin_path)])
        if p_cc.returncode != 0:
            fail(f"Ball256 regression compile ({name}) failed: {p_cc.stderr.decode(errors='replace')}")
        p_run = run_cmd([str(bin_path)])
        if p_run.returncode != 0 or b"PASS_BALL256_REG" not in p_run.stdout:
            fail(f"Ball256 regression run ({name}) failed: rc={p_run.returncode} out={p_run.stdout!r} err={p_run.stderr!r}")
        pos_count += 1
    return pos_count


def test_ldl_b_direct(scratch, vb, work):
    """Live fail-closed negative tests + positive controls against B and SB."""
    neg_count = 0
    pos_count = 0
    perm_data = (ROOT / "witness/cr_perm.bin").read_bytes()
    pos = 16
    recs = []
    for _ in range(12):
        tag = perm_data[pos : pos + 16].split(b"\x00", 1)[0].decode()
        par = perm_data[pos + 16 : pos + 20].split(b"\x00", 1)[0].decode()
        dim, n, exp_neg, pid, N, target_pi2, tau_cert = struct.unpack_from("<iiiiidd", perm_data, pos + 20)
        recs.append((tag, dim, par, n, exp_neg, pid, N, target_pi2, tau_cert))
        pos += 56
    (Np,) = struct.unpack_from("<i", perm_data, pos)
    perm0 = np.frombuffer(perm_data, dtype="<i4", count=Np, offset=pos + 4).copy()
    N, col_ptr, row_idx, a_val, m_val = vb.assemble_cr_upper_csc(2, 16, "++", perm0)
    nnz = len(row_idx)
    base_mat = work / "mat_2d.bin"
    with base_mat.open("wb") as f:
        f.write(struct.pack("<qq", N, nnz))
        f.write(col_ptr.astype("<i8").tobytes())
        f.write(row_idx.astype("<i4").tobytes())
        f.write(a_val.astype("<i8").tobytes())
        f.write(m_val.astype("<i8").tobytes())
    raw_mat = base_mat.read_bytes()
    tau0 = recs[0][8]
    tau0_hex = float(tau0).hex()

    # Positive sanity controls (exit 0)
    for bname in ("B", "SB"):
        p = run_cmd([str(scratch / bname), str(base_mat), tau0_hex, tau0_hex])
        if p.returncode != 0 or f"n_neg=1 n_pos={N - 1} " not in p.stdout.decode():
            fail(f"{bname} sanity failed: rc={p.returncode} out={p.stdout!r}")
        pos_count += 1

    mutations = []
    def add_mat(name, data, tlo=tau0_hex, thi=tau0_hex, msg=None):
        fp = work / f"m_{name}.bin"
        fp.write_bytes(data)
        mutations.append((name, [str(fp), tlo, thi], msg))

    add_mat("trunc_hdr", raw_mat[:8])
    add_mat("trunc_body", raw_mat[:-16])
    add_mat("pad_8", raw_mat + b"\x00" * 8)
    b = bytearray(raw_mat); struct.pack_into("<q", b, 0, 0); add_mat("n_zero", bytes(b))
    b = bytearray(raw_mat); struct.pack_into("<q", b, 0, -5); add_mat("n_neg", bytes(b))
    b = bytearray(raw_mat); struct.pack_into("<q", b, 0, 999999); add_mat("n_huge", bytes(b))
    b = bytearray(raw_mat); struct.pack_into("<q", b, 8, N - 1); add_mat("nnz_small", bytes(b))
    b = bytearray(raw_mat); struct.pack_into("<q", b, 8, 60000000); add_mat("nnz_huge", bytes(b))
    b = bytearray(raw_mat); struct.pack_into("<q", b, 16, 1); add_mat("colptr0", bytes(b))
    b = bytearray(raw_mat); struct.pack_into("<q", b, 16 + 80, 0); add_mat("colptr_dec", bytes(b))
    b = bytearray(raw_mat); struct.pack_into("<q", b, 16 + 8 * N, nnz - 1); add_mat("colptr_end", bytes(b))
    row_off = 16 + 8 * (N + 1)
    b = bytearray(raw_mat); struct.pack_into("<i", b, row_off, -1); add_mat("row_neg", bytes(b))
    b = bytearray(raw_mat); struct.pack_into("<i", b, row_off, N); add_mat("row_oob", bytes(b))
    b = bytearray(raw_mat); struct.pack_into("<i", b, row_off, 1); add_mat("row_gt_col", bytes(b))
    a_off = row_off + 4 * nnz
    m_off = a_off + 8 * nnz
    b = bytearray(raw_mat)
    struct.pack_into("<q", b, a_off, 0)
    struct.pack_into("<q", b, m_off, 0)
    add_mat("zero_pivot", bytes(b), msg="pivot contains zero")
    mutations.append(("bad_argc", [str(base_mat), tau0_hex], "Usage:"))
    mutations.append(("missing_file", [str(work / "nope.bin"), tau0_hex, tau0_hex], "fopen"))
    mutations.append(("tau_swapped", [str(base_mat), float(tau0 + 1.0).hex(), tau0_hex], None))
    mutations.append(("tau_nan", [str(base_mat), "nan", tau0_hex], None))
    mutations.append(("tau_inf", [str(base_mat), tau0_hex, "inf"], None))
    mutations.append(("tau_garbage", [str(base_mat), "0x1.0p0junk", tau0_hex], None))
    mutations.append(("tau_huge_interval", [str(base_mat), "0.0", "100.0"], "pivot contains zero"))

    for bname in ("B", "SB"):
        for name, args, msg in mutations:
            expect_fail([str(scratch / bname)] + args, f"{bname}:{name}", expected_msg=msg)
            neg_count += 1
        p = run_cmd([str(scratch / bname), str(base_mat), float(tau0 * 0.25).hex(), float(tau0 * 0.25).hex()])
        if p.returncode != 0 or "n_neg=0 " not in p.stdout.decode():
            fail(f"{bname}:tau_shift_low unexpected out={p.stdout!r}")
        pos_count += 1
        p = run_cmd([str(scratch / bname), str(base_mat), float(tau0 * 2.5).hex(), float(tau0 * 2.5).hex()])
        if p.returncode != 0 or "n_neg=1 " in p.stdout.decode():
            fail(f"{bname}:tau_shift_high returned n_neg=1")
        pos_count += 1
    return neg_count, pos_count


def test_cr_perm_a_sa(scratch, vb, work):
    """Live hostile tests against A, SA, and Verifier B on cr_perm.bin & claims.tsv."""
    count = 0
    raw = (ROOT / "witness/cr_perm.bin").read_bytes()
    claims_raw = (ROOT / "data/claims.tsv").read_text()
    perm0_off = 16 + 12 * 56

    cases = []
    def add_cr(name, data, claims_text=None, a_msg="FAIL:"):
        d = work / f"cr_{name}"
        d.mkdir(exist_ok=True)
        (d / "cr_perm.bin").write_bytes(data)
        cpath = str(ROOT / "data/claims.tsv")
        if claims_text is not None:
            cf = d / "claims.tsv"
            cf.write_text(claims_text)
            cpath = str(cf)
        cases.append((name, str(d), cpath, a_msg))

    b = bytearray(raw); b[0:4] = b"NOPE"; add_cr("bad_magic", bytes(b))
    add_cr("trunc_4", raw[:4])
    add_cr("trunc_12", raw[:12])
    add_cr("trunc_100", raw[:100])
    add_cr("trunc_end", raw[:-4])
    add_cr("pad_1", raw + b"\x00")
    add_cr("pad_4", raw + b"\x00" * 4)
    b = bytearray(raw); struct.pack_into("<i", b, 8, 11); add_cr("nrec_11", bytes(b))
    b = bytearray(raw); struct.pack_into("<i", b, 8, 13); add_cr("nrec_13", bytes(b))
    b = bytearray(raw); struct.pack_into("<i", b, 8, 0); add_cr("nrec_0", bytes(b))
    b = bytearray(raw); struct.pack_into("<i", b, 12, 0); add_cr("nperm_0", bytes(b))
    b = bytearray(raw); struct.pack_into("<i", b, 36, 4); add_cr("rec0_dim4", bytes(b), a_msg="CR schema mismatch")
    b = bytearray(raw); struct.pack_into("<i", b, 44, 0); add_cr("rec0_expneg0", bytes(b), a_msg="CR schema mismatch")
    b = bytearray(raw); struct.pack_into("<i", b, 44, 2); add_cr("rec0_expneg2", bytes(b), a_msg="CR schema mismatch")
    b = bytearray(raw); struct.pack_into("<i", b, 48, 99); add_cr("rec0_badpid", bytes(b))
    b = bytearray(raw); struct.pack_into("<i", b, 52, 999); add_cr("rec0_badN", bytes(b))
    b = bytearray(raw); struct.pack_into("<d", b, 56, 2.0); add_cr("rec0_target_high", bytes(b), a_msg="CR schema mismatch")
    b = bytearray(raw); struct.pack_into("<d", b, 64, -0.01); add_cr("rec0_tau_neg", bytes(b))
    b = bytearray(raw); struct.pack_into("<d", b, 64, 0.0); add_cr("rec0_tau_zero", bytes(b))
    b = bytearray(raw); struct.pack_into("<d", b, 64, float("nan")); add_cr("rec0_tau_nan", bytes(b))
    b = bytearray(raw); struct.pack_into("<d", b, 64, float("inf")); add_cr("rec0_tau_inf", bytes(b))
    tau0 = struct.unpack_from("<d", raw, 64)[0]
    b = bytearray(raw); struct.pack_into("<d", b, 64, tau0 * 0.5); add_cr("rec0_tau_low", bytes(b), a_msg="CR LB")
    b = bytearray(raw); struct.pack_into("<d", b, 64, tau0 * 2.5); add_cr("rec0_tau_high", bytes(b), a_msg="inertia mismatch")
    b = bytearray(raw)
    p0 = struct.unpack_from("<i", b, perm0_off + 4)[0]
    struct.pack_into("<i", b, perm0_off + 8, p0)
    add_cr("perm0_dup", bytes(b))
    b = bytearray(raw); struct.pack_into("<i", b, perm0_off + 4, -1); add_cr("perm0_neg", bytes(b))
    b = bytearray(raw); struct.pack_into("<i", b, perm0_off + 4, 99999); add_cr("perm0_oob", bytes(b))
    # CR schema binding: swap 2d_pp_cnt payload with 2d_mm_cnt payload while keeping tag 2d_pp_cnt
    b = bytearray(raw)
    b[16 + 16 : 16 + 56] = raw[16 + 2 * 56 + 16 : 16 + 2 * 56 + 56]
    add_cr("rec0_swap_mm_keep_tag", bytes(b), a_msg="CR schema mismatch")
    # CR schema binding: share pid=0 across mismatched (dim, n, par) on 2d_mm_cnt
    b = bytearray(raw)
    struct.pack_into("<i", b, 16 + 2 * 56 + 48 - 16, 0)
    add_cr("rec2_pid_mismatch", bytes(b), a_msg="shared across mismatched")
    # CR schema binding: unknown tag and duplicate tag
    b = bytearray(raw); b[16 : 25] = b"2d_xx_cnt"; add_cr("rec0_bad_tag", bytes(b), a_msg="unexpected or duplicate CR tag")
    b = bytearray(raw); b[16 + 56 : 16 + 56 + 16] = b[16 : 32]; add_cr("rec1_dup_tag", bytes(b), a_msg="unexpected or duplicate CR tag")
    # Claims.tsv parser hardening (including duplicate key prepend!)
    add_cr("claims_bad_kind", raw, claims_raw + "bogus foo 1 2\n", a_msg="cannot parse claims")
    add_cr("claims_missing_row", raw, claims_raw.replace("cr\t2d_pp_cnt\t1\t1.256323\n", "", 1), a_msg="expected 12 CR")
    add_cr("claims_dup_cr_prepend", raw, "cr\t2d_pp_cnt\t0\t999.999999\n" + claims_raw, a_msg="duplicate claim key")
    add_cr("claims_missing_file", raw, a_msg="cannot parse claims")

    for bname in ("A", "SA"):
        for name, d, cpath, a_msg in cases:
            if name == "claims_missing_file":
                cpath = str(work / "no_claims.tsv")
            expect_fail([str(scratch / bname), d, cpath, "cr_only"], f"{bname}:cr:{name}", expected_msg=a_msg)
            count += 1

    # Direct Verifier B CR schema & permutation fail-closed checks with exact exception & message assertions
    b_cr_cases = [
        ("rec0_swap_mm_keep_tag", ValueError, "CR schema mismatch"),
        ("rec2_pid_mismatch", ValueError, "shared across mismatched"),
        ("rec0_bad_tag", ValueError, "Unexpected or duplicate CR tag"),
        ("rec1_dup_tag", ValueError, "Unexpected or duplicate CR tag"),
        ("bad_magic", ValueError, "Bad cr_perm.bin magic"),
        ("trunc_end", ValueError, "Invalid permutation size"),
        ("pad_1", ValueError, "Trailing bytes"),
        ("nrec_11", ValueError, "Invalid CR header counts"),
        ("rec0_dim4", ValueError, "CR schema mismatch"),
        ("rec0_expneg0", ValueError, "CR schema mismatch"),
        ("rec0_target_high", ValueError, "CR schema mismatch"),
        ("rec0_tau_low", RuntimeError, "CR arb LB"),
        ("rec0_tau_high", RuntimeError, "B-LDL inertia mismatch"),
        ("perm0_dup", ValueError, "Permutation is not a bijection"),
    ]
    case_map = {name: (d, cpath) for name, d, cpath, _ in cases}
    for name, exc_t, sub in b_cr_cases:
        d, _ = case_map[name]
        def run_bcr(cr_dir=d):
            with tempfile.TemporaryDirectory(prefix="wg_bcr_") as bt:
                vb.verify_all_cr_b(str(Path(cr_dir) / "cr_perm.bin"), str(scratch / "B"), bt)
        must_raise(run_bcr, f"verify_b:cr:{name}", exc_t, sub)
        count += 1

    # Live Verifier B subprocess checks for swapped CR payload and duplicate CR claim prepend
    for name, msg in [
        ("rec0_swap_mm_keep_tag", "CR schema mismatch"),
        ("claims_dup_cr_prepend", "Duplicate claim key"),
    ]:
        d_c, c_c = case_map[name]
        expect_fail(
            [sys.executable, "-B", str(ROOT / "b/verify_b.py"), d_c, c_c, str(scratch / "B"), "cr_only"],
            f"verify_b_sub:{name}",
            expected_msg=msg,
        )
        count += 1
    return count


def test_enc_verify_b(scratch, vb, work):
    """Live hostile enclosure & claim tests + 2D/3D positive controls through Verifier B (169-bit flint.arb/acb)."""
    from flint import arb
    count = 0
    pos_count = 0
    ref2 = vb.build_ref_2d_exact_arb(4, 12)
    ref3 = vb.build_ref_3d_exact_arb(4, 13)
    cr_claims, enc_claims, _excl_claims = vb.load_claims(str(ROOT / "data/claims.tsv"))

    # Positive controls for verify_b (unmodified 2D AND 3D witnesses, confirming mp.Pool pickling & claim containment!)
    w_pos2 = vb.load_enc_file(str(ROOT / "witness/enc_2d_a1.bin"))
    lb2, ub2, _, _ = vb.verify_2d_enc_b(w_pos2, ref2)
    vb.check_enc_claims_b("2d_a1", lb2, ub2, enc_claims)
    pos_count += 1

    w_pos3 = vb.load_enc_file(str(ROOT / "witness/enc_3d_a1g.bin"))
    lb3, ub3, _, _ = vb.verify_3d_enc_b(w_pos3, ref3, n1d_arm=13, rho_ell_val=4.5)
    vb.check_enc_claims_b("3d_a1g", lb3, ub3, enc_claims)
    pos_count += 1

    files = [
        ("2d_a1", "witness/enc_2d_a1.bin", 2),
        ("2d_b2", "witness/enc_2d_b2.bin", 2),
        ("3d_a1g", "witness/enc_3d_a1g.bin", 3),
        ("3d_t2g", "witness/enc_3d_t2g.bin", 3),
        ("3d_a2u", "witness/enc_3d_a2u.bin", 3),
    ]
    infos = {nm: (parse_enc_raw(ROOT / rel), dim) for nm, rel, dim in files}

    expected_enc_err = {
        "bad_magic": (ValueError, "Bad WG3DENC1 magic"),
        "trunc_hdr": (ValueError, "Truncated enc header"),
        "trunc_end": (ValueError, "Invalid enc buffer length"),
        "pad_1": (ValueError, "Invalid enc buffer length"),
        "dup_mode": (ValueError, "Duplicate tail modes"),
        "coord_nan": (ValueError, "Non-finite float"),
        "ufe_nan": (ValueError, "Non-finite float"),
        "ufe_inf": (ValueError, "Non-finite float"),
        "ctail_nan": (ValueError, "Non-finite float"),
        "qk_nan": (ValueError, "Non-finite float"),
        "coord_pert_1e12": (ValueError, "grid/cut exact check failed"),
        "elem_swap": (ValueError, ("topology mismatch", "mesh partition mismatch")),
        "arm_flip": (ValueError, ("topology mismatch", "mesh partition mismatch")),
        "L_bad": (ValueError, "grid/cut exact check failed"),
        "L_1ulp_short": (ValueError, "grid/cut exact check failed"),
        "bc_dirichlet_1e15": (ValueError, "Dirichlet BC violation"),
        "bc_dirichlet_1e6": (ValueError, "Dirichlet BC violation"),
        "q_jump_1e14": (ValueError, ("Neumann/cut flux non-zero", "H(div) normal jump non-zero")),
        "q_jump_1e6": (ValueError, ("Neumann/cut flux non-zero", "H(div) normal jump non-zero")),
        "q_jump_last": (ValueError, "H(div) normal jump non-zero"),
        "mu_neg": (ValueError, "Invalid header float parameter"),
        "mu_huge": (ValueError, "nu <= mu"),
        "rho_bad": (ValueError, "rho_pi2 mismatch"),
        "ess_spec_viol": (ValueError, "essential-spectrum validity failed"),
        "m0_split": (ValueError, "Invalid 2D tail mode"),
        "bad_arm_2d": (ValueError, "Invalid 2D tail mode"),
        "bad_arm_3d": (ValueError, "tail mode"),
        "unsorted_m1m2_a1g": (ValueError, "Invalid symmetrized 3D tail mode"),
        "unsorted_m1m2_t2g_arm1": (ValueError, "Invalid T2g 3D tail mode"),
    }

    muts_all = [
        "bad_magic", "trunc_hdr", "trunc_end", "pad_1", "dup_mode",
        "coord_nan", "ufe_nan", "ufe_inf", "ctail_nan", "qk_nan",
        "coord_pert_1e12", "elem_swap", "arm_flip", "L_bad", "L_1ulp_short",
        "bc_dirichlet_1e15", "bc_dirichlet_1e6",
        "q_jump_1e14", "q_jump_1e6", "q_jump_last",
        "mu_neg", "mu_huge", "rho_bad", "ess_spec_viol",
    ]
    for nm, (info, dim) in infos.items():
        mlist = muts_all if nm in ("2d_a1", "3d_a1g") else [
            "bad_magic", "trunc_end", "pad_1", "dup_mode", "coord_pert_1e12",
            "elem_swap", "arm_flip", "L_1ulp_short", "bc_dirichlet_1e15",
            "q_jump_1e14", "q_jump_last", "mu_huge",
        ]
        extra = []
        if nm == "2d_a1":
            extra = ["m0_split", "bad_arm_2d"]
        elif nm == "3d_a1g":
            extra = ["bad_arm_3d", "unsorted_m1m2_a1g"]
        elif nm == "3d_t2g":
            extra = ["bad_arm_3d", "unsorted_m1m2_t2g_arm1"]
        for mk in mlist + extra:
            fp = work / f"vb_{nm}_{mk}.bin"
            fp.write_bytes(mutate_enc(info, mk))
            def run_one(path=str(fp), d=dim):
                w = vb.load_enc_file(path)
                if d == 2:
                    vb.verify_2d_enc_b(w, ref2)
                else:
                    vb.verify_3d_enc_b(w, ref3, n1d_arm=13, rho_ell_val=4.5)
            exc_t, sub = expected_enc_err[mk]
            must_raise(run_one, f"verify_b:{nm}:{mk}", exc_t, sub)
            count += 1

    # 2. Verify c_tail perturbation widens enclosure OUTSIDE data/claims.tsv on 2d_a1
    fp = work / "vb_2d_a1_ctail_big.bin"
    fp.write_bytes(mutate_enc(infos["2d_a1"][0], "ctail_pert_big"))
    w = vb.load_enc_file(str(fp))
    lb_a, ub_a, _, _ = vb.verify_2d_enc_b(w, ref2)
    must_raise(lambda: vb.check_enc_claims_b("2d_a1", lb_a, ub_a, enc_claims), "verify_b:2d_a1:ctail_pert_big", RuntimeError, "ENC_B claim mismatch")
    count += 1

    # 3. Verify Verifier B's check_enc_claims_b rejects tightened claim endpoints (4 checks)
    cl_lp, cl_up, cl_lr, cl_ur = enc_claims["2d_a1"]
    for lbl, bad in [
        ("lb_pi2_tight", (cl_lp + arb("1e-8"), cl_up, cl_lr, cl_ur)),
        ("ub_pi2_tight", (cl_lp, cl_up - arb("1e-8"), cl_lr, cl_ur)),
        ("lb_raw_tight", (cl_lp, cl_up, cl_lr + arb("1e-6"), cl_ur)),
        ("ub_raw_tight", (cl_lp, cl_up, cl_lr, cl_ur - arb("1e-6"))),
    ]:
        must_raise(
            lambda b_cl=bad: vb.check_enc_claims_b("2d_a1", lb2, ub2, {"2d_a1": b_cl}),
            f"verify_b:claims:{lbl}",
            RuntimeError,
            "ENC_B claim mismatch",
        )
        count += 1

    # 3b. Live Verifier B subprocess tests for rho_bad, lam_rough_high, m0_split, L_1ulp_short, ess_spec_viol
    for mk, msg in [
        ("rho_bad", "rho_pi2 mismatch"),
        ("lam_rough_high", "lam_rough not certified"),
        ("m0_split", "Invalid 2D tail mode"),
        ("L_1ulp_short", "grid/cut exact check failed"),
        ("ess_spec_viol", "essential-spectrum validity failed"),
    ]:
        fp = work / f"vb_sub_2d_a1_{mk}.bin"
        fp.write_bytes(mutate_enc(infos["2d_a1"][0], mk))
        expect_fail(
            [sys.executable, "-B", str(ROOT / "b/verify_b.py"), str(ROOT / "witness"), str(ROOT / "data/claims.tsv"), str(scratch / "B"), str(fp)],
            f"verify_b_sub:2d_a1:{mk}",
            expected_msg=msg,
        )
        count += 1

    # 4. Bad claims.tsv parse checks (including duplicate claim prepend)
    claims_raw = (ROOT / "data/claims.tsv").read_text()
    for cname, txt, msg in [
        ("unknown_kind", "foo bar 1 2\n", "Unknown claim kind"),
        ("bad_int", "cr 2d_pp_cnt nope 1.0\n", "invalid literal"),
        ("missing_cols", "enc 2d_a1 0.65\n", "Malformed enc claim row"),
        ("dup_cr_prepend", "cr\t2d_pp_cnt\t0\t999.999999\n" + claims_raw, "Duplicate claim key"),
    ]:
        cf = work / f"bad_cl_{cname}.tsv"
        cf.write_text(txt)
        must_raise(lambda p=str(cf): vb.load_claims(p), f"verify_b:load_claims:{cname}", ValueError, msg)
        count += 1

    return count, pos_count


def test_enc_a_sa_parallel(scratch, work):
    """Live full-path enclosure + claims tampers on A and SA (4 parallel workers)."""
    info_2d = parse_enc_raw(ROOT / "witness/enc_2d_a1.bin")
    info_3d = parse_enc_raw(ROOT / "witness/enc_3d_a1g.bin")
    info_t2g = parse_enc_raw(ROOT / "witness/enc_3d_t2g.bin")
    claims_txt = (ROOT / "data/claims.tsv").read_text()

    jobs = []
    for tag, info, mk, msg in [
        ("2d_magic", info_2d, "bad_magic", "FAIL:"),
        ("2d_trunc", info_2d, "trunc_end", "FAIL:"),
        ("2d_pad", info_2d, "pad_8", "FAIL:"),
        ("2d_coord", info_2d, "coord_pert_1e12", "FAIL:"),
        ("2d_swap", info_2d, "elem_swap", "FAIL:"),
        ("2d_arm", info_2d, "arm_flip", "FAIL:"),
        ("2d_L_1ulp", info_2d, "L_1ulp_short", "exact cut/length mismatch"),
        ("2d_bc", info_2d, "bc_dirichlet_1e15", "Dirichlet BC violated"),
        ("2d_qjump", info_2d, "q_jump_1e14", ("Neumann/cut flux", "H(div) normal jump")),
        ("2d_dupmode", info_2d, "dup_mode", "FAIL:"),
        ("2d_rho", info_2d, "rho_bad", "FAIL:"),
        ("2d_lamrough", info_2d, "lam_rough_high", "not certified by CR"),
        ("2d_ess_spec", info_2d, "ess_spec_viol", "2D essential-spectrum validity failed"),
        ("2d_ctail", info_2d, "ctail_pert_big", "outside claims"),
        ("3d_bc", info_3d, "bc_dirichlet_1e15", "Dirichlet BC violated"),
        ("3d_qjump", info_3d, "q_jump_1e14", ("Neumann/cut flux", "H(div) normal jump")),
        ("3d_t2g_qjump_last", info_t2g, "q_jump_last", "3D H(div) normal jump"),
        ("3d_coord", info_3d, "coord_pert_1e12", "FAIL:"),
        ("3d_L_1ulp", info_3d, "L_1ulp_short", "exact cut/length mismatch"),
        ("3d_lamrough", info_3d, "lam_rough_high", "not certified by CR"),
        ("3d_ess_spec", info_3d, "ess_spec_viol", "3D essential-spectrum validity failed"),
        ("2d_m0_split", info_2d, "m0_split", "FAIL:"),
        ("2d_bad_arm", info_2d, "bad_arm_2d", "FAIL:"),
        ("3d_bad_arm", info_3d, "bad_arm_3d", "FAIL:"),
        ("3d_unsorted_a1g", info_3d, "unsorted_m1m2_a1g", "FAIL:"),
        ("3d_unsorted_t2g", info_t2g, "unsorted_m1m2_t2g_arm1", "FAIL:"),
    ]:
        fp = work / f"a_{tag}.bin"
        fp.write_bytes(mutate_enc(info, mk))
        jobs.append(("A", f"A:enc:{tag}", [str(scratch / "A"), str(ROOT / "witness"), str(ROOT / "data/claims.tsv"), str(fp)], msg))

    # Tightened / malformed claims.tsv checks on A
    for tag, new_txt, arg4, msg in [
        ("cr_tight", claims_txt.replace("1.256323", "1.256325", 1), "cr_only", "CR claim mismatch"),
        ("a1_lb_tight", claims_txt.replace("0.659606362", "0.659606370", 1), str(ROOT / "witness/enc_2d_a1.bin"), "outside claims"),
        ("a1_ub_tight", claims_txt.replace("0.659606378", "0.659606370", 1), str(ROOT / "witness/enc_2d_a1.bin"), "outside claims"),
        ("cr_extra", claims_txt + "cr\tghost_cr\t0\t1.0\n", "cr_only", "expected 12 CR"),
    ]:
        cf = work / f"cl_{tag}.tsv"
        cf.write_text(new_txt)
        jobs.append(("A", f"A:claims:{tag}", [str(scratch / "A"), str(ROOT / "witness"), str(cf), arg4], msg))

    # Key live enclosure tampers on fatal ASan/UBSan SA
    for tag, info, mk, msg in [
        ("sa_2d_bc", info_2d, "bc_dirichlet_1e15", "Dirichlet BC violated"),
        ("sa_2d_qjump", info_2d, "q_jump_1e14", ("Neumann/cut flux", "H(div) normal jump")),
        ("sa_2d_L_1ulp", info_2d, "L_1ulp_short", "exact cut/length mismatch"),
        ("sa_2d_ess_spec", info_2d, "ess_spec_viol", "2D essential-spectrum validity failed"),
        ("sa_3d_qjump", info_3d, "q_jump_1e14", ("Neumann/cut flux", "H(div) normal jump")),
        ("sa_3d_t2g_qjump_last", info_t2g, "q_jump_last", "3D H(div) normal jump"),
        ("sa_3d_coord", info_3d, "coord_pert_1e12", "FAIL:"),
        ("sa_2d_m0_split", info_2d, "m0_split", "FAIL:"),
        ("sa_3d_unsorted_a1g", info_3d, "unsorted_m1m2_a1g", "FAIL:"),
    ]:
        fp = work / f"{tag}.bin"
        fp.write_bytes(mutate_enc(info, mk))
        jobs.append(("SA", f"SA:enc:{tag}", [str(scratch / "SA"), str(ROOT / "witness"), str(ROOT / "data/claims.tsv"), str(fp)], msg))

    def run_job(item):
        _, label, cmd, msg = item
        expect_fail(cmd, label, expected_msg=msg)
        return 1

    with ThreadPoolExecutor(max_workers=4) as ex:
        return sum(ex.map(run_job, jobs))


def _make_writable_tree(root):
    for p in [root, *root.rglob("*")]:
        mode = p.lstat().st_mode
        if stat.S_ISDIR(mode):
            os.chmod(p, 0o755)
        elif stat.S_ISREG(mode):
            os.chmod(p, 0o755 if p.suffix == ".sh" else 0o644)


def test_guard_tampers(guard, work):
    """Live hostile tampers + positive controls against audit/guard.py."""
    count = 0
    pos_count = 0
    base = work / "rel_copy"
    shutil.copytree(ROOT, base, ignore=lambda d, names: [".git"] if Path(d) == ROOT and ".git" in names else [])
    _make_writable_tree(base)
    guard.inventory(base)
    pos_count += 1

    def must_fail_inv(label, setup_fn, restore_fn, msg_sub):
        nonlocal count
        setup_fn()
        try:
            must_raise(lambda: guard.inventory(base), f"guard:inventory:{label}", ValueError, msg_sub)
        finally:
            restore_fn()
        count += 1

    # 1. Foreign file, symlink, mutated manifest, bad modes
    f_for = base / "stray.txt"
    must_fail_inv("foreign_file", lambda: f_for.write_text("hi\n"), lambda: f_for.unlink(), "foreign:stray.txt")
    f_sym = base / "stray_link"
    must_fail_inv("symlink_entry", lambda: os.symlink("README.md", f_sym), lambda: f_sym.unlink(), "special:stray_link")
    m_orig = (base / "MANIFEST.sha256").read_bytes()
    must_fail_inv("mutated_manifest", lambda: (base / "MANIFEST.sha256").write_bytes(m_orig.replace(b"a", b"b", 1)), lambda: (base / "MANIFEST.sha256").write_bytes(m_orig), "manifest")
    must_fail_inv("bad_mode_txt", lambda: os.chmod(base / "README.md", 0o755), lambda: os.chmod(base / "README.md", 0o644), "mode:README.md")
    must_fail_inv("bad_mode_sh", lambda: os.chmod(base / "verify_all.sh", 0o644), lambda: os.chmod(base / "verify_all.sh", 0o755), "mode:verify_all.sh")

    # 2. Text hygiene, AST/C++ checks, duplicate claims, and complete doc parity
    def with_text_mut(label, rel, transform, msg_sub):
        nonlocal count
        p = base / rel
        orig = p.read_bytes()
        try:
            p.write_bytes(transform(orig))
            (base / "MANIFEST.sha256").write_bytes(guard.manifest(base))
            must_raise(lambda: guard.inventory(base), f"guard:{label}", ValueError, msg_sub)
        finally:
            p.write_bytes(orig)
            (base / "MANIFEST.sha256").write_bytes(m_orig)
        count += 1

    with_text_mut("no_trailing_nl", "README.md", lambda b: b[:-1], "text:README.md")
    with_text_mut("cr_byte", "README.md", lambda b: b + b"\r\n", "text:README.md")
    with_text_mut("nul_byte", "README.md", lambda b: b + b"\x00\n", "text:README.md")
    with_text_mut("users_path", "README.md", lambda b: b + b"/".join((b"", b"Users", b"foo\n")), "text:README.md")
    with_text_mut("ctrl_byte", "README.md", lambda b: b + b"\x07\n", "text:README.md")
    with_text_mut("py_assert", "b/verify_b.py", lambda b: b + b"\nassert True\n", "python-assert")
    with_text_mut("cpp_assert", "a/main.cpp", lambda b: b + b"\n// assert(1)\n", "cpp-assert")
    with_text_mut("dup_claim_row", "data/claims.tsv", lambda b: b"cr\t2d_pp_cnt\t0\t999.999999\n" + b, "dup-claim:2d_pp_cnt")
    with_text_mut("readme_claim_drift", "README.md", lambda b: b.replace(b"0.659606362", b"0.659606361"), "doc-enc-row:README.md:2d_a1")
    with_text_mut("readme_count_drift", "README.md", lambda b: b.replace(b"exact count **1** (`2d_pp_cnt`", b"exact count **2** (`2d_pp_cnt`"), "doc-cr-row:README.md:2d_pp_cnt")
    with_text_mut("readme_relw_drift", "README.md", lambda b: b.replace(b"`2.43e-08`", b"`2.44e-08`"), "doc-enc-row:README.md:2d_a1")
    with_text_mut("tex_claim_drift", "paper/main.tex", lambda b: b.replace(b"1.2801789", b"1.2801788"), "doc-enc-row:paper/main.tex:3d_a1g")
    with_text_mut("tex_relw_drift", "paper/main.tex", lambda b: b.replace(b"2.43\\times 10^{-8}", b"2.44\\times 10^{-8}"), "doc-enc-row:paper/main.tex:2d_a1")
    with_text_mut("witness_pin_drift", "witness/enc_2d_a1.bin", lambda b: b[:-1] + bytes([b[-1] ^ 1]), "pin:witness/enc_2d_a1.bin")
    with_text_mut("lake_packages", "lean/lake-manifest.json", lambda b: b.replace(b"[]", b'[{"name":"x"}]'), "packages")

    # 3. Lean formal checks: all 11 banned keywords + import + theorem + claim link
    for kw in ("axiom", "admit", "sorry", "native_decide", "unsafe", "partial", "opaque", "Classical", "Float", "Mathlib", "omega"):
        with_text_mut(f"lean_kw_{kw}", "lean/Waveguides.lean", lambda b, k=kw: b + f"-- {k}\n".encode(), "formal-banned")
    with_text_mut("lean_bad_import", "lean/Waveguides.lean", lambda b: b.replace(b"import Init", b"import Init\nimport Std"), "imports")
    with_text_mut("lean_missing_thm", "lean/Waveguides.lean", lambda b: b.replace(b"theorem oh_order_48", b"lemma oh_order_48"), "theorems")
    with_text_mut("lean_claim_drift", "lean/Waveguides.lean", lambda b: b.replace(b"659606362", b"659606361"), "lean-enc-link:2d_a1")
    with_text_mut("lean_cn_drift", "lean/Waveguides.lean", lambda b: b.replace(b"12634903 < 12900000", b"12634903 < 12900001"), "lean-cn-a1g")
    with_text_mut("readme_excl_drift", "README.md", lambda b: b.replace(b"`>= 6.892554`", b"`>= 6.892555`"), "doc-excl-row:README.md:3d_a2u_excl_ppp")
    with_text_mut("tex_excl_drift", "paper/main.tex", lambda b: b.replace(b"\\ge 8.839412", b"\\ge 8.839413"), "doc-excl-row:paper/main.tex:3d_a2u_excl_pmm")
    with_text_mut("lean_excl_drift", "lean/Waveguides.lean", lambda b: b.replace(b"6892554", b"6892555"), "lean-excl-link:3d_a2u_excl_ppp")
    with_text_mut("lean_t2g_mmm_drift", "lean/Waveguides.lean", lambda b: b.replace(b"4575266 < 5833582", b"4575266 < 5833583"), "lean-t2g-mmm")

    # 4. Lean pins checks
    lean_copy = work / "lean_pins"
    shutil.copytree(ROOT / "lean", lean_copy)
    _make_writable_tree(lean_copy)
    guard.pins(lean_copy)
    pos_count += 1
    for lbl, fname, transform, msg_sub in [
        ("bad_toolchain", "lean-toolchain", lambda s: "leanprover/lean4:v4.35.0\n", "version"),
        ("bad_nanoda_axiom", "nanoda.json", lambda s: s.replace('"Quot.sound"', '"Classical.choice"'), "allowed"),
        ("bad_tool_hash", "tools.tsv", lambda s: s.replace(s.splitlines()[0].split("\t")[2], "0" * 64), "binary:lean"),
    ]:
        p = lean_copy / fname
        orig = p.read_text()
        try:
            p.write_text(transform(orig))
            must_raise(lambda: guard.pins(lean_copy), f"guard:pins:{lbl}", ValueError, msg_sub)
        finally:
            p.write_text(orig)
        count += 1

    # 5. Lean export checks (forbidden axiom Classical.choice, Lean.ofReduceBool, missing/extra theorem)
    def make_export(axioms_list, thm_list):
        lines = []
        nid = 1
        wg_id = nid; nid += 1
        lines.append(json.dumps({"in": wg_id, "str": {"pre": 0, "str": "Waveguides"}}))
        for ax in axioms_list:
            parts = ax.split(".")
            pre = 0
            for part in parts:
                cur = nid; nid += 1
                lines.append(json.dumps({"in": cur, "str": {"pre": pre, "str": part}}))
                pre = cur
            lines.append(json.dumps({"axiom": {"name": pre}}))
        for th in thm_list:
            cur = nid; nid += 1
            lines.append(json.dumps({"in": cur, "str": {"pre": wg_id, "str": th}}))
            lines.append(json.dumps({"thm": {"name": cur}}))
        return "\n".join(lines) + "\n"

    ep = work / "exp_ok.ndjson"
    ep.write_text(make_export(["propext"], guard.TARGETS))
    guard.export(ep)
    pos_count += 1
    for lbl, axs, ths, msg_sub in [
        ("classical_choice", ["propext", "Classical.choice"], guard.TARGETS, "dependency:"),
        ("of_reduce_bool", ["propext", "Lean.ofReduceBool"], guard.TARGETS, "dependency:"),
        ("missing_theorem", ["propext"], guard.TARGETS[:-1], "coverage"),
        ("extra_theorem", ["propext"], guard.TARGETS + ["extra_thm"], "coverage"),
    ]:
        ep = work / f"exp_{lbl}.ndjson"
        ep.write_text(make_export(axs, ths))
        must_raise(lambda p=ep: guard.export(p), f"guard:export:{lbl}", ValueError, msg_sub)
        count += 1

    return count, pos_count



def test_excl_tampers(scratch, work):
    """Live hostile tampers + positive controls for the 7 competing-sector Robin exclusions."""
    claims_raw = (ROOT / "data/claims.tsv").read_text()
    edir = work / "excl_tampers"
    edir.mkdir(exist_ok=True)
    pos_count = 0

    for lbl, cmd, marker in [
        ("A:excl_pos", [str(scratch / "A"), str(ROOT / "witness"), str(ROOT / "data/claims.tsv"), "excl_only"], "PASS_A excl_only"),
        ("SA:excl_pos", [str(scratch / "SA"), str(ROOT / "witness"), str(ROOT / "data/claims.tsv"), "excl_only"], "PASS_A excl_only"),
        ("B:excl_pos", [sys.executable, "-B", str(ROOT / "b/verify_b.py"), str(ROOT / "witness"), str(ROOT / "data/claims.tsv"), str(scratch / "B"), "excl_only"], "PASS_B excl_only"),
    ]:
        r = run_cmd(cmd)
        if r.returncode != 0 or marker.encode() not in r.stdout:
            fail(f"{lbl} positive control failed (rc={r.returncode}): {r.stdout} {r.stderr}")
        pos_count += 1

    mutations = [
        ("over_beta_a2u_ppp", claims_raw.replace("1.77,1.77,1.77", "1.78,1.78,1.78")),
        ("over_beta_a2u_pmm", claims_raw.replace("1.06,0,2.47", "1.07,0,2.47")),
        ("neg_beta", claims_raw.replace("2d_b2_excl_pp\t2d_b2\t++\t0,0", "2d_b2_excl_pp\t2d_b2\t++\t-0.1,0")),
        ("inflated_mu2_a2u_ppp", claims_raw.replace("6.892554", "6.892600")),
        ("mu2_below_lam_hi", claims_raw.replace("2d_b2_excl_pp\t2d_b2\t++\t0,0\t1,1\t4.000000", "2d_b2_excl_pp\t2d_b2\t++\t0,0\t1,1\t3.700000")),
        ("deflated_rq", claims_raw.replace("9.256004\t6.000000", "9.256004\t5.999999")),
        ("rq_above_lam_lo", claims_raw.replace("8.839412\t6.000000", "8.839412\t6.900000")),
        ("trial_two_open_faces", claims_raw.replace("2d_b2_excl_mp\t2d_b2\t-+\t0,0\t1,1", "2d_b2_excl_mp\t2d_b2\t-+\t0,0\t1,2")),
        ("trial_closed_channel_trace", claims_raw.replace("3d_a2u_excl_pmm\t3d_a2u\t+--\t1.06,0,2.47\t1,1,2", "3d_a2u_excl_pmm\t3d_a2u\t+--\t1.06,0,2.47\t3,1,2")),
        ("missing_excl_row", "\n".join(ln for ln in claims_raw.splitlines() if not ln.startswith("excl\t3d_a2u_excl_pmm")) + "\n"),
        ("bad_3d_mmm_lb1", claims_raw.replace("cr\t3d_mmm_lb1\t0\t5.833582", "cr\t3d_mmm_lb1\t0\t4.500000")),
    ]
    count = 0
    for tag, mutated in mutations:
        if mutated == claims_raw:
            fail(f"excl tamper mutation {tag} was a no-op!")
        cf = edir / f"claims_{tag}.tsv"
        cf.write_text(mutated)
        for eng, cmd in [
            ("A", [str(scratch / "A"), str(ROOT / "witness"), str(cf), "excl_only"]),
            ("SA", [str(scratch / "SA"), str(ROOT / "witness"), str(cf), "excl_only"]),
            ("B", [sys.executable, "-B", str(ROOT / "b/verify_b.py"), str(ROOT / "witness"), str(cf), str(scratch / "B"), "excl_only"]),
        ]:
            expect_fail(cmd, f"{eng}:excl:{tag}")
            count += 1
    return count, pos_count


def main():
    if len(sys.argv) not in (2, 3) or (len(sys.argv) == 3 and sys.argv[2] != "--quick"):
        sys.exit("Usage: python3 -B audit/tamper.py <build_scratch_dir> [--quick]")
    scratch = Path(sys.argv[1]).resolve()
    quick = len(sys.argv) == 3 and sys.argv[2] == "--quick"
    vb = load_module("verify_b", ROOT / "b/verify_b.py")
    guard = load_module("guard", ROOT / "audit/guard.py")

    with tempfile.TemporaryDirectory(prefix="wg_tamper_") as td:
        work = Path(td)
        p0 = test_ball256_regressions(work)
        c6, p6 = test_excl_tampers(scratch, work)
        c5, p5 = test_guard_tampers(guard, work)
        if quick:
            neg_total = c5 + c6
            pos_total = p0 + p5 + p6
            print(
                f"PASS tamper suite (--quick): {neg_total}/{neg_total} hostile tampers failed closed + "
                f"{pos_total}/{pos_total} positive controls passed "
                f"(guard={c5}, excl={c6}; pos=Ball256:{p0}+guard:{p5}+excl:{p6})"
            )
            return
        c1, p1 = test_ldl_b_direct(scratch, vb, work)
        c2 = test_cr_perm_a_sa(scratch, vb, work)
        c3, p3 = test_enc_verify_b(scratch, vb, work)
        c4 = test_enc_a_sa_parallel(scratch, work)
        neg_total = c1 + c2 + c3 + c4 + c5 + c6
        pos_total = p0 + p1 + p3 + p5 + p6
        print(
            f"PASS tamper suite: {neg_total}/{neg_total} hostile tampers failed closed + "
            f"{pos_total}/{pos_total} positive controls passed "
            f"(B/SB={c1}, cr={c2}, verify_b={c3}, A/SA_enc={c4}, guard={c5}, excl={c6}; "
            f"pos=Ball256:{p0}+B/SB:{p1}+verify_b:{p3}+guard:{p5}+excl:{p6})"
        )


if __name__ == "__main__":
    main()

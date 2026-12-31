"""Closed inventory, theorem/export correspondence, claim parity, PDF check, and code hygiene."""

import ast
from decimal import Decimal
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import stat
import subprocess
import sys

FILES = set(
    """README.md SOURCE.md PRIOR_ART.md ARITHMETIC.md LICENSE CITATION.cff
verify_all.sh MANIFEST.sha256
a/main.cpp a/iv.hpp a/fp256.hpp a/build_ref_256.hpp a/cr_verify.hpp a/hdiv_verify.hpp a/excl_verify.hpp
b/ldl_b.cpp b/verify_b.py
data/claims.tsv
witness/cr_perm.bin witness/enc_2d_a1.bin witness/enc_2d_b2.bin
witness/enc_3d_a1g.bin witness/enc_3d_t2g.bin witness/enc_3d_a2u.bin
paper/main.tex paper/main.pdf
audit/guard.py audit/tamper.py audit/compile.sh audit/kernels.sh audit/paper.sh audit/pdf.swift
lean/Waveguides.lean lean/lean-toolchain lean/lakefile.toml lean/lake-manifest.json lean/tools.tsv lean/nanoda.json""".split()
)
DIRS = set("a b audit data lean paper witness".split())
TARGETS = """oh_order_48 oh_irrep_dim_squares t2g_cyclic_multiplicity_3 d4_order_8_and_irreps
cr_cauchy_schwarz_core cr_lower_bound_monotone kuhn_simplex_moment_exact
tail_lift_hermite_exact tail_flux_div_exact tail_flux_cut_matching
kato_temple_essential_spectrum quad_telescoping_3d
cert_cr_counts cert_enclosures_2d cert_enclosures_3d
core_2d_subspace_exclusion robin_arm_energy_lower_bound
full_space_multiplicity_accounting cert_exclusions_full_space""".split()

ENC_KEYS = frozenset({"2d_a1", "2d_b2", "3d_a1g", "3d_t2g", "3d_a2u"})
EXCL_SPECS = {
    "2d_b2_excl_pp": ("2d_b2", "++"),
    "2d_b2_excl_mp": ("2d_b2", "-+"),
    "3d_t2g_excl_ppp": ("3d_t2g", "+++"),
    "3d_t2g_excl_mpp": ("3d_t2g", "-++"),
    "3d_a2u_excl_ppp": ("3d_a2u", "+++"),
    "3d_a2u_excl_mpp": ("3d_a2u", "-++"),
    "3d_a2u_excl_pmm": ("3d_a2u", "+--"),
}

PINS = {
    "witness/cr_perm.bin": "98fe781e20d365a8879ef5421e0dca3fd0963d7f52bb20d22c431acda068f187",
    "witness/enc_2d_a1.bin": "f4bd6701089eefaef719ec585889bed1aea0675c314d5cfd3e20fca80315fa01",
    "witness/enc_2d_b2.bin": "5963733e50287f5374bb154ec4539b383d61dd46cc79c196999dddd174c246ad",
    "witness/enc_3d_a1g.bin": "b755346defa6dd86f3f88857cf0d2caf36bdea785101172069d6c10bddc8daf7",
    "witness/enc_3d_t2g.bin": "557621ab6b87724430ff58193c45ee0429d4bf0ea5de79e17b44141b89e1fc80",
    "witness/enc_3d_a2u.bin": "195c90421dcd00949dceac44054f98e9efb8979063d0cb54a7458a5dd845a9cb",
}

PDF_REQUIRED_PHRASES = (
    "AndersHoulberg",
    "AuthorandAI-UseDisclosure",
    "0009-0001-5943-3957",
    "anders@ainders.dk",
    "AindersMathLab,Copenhagen",
    "0.659606362",
    "0.659606378",
    "3.716481571",
    "3.716481718",
    "0.929120392",
    "0.929120430",
    "1.2801789",
    "1.2801833",
    "4.575072",
    "4.575266",
    "6.861057",
    "6.861243",
    "12.634859",
    "12.634903",
    "45.15415",
    "45.15607",
    "67.71592",
    "67.71776",
    "7.395958",
    "6.892554",
    "9.256004",
    "8.839412",
    "core_2d_subspace_exclusion",
    "10.1051/m2an/2023082",
    "10.1090/spmj/1444",
    "10.1016/j.jfa.2021.109071",
)


def need(ok, reason):
    if not ok:
        raise ValueError(reason)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def source(text):
    need(not any(isinstance(n, ast.Assert) for n in ast.walk(ast.parse(text))), "python-assert")


def cpp(text):
    need(not re.search(r"\b(?:static_)?assert\b", text), "cpp-assert")


def parse_claims(path):
    cr, enc, excl = {}, {}, {}
    for line in path.read_text().splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        parts = s.split()
        need(len(parts) >= 2, f"bad-claim-row:{line}")
        kind, key = parts[0], parts[1]
        need(key not in cr and key not in enc and key not in excl, f"dup-claim:{key}")
        if kind == "cr":
            need(len(parts) == 4, f"bad-cr-cols:{key}")
            neg = int(parts[2])
            lb = Decimal(parts[3])
            need(neg >= 0 and lb > 0, f"bad-cr-vals:{key}")
            cr[key] = (parts[2], parts[3])
        elif kind in ("enc", "lbend"):
            need(len(parts) == 6, f"bad-enc-cols:{key}")
            if kind == "lbend":
                need(key == "2d_lbend", f"bad-lbend-key:{key}")
            else:
                need(key in ENC_KEYS, f"bad-enc-key:{key}")
            lp, up, lr, ur = (Decimal(v) for v in parts[2:6])
            need(lp < up and lr < ur, f"bad-enc-order:{key}")
            enc[key] = tuple(parts[2:6])
        elif kind == "excl":
            need(len(parts) == 8, f"bad-excl-cols:{key}")
            need(key in EXCL_SPECS, f"bad-excl-key:{key}")
            target, sector, betas_s, tk_s, mu2_s, rq_s = parts[2:8]
            need((target, sector) == EXCL_SPECS[key], f"bad-excl-spec:{key}")
            dim = 2 if target == "2d_b2" else 3
            betas = betas_s.split(",")
            tks = tk_s.split(",")
            need(len(betas) == dim and len(tks) == dim, f"bad-excl-dim:{key}")
            for b in betas:
                need(Decimal(b) >= 0, f"bad-excl-beta:{key}")
            for k in tks:
                need(k.isdigit() and int(k) > 0, f"bad-excl-k:{key}")
            mu2_d, rq_d = Decimal(mu2_s), Decimal(rq_s)
            need(mu2_d > 0 and rq_d > 0 and rq_d < mu2_d, f"bad-excl-bounds:{key}")
            excl[key] = (target, sector, betas_s, tk_s, mu2_s, rq_s)
        else:
            raise ValueError(f"bad claim row: {line}")
    need(len(cr) == 12 and len(enc) == 6 and len(excl) == 7, "claim-counts")
    return cr, enc, excl


def digits_int(s):
    return str(int(s.replace(".", "")))


def scale_decimal_to_int(s, frac_digits):
    d = Decimal(s)
    scaled = d * (Decimal(10) ** frac_digits)
    need(scaled == int(scaled), f"scale-inexact:{s}")
    return str(int(scaled))


def rel_width_tokens(lb_s, ub_s):
    lb_d, ub_d = Decimal(lb_s), Decimal(ub_s)
    rw = float((ub_d - lb_d) / ub_d)
    sci = f"{rw:.2e}"  # e.g. 2.43e-08
    mant, exp_s = sci.split("e")
    exp_i = int(exp_s)
    return sci, rf"{mant}\times 10^{{{exp_i}}}"


def formal(text, claims_path):
    need(
        not re.search(
            r"\b(axiom|admit|sorry|native_decide|unsafe|partial|opaque|Classical|Float|Mathlib|omega)\b",
            text,
        ),
        "formal-banned",
    )
    need(re.findall("^import (.*)$", text, re.M) == ["Init"], "imports")
    need(re.findall(r"^theorem (\w+)", text, re.M) == TARGETS, "theorems")
    cr, enc, excl = parse_claims(claims_path)
    for key, (_neg, lb) in cr.items():
        need(f"crCheck {digits_int(lb)} " in text, f"lean-cr-link:{key}")
    for key in ("2d_a1", "2d_b2", "2d_lbend", "3d_a1g", "3d_t2g", "3d_a2u"):
        lb_p, ub_p, _lb_r, _ub_r = enc[key]
        need(f"encCheck {digits_int(lb_p)} {digits_int(ub_p)} " in text, f"lean-enc-link:{key}")
    need(f"{digits_int(enc['3d_a1g'][3])} < 12900000" in text, "lean-cn-a1g")
    need(f"{digits_int(enc['3d_t2g'][3])} < 4670000" in text, "lean-cn-t2g")
    for key, (target, _sector, _betas, _tk, mu2_s, rq_s) in excl.items():
        lb_p, ub_p, _lb_r, _ub_r = enc[target]
        frac = len(lb_p.split(".")[1])
        need(
            f"exclCheck {scale_decimal_to_int(rq_s, frac)} {digits_int(lb_p)} {digits_int(ub_p)} {scale_decimal_to_int(mu2_s, frac)}"
            in text,
            f"lean-excl-link:{key}",
        )
    need(f"{digits_int(enc['3d_t2g'][1])} < {digits_int(cr['3d_mmm_lb1'][1])}" in text, "lean-t2g-mmm")


def hygiene(base):
    found = set()
    for root, dirs, files in os.walk(base, followlinks=False):
        root_p = Path(root)
        if root_p == base and ".git" in dirs:
            if stat.S_ISDIR((root_p / ".git").lstat().st_mode):
                dirs.remove(".git")
        for name in dirs + files:
            path = root_p / name
            flags = path.lstat().st_mode
            rel = path.relative_to(base).as_posix()
            need(stat.S_ISDIR(flags) or stat.S_ISREG(flags), f"special:{rel}")
            need(rel in (DIRS if stat.S_ISDIR(flags) else FILES), f"foreign:{rel}")
            allowed = (0o755, 0o555) if stat.S_ISDIR(flags) or rel.endswith(".sh") else (0o644, 0o444)
            need(stat.S_IMODE(flags) in allowed, f"mode:{rel}")
            found.add(rel)
    return found


def manifest(base):
    return "".join(f"{sha(base / k)}  {k}\n" for k in sorted(FILES - {"MANIFEST.sha256"})).encode()


def check_doc_parity(base, cr, enc, excl):
    readme_lines = (base / "README.md").read_text().splitlines()
    tex_lines = (base / "paper/main.tex").read_text().splitlines()

    # Check complete keyed enclosure rows (4 endpoints + relative width together on the same line)
    for key, (lb_p, ub_p, lb_r, ub_r) in enc.items():
        rw_md, rw_tex = rel_width_tokens(lb_p, ub_p)
        need(
            any(
                f"[{lb_p}, {ub_p}]" in ln and f"[{lb_r}, {ub_r}]" in ln and f"`{rw_md}`" in ln
                for ln in readme_lines
            ),
            f"doc-enc-row:README.md:{key}",
        )
        need(
            any(
                f"[{lb_p},\\; {ub_p}]" in ln and f"[{lb_r},\\; {ub_r}]" in ln and rw_tex in ln
                for ln in tex_lines
            ),
            f"doc-enc-row:paper/main.tex:{key}",
        )

    # Check complete keyed CR rows (tag + exact count/inertia + lower bound together on the same line)
    for key, (neg_s, lb) in cr.items():
        neg = int(neg_s)
        if key.endswith("_cnt"):
            need(
                any(
                    f"`{key}`" in ln
                    and f"exact count **{neg}**" in ln
                    and f"\\mu_{neg + 1}^N \\ge {lb}" in ln
                    for ln in readme_lines
                ),
                f"doc-cr-row:README.md:{key}",
            )
        else:
            need(
                any(f"`{key}`" in ln and f"\\ge {lb}" in ln for ln in readme_lines),
                f"doc-cr-row:README.md:{key}",
            )
        tex_key = key.replace("_", "\\_")
        need(
            any(
                f"\\texttt{{{tex_key}}}" in ln
                and f"$({neg}, " in ln
                and f"\\ge {lb}" in ln
                for ln in tex_lines
            ),
            f"doc-cr-row:paper/main.tex:{key}",
        )

    # Check complete keyed exclusion rows (tag + target + sector + betas + trial_k + mu2_lb + rq_ub)
    for key, (target, sector, betas_s, tk_s, mu2_s, rq_s) in excl.items():
        need(
            any(
                f"`{key}`" in ln
                and f"`{target}`" in ln
                and f"`{sector}`" in ln
                and f"`{betas_s}`" in ln
                and f"`{tk_s}`" in ln
                and f"`>= {mu2_s}`" in ln
                and f"`<= {rq_s}`" in ln
                for ln in readme_lines
            ),
            f"doc-excl-row:README.md:{key}",
        )
        tex_key = key.replace("_", "\\_")
        tex_tgt = target.replace("_", "\\_")
        need(
            any(
                f"\\texttt{{{tex_key}}}" in ln
                and f"\\texttt{{{tex_tgt}}}" in ln
                and f"\\texttt{{{sector}}}" in ln
                and f"\\texttt{{{betas_s}}}" in ln
                and f"\\texttt{{{tk_s}}}" in ln
                and f"\\ge {mu2_s}" in ln
                and f"\\le {rq_s}" in ln
                for ln in tex_lines
            ),
            f"doc-excl-row:paper/main.tex:{key}",
        )


def check_pdf_text(pdf_path, render_dir=None):
    pdf_path = Path(pdf_path).resolve()
    need(pdf_path.is_file(), f"missing-pdf:{pdf_path}")
    pdftotext = shutil.which("pdftotext")
    swift = shutil.which("swift")
    checked = []

    if swift and render_dir is not None:
        r = subprocess.run(
            [swift, str(Path(__file__).resolve().parent / "pdf.swift"), str(pdf_path), str(render_dir)],
            capture_output=True,
            text=True,
        )
        if r.returncode != 0:
            raise ValueError(f"pdfkit-failed:{r.stderr.strip() or r.stdout.strip()}")
        print(r.stdout.strip())
        checked.append("PDFKit")

    if pdftotext:
        r = subprocess.run([pdftotext, "-layout", str(pdf_path), "-"], capture_output=True, text=True)
        if r.returncode != 0:
            raise ValueError(f"pdftotext-failed:{r.stderr.strip()}")
        pages = [pg for pg in r.stdout.split("\x0c") if pg.strip()]
        need(len(pages) == 11, f"pdftotext-pages:{len(pages)}")
        for idx, pg in enumerate(pages, 1):
            need(len(pg) > 2000, f"pdftotext-short-page:{idx}:{len(pg)}")
        compact = "".join(r.stdout.split())
        for phrase in PDF_REQUIRED_PHRASES:
            need(phrase in compact, f"pdftotext-missing:{phrase}")
        print(f"Poppler pdftotext -layout check passed for {len(pages)} pages")
        checked.append("pdftotext")

    need(len(checked) >= 1, "no-pdf-inspector")
    return checked


def inventory(base=Path(".")):
    need(hygiene(base) == FILES | DIRS, "inventory")
    expected = manifest(base)
    need((base / "MANIFEST.sha256").read_bytes() == expected, "manifest")
    for rel, pin in PINS.items():
        need(f"{pin}  {rel}\n".encode() in expected, f"pin:{rel}")
    for name in sorted(FILES):
        p = base / name
        if p.suffix in (".pdf", ".bin"):
            continue
        buf = p.read_bytes()
        need(
            buf.endswith(b"\n")
            and not any((b < 0x20 and b not in (9, 10)) or b == 0x7F for b in buf)
            and b"/".join((b"", b"Users", b"")) not in buf,
            f"text:{name}",
        )
        text = buf.decode()
        if p.suffix == ".py":
            source(text)
        if p.suffix in (".hpp", ".cpp"):
            cpp(text)
    formal((base / "lean/Waveguides.lean").read_text(), base / "data/claims.tsv")
    need(json.loads((base / "lean/lake-manifest.json").read_text())["packages"] == [], "packages")
    cr, enc, excl = parse_claims(base / "data/claims.tsv")
    check_doc_parity(base, cr, enc, excl)
    print("Inventory OK", len(FILES), "files", sha(base / "MANIFEST.sha256"))


def pins(base):
    for line, tool in zip(
        (base / "tools.tsv").read_text().splitlines(),
        ["lean", "lake", "leanchecker", "leanexport", "nanoda_bin", "con-ron"],
        strict=True,
    ):
        k, v, h = line.split("\t")
        path = shutil.which(tool)
        need(k == tool and v and path and sha(Path(path)) == h, f"binary:{tool}")
    need((base / "lean-toolchain").read_text() == "leanprover/lean4:v4.36.0\n", "version")
    need(
        json.loads((base / "nanoda.json").read_text())["permitted_axioms"]
        == ["propext", "Quot.sound"],
        "allowed",
    )


def export(path):
    names = {0: ""}
    axioms = set()
    thms = set()
    with path.open() as f:
        for line in f:
            obj = json.loads(line)
            if "in" in obj:
                part = obj.get("str", obj.get("num"))
                names[obj["in"]] = (
                    names[part["pre"]] + "." + str(part.get("str", part.get("i")))
                ).lstrip(".")
            if "axiom" in obj:
                axioms.add(names[obj["axiom"]["name"]])
            if "thm" in obj:
                thms.add(names[obj["thm"]["name"]])
    need(axioms <= {"propext", "Quot.sound"}, f"dependency:{sorted(axioms)}")
    need(
        {k for k in thms if k.startswith("Waveguides.") and "._proof_" not in k}
        == {"Waveguides." + k for k in TARGETS},
        "coverage",
    )
    print("Checked export of", len(TARGETS), "theorems. Axioms", sorted(axioms))


def main():
    if len(sys.argv) < 2:
        sys.exit("Usage: guard.py <inventory|pins|export|pdf> [args...]")
    cmd = sys.argv[1]
    if cmd == "inventory":
        inventory(Path(sys.argv[2]) if len(sys.argv) > 2 else Path("."))
    elif cmd == "pins":
        pins(Path(sys.argv[2]))
    elif cmd == "export":
        export(Path(sys.argv[2]))
    elif cmd == "pdf":
        render_dir = Path(sys.argv[3]) if len(sys.argv) > 3 else None
        check_pdf_text(Path(sys.argv[2]), render_dir)
    else:
        raise ValueError(f"unknown-cmd:{cmd}")


if __name__ == "__main__":
    main()

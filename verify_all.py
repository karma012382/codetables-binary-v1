#!/usr/bin/env python3
"""verify_all.py -- one-command independent verifier for the Binary v1.0 release (Python standard library only).
Run from the release root: python verify_all.py   (last line must read BAD = 0).

Checks:
  1. MASTER_CHECKSUMS.sha256 for every file in the archive.
  2. Plain ASCII text and no local filesystem paths in every file (including decompressed .gz).
  3. lp/verify_all_lp_bounds.py -> BAD = 0 (all binary even-weight LP and linear-only two-branch certificates).
  4. magma/verify_binary_mothers.m and lower_bounds/*.tsv:
     - All 204 binary mother matrices parsed, verified to have full rank k, zero_cols = 0, and systematic RREF.
     - All 1,549 Tier A derived recipes applied over GF(2) and verified for exact [n, k] and d propagation.
     - All 38 direct update codes verified against binary_update.tsv.
  5. Complete lower-bound vs. upper-bound pair consistency check across all (1,587 x 8,554) pairs (0 contradictions).
  6. quickcheck/lp_quickcheck.py -> BAD = 0 (6 representative exact rational binary LP certificates).
  7. quickcheck/magma_online_binary.m: size < 45,000 bytes, https://magma-maths.org/calc/ URL, and exact
     entry-for-entry match against magma/verify_binary_mothers.m.
  8. Synchronization of summary.json, README.md, CITATION.cff, and LICENSE.
"""
import contextlib, gzip, hashlib, io, json, os, re, runpy, sys

PATH_RE = re.compile(r"(?<![A-Za-z])[A-Za-z]:[\\/]|[\\/](Users|home)[\\/]")
MAT_RE = re.compile(
    r"// mother (\w+) \[(\d+), (\d+), (\d+)\][^\n]*\n"
    r"\1 := LinearCode\(Matrix\(F, (\d+), (\d+), \[([^\]]+)\]\)\);"
)


def rd(p):
    return open(p, encoding="ascii", errors="replace").read() if os.path.exists(p) else ""


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def all_files(root):
    out = []
    for d, dirs, fs in os.walk(root):
        if d == root and ".git" in dirs:
            dirs.remove(".git")
        for f in fs:
            out.append(os.path.relpath(os.path.join(d, f), root).replace("\\", "/"))
    return sorted(out)


def tsv(p):
    L = [x for x in rd(p).splitlines() if x]
    h = L[0].split("\t")
    return [dict(zip(h, x.split("\t"))) for x in L[1:]]


def run_script(path, args):
    buf = io.StringIO()
    old = sys.argv
    sys.argv = [path] + list(args)
    code = 0
    try:
        with contextlib.redirect_stdout(buf):
            runpy.run_path(path, run_name="__main__")
    except SystemExit as e:
        code = e.code or 0
    finally:
        sys.argv = old
    return code, [x for x in buf.getvalue().split("\n") if x]


def gf2_rank(rows):
    piv = {}
    for r in rows:
        while r:
            b = r.bit_length() - 1
            if b in piv:
                r ^= piv[b]
            else:
                piv[b] = r
                break
    return len(piv)


def apply_recipe(rows, n, ops):
    ops_list = [] if ops == "direct" else ops.split(";")
    rows = list(rows)
    dele = set()
    punc = 0
    for op in ops_list:
        if op.startswith("sh:"):
            c = int(op[3:])
            pv = next((r for r in rows if (r >> c) & 1), None)
            if pv is not None:
                rows = [r ^ pv if (r >> c) & 1 else r for r in rows if r is not pv]
            dele.add(c)
    for op in ops_list:
        if op.startswith("drop0:"):
            c = int(op[6:])
            if any((r >> c) & 1 for r in rows):
                raise ValueError("drop0 col not zero")
            dele.add(c)
        elif op.startswith("punc:"):
            dele.add(int(op[5:]))
            punc += 1
    keep = [c for c in range(n) if c not in dele]
    new = [sum(1 << i for i, c in enumerate(keep) if (r >> c) & 1) for r in rows]
    m = len(keep)
    ext = False
    for op in ops_list:
        if op.startswith("rep:"):
            c = keep.index(int(op[4:]))
            new = [r | (((r >> c) & 1) << m) for r in new]
            m += 1
        elif op == "ext":
            new = [r | ((r.bit_count() & 1) << m) for r in new]
            m += 1
            ext = True
    return new, m, punc, ext


def parse_mothers(m_txt, bad):
    mothers = {}
    for m in MAT_RE.finditer(m_txt):
        mid = m.group(1)
        n, k, d = int(m.group(2)), int(m.group(3)), int(m.group(4))
        rk, rn = int(m.group(5)), int(m.group(6))
        entries = [int(x) for x in m.group(7).split(",")]
        if rk != k or rn != n or len(entries) != k * n:
            bad("mother %s dimension mismatch" % mid)
            continue
        rows = []
        or_all = 0
        for i in range(k):
            v = 0
            base = i * n
            for j in range(n):
                if entries[base + j]:
                    v |= 1 << j
            rows.append(v)
            or_all |= v
        if gf2_rank(rows) != k:
            bad("mother %s rank != k" % mid)
        if or_all != (1 << n) - 1:
            bad("mother %s has zero column" % mid)
        # Check systematic RREF [I_k | P]
        mask_k = (1 << k) - 1
        for i in range(k):
            if (rows[i] & mask_k) != (1 << i):
                bad("mother %s not systematic RREF" % mid)
                break
        mothers[mid] = (n, k, d, rows, m.group(7))
    return mothers


def main(root=None, skip_lp=False):
    root = root or os.path.dirname(os.path.abspath(__file__))
    BAD = [0]

    def bad(m):
        BAD[0] += 1
        print("BAD:", m)

    # 1. Master checksums
    files = all_files(root)
    listed = {}
    for ln in rd(os.path.join(root, "MASTER_CHECKSUMS.sha256")).split("\n"):
        if ln.strip():
            h, f = ln.split("  ", 1)
            listed[f] = h
    for f in files:
        if f == "MASTER_CHECKSUMS.sha256":
            continue
        if f not in listed:
            bad("unlisted file " + f)
        elif sha(os.path.join(root, f)) != listed[f]:
            bad("checksum mismatch " + f)
    for f in listed:
        if f not in files:
            bad("missing file " + f)

    # 2. Pure ASCII + no local paths
    for f in files:
        if not f.isascii():
            bad("non-ASCII filename " + f)
            continue
        raw = open(os.path.join(root, f), "rb").read()
        if f.endswith(".gz"):
            raw = gzip.decompress(raw)
        try:
            txt = raw.decode("ascii")
        except UnicodeDecodeError:
            bad("non-ASCII content in " + f)
            continue
        if PATH_RE.search(txt):
            bad("local path in " + f)

    # 3. LP verifier
    lp_dir = os.path.join(root, "lp")
    lp_counts = {}
    if not skip_lp:
        c1, o1 = run_script(os.path.join(lp_dir, "verify_all_lp_bounds.py"), [lp_dir])
        if c1 or not o1 or o1[-1] != "BAD = 0":
            bad("verify_all_lp_bounds failed: %s" % o1[-5:])
        elif len(o1) >= 2:
            lp_counts = json.loads(o1[-2])
    else:
        lp_counts = {
            "binary_even": sum(1 for l in gzip.open(os.path.join(lp_dir, "certificates", "binary_even.jsonl.gz"), "rt", encoding="ascii") if l.strip()),
            "linear_branch": sum(1 for l in gzip.open(os.path.join(lp_dir, "certificates", "linear_branch.jsonl.gz"), "rt", encoding="ascii") if l.strip()),
            "final_bounds": len(tsv(os.path.join(lp_dir, "final_bounds.tsv"))),
        }

    # 4. Binary mothers + derived recipes + direct updates
    m_txt = rd(os.path.join(root, "magma", "verify_binary_mothers.m"))
    mothers = parse_mothers(m_txt, bad)
    ta = tsv(os.path.join(root, "lower_bounds", "binary_tier_a.tsv"))
    tb = tsv(os.path.join(root, "lower_bounds", "binary_tier_b.tsv"))
    tu = tsv(os.path.join(root, "lower_bounds", "binary_update.tsv"))
    if len(mothers) != 204:
        bad("expected 204 binary mothers, found %d" % len(mothers))
    for r in ta:
        mid = r["mother_id"]
        if mid not in mothers:
            bad("missing mother " + mid)
            continue
        mn, mk, md, rows, _ = mothers[mid]
        try:
            new, mlen, punc, ext = apply_recipe(rows, mn, r["ops"])
        except Exception as e:
            bad("recipe error %s %s: %s" % (mid, r["ops"], e))
            continue
        d_imp = md - punc
        if ext and d_imp % 2 == 1:
            d_imp += 1
        rk = gf2_rank(new)
        if mlen != int(r["n"]) or rk != int(r["k"]) or int(r["d"]) != d_imp or int(r["d"]) <= int(r["live_lb"]):
            bad("recipe mismatch %s [%s,%s,%s] ops=%s" % (mid, r["n"], r["k"], r["d"], r["ops"]))
    u_mothers = {mid: (n, k, d) for mid, (n, k, d, _, _) in mothers.items() if mid.startswith("U")}
    if len(u_mothers) != len(tu):
        bad("direct updates count mismatch (%d vs %d)" % (len(u_mothers), len(tu)))
    tu_by_nkd = sorted((int(r["n"]), int(r["k"]), int(r["d"])) for r in tu)
    um_by_nkd = sorted(u_mothers.values())
    if tu_by_nkd != um_by_nkd:
        bad("direct update matrices do not match binary_update.tsv")

    # 5. Full pairwise lower-vs-upper consistency (all 1,587 x 8,554 pairs) & squeeze stats
    live = {}
    up = {}
    for r in tsv(os.path.join(lp_dir, "final_bounds.tsv")):
        key = (int(r["n"]), int(r["k"]))
        live[key] = (int(r["live_lb"]), int(r["live_ub"]))
        up[key] = int(r["new_ub"])
    low = {}
    for r in ta:
        key = (int(r["n"]), int(r["k"]))
        live.setdefault(key, (int(r["live_lb"]), int(r["ub"])))
        low[key] = max(low.get(key, -1), int(r["d"]))
    for r in tu:
        key = (int(r["n"]), int(r["k"]))
        live.setdefault(key, (int(r["live_lb"]), int(r["live_ub"])))
        low[key] = max(low.get(key, -1), int(r["d"]))

    low_items = [(n, k, d) for (n, k), d in sorted(low.items())]
    up_items = [(n, k, u) for (n, k), u in sorted(up.items())]
    contradictions = 0
    for nl, kl, dl in low_items:
        for nu, ku, uu in up_items:
            if ku <= kl:
                p = (nl - nu) - (kl - ku)
                d_imp = dl - (p if p > 0 else 0)
                if d_imp > uu:
                    contradictions += 1
    if contradictions != 0:
        bad("lower-upper contradictions: %d" % contradictions)
    pairs_checked = len(low_items) * len(up_items)

    cells = sorted(set(low) | set(up))
    both_sided = sum(1 for c in cells if c in low and c in up)
    sq_tot = 0
    best_sq = (0, None)
    for c in cells:
        lb0, ub0 = live[c]
        lb1 = max(lb0, low.get(c, -1))
        ub1 = min(ub0, up.get(c, 10 ** 9))
        if lb1 > ub1:
            bad("cell contradiction at %s" % (c,))
        sq = (ub0 - lb0) - (ub1 - lb1)
        sq_tot += sq
        if sq > best_sq[0]:
            best_sq = (sq, c)

    # 6. LP quickcheck
    c2, o2 = run_script(os.path.join(root, "quickcheck", "lp_quickcheck.py"), [])
    if c2 or not o2 or o2[-1] != "BAD = 0":
        bad("lp_quickcheck failed: %s" % o2[-5:])

    # 7. Magma online binary quickcheck (< 45,000 B & entry-for-entry match)
    qc_path = os.path.join(root, "quickcheck", "magma_online_binary.m")
    qc_bytes = open(qc_path, "rb").read()
    if len(qc_bytes) >= 45000:
        bad("magma_online_binary.m size %d >= 45000" % len(qc_bytes))
    qc_txt = qc_bytes.decode("ascii")
    if "https://magma-maths.org/calc/" not in qc_txt:
        bad("magma_online_binary.m missing https://magma-maths.org/calc/")
    qc_mats = list(MAT_RE.finditer(qc_txt))
    if len(qc_mats) < 4:
        bad("magma_online_binary.m has fewer than 4 mothers")
    for m in qc_mats:
        mid = m.group(1)
        if mid not in mothers:
            bad("magma_online_binary.m unknown mother %s" % mid)
        else:
            mn, mk, md, _, flat = mothers[mid]
            if (int(m.group(2)), int(m.group(3)), int(m.group(4)), m.group(7)) != (mn, mk, md, flat):
                bad("magma_online_binary.m mismatch on %s" % mid)

    # 8. summary.json, README.md, CITATION.cff, LICENSE synchronization
    S_disk = json.loads(rd(os.path.join(root, "summary.json")))
    S_want = {
        "both_sided_cells": both_sided,
        "cells_touched": len(cells),
        "contradictions": contradictions,
        "even_lp_cells": int(lp_counts["binary_even"]),
        "field": "GF(2)",
        "lower_cells": len(low),
        "lower_upper_pairs_checked": pairs_checked,
        "max_squeeze": best_sq[0],
        "max_squeeze_cell": list(best_sq[1]),
        "mothers": len(mothers),
        "squeeze_total": sq_tot,
        "status": "v1.0",
        "tier_a": len(ta),
        "tier_b": len(tb),
        "total_improved_bounds": len(low) + len(up),
        "two_branch_cells": int(lp_counts["linear_branch"]),
        "updates": len(tu),
        "upper_cells": len(up),
    }
    if S_disk != S_want:
        bad("summary.json differs from verified values")

    readme = rd(os.path.join(root, "README.md"))
    cit = rd(os.path.join(root, "CITATION.cff"))
    lic = rd(os.path.join(root, "LICENSE"))
    if "Status: **v1.0**" not in readme or "https://magma-maths.org/calc/" not in readme:
        bad("README.md status or URL mismatch")
    if 'version: "1.0.0"' not in cit or 'family-names: "Kim"' not in cit or 'given-names: "KangSu"' not in cit:
        bad("CITATION.cff metadata mismatch")
    if "KangSu Kim" not in lic or "CC BY 4.0" not in lic or "MIT License" not in lic:
        bad("LICENSE metadata mismatch")
    for num in (str(len(low)), str(len(up)), str(len(low) + len(up)), str(lp_counts["linear_branch"]),
                str(sq_tot), str(both_sided), str(len(cells))):
        if num not in readme:
            bad("README.md missing count %s" % num)

    print(json.dumps(dict(
        status=S_want["status"],
        files=len(files),
        lp_counts=lp_counts,
        mothers=len(mothers),
        lower_cells=len(low),
        upper_cells=len(up),
        total_improved_bounds=len(low) + len(up),
        pairs_checked=pairs_checked,
        contradictions=contradictions,
        squeeze_total=sq_tot,
        both_sided_cells=both_sided,
        magma_online_bytes=len(qc_bytes),
    ), sort_keys=True))
    print("BAD = %d" % BAD[0])
    return BAD[0]


if __name__ == "__main__":
    sys.exit(1 if main(skip_lp=("--skip-lp" in sys.argv[1:])) else 0)

#!/usr/bin/env python3
"""verify_all_lp_bounds.py -- exact (rational, no floating point) verifier for binary GF(2) LP upper-bound
certificates (certificates/binary_even.jsonl.gz, certificates/linear_branch.jsonl.gz, final_bounds.tsv).
Standard library only. Usage: python verify_all_lp_bounds.py [folder]   (last line must read BAD = 0).

Two certificate formats:
 (1) binary_even.jsonl.gz:
     An [n, k, D]_2 code gives an even-weight [N, k, >= t2]_2 code (N = n, t2 = D for even D; N = n + 1,
     t2 = D + 1 for odd D) whose dual contains the all-one word, so B_N = 1 and K_{N-j} = K_j on even weights.
     A symmetric polynomial f = sum_{j=0..N} (F_j / L) K_j with F_j = F_{N-j} >= 0, F_0 = F_N = L,
     f(w) <= 0 for even w = t2..N, and f(0) < 2^{k+1} excludes [n, k, D]_2 (hence U(n, k) <= D - 1).
 (2) linear_branch.jsonl.gz:
     Linear-only two-branch certificate splitting on whether the all-one codeword 1^N belongs to the even-weight
     [N, k, >= D]_2 code. Branch 1 (1^N not in C): allowed even weights D..N-2 minus forbidden weights.
     Branch 2 (1^N in C): symmetric weights D..N-D minus forbidden weights and their complements, with f(0) + f(N)
     counted. f = L + sum_{j=1..N/2} G_j K_j with G_j >= 0 (G_1 unconstrained when B_1 = 0), f(w) <= 0 on allowed
     weights, and f(0) (+ f(N) in branch 2) < 2^k L proves both branches infeasible.
"""
import gzip, json, os, sys
from fractions import Fraction

_KC = {}


def kraw2(n):
    if n in _KC:
        return _KC[n]
    K = [[0] * (n + 1) for _ in range(n + 1)]
    for x in range(n + 1):
        K[0][x] = 1
        if n >= 1:
            K[1][x] = n - 2 * x
        for j in range(1, n):
            a, r = divmod((n - 2 * x) * K[j][x] - (n - j + 1) * K[j - 1][x], j + 1)
            assert r == 0
            K[j + 1][x] = a
    if len(_KC) > 4:
        _KC.clear()
    _KC[n] = K
    return K


def load_gz(path):
    return [json.loads(l) for l in gzip.open(path, "rt", encoding="ascii") if l.strip()]


def _lb_griesmer(n, k):
    if k <= 0:
        return n
    if k > n:
        return 0
    d = 0
    while sum(-(-(d + 1) // (1 << i)) for i in range(k)) <= n:
        d += 1
    return d


def _lb_allowed(N, D, forb, br):
    fs = set(forb)
    if br == 0:
        return [w for w in range(D, N + 1, 2) if w not in fs]
    if br == 1:
        return [w for w in range(D, N, 2) if w not in fs]
    fs2 = fs | {N - w for w in fs}
    return [w for w in range(D, N - D + 1, 2) if w not in fs2]


def check_even(c):
    if int(c["q"]) != 2:
        return "q != 2"
    n, k, N, t2, L = int(c["n"]), int(c["k"]), int(c["lp_N"]), int(c["t2"]), int(c["L"])
    D = int(c["excluded_d"])
    F = [int(x) for x in c["F"]]
    if int(c["new_ub"]) != D - 1:
        return "new_ub != excluded_d - 1"
    if not ((D % 2 == 0 and N == n and t2 == D) or (D % 2 == 1 and N == n + 1 and t2 == D + 1)):
        return "length / parity bookkeeping"
    if len(F) != N + 1 or L <= 0 or F[0] != L or F[N] != L:
        return "f_0 = f_N = 1 fails"
    if any(F[j] != F[N - j] for j in range(N + 1)) or any(x < 0 for x in F):
        return "f not symmetric or negative coefficient"
    K = kraw2(N)
    nz = [(j, v) for j, v in enumerate(F) if v]
    for w in range(t2, N + 1, 2):
        if sum(v * K[j][w] for j, v in nz) > 0:
            return "f(%d) > 0" % w
    f0 = sum(v * K[j][0] for j, v in nz)
    if not f0 < (1 << (k + 1)) * L:
        return "f(0) >= 2^(k+1)"
    if "f0" in c and Fraction(c["f0"]) != Fraction(f0, L):
        return "f0 field differs"
    if not int(c["live_lb"]) <= int(c["new_ub"]) < int(c["live_ub"]):
        return "bound bookkeeping"
    return None


def check_linear_branch(c):
    if int(c["q"]) != 2:
        return "q != 2"
    n, k, d = int(c["n"]), int(c["k"]), int(c["excluded_d"])
    if int(c["new_ub"]) != d - 1:
        return "new_ub != excluded_d - 1"
    N, D = (n + 1, d + 1) if d % 2 else (n, d)
    J = c["justification"]
    if (int(J["N"]), int(J["D"])) != (N, D):
        return "N / D"
    forb = []
    for w, u, src in J["forbidden"]:
        w = int(w)
        if w % 2 or not D <= w < 2 * D or w > N:
            return "forbidden weight %d out of range" % w
        if u is None:
            if not N - w < k - 1:
                return "forbidden weight %d not justified (length)" % w
        elif not int(u) < D - w // 2:
            return "forbidden weight %d not justified" % w
        elif src == "griesmer" and int(u) != _lb_griesmer(N - w, k - 1):
            return "forbidden weight %d: Griesmer value" % w
        forb.append(w)
    b1 = J["b1"] is not None
    if b1 and not (int(J["b1"][0]) < D and (J["b1"][1] != "griesmer" or int(J["b1"][0]) == _lb_griesmer(N - 1, k))):
        return "B1 not justified"
    want = [1, 2] if N % 2 == 0 else [0]
    if sorted(int(b["branch"]) for b in c["branches"]) != want:
        return "branches"
    K = kraw2(N)
    for b in c["branches"]:
        if (int(b["N"]), int(b["D"]), int(b["k"])) != (N, D, k) or [int(x) for x in b["forbidden"]] != forb or bool(b["b1_zero"]) != b1:
            return "branch header"
        L, G, br = int(b["L"]), [int(x) for x in b["G"]], int(b["branch"])
        if L <= 0 or len(G) != N // 2:
            return "branch shape"
        if any(G[j - 1] < 0 and not (j == 1 and b1) for j in range(1, N // 2 + 1)):
            return "negative coefficient"
        gam, Hs = 0, set()
        if b.get("comp_cut"):
            if br != 1 or J.get("comp") is None:
                return "complement cut outside branch 1 or without justification"
            uc, sc = int(J["comp"][0]), J["comp"][1]
            if sc == "griesmer" and uc != _lb_griesmer(N, k + 1):
                return "complement cut: Griesmer value"
            ue = uc - uc % 2
            hmin = max(D, N - ue)
            gam = int(b["gamma"])
            if gam < 0 or not ue < D or (int(b["u_even_kp1"]), int(b["H_min"])) != (ue, hmin):
                return "complement cut bookkeeping"
            Hs = set(range(hmin, N - 1, 2))
        nz = [(j, G[j - 1]) for j in range(1, N // 2 + 1) if G[j - 1]]

        def f(x):
            return L + sum(g * K[j][x] for j, g in nz)

        for w in _lb_allowed(N, D, forb, br):
            if f(w) + (gam if w in Hs else 0) > 0:
                return "branch %d: f(%d) > 0" % (br, w)
        if not f(0) + (f(N) if br == 2 else 0) - gam < (1 << k) * L:
            return "branch %d: f(0) >= 2^k L" % br
    if not int(c["live_lb"]) <= int(c["new_ub"]) < int(c["live_ub"]):
        return "bound bookkeeping"
    return None


def main(folder):
    bad = 0
    S = json.load(open(os.path.join(folder, "STATUS.json"), encoding="ascii"))
    if S != {"binary_even": "present", "linear_branch": "present"}:
        bad += 1
        print("BAD: unexpected STATUS.json")
    U, src, counts = {}, {}, {}

    def put(key, v, s):
        if key not in U or v < U[key]:
            U[key], src[key] = v, s

    for part, chk in (("binary_even", check_even), ("linear_branch", check_linear_branch)):
        recs = load_gz(os.path.join(folder, "certificates", part + ".jsonl.gz"))
        good = 0
        for c in sorted(recs, key=lambda c: (int(c.get("lp_N", c["n"])), int(c["k"]))):
            why = chk(c)
            if why:
                bad += 1
                print("BAD: %s [%s,%s] %s" % (part, c.get("n"), c.get("k"), why))
            else:
                good += 1
                put((int(c["n"]), int(c["k"])), int(c["new_ub"]), part)
        counts[part] = good

    rows = [x.split("\t") for x in open(os.path.join(folder, "final_bounds.tsv"), encoding="ascii").read().splitlines()[1:] if x]
    table = {(int(r[1]), int(r[2])): (int(r[0]), int(r[3]), int(r[4]), int(r[5]), r[6]) for r in rows}
    if len(table) != len(rows):
        bad += 1
        print("BAD: duplicate (n,k) in final_bounds.tsv")
    if set(table) != set(U):
        bad += 1
        print("BAD: final_bounds.tsv cells differ from certified set (%d vs %d)" % (len(table), len(U)))
    for key, (q, lb, ub0, v, s) in table.items():
        if q != 2:
            bad += 1
            print("BAD: non-binary q=%d in final_bounds.tsv" % q)
            break
        if U.get(key) != v or src.get(key) != s:
            bad += 1
            print("BAD: final_bounds.tsv %s value/source mismatch" % (key,))
            break
        if not lb <= v < ub0:
            bad += 1
            print("BAD: final_bounds.tsv %s not an improvement within [lb, ub)" % (key,))
            break

    counts["final_bounds"] = len(table)
    print(json.dumps(counts, sort_keys=True))
    print("BAD = %d" % bad)
    return bad


if __name__ == "__main__":
    folder = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.abspath(__file__))
    sys.exit(1 if main(folder) else 0)

#!/usr/bin/env python3
"""Random cross-check of the Singular library sgcomp.lib against the Python
reference implementation python/h2test_rev.py.

For N random instances (order matrices W, W', exponent vectors G and target
images N, either N = E G or arbitrary nu-images with a consistent nu), both
implementations are run and their verdicts, rejection kinds, lattice
coefficient vectors u and witness monomials are compared.  Every ACCEPT is
also checked against a bounded brute-force comparison.

Usage:  python3 crosscheck_random.py [N] [seed] [--big]   (needs Singular on PATH)
With --big the first row of each order matrix has entries up to 2^30, so that
intermediate values and witnesses exceed machine integers.
"""
import os, random, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "python"))
from h2test_rev import decide_order, valid_order_matrix, nu_consistent, lexsign  # noqa: E402


BIG = "--big" in sys.argv


def rand_order(n, rng):
    while True:
        first = [rng.randint(0, 2**30 if BIG else 3) for _ in range(n)]
        rows = [first] + [[rng.randint(-2, 2) for _ in range(n)] for _ in range(n - 1 + rng.randint(0, 1))]
        if valid_order_matrix(rows, n):
            return rows


def instance(rng):
    n, np_ = rng.randint(1, 4), rng.randint(1, 4)
    W, Wp = rand_order(n, rng), rand_order(np_, rng)
    s = rng.randint(1, 4)
    G = [[rng.randint(0, 2) for _ in range(n)] for _ in range(s)]
    if rng.random() < 0.5:                                  # mu: N = E G
        E = [[rng.randint(0, 2) for _ in range(n)] for _ in range(np_)]
        N = [[sum(E[i][m] * g[m] for m in range(n)) for i in range(np_)] for g in G]
    else:                                                   # nu: random images, keep if consistent
        N = [[rng.randint(0, 2) for _ in range(np_)] for _ in range(s)]
        if not nu_consistent(G, N):
            return instance(rng)
    return W, Wp, G, N


def sing_intmat(name, M):
    return "intmat %s[%d][%d] = %s;" % (name, len(M), len(M[0]), ",".join(str(a) for row in M for a in row))


def sing_list(L):
    return "list(" + ",".join("intvec(%s)" % ",".join(map(str, v)) for v in L) + ")"


def brute_ok(W, Wp, G, N, bound=3):
    from itertools import product
    s = len(G)
    pts = []
    for e in product(range(bound + 1), repeat=s):
        a = [sum(e[j] * G[j][m] for j in range(s)) for m in range(len(G[0]))]
        b = [sum(e[j] * N[j][m] for j in range(s)) for m in range(len(N[0]))]
        pts.append((a, b))
    for a, b in pts:
        for c, d in pts:
            if a != c:
                sw = lexsign([sum(W[i][m] * (a[m] - c[m]) for m in range(len(a))) for i in range(len(W))])
                sp = lexsign([sum(Wp[i][m] * (b[m] - d[m]) for m in range(len(b))) for i in range(len(Wp))])
                if sw == 1 and sp != 1:
                    return False
    return True


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    N = int(args[0]) if len(args) > 0 else 300
    seed = int(args[1]) if len(args) > 1 else 2026
    rng = random.Random(seed)
    cases = [instance(rng) for _ in range(N)]
    lines = ['LIB "sgcomp.lib";', "list rs;"]
    for k, (W, Wp, G, Nn) in enumerate(cases):
        lines += [sing_intmat("W", W), sing_intmat("Wp", Wp),
                  "rs = decideOrder(W, Wp, %s, %s);" % (sing_list(G), sing_list(Nn)),
                  'if (rs[1] == "ACCEPT") { "CASE %d ACCEPT " + string(rs[2]); }' % k,
                  'else { "CASE %d REJECT " + rs[2] + " | " + string(rs[3]) + " | " + string(rs[5]) + " | " + string(rs[6]); }' % k,
                  "kill W; kill Wp;"]
    lines.append("quit;")
    script = os.path.join(HERE, "_crosscheck_tmp.sing")
    with open(script, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    env = dict(os.environ, SINGULARPATH=os.path.join(HERE, "..", "lib"))
    out = subprocess.run(["Singular", "-q", "--no-rc", script], stdin=subprocess.DEVNULL,
                         capture_output=True, text=True, env=env, timeout=1800).stdout
    if "--keep" not in sys.argv:
        os.remove(script)
    sing = {}
    for line in out.splitlines():
        if line.startswith("CASE "):
            parts = line.split(" ", 3)
            sing[int(parts[1])] = parts[2] + " " + parts[3]
    agree = acc = rej = brute_fail = shown = 0
    for k, (W, Wp, G, Nn) in enumerate(cases):
        verdict, info = decide_order(W, Wp, G, Nn)
        if verdict == "ACCEPT":
            py = "ACCEPT %d" % info["rank"]
            acc += 1
            if not BIG and not brute_ok(W, Wp, G, Nn):
                brute_fail += 1
        else:
            kind = "collision" if info["kind"].startswith("collision") else "reversal"
            py = "REJECT %s | %s | %s | %s" % (kind, ",".join(map(str, info["u_on_basis"])),
                                               ",".join(map(str, info["larger_in_source"])),
                                               ",".join(map(str, info["smaller_in_source"])))
            rej += 1
        if (sing.get(k) or "").replace(" ", "") == py.replace(" ", ""):   # bigintmat prints ", "
            agree += 1
        elif shown < 5:
            shown += 1
            print("DISAGREE case", k, "\n  python:  ", py, "\n  singular:", sing.get(k), "\n  input:", W, Wp, G, Nn)
    print("instances: %d (seed %d%s); ACCEPT %d, REJECT %d" % (N, seed, ", large entries" if BIG else "", acc, rej))
    print("Singular and Python agree (verdict, kind, u, witness): %d / %d" % (agree, N))
    if BIG:
        print("(brute-force comparison skipped for large entries)")
    else:
        print("ACCEPT instances violating a brute-force comparison (bound 3): %d" % brute_fail)


if __name__ == "__main__":
    main()

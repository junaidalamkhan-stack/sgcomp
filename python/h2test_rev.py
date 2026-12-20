#!/usr/bin/env python3
"""Exact decision procedure for the order condition (H2) and its nu-version.

Revised for the manuscript "SAGBI-Groebner bases under polynomial composition
with two monomial orders" (Algorithm 5.4 there; the line numbers in the comments
refer to its pseudocode).  Changes against the earlier
version h2test.py (archived in archive_stage2/):
  * at a collision (line 8) the witness is oriented so that W d is lex-positive;
  * the rejecting witness is returned as a pair of monomials of Lambda, built
    from the integer coefficient vector u on the chosen generators
    (the earlier version reported max(d,0), max(-d,0), which lie in Lambda only
    when Lambda is saturated);
  * rational order matrices are made integral row by row before use, as in
    the complexity analysis;
  * a nu-version (arbitrary images of the generators) and the rank test for the
    existence of nu are included;
  * a bounded brute-force comparison is printed for two inputs, to illustrate
    that a finite sample of comparisons does not decide (H2).

Input conventions: W (r x n) represents the source order, Wp (r' x n') the
target order, so that alpha < beta iff W(beta-alpha) is lex-positive.
gens = exponent vectors g_1..g_s of LM(h_1)..LM(h_s); images = target
exponent vectors of the images of the generators (E g_j for mu, or nu_j).
All arithmetic uses fractions.Fraction (exact rationals in lowest terms).
"""
from fractions import Fraction as F
from math import gcd
from itertools import product


def lexsign(v):
    for a in v:
        if a != 0:
            return 1 if a > 0 else -1
    return 0


def matvec(M, v):
    return [sum(F(M[i][j]) * v[j] for j in range(len(v))) for i in range(len(M))]


def integral_rows(M):
    """Scale each row by the lcm of its denominators (does not change the order)."""
    out = []
    for row in M:
        row = [F(a) for a in row]
        den = 1
        for a in row:
            den = den * a.denominator // gcd(den, a.denominator)
        out.append([int(a * den) for a in row])
    return out


def rank_and_pivots(vectors):
    """Greedy choice of a Q-basis among the given vectors (Gaussian elimination)."""
    red, chosen = [], []
    for idx, c in enumerate(vectors):
        v = [F(a) for a in c]
        for (p, b) in red:
            if v[p] != 0:
                f = v[p] / b[p]
                v = [vi - f * bi for vi, bi in zip(v, b)]
        nz = [i for i, a in enumerate(v) if a != 0]
        if nz:
            red.append((nz[0], v))
            chosen.append(idx)
    return chosen


def valid_order_matrix(W, n):
    """A rational W represents a global monomial order iff rank W = n and every column is lex-positive."""
    columns = [[W[i][j] for i in range(len(W))] for j in range(n)]
    return len(rank_and_pivots(columns)) == n and all(lexsign(c) > 0 for c in columns)


def nu_consistent(gens, images):
    """A monoid map nu with nu(g_j) = images[j] exists iff rank [G; N] = rank G."""
    stacked = [list(g) + list(h) for g, h in zip(gens, images)]
    return len(rank_and_pivots(stacked)) == len(rank_and_pivots(gens))


def decide_order(W, Wp, gens, images):
    """Decide: for all d in L = Z<gens>, d != 0: sign(W d) = sign(Wp N d), N linear with N g_j = images[j]."""
    W, Wp = integral_rows(W), integral_rows(Wp)
    n = len(W[0])
    Jidx = rank_and_pivots(gens)                               # line 1
    k = len(Jidx)
    if k == 0:                                                 # line 2
        return ("ACCEPT", {"rank": 0, "trace": []})
    P = [[sum(F(W[i][m]) * gens[j][m] for m in range(n)) for j in Jidx] for i in range(len(W))]
    Pp = [[sum(F(Wp[i][m]) * images[j][m] for m in range(len(images[j]))) for j in Jidx]
          for i in range(len(Wp))]                             # line 3
    Z = [[F(int(i == j)) for j in range(k)] for i in range(k)]  # line 4: columns span U
    i = ip = 0
    trace = []

    def on_U(row):
        return [sum(row[l] * Z[l][c] for l in range(k)) for c in range(len(Z[0]))]

    while Z and len(Z[0]) > 0:                                 # line 5
        t = len(Z[0])
        while i < len(P) and all(w == 0 for w in on_U(P[i])):
            i += 1                                             # line 6
        if i == len(P):
            raise ValueError("W is not injective on L: invalid source order matrix")
        while ip < len(Pp) and all(w == 0 for w in on_U(Pp[ip])):
            ip += 1                                            # line 7
        if ip == len(Pp):                                      # line 8: all of P' vanishes on U
            w = on_U(P[i])
            j0 = next(l for l in range(t) if w[l] != 0)
            c = [F(0)] * t
            c[j0] = 1 / w[j0]
        else:
            w, wp = on_U(P[i]), on_U(Pp[ip])                   # line 9
            j0 = next(l for l in range(t) if w[l] != 0)
            lam = wp[j0] / w[j0]
            proportional = all(wp[l] == lam * w[l] for l in range(t))
            if proportional and lam > 0:                       # line 10
                trace.append((i + 1, ip + 1, t, str(lam)))
                newZ = []
                for l in range(t):
                    if l == j0:
                        continue
                    f = w[l] / w[j0]
                    newZ.append([Z[m][l] - f * Z[m][j0] for m in range(k)])
                Z = [[newZ[cc][m] for cc in range(len(newZ))] for m in range(k)] if newZ else []
                i += 1
                ip += 1
                continue
            if proportional:                                   # line 12: lam < 0
                c = [F(0)] * t
                c[j0] = 1 / w[j0]
            else:                                              # line 13: w.c = 1, w'.c = -1
                c = None
                for p in range(t):
                    for q in range(p + 1, t):
                        det = w[p] * wp[q] - w[q] * wp[p]
                        if det != 0 and c is None:
                            c = [F(0)] * t
                            c[p] = (wp[q] + w[q]) / det
                            c[q] = -(wp[p] + w[p]) / det
        # WITNESS (lines 16-19)
        v = [sum(Z[m][l] * c[l] for l in range(t)) for m in range(k)]
        den = 1
        for x in v:
            den = den * x.denominator // gcd(den, x.denominator)
        u = [int(x * den) for x in v]
        g_u = gcd(*[abs(x) for x in u])
        u = [x // g_u for x in u]
        pos = [sum(max(u[l], 0) * gens[Jidx[l]][m] for l in range(k)) for m in range(n)]
        neg = [sum(max(-u[l], 0) * gens[Jidx[l]][m] for l in range(k)) for m in range(n)]
        npos = [sum(max(u[l], 0) * images[Jidx[l]][m] for l in range(k)) for m in range(len(images[0]))]
        nneg = [sum(max(-u[l], 0) * images[Jidx[l]][m] for l in range(k)) for m in range(len(images[0]))]
        d = [x - y for x, y in zip(pos, neg)]
        Nd = [x - y for x, y in zip(npos, nneg)]
        sW, sWp = lexsign(matvec(W, d)), lexsign(matvec(Wp, Nd))
        assert sW == 1 and sWp <= 0, "internal error: witness has wrong signs"
        kind = "collision (N d = 0)" if all(x == 0 for x in Nd) else "reversal"
        return ("REJECT", {"kind": kind, "u_on_basis": u, "basis_gen_indices": [j + 1 for j in Jidx],
                           "d": d, "larger_in_source": pos, "smaller_in_source": neg,
                           "image_of_larger": npos, "image_of_smaller": nneg,
                           "sign_W_d": sW, "sign_Wp_Nd": sWp, "trace": trace})
    return ("ACCEPT", {"rank": k, "trace": trace})            # line 15


def decide_H2(W, Wp, E, gens):
    """(H2) for mu: the images are E g_j."""
    images = [[sum(E[i][m] * g[m] for m in range(len(g))) for i in range(len(E))] for g in gens]
    return decide_order(W, Wp, gens, images)


def brute_force(W, Wp, E, gens, bound):
    """Compare all pairs of H-power products with exponents <= bound (corroboration only)."""
    W, Wp = integral_rows(W), integral_rows(Wp)
    s, n = len(gens), len(gens[0])
    mons = []
    for e in product(range(bound + 1), repeat=s):
        a = [sum(e[j] * gens[j][m] for j in range(s)) for m in range(n)]
        if a not in mons:
            mons.append(a)
    bad = []
    for a in mons:
        for b in mons:
            if a == b:
                continue
            d = [x - y for x, y in zip(a, b)]
            Ed = [sum(E[i][m] * d[m] for m in range(n)) for i in range(len(E))]
            if lexsign(matvec(W, d)) == 1 and lexsign(matvec(Wp, Ed)) != 1:
                bad.append((b, a))
    return len(mons), bad


def show(title, W, Wp, E, gens, n_src, n_tgt):
    print("====", title)
    print("  W valid:", valid_order_matrix(W, n_src), "  W' valid:", valid_order_matrix(Wp, n_tgt))
    print("  result:", decide_H2(W, Wp, E, gens))


def show_nu(title, W, Wp, gens, images, n_src, n_tgt):
    print("====", title)
    print("  W valid:", valid_order_matrix(W, n_src), "  W' valid:", valid_order_matrix(Wp, n_tgt))
    print("  nu exists (rank [G;N] = rank G):", nu_consistent(gens, images))
    print("  result:", decide_order(W, Wp, gens, images))


if __name__ == "__main__":
    LEX3 = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
    # Example E: source deglex x>y>z, target deglex x>z>y, both in coordinates (x,y,z);
    # phi: x->x, y->x+y, z->z; M = (x,x,z); H = {x+z, yz+x}; LM(H) = {x, yz}.
    W = [[1, 1, 1], [1, 0, 0], [0, 1, 0]]
    Wp = [[1, 1, 1], [1, 0, 0], [0, 0, 1]]
    E = [[1, 1, 0], [0, 0, 0], [0, 0, 1]]
    show("Example E (accept expected)", W, Wp, E, [[1, 0, 0], [0, 1, 1]], 3, 3)
    print("  brute force, H-exponents <= 6 (corroboration only): (#monomials, violations) =",
          brute_force(W, Wp, E, [[1, 0, 0], [0, 1, 1]], 6))
    # Example R: A = R = K[x,y], H = {x,y}, phi = id, source lex x>y, target deglex x>y.
    show("Example R (reject expected; witness x versus y^2)", [[1, 0], [0, 1]], [[1, 1], [1, 0]],
         [[1, 0], [0, 1]], [[1, 0], [0, 1]], 2, 2)
    print("  brute force, exponents <= 1 (all products of at most one copy of each generator):",
          brute_force([[1, 0], [0, 1]], [[1, 1], [1, 0]], [[1, 0], [0, 1]], [[1, 0], [0, 1]], 1))
    # Example A (coordinates z,x,y): lex z>x>y on both sides; M = (z,x,z^2); LM(H) = {z,x}.
    show("Example A (accept expected; (H1) fails separately)", LEX3, LEX3,
         [[1, 0, 2], [0, 1, 0], [0, 0, 0]], [[1, 0, 0], [0, 1, 0]], 3, 3)
    # Example F (coordinates z,x,y): lex z>x>y; phi: z->z, x->z^2, y->y-z^2; M = (z,z^2,z^2).
    show("Example F, mu (reject expected)", LEX3, LEX3,
         [[1, 2, 2], [0, 0, 0], [0, 0, 0]], [[1, 0, 0], [0, 1, 0]], 3, 3)
    # Example F, nu: nu(z) = z, nu(x) = y = LM(phi(x+y)).
    show_nu("Example F, nu (accept expected)", LEX3, LEX3, [[1, 0, 0], [0, 1, 0]],
            [[1, 0, 0], [0, 0, 1]], 3, 3)
    # Example C, nu: lex z>x>y, phi(y) = y + x^2, nu(z) = z, nu(x) = x^2 = LM(phi(x+y)).
    show_nu("Example C, nu (accept expected)", LEX3, LEX3, [[1, 0, 0], [0, 1, 0]],
            [[1, 0, 0], [0, 2, 0]], 3, 3)
    # Relation test for nu: H = {x^2, xy, y^2}, relation x^2 * y^2 = (xy)^2.
    print("==== nu-relation test on LM(H) = {x^2, xy, y^2}")
    print("  images (u^2, uv, v^2) consistent:", nu_consistent([[2, 0], [1, 1], [0, 2]], [[2, 0], [1, 1], [0, 2]]))
    print("  images (u^2, uv, u v^2) consistent:", nu_consistent([[2, 0], [1, 1], [0, 2]], [[2, 0], [1, 1], [1, 2]]))
    # Collision: A = R = K[x,y], source lex x>y, phi: x->u, y->u+v, target lex u>v; E = [[1,1],[0,0]].
    show("Collision and reversal input (reject expected)", [[1, 0], [0, 1]], [[1, 0], [0, 1]],
         [[1, 1], [0, 0]], [[1, 0], [0, 1]], 2, 2)
    # Pure collision: source deglex x>y, A = K[y], phi(y) a nonzero constant, so M_y = 1.
    show("Pure collision input (reject expected, N d = 0)", [[1, 1], [1, 0]], [[1, 0], [0, 1]],
         [[1, 0], [0, 0]], [[0, 1]], 2, 2)
    # Rational order matrix: weights (1/2, 1/3) then lex; same order as weights (3, 2) then lex.
    show("Rational source matrix (integralised internally), target deglex", [[F(1, 2), F(1, 3)], [1, 0]],
         [[1, 1], [1, 0]], [[1, 0], [0, 1]], [[1, 0], [0, 1]], 2, 2)
    # Trivial lattice: all LM(h) = 1.
    show("L = {0} (accept)", [[1, 0], [0, 1]], [[1, 0], [0, 1]], [[1, 0], [0, 1]], [[0, 0]], 2, 2)

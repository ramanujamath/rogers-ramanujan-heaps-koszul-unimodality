"""Section 5: the square-coefficient algebra, its Koszul dual, and the syzygies.

All linear algebra is exact over Q.

Commutative side, C_B = C[y_0..y_d]/(f_0..f_{2d}), d = B-1, f_s = [t^s] Y(t)^2:
  * Lemma 5.2: under the order (degree, then w-weight with w_i = d^2+1-i^2, then lex)
    the leading monomial of f_s is y_{s/2}^2 or y_{(s-1)/2} y_{(s+1)/2}, and the
    initial ideal in each degree r is exactly the monomial ideal of squares and
    neighbouring products (B <= 7, r <= 5);
  * Lemma 5.1: Hilb_q (C_B)_r = A_{B,r}(q); and every functional
    F = Delta(t)^2 g(t) with g symmetric of individual degree <= B-2r+1 kills the
    degree-r part of the ideal (B <= 7, r <= 3).

Noncommutative side, A_B = T(V)/(R), R = ker(mu: Sym^2 V -> Sym^{2B-2} C^2):
  * Proposition 5.3: the relations x_i x_j + x_j x_i - x_{i+1}x_{j-1} - x_{j-1}x_{i+1}
    lie in ker mu and span it; dim (A_B)_m by weight equals the number of
    restricted words over [B] (B <= 6, m <= 4);
  * the sl_2 operators e x_j = (B-j)x_{j+1}, f x_j = (j-1)x_{j-1} satisfy
    [e,f] = h, and preserve R (as derivations);
  * Koszul complex: for B <= 7 and small m (see the printed ranges), the complex
        ... -> A_{m-r} (x) K_r -> A_{m-r+1} (x) K_{r-1} -> ... -> A_m -> 0,
    K_r = intersection of V^i (x) R (x) V^{r-2-i}, is exact; dim K_r by weight is
    A_{B,r}; and dim ker d_K by weight equals the coefficients of P_{B,K,m}
    (Theorem 5.4, equation (5.8)).
  * equation (5.6): t^{-r(B+1)} A_{B,r}(t^2) is the character of Sym^r Sym^{B-2r+1} C^2.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, permutations, product

from heaps import A_B_r, check, remainder_series, restricted_words
from linalg import EchelonBasis, nullspace, rank


# ------------------------------------------------------------ commutative side

def monomials(nvars, deg):
    for combo in combinations_with_replacement(range(nvars), deg):
        e = [0] * nvars
        for i in combo:
            e[i] += 1
        yield tuple(e)


def f_s(d, s):
    out = Counter()
    for i in range(d + 1):
        j = s - i
        if 0 <= j <= d:
            e = [0] * (d + 1)
            e[i] += 1
            e[j] += 1
            out[tuple(e)] += 1
    return dict(out)


def check_groebner():
    for B in range(1, 8):
        d = B - 1
        w = [d * d + 1 - i * i for i in range(d + 1)]
        key = lambda e: (sum(a * b for a, b in zip(w, e)), e)
        for s in range(2 * d + 1):
            lm = max(f_s(d, s), key=key)
            e = [0] * (d + 1)
            e[s // 2] += 1
            e[(s + 1) // 2] += 1
            check(lm == tuple(e), f"leading monomial of f_{s}, B={B}")
        for r in range(2, 6):
            E = EchelonBasis(key=key)
            for s in range(2 * d + 1):
                for beta in monomials(d + 1, r - 2):
                    v = {tuple(a + b for a, b in zip(alpha, beta)): c for alpha, c in f_s(d, s).items()}
                    E.add(v)
            allmon = list(monomials(d + 1, r))
            J = {e for e in allmon if any(x >= 2 for x in e) or
                 any(e[i] and e[i + 1] for i in range(d))}
            check(E.pivots() == J, f"initial ideal B={B} r={r}")
            # Hilbert series of standard monomials by auxiliary weight sum (i+1)
            hil = Counter(sum((i + 1) * x for i, x in enumerate(e)) for e in allmon if e not in J)
            expect = A_B_r(B, r)
            got = [hil.get(n, 0) for n in range(len(expect))]
            check(got == expect and sum(hil.values()) == sum(expect), f"Hilbert B={B} r={r}")
    print("  Lemma 5.2: quadratic Groebner basis, initial ideal = squares and neighbour products "
          "(B <= 7, degrees <= 5)")
    print("  Lemma 5.1: Hilb_q (C_B)_r = A_{B,r}(q) (same range)")


def pmul(a, b):
    out = Counter()
    for ea, ca in a.items():
        for eb, cb in b.items():
            out[tuple(x + y for x, y in zip(ea, eb))] += ca * cb
    return {k: v for k, v in out.items() if v}


def multiset_perms(seq):
    return set(permutations(seq))


def check_functional_model():
    count = 0
    for B in range(2, 8):
        d = B - 1
        for r in range(2, 4):
            ell = B - 2 * r + 1
            if ell < 0:
                continue
            one = tuple([0] * r)
            Delta = {one: 1}
            for i in range(r):
                for j in range(i + 1, r):
                    ej = [0] * r
                    ej[j] = 1
                    ei = [0] * r
                    ei[i] = 1
                    Delta = pmul(Delta, {tuple(ej): 1, tuple(ei): -1})
            D2 = pmul(Delta, Delta)
            funcs = []
            for lam in combinations_with_replacement(range(ell + 1), r):
                g = {e: 1 for e in multiset_perms(lam)}
                funcs.append(pmul(D2, g))

            # F = ell(Y(t_1)...Y(t_r)) = sum ell(y_{i_1}...y_{i_r}) t^i, so ell(y^alpha)
            # is the coefficient of any one ordering of the exponent multiset.
            def ev(F, alpha):
                idx = tuple(i for i, a in enumerate(alpha) for _ in range(a))
                return F.get(idx, 0)

            for F in funcs:
                check(max(max(e) for e in F) <= d, "individual degree <= d")
                for s in range(2 * d + 1):
                    for beta in monomials(d + 1, r - 2):
                        val = sum(c * ev(F, tuple(a + b for a, b in zip(alpha, beta)))
                                  for alpha, c in f_s(d, s).items())
                        check(val == 0, f"functional model B={B} r={r}")
                count += 1
            mons = list(monomials(d + 1, r))
            vecs = [{mon: Fraction(ev(F, mon)) for mon in mons} for F in funcs]
            check(rank(vecs) == len(funcs) == sum(A_B_r(B, r)), "functional count")
    print(f"  Lemma 5.1: {count} Vandermonde-square functionals kill the ideal and are independent "
          "(B <= 7, r <= 3)")


# ------------------------------------------------------------ noncommutative side

def relations(B):
    out = []
    for i in range(1, B + 1):
        for j in range(i + 2, B + 1):
            v = Counter()
            v[(i, j)] += 1
            v[(j, i)] += 1
            v[(i + 1, j - 1)] -= 1
            v[(j - 1, i + 1)] -= 1
            out.append({k: x for k, x in v.items() if x})
    return out


def mu(v):
    """Multiply binary forms: x_i x_j -> X^{2B-i-j} Y^{i+j-2}; key = i+j."""
    out = Counter()
    for (i, j), c in v.items():
        out[i + j] += c
    return {k: x for k, x in out.items() if x}


def check_relations():
    for B in range(1, 9):
        rel = relations(B)
        check(all(not mu(v) for v in rel), "relations in ker mu")
        # ker mu inside Sym^2 V: symmetric tensors e_i e_j + e_j e_i
        sym = []
        for i in range(1, B + 1):
            for j in range(i, B + 1):
                sym.append(((i, j), {(i, j): 1, (j, i): 1} if i != j else {(i, i): 2}))
        # kernel dimension = dim Sym^2 V - dim Sym^{2B-2}
        dimker = B * (B + 1) // 2 - (2 * B - 1)
        check(rank(rel) == len(rel) == dimker, f"relations span ker mu, B={B}")
        # leading words in deglex with x_1 > ... > x_B: x_i x_j with j >= i+2
        key = lambda w: tuple(-x for x in w)
        lead = {max(v, key=key) for v in rel}
        check(lead == {(i, j) for i in range(1, B + 1) for j in range(i + 2, B + 1)}, "leading words")
    print("  Proposition 5.3: relations (5.7) lie in ker mu, span it, leading words x_i x_j (j >= i+2)")


def ideal_generators(B, rel, k, m, w):
    """Generators of I_k (x) V^{m-k} inside the weight-w block of V^{(x)m}."""
    out = []
    for p in range(0, k - 1):
        for u in product(range(1, B + 1), repeat=p):
            for v in product(range(1, B + 1), repeat=m - p - 2):
                for rr in rel:
                    first = next(iter(rr))
                    if sum(u) + sum(v) + sum(first) != w:
                        continue
                    out.append({u + pair + v: c for pair, c in rr.items()})
    return out


def check_A_dimensions():
    for B in range(1, 7):
        rel = relations(B)
        for m in range(1, 5 if B <= 5 else 4):
            words = Counter(sum(c) for c in restricted_words(m, B * m, B))
            for w in range(m, B * m + 1):
                block = sum(1 for x in product(range(1, B + 1), repeat=m) if sum(x) == w)
                r = rank(ideal_generators(B, rel, m, m, w))
                check(block - r == words.get(w, 0), f"dim A_B B={B} m={m} w={w}")
    print("  Proposition 5.3: dim (A_B)_m by weight = number of restricted words (B <= 6)")


def check_sl2():
    for B in range(1, 9):
        def e_op(j):
            return {j + 1: B - j} if j < B else {}

        def f_op(j):
            return {j - 1: j - 1} if j > 1 else {}

        def apply(op, vec):
            out = Counter()
            for j, c in vec.items():
                for k, x in op(j).items():
                    out[k] += c * x
            return out

        for j in range(1, B + 1):
            ef = apply(e_op, apply(f_op, {j: 1}))
            fe = apply(f_op, apply(e_op, {j: 1}))
            comm = {k: ef.get(k, 0) - fe.get(k, 0) for k in set(ef) | set(fe)}
            comm = {k: x for k, x in comm.items() if x}
            hj = 2 * j - (B + 1)
            check(comm == ({j: hj} if hj else {}), f"[e,f]=h on x_{j}, B={B}")
        rel = relations(B)
        span = EchelonBasis()
        for v in rel:
            span.add(v)
        for op in (e_op, f_op):
            for v in rel:
                out = Counter()
                for (a, b), c in v.items():
                    for k, x in op(a).items():
                        out[(k, b)] += c * x
                    for k, x in op(b).items():
                        out[(a, k)] += c * x
                out = {k: x for k, x in out.items() if x}
                red, _ = span.reduce(out)
                check(not red, f"sl2 preserves R, B={B}")
    print("  sl_2: [e,f] = h on V and e, f preserve the relation space R (B <= 8)")


def koszul_dual_terms(B, r):
    """Basis of K_r = intersection of V^i (x) R (x) V^{r-2-i} (as dicts on words)."""
    if r == 0:
        return [{(): 1}]
    if r == 1:
        return [{(j,): 1} for j in range(1, B + 1)]
    msets = list(combinations_with_replacement(range(1, B + 1), r))
    conds = []
    for rest in combinations_with_replacement(range(1, B + 1), r - 2):
        for s in range(2, 2 * B + 1):
            cond = Counter()
            for j in range(1, B + 1):
                k = s - j
                if 1 <= k <= B:
                    cond[tuple(sorted(rest + (j, k)))] += 1
            cond = {k: x for k, x in cond.items() if x}
            if cond:
                conds.append(cond)
    basis = nullspace(conds, msets)
    out = []
    for vec in basis:
        tensor = {}
        for word in product(range(1, B + 1), repeat=r):
            val = vec.get(tuple(sorted(word)), 0)
            if val:
                tensor[word] = val
        out.append(tensor)
    return out


def check_koszul_complex():
    report = []
    for B, Mmax in [(1, 5), (2, 6), (3, 6), (4, 6), (5, 5), (6, 4), (7, 4)]:
        rel = relations(B)
        rmax = (B + 1) // 2
        K = {r: koszul_dual_terms(B, r) for r in range(0, rmax + 2)}
        for r in range(0, rmax + 2):
            got = [0] * (B * r + 1)
            for t in K[r]:
                ws = {sum(wd) for wd in t}
                check(len(ws) == 1, "homogeneous K_r basis")
                got[ws.pop()] += 1
            expect = A_B_r(B, r, B * r)
            check(got == expect, f"dim K_r B={B} r={r}")
        P = {Kk: remainder_series(Kk, Mmax, B * Mmax, B) for Kk in range(0, rmax + 1)}
        for m in range(1, Mmax + 1):
            for w in range(m, B * m + 1):
                def gens_U(r):
                    out = []
                    for u in product(range(1, B + 1), repeat=m - r):
                        for t in K[r]:
                            if sum(u) + sum(next(iter(t))) != w:
                                continue
                            out.append({u + wd: c for wd, c in t.items()})
                    return out

                def span_rank(*lists):
                    E = EchelonBasis()
                    for L in lists:
                        for v in L:
                            E.add(v)
                    return len(E)

                rank_d = {0: 0}
                dimX = {}
                for r in range(0, min(m, rmax) + 1):
                    base_X = ideal_generators(B, rel, m - r, m, w)
                    U = gens_U(r)
                    dimX[r] = span_rank(U, base_X) - span_rank(base_X)
                    if r >= 1:
                        base_d = ideal_generators(B, rel, m - r + 1, m, w)
                        rank_d[r] = span_rank(U, base_d) - span_rank(base_d)
                top = min(m, rmax)
                rank_d[top + 1] = 0
                for r in range(0, top + 1):
                    check(dimX[r] == rank_d[r] + rank_d[r + 1],
                          f"Koszul complex not exact at B={B} m={m} w={w} r={r}")
                # syzygies: W_0 = A_m, W_K = ker d_K
                for Kk in range(0, rmax + 1):
                    if Kk == 0:
                        dimW = dimX[0]
                    elif Kk <= top:
                        dimW = dimX[Kk] - rank_d[Kk]
                    else:
                        dimW = 0
                    check(dimW == P[Kk][m][w], f"syzygy character B={B} K={Kk} m={m} w={w}")
        report.append(f"B={B} (m<={Mmax})")
    print("  Koszul complex exact, dim K_r = A_{B,r}, and dim ker d_K = [q^w] P_{B,K,m}: "
          + ", ".join(report))


def check_equivariant_terms():
    for B in range(1, 12):
        for r in range(1, (B + 1) // 2 + 1):
            ell = B - 2 * r + 1
            # character of Sym^r Sym^ell C^2 in q = t^2, shifted: multisets of size r from {0..ell}
            ch = Counter(sum(c) for c in combinations_with_replacement(range(ell + 1), r))
            A = A_B_r(B, r)
            # t^{-r(B+1)} A(t^2) vs t^{-r ell} ch(t^2): exponents shift by r^2
            for n, x in enumerate(A):
                check(ch.get(n - r * r, 0) == x, f"(5.6) B={B} r={r}")
    print("  equation (5.6): (C_B)^*_r has the character of Sym^r Sym^{B-2r+1} C^2 (B <= 11)")


if __name__ == "__main__":
    check_groebner()
    check_functional_model()
    check_relations()
    check_A_dimensions()
    check_sl2()
    check_equivariant_terms()
    check_koszul_complex()
    print("check_algebra: OK")

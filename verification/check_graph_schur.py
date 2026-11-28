"""Section 7: graph-Schur hook specialization and Kaliszewski's hook formula.

Checks
  * the hook expansion s_{(m-K,1^K)} = sum_{r<=K} (-1)^{K-r} e_r h_{m-r}
    (as an identity a_delta * RHS = a_{lambda+delta} in m variables, m <= 5);
  * (7.1): e^G_r(q, ..., q^B) = A_{B,r}(q) and hence
    P_{B,K,m}(q) = s^G_{(m-K,1^K)}(q, ..., q^B)  (B <= 8);
  * the overlap with Kaliszewski: for each content nu (|nu| <= 6), the coefficient of
    the Schur function s_{(K+1, 1^{m-K-1})} in the chromatic symmetric function of
    G_nu equals prod(nu_j!) * sum over heaps of content nu of binom(rho - 1, K).
"""

from collections import Counter
from itertools import combinations, permutations, product
from math import comb, factorial, prod

from heaps import (A_B_r, check, poly_mul, reciprocal, remainder_series, restricted_words,
                   rho_word)


def pmul(a, b):
    out = Counter()
    for ea, ca in a.items():
        for eb, cb in b.items():
            out[tuple(x + y for x, y in zip(ea, eb))] += ca * cb
    return {k: v for k, v in out.items() if v}


def padd(a, b, s=1):
    out = Counter(a)
    for k, v in b.items():
        out[k] += s * v
    return {k: v for k, v in out.items() if v}


def perm_sign(p):
    s, seen = 1, [False] * len(p)
    for i in range(len(p)):
        if not seen[i]:
            j, L = i, 0
            while not seen[j]:
                seen[j] = True
                j = p[j]
                L += 1
            if L % 2 == 0:
                s = -s
    return s


def alternant(exps, n):
    out = {}
    for p in permutations(range(n)):
        e = [0] * n
        for i in range(n):
            e[p[i]] = exps[i]
        out = padd(out, {tuple(e): 1}, perm_sign(p))
    return out


def elem(r, n):
    out = {}
    for S in combinations(range(n), r):
        e = [0] * n
        for i in S:
            e[i] = 1
        out[tuple(e)] = out.get(tuple(e), 0) + 1
    return out


def complete(r, n):
    out = {}
    for S in product(range(n), repeat=r):
        if list(S) != sorted(S):
            continue
        e = [0] * n
        for i in S:
            e[i] += 1
        out[tuple(e)] = out.get(tuple(e), 0) + 1
    return out


def check_hook_expansion():
    for m in range(1, 6):
        n = m
        delta = list(range(n - 1, -1, -1))
        ad = alternant(delta, n)
        for K in range(0, m):
            lam = [m - K] + [1] * K + [0] * (n - K - 1)
            lhs = alternant([l + d for l, d in zip(lam, delta)], n)
            rhs = {}
            for r in range(0, K + 1):
                rhs = padd(rhs, pmul(elem(r, n), complete(m - r, n)), (-1) ** (K - r))
            check(pmul(ad, rhs) == lhs, f"hook expansion m={m} K={K}")
    print("  hook expansion s_(m-K,1^K) = sum (-1)^(K-r) e_r h_(m-r) (m <= 5)")


def check_specialization():
    N = 60
    for B in range(1, 9):
        # e^G_r at x_j = q^j: independent sets of the path weighted by label sums
        for r in range(0, B + 1):
            eg = [0] * (N + 1)
            for S in combinations(range(1, B + 1), r):
                if all(S[i + 1] - S[i] >= 2 for i in range(r - 1)) and sum(S) <= N:
                    eg[sum(S)] += 1
            check(eg == A_B_r(B, r, N), "e^G_r specialization")
        G, D = reciprocal(6, N, B)            # G[m] = h^G_m(q, ..., q^B)
        for K in range(0, 3):
            PB = remainder_series(K, 6, N, B)
            for m in range(K + 1, 7):
                acc = [0] * (N + 1)
                for r in range(0, K + 1):
                    pr = poly_mul(A_B_r(B, r, N), G[m - r], N)
                    acc = [x + (-1) ** (K - r) * y for x, y in zip(acc, pr)]
                check(acc == PB[m], f"(7.1) B={B} K={K} m={m}")
    print("  (7.1): P_{B,K,m}(q) = s^G_{(m-K,1^K)}(q, ..., q^B) (B <= 8)")


def chromatic_tally(nu):
    """Map exponent vector -> number of proper colorings of G_nu with n = |nu| colours."""
    verts = [j for j, a in enumerate(nu) for _ in range(a)]
    n = len(verts)
    edges = [(u, v) for u in range(n) for v in range(u + 1, n) if abs(verts[u] - verts[v]) <= 1]
    tally = Counter()
    for col in product(range(n), repeat=n):
        if all(col[u] != col[v] for u, v in edges):
            e = [0] * n
            for c in col:
                e[c] += 1
            tally[tuple(e)] += 1
    return tally, n


def schur_coefficient(tally, lam, n):
    delta = list(range(n - 1, -1, -1))
    target = [l + d for l, d in zip(lam, delta)]
    tot = 0
    for p in permutations(range(n)):
        sd = [0] * n
        for i in range(n):
            sd[p[i]] = delta[i]
        alpha = tuple(t - s for t, s in zip(target, sd))
        if min(alpha) < 0:
            continue
        tot += perm_sign(p) * tally.get(alpha, 0)
    return tot


def heap_side(nu, K):
    m = sum(nu)
    labels = [j + 1 for j, a in enumerate(nu) for _ in range(a)]
    total = 0
    for w in set(permutations(labels)):
        if all(w[i + 1] <= w[i] + 1 for i in range(m - 1)):
            total += comb(rho_word(w) - 1, K)
    return prod(factorial(a) for a in nu) * total


def check_kaliszewski():
    contents = [(1,), (2,), (1, 1), (2, 1), (1, 2), (1, 0, 1), (1, 1, 1), (2, 2), (3, 1), (2, 1, 1),
                (1, 2, 1), (1, 1, 1, 1), (1, 0, 1, 1), (2, 1, 2), (1, 3, 1), (2, 2, 1), (3, 2),
                (1, 1, 1, 1, 1), (1, 2, 1, 1), (2, 1, 1, 1), (1, 1, 2, 1, 1), (2, 2, 2), (1, 2, 2, 1)]
    count = 0
    for nu in contents:
        tally, n = chromatic_tally(nu)
        m = sum(nu)
        for K in range(0, m):
            lam = [K + 1] + [1] * (m - K - 1)
            lam += [0] * (n - len(lam))
            check(schur_coefficient(tally, lam, n) == heap_side(nu, K),
                  f"Kaliszewski overlap nu={nu} K={K}")
            count += 1
    print(f"  Kaliszewski: [s_(K+1,1^(m-K-1))] X_(G_nu) = prod nu_j! * sum_H binom(rho-1,K) "
          f"({count} cases, |nu| <= 6)")


if __name__ == "__main__":
    check_hook_expansion()
    check_specialization()
    check_kaliszewski()
    print("check_graph_schur: OK")

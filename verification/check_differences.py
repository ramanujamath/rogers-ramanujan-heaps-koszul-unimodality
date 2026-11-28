"""Section 6: first differences, strict growth, and the finite-bound correction.

Checks
  * Proposition 6.1: raising the first letter is an injection on marked words; the
    complement is the two boundary classes, enumerated by (1-q)P_{K,m};
  * Corollary 6.2: formula (6.1) for (1-q)P_{K,m};
  * Theorem 6.3: strict growth p(n) > p(n-1) for n >= L when m >= 3, K <= m-2;
    the explicit witness words of the proof; formulas (6.3)-(6.5);
  * Theorem 6.4: P_{K,m} - P_{B,K,m} = q^{L+beta} + O(q^{L+beta+1}), beta = B-2K, and is
    coefficientwise nonnegative;
  * Corollary 6.5: stable multiplicities equal boundary-word counts, and
    mu_beta = [q^{L+beta}](1-q)P_{K,m} - 1; the example m = 4, K = 1, B = 5.
"""

from itertools import combinations
from math import comb

from heaps import (check, geometric, inv_q_pochhammer, is_restricted, poly_mul,
                   remainder_dp, remainder_series, restricted_words, roof_set, series_list)


def marked_words(m, K, N):
    for c in restricted_words(m, N):
        for S in combinations(roof_set(c), K):
            yield c, frozenset(S)


def boundary_class(c, S):
    v = c[1:]
    if 1 not in S and c[0] == max(1, v[0] - 1):
        return 1
    if 1 in S and c[0] == 2 + max(v):
        return 2
    return 0


def diff(p):
    return [p[0]] + [p[n] - p[n - 1] for n in range(1, len(p))]


def check_injection():
    N = 30
    for m in range(1, 7):
        for K in range(0, m):
            words = set(marked_words(m, K, N))
            image = set()
            for c, S in words:
                if sum(c) + 1 > N:
                    continue
                d = (c[0] + 1,) + c[1:]
                check(is_restricted(d) and set(S) <= set(roof_set(d)), "image is a marked word")
                image.add((d, S))
            check(image <= words, "image inside marked words")
            outside = [(c, S) for c, S in words if (c, S) not in image]
            if m >= 2:
                for c, S in outside:
                    check(boundary_class(c, S) in (1, 2), f"non-boundary word outside image {c},{S}")
                for c, S in words:
                    if boundary_class(c, S):
                        check((c, S) not in image, "boundary word in image")
            else:
                check(outside == ([((1,), frozenset())] if K == 0 else []), "m = 1 boundary")
            gen = [0] * (N + 1)
            for c, S in outside:
                gen[sum(c)] += 1
            P = remainder_dp(K, m, N)
            check(gen == diff(P), f"(1-q)P_{K},{m} = boundary words")
    print("  Proposition 6.1: injection and boundary classes (m <= 6, n <= 30)")


def check_formula_6_1():
    N = 40
    for m in range(2, 8):
        for K in range(0, m):
            out = [0] * (N + 1)
            for v in restricted_words(m - 1, N):
                R1 = len(roof_set(v))                # = R(v) - 1
                a = max(1, v[0] - 1)
                b = max(v) + 2
                if sum(v) + a <= N:
                    out[sum(v) + a] += comb(R1, K)
                if K >= 1 and sum(v) + b <= N:
                    out[sum(v) + b] += comb(R1, K - 1)
            check(out == diff(remainder_dp(K, m, N)), f"(6.1) K={K} m={m}")
    print("  Corollary 6.2: formula (6.1) (m <= 7, n <= 40)")


def check_strict_growth():
    N = 80
    for m in range(3, 10):
        for K in range(0, m - 1):
            p = remainder_dp(K, m, N)
            L = m + K * (K + 1)
            for n in range(L, N + 1):
                check(p[n] > p[n - 1], f"strict growth K={K} m={m} n={n}")
    print("  Theorem 6.3: strict growth for 3 <= m <= 9, 0 <= K <= m-2, n <= 80")


def witness_words():
    """The explicit boundary words of the proof of Theorem 6.3."""
    W = []                                   # (K, word, marked set, class, weight)
    W.append((0, (1, 1, 1), set(), 1))
    for a in range(1, 12):
        W.append((0, (a, a + 1, 1), set(), 1))
        W.append((0, (a, a + 1, 2), set(), 1))
    for t in range(0, 12):
        W.append((1, (3 + t, 1 + t, 1), {1}, 2))
        W.append((1, (4 + t, 2 + t, 2), {1}, 2))
    W.append((1, (2, 3, 1), {2}, 1))
    for t in range(0, 12):
        W.append((2, (5 + t, 3 + t, 1, 1), {1, 2}, 2))
        if t >= 1:
            W.append((2, (5 + t, 3 + t, 2, 1), {1, 2}, 2))
    W.append((2, (5, 2, 3, 1), {1, 3}, 2))
    for K in range(3, 8):
        for t in range(0, 6):
            tail = list(range(2 * K - 3, 0, -2))            # 2K-3, ..., 3, 1
            W.append((K, tuple([2 * K + 1 + t, 2 * K - 1 + t] + tail + [1]), None, 2))
            tail2 = list(range(2 * K - 3, 4, -2))            # 2K-3, ..., 5
            W.append((K, tuple([2 * K + 1 + t, 2 * K - 1 + t] + tail2 + [2, 3, 1]), None, 2))
    return W


def check_witnesses():
    covered = {}
    for K, c, S, cls in witness_words():
        check(is_restricted(c), f"witness {c} restricted")
        roofs = set(roof_set(c))
        if S is None:                        # K >= 3 families: mark every nonfinal roof
            check(len(roofs) == K, f"witness {c} has K roofs")
            S = roofs
        check(len(S) == K and S <= roofs, f"witness {c} marking")
        check(boundary_class(c, frozenset(S)) == cls, f"witness {c} boundary class")
        m = len(c)
        check(m == (3 if K == 0 else K + 2), "witness length")
        covered.setdefault(K, set()).add(sum(c))
    for K, ws in covered.items():
        m = 3 if K == 0 else K + 2
        L = m + K * (K + 1)
        for n in range(L, L + 12):
            check(n in ws, f"weight {n} not covered for K={K}")
    print("  Theorem 6.3: the explicit witness words are boundary words covering every weight >= L "
          "(K <= 7)")


def check_exceptions():
    N = 60
    check(diff(remainder_dp(0, 1, N)) == series_list([0, 1], N), "(6.3)")
    expect = [0] * (N + 1)
    expect[2] = 1
    for n in range(3, N + 1, 2):
        expect[n] += 1
    check(diff(remainder_dp(0, 2, N)) == expect, "(6.4)")
    for m in range(2, 8):
        prod = [0] * (N + 1)
        if m * m <= N:
            prod[m * m] = 1
        for j in range(2, m + 1):
            prod = poly_mul(prod, geometric(j, N), N)
        d = diff(remainder_dp(m - 1, m, N))
        check(d == prod, f"(6.5) m={m}")
        if m >= 3:
            zeros = [n for n in range(m * m, N + 1) if d[n] == 0]
            check(zeros == [m * m + 1], f"single exception m={m}")
    print("  formulas (6.3)-(6.5); for K = m-1 >= 2 the only zero difference beyond m^2 is at m^2+1")


def check_onset():
    N = 60
    count = 0
    for K in range(0, 3):
        for m in range(K + 1, 7):
            P = remainder_dp(K, m, N)
            L = m + K * (K + 1)
            for B in range(max(2, 2 * K + 1), 12):
                beta = B - 2 * K
                if L + beta > N:
                    continue
                PB = remainder_dp(K, m, N, B)
                dlt = [x - y for x, y in zip(P, PB)]
                check(all(x >= 0 for x in dlt), "nonnegative difference")
                first = next(n for n, x in enumerate(dlt) if x)
                check(first == L + beta and dlt[first] == 1, f"onset K={K} m={m} B={B}")
                count += 1
    print(f"  Theorem 6.4: first correction is exactly q^(L+B-2K) ({count} cases)")


def check_stable_multiplicities():
    count = 0
    for K in range(0, 3):
        for m in range(K + 1, 7):
            L = m + K * (K + 1)
            for B in range(max(2, 2 * K + 1), 10):
                U = B * m - K * (K + 1)
                N = U - L
                pB = remainder_dp(K, m, U, B)
                p = remainder_dp(K, m, U)
                mu = [pB[L + j] - pB[L + j - 1] for j in range(N // 2 + 1)]
                d = diff(p)
                beta = B - 2 * K
                for j in range(0, min(beta, N // 2 + 1)):
                    check(mu[j] == d[L + j], f"stable multiplicity K={K} m={m} B={B} j={j}")
                    if m >= 3 and K <= m - 2:
                        check(mu[j] > 0, "positive stable multiplicity")
                if beta <= N // 2:
                    check(mu[beta] == d[L + beta] - 1, f"mu_beta K={K} m={m} B={B}")
                count += 1
    # example
    d = diff(remainder_dp(1, 4, 20))
    check(d[6:13] == [1, 2, 3, 5, 5, 8, 8], "example first differences")
    pB = remainder_dp(1, 4, 20, 5)
    mu = [pB[6 + j] - pB[5 + j] for j in range(7)]
    check(mu[:4] == [1, 2, 3, 4], "example multiplicities")
    print(f"  Corollary 6.5: stable multiplicities and mu_beta ({count} cases); "
          "example m=4, K=1: differences 1,2,3,5,5,8,8 and mu = 1,2,3,4 at B = 5")


if __name__ == "__main__":
    check_injection()
    check_formula_6_1()
    check_strict_growth()
    check_witnesses()
    check_exceptions()
    check_onset()
    check_stable_multiplicities()
    print("check_differences: OK")

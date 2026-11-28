"""Section 3: edge shuffles and the positive expansions.

Checks
  * Lemma 3.2: for each content, heaps are counted by independent edge shuffles;
    orienting each edge toward the label that occurs last, the number of heaps with
    orientation O is Omega(a,O) and the number of maximal pieces is sink(O);
  * Theorem 3.1: formulas (3.2) (unbounded) and (3.3) (bounded) agree with the
    series definition of the remainders;
  * the example a = (1,1,1), J = {} contributing q^6/(1-q^3) to P_{1,3};
  * Corollary 3.4: (q;q)_m P_{K,m} is a polynomial, and the leading asymptotic
    binom(m-1,K) n^{m-1}/(m!(m-1)!);
  * the first slice P_{K,K+1} = q^{(K+1)^2}/(q;q)_{K+1}, P_{B,K,K+1} = A_{B,K+1}.
"""

from fractions import Fraction
from itertools import product
from math import comb, factorial

from heaps import (A_B_r, check, geometric, inv_q_pochhammer, poly_mul, remainder_series,
                   restricted_words, rho_word, series_list)


def compositions(m):
    if m == 0:
        yield ()
        return
    for first in range(1, m + 1):
        for rest in compositions(m - first):
            yield (first,) + rest


def subsets(n):
    for mask in range(1 << n):
        yield [i + 1 for i in range(n) if mask >> i & 1]


def orientations(s, J):
    """Yield (edges, sink count, Omega numerator data) for forest F_J on [s]."""
    edges = [i for i in range(1, s) if i not in J]
    for dirs in product((0, 1), repeat=len(edges)):
        out = []          # list of (tail, head)
        for e, d in zip(edges, dirs):
            out.append((e, e + 1) if d == 0 else (e + 1, e))
        tails = {t for t, _ in out}
        sinks = sum(1 for v in range(1, s + 1) if v not in tails)
        yield out, sinks


def Omega(a, arcs):
    val = 1
    for i, j in arcs:
        val *= comb(a[i - 1] + a[j - 1] - 1, a[i - 1])
    return val


def C_K(a, J, K):
    s = len(a)
    return sum(comb(sinks - 1, K) * Omega(a, arcs) for arcs, sinks in orientations(s, set(J)))


def b_and_T(a, J):
    s = len(a)
    T = {j: sum(a[j:]) for j in range(1, s)}
    b = sum((i + 1) * a[i] for i in range(s)) + sum(T[j] for j in J)
    return b, T


def complete_h(ell, steps, N):
    """h_ell(q^{e_0}, ..., q^{e_t}) as a polynomial (coefficients up to q^N)."""
    if ell < 0:
        return [0] * (N + 1)
    # dp over variables: number of ways to distribute ell among variables
    dp = [[0] * (N + 1) for _ in range(ell + 1)]
    dp[0][0] = 1
    for e in steps:
        new = [row[:] for row in dp]
        # each variable may be used any number of times (unbounded knapsack)
        for used in range(1, ell + 1):
            for n in range(e, N + 1):
                new[used][n] += new[used - 1][n - e]
        dp = new
    return dp[ell]


def expansion_unbounded(K, m, N):
    out = [0] * (N + 1)
    for a in compositions(m):
        s = len(a)
        for J in subsets(s - 1):
            c = C_K(a, J, K)
            if c == 0:
                continue
            b, T = b_and_T(a, J)
            if b > N:
                continue
            ser = [0] * (N + 1)
            ser[b] = c
            ser = poly_mul(ser, geometric(m, N), N)
            for j in J:
                ser = poly_mul(ser, geometric(T[j], N), N)
            out = [x + y for x, y in zip(out, ser)]
    return out


def expansion_bounded(B, K, m, N):
    out = [0] * (N + 1)
    for a in compositions(m):
        s = len(a)
        for J in subsets(s - 1):
            ell = B - s - len(J)
            if ell < 0:
                continue
            c = C_K(a, J, K)
            if c == 0:
                continue
            b, T = b_and_T(a, J)
            if b > N:
                continue
            h = complete_h(ell, [0, m] + [T[j] for j in J], N)
            ser = [0] * (N + 1)
            for n in range(N + 1 - b):
                ser[n + b] = c * h[n]
            out = [x + y for x, y in zip(out, ser)]
    return out


def check_lemma_3_2():
    count = 0
    for a in [(1, 1, 1), (2, 1), (1, 2), (2, 2), (1, 2, 1), (2, 1, 2), (3, 1, 2), (1, 1, 1, 1),
              (2, 2, 1), (1, 3, 1), (2, 1, 1, 1)]:
        for J in subsets(len(a) - 1):
            # place labels: j_1 = 1, j_{i+1} = j_i + 1 (i not in J) or + 2 (i in J)
            labels = [1]
            for i in range(1, len(a)):
                labels.append(labels[-1] + (2 if i in J else 1))
            m = sum(a)
            content = {labels[i]: a[i] for i in range(len(a))}
            tally = {}
            for c in restricted_words(m, sum(l * x for l, x in content.items()), max(labels)):
                if any(c.count(l) != content.get(l, 0) for l in set(c) | set(content)):
                    continue
                arcs = []
                for i in range(1, len(a)):
                    if i in J:
                        continue
                    x, y = labels[i - 1], labels[i]
                    last = [l for l in c if l in (x, y)][-1]
                    arcs.append((i, i + 1) if last == y else (i + 1, i))
                key = tuple(sorted(arcs))
                tally.setdefault(key, []).append(rho_word(c))
            for arcs, sinks in orientations(len(a), set(J)):
                key = tuple(sorted(arcs))
                got = tally.get(key, [])
                check(len(got) == Omega(a, arcs), f"Omega for a={a}, J={J}, O={arcs}")
                check(all(r == sinks for r in got), f"sinks for a={a}, J={J}")
                count += 1
    print(f"  Lemma 3.2: heap counts per orientation = Omega(a,O), rho = sinks ({count} cases)")


def check_theorem_3_1():
    N = 36
    for K in range(0, 4):
        P = remainder_series(K, 6, N)
        for m in range(K + 1, 7):
            check(expansion_unbounded(K, m, N) == P[m], f"(3.2) K={K} m={m}")
    for B in range(1, 8):
        for K in range(0, 3):
            PB = remainder_series(K, 5, N, B)
            for m in range(K + 1, 6):
                check(expansion_bounded(B, K, m, N) == PB[m], f"(3.3) B={B} K={K} m={m}")
    print("  Theorem 3.1: expansions (3.2) and (3.3) match the series "
          "(K <= 3, m <= 6; B <= 7, K <= 2, m <= 5; n <= 36)")
    # example
    a, J = (1, 1, 1), []
    check(C_K(a, J, 1) == 1 and b_and_T(a, J)[0] == 6, "example a=(1,1,1)")
    print("  example: a = (1,1,1), J = {} gives C_1 = 1 and q^6/(1-q^3)")


def check_corollary_3_3():
    N = 60
    for K in range(0, 4):
        P = remainder_series(K, 6, N)
        for m in range(K + 1, 7):
            poch = [1] + [0] * N
            for j in range(1, m + 1):
                f = [0] * (N + 1)
                f[0], f[j] = 1, -1
                poch = poly_mul(poch, f, N)
            prod = poly_mul(P[m], poch, N)
            # the numerator is a polynomial: its tail must vanish well below N
            deg_bound = 3 * m * m
            if deg_bound < N:
                check(all(x == 0 for x in prod[deg_bound + 1:]), f"denominator K={K} m={m}")
    # asymptotic: use the exact expansion with a long tail
    for K, m in [(0, 2), (1, 3), (0, 3), (2, 4), (1, 4)]:
        N = 1500 if m <= 3 else 600
        p = expansion_unbounded(K, m, N)
        lead = Fraction(comb(m - 1, K), factorial(m) * factorial(m - 1))
        ratio = p[N] / (float(lead) * N ** (m - 1))
        check(abs(ratio - 1) < 4.0 * m * m / N, f"asymptotic K={K} m={m}: ratio {ratio}")
    print("  Corollary 3.4: (q;q)_m P_{K,m} is a polynomial; leading term "
          "binom(m-1,K) n^{m-1}/(m!(m-1)!) confirmed")


def check_first_slice():
    N = 50
    for K in range(0, 5):
        P = remainder_series(K, K + 1, N)
        r = K + 1
        expect = series_list([0] * (r * r) + inv_q_pochhammer(r, N), N)
        check(P[r] == expect, f"first slice K={K}")
        for B in range(1, 12):
            PB = remainder_series(K, K + 1, N, B)
            check(PB[r] == A_B_r(B, r, N), f"bounded first slice B={B} K={K}")
    print("  first slice: P_{K,K+1} = q^{(K+1)^2}/(q;q)_{K+1} and P_{B,K,K+1} = A_{B,K+1}")


if __name__ == "__main__":
    check_lemma_3_2()
    check_theorem_3_1()
    check_corollary_3_3()
    check_first_slice()
    print("check_expansions: OK")

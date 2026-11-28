"""Sections 4 and 5 (numerical side): support, symmetry, unimodality, intervals.

Checks, for B <= 14, K <= 4, m <= 7 (all coefficients exactly):
  * Theorem 4.1: P_{B,K,m} != 0 iff m >= K+1 and B >= 2K+1; positive exactly on
    [m + K(K+1), Bm - K(K+1)]; extreme coefficients 1; symmetry about m(B+1)/2;
  * unbounded support: [q^n]P_{K,m} > 0 iff m >= K+1 and n >= m+K(K+1), first coefficient 1;
  * Theorem 5.4 (numerical consequence): symmetric and unimodal;
  * Corollary 5.5: nonnegative interval multiplicities, mu_0 = 1, and the example
    P_{5,1,4} = q^6([13] + 2q[11] + 3q^2[9] + 4q^3[7] + 2q^4[5] + 3q^5[3]);
  * the log-concavity counterexample P_{4,0,2};
  * Corollary 5.7: coefficients of P_{K,m} are nondecreasing.
"""

from heaps import check, remainder_series


def trim(p):
    while p and p[-1] == 0:
        p = p[:-1]
    return p


def check_finite():
    cases = 0
    for B in range(1, 15):
        Nmax = 7 * B + 2
        for K in range(0, 5):
            P = remainder_series(K, 7, Nmax, B)
            for m in range(1, 8):
                p = P[m]
                nonzero = any(p)
                check(nonzero == (m >= K + 1 and B >= 2 * K + 1), f"nonvanishing B={B} K={K} m={m}")
                if not nonzero:
                    continue
                L, U = m + K * (K + 1), B * m - K * (K + 1)
                support = [n for n, x in enumerate(p) if x]
                check(all(x >= 0 for x in p), "nonnegative")
                check(support == list(range(L, U + 1)), f"support B={B} K={K} m={m}")
                check(p[L] == 1 and p[U] == 1, "extreme coefficients")
                c2 = m * (B + 1)
                check(all(p[n] == p[c2 - n] for n in range(L, U + 1)), "symmetry")
                half = [p[n] for n in range(L, c2 // 2 + 1)]
                check(all(half[i] <= half[i + 1] for i in range(len(half) - 1)), "unimodal")
                # interval multiplicities
                N = U - L
                mu = [p[L + j] - (p[L + j - 1] if j else 0) for j in range(N // 2 + 1)]
                check(all(x >= 0 for x in mu) and mu[0] == 1, "interval multiplicities")
                recon = [0] * (Nmax + 1)
                for j, x in enumerate(mu):
                    for n in range(L + j, U - j + 1):
                        recon[n] += x
                check(recon == p, "interval reconstruction")
                cases += 1
    print(f"  Theorem 4.1, Theorem 5.4, Corollary 5.5 (numerics): {cases} nonzero polynomials")


def check_example():
    P = remainder_series(1, 4, 40, 5)[4]
    target = [0] * 41
    for shift, mult, length in [(0, 1, 13), (1, 2, 11), (2, 3, 9), (3, 4, 7), (4, 2, 5), (5, 3, 3)]:
        for n in range(6 + shift, 6 + shift + length):
            target[n] += mult
    check(P == target, "P_{5,1,4} interval expansion")
    print("  example P_{5,1,4}: multiplicities 1,2,3,4,2,3 for highest weights 12,...,2")


def check_log_concavity():
    p = trim(remainder_series(0, 2, 20, 4)[2])
    check(p == [0, 0, 1, 2, 2, 3, 2, 2, 1], "P_{4,0,2}")
    check(p[4] ** 2 < p[3] * p[5], "log-concavity fails")
    print("  P_{4,0,2} = q^2(1+2q+2q^2+3q^3+2q^4+2q^5+q^6): 2^2 < 2*3, not log-concave")


def check_unbounded():
    N = 70
    for K in range(0, 5):
        P = remainder_series(K, 8, N)
        for m in range(1, 9):
            p = P[m]
            L = m + K * (K + 1)
            for n in range(N + 1):
                check((p[n] > 0) == (m >= K + 1 and n >= L), f"unbounded support K={K} m={m} n={n}")
            if m >= K + 1 and L <= N:
                check(p[L] == 1, "first coefficient 1")
            check(all(p[n] <= p[n + 1] for n in range(N)), f"monotone K={K} m={m}")
    print("  unbounded support, first coefficient 1, and Corollary 5.7 monotonicity "
          "(K <= 4, m <= 8, n <= 70)")


if __name__ == "__main__":
    check_finite()
    check_example()
    check_log_concavity()
    check_unbounded()
    print("check_support: OK")

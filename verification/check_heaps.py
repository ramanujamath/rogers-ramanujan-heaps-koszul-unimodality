"""Section 2: heaps, normal words, and the roof statistic.

Checks
  * A_{B,r} = q^{r^2} [B-r+1 choose r]_q, and A_{B,r} = 0 when 2r-1 > B   (eq. (1.3)).
  * every commutation class of words over [B] contains exactly one restricted word,
    and the number of maximal pieces equals 1 + #(non-final roof positions)
    (Proposition 2.3);
  * E_K = sum over heaps of binom(rho-1, K) z^|H| q^wt(H), bounded and unbounded
    (Proposition 2.1), compared with the series definition;
  * the all-K generating function sum_H u^rho z^|H| q^wt = D((1-u)z,q)/D(z,q)
    (Corollary 2.2);
  * the worked example of Figure 1.
"""

from itertools import product
from math import comb

from heaps import (A_B_r, A_B_r_brute, check, commutation_class, is_restricted,
                   maximal_pieces_of_word, reciprocal, remainder_dp, remainder_series,
                   rho_word, roof_set, series_list, D_coeffs, poly_mul)


def check_A():
    for B in range(1, 13):
        for r in range(0, 8):
            a, b = A_B_r(B, r), A_B_r_brute(B, r)
            L = max(len(a), len(b))
            check(series_list(a, L) == series_list(b, L), f"A_{B},{r}")
    print("  A_{B,r} = q^{r^2}[B-r+1, r]_q for B <= 12, r <= 7")


def check_normal_forms():
    total = 0
    for B in range(1, 6):
        for m in range(1, 7 if B <= 3 else 6):
            seen = set()
            for w in product(range(1, B + 1), repeat=m):
                if w in seen:
                    continue
                cls = commutation_class(w)
                seen |= cls
                reps = [v for v in cls if is_restricted(v)]
                check(len(reps) == 1, f"class of {w} has {len(reps)} restricted words")
                rho = {maximal_pieces_of_word(v) for v in cls}
                check(len(rho) == 1, "rho not a class invariant")
                check(rho.pop() == rho_word(reps[0]), f"rho(H) != rho(c) on {reps[0]}")
                total += 1
    print(f"  unique restricted representative and rho(H) = rho(c): {total} heaps (B <= 5)")


def check_remainders():
    M, N = 7, 40
    for K in range(0, 5):
        P = remainder_series(K, M, N)
        for m in range(1, M + 1):
            check(P[m] == remainder_dp(K, m, N), f"E_{K}, m={m}")
        for B in range(1, 9):
            PB = remainder_series(K, M, N, B)
            for m in range(1, M + 1):
                check(PB[m] == remainder_dp(K, m, N, B), f"E_{B},{K}, m={m}")
            check(PB[0] == [0] * (N + 1), "m = 0 component")
    print("  Proposition 2.1/2.3: series definition = roof-weighted words "
          "(K <= 4, m <= 7, n <= 40, B <= 8 and B = infinity)")


def check_all_K():
    # coefficient of u^t: number of heaps with exactly t maximal pieces
    M, N = 6, 30
    for B in (None, 4, 6):
        G, D = reciprocal(M, N, B)
        # D((1-u)z, q)/D(z,q): coefficient of z^m u^t
        for m in range(1, M + 1):
            for t in range(0, m + 1):
                acc = [0] * (N + 1)
                for r in range(0, m + 1):
                    # [(z)^r] D((1-u)z) = (-1)^r (1-u)^r D_r ; [u^t](1-u)^r = (-1)^t C(r,t)
                    coef = (-1) ** r * (-1) ** t * comb(r, t)
                    if coef == 0:
                        continue
                    prod = poly_mul(D[r], G[m - r], N)
                    for n in range(N + 1):
                        acc[n] += coef * prod[n]
                # direct count
                from heaps import restricted_words
                direct = [0] * (N + 1)
                for c in restricted_words(m, N, B):
                    if rho_word(c) == t:
                        direct[sum(c)] += 1
                check(acc == direct, f"Cor 2.2 B={B} m={m} t={t}")
    print("  Corollary 2.2: D((1-u)z,q)/D(z,q) counts heaps by maximal pieces")


def check_figure():
    c = (6, 4, 1, 2)
    check(is_restricted(c) and sum(c) == 13 and rho_word(c) == 3, "figure word")
    check(roof_set(c) == [1, 2], "figure roofs")
    check(comb(rho_word(c) - 1, 1) == 2 and comb(rho_word(c) - 1, 2) == 1, "figure weights")
    check(maximal_pieces_of_word(c) == 3, "figure maximal pieces")
    print("  Figure 1: c = (6,4,1,2) has rho(c) = 3, weight 13, contributions 2 and 1")


if __name__ == "__main__":
    check_A()
    check_normal_forms()
    check_remainders()
    check_all_K()
    check_figure()
    print("check_heaps: OK")

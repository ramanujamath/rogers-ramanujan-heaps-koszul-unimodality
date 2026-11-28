"""Shared tools: truncated series, restricted words, heaps, and the remainders.

Conventions follow the manuscript.
  * A bivariate series in z and q is a list S with S[m][n] = [z^m q^n] S,
    truncated at m <= M and n <= N.
  * A restricted word is a tuple (c_1, ..., c_m) of positive integers with
    c_{i+1} <= c_i + 1.
  * roof_set(c) is the set of non-final roof positions (1-based); the number of
    maximal pieces of the corresponding heap is rho(c) = 1 + len(roof_set(c)).
"""

from functools import lru_cache
from math import comb


def check(cond, msg):
    if not cond:
        raise AssertionError(msg)


# ---------------------------------------------------------------- q-series

def poly_mul(a, b, N):
    out = [0] * (N + 1)
    for i, x in enumerate(a):
        if x == 0 or i > N:
            continue
        for j, y in enumerate(b):
            if i + j > N:
                break
            out[i + j] += x * y
    return out


def inv_q_pochhammer(r, N):
    """Coefficients of 1/(q;q)_r up to q^N."""
    out = [1] + [0] * N
    for j in range(1, r + 1):
        for n in range(j, N + 1):
            out[n] += out[n - j]
    return out


def geometric(step, N):
    """1/(1-q^step) up to q^N."""
    return [1 if n % step == 0 else 0 for n in range(N + 1)]


@lru_cache(maxsize=None)
def _gauss(n, r):
    if r < 0 or r > n:
        return (0,)
    if r == 0 or r == n:
        return (1,)
    a = _gauss(n - 1, r - 1)
    b = _gauss(n - 1, r)
    deg = r * (n - r)
    out = [0] * (deg + 1)
    for i, x in enumerate(a):
        out[i] += x
    for i, x in enumerate(b):
        out[i + r] += x
    return tuple(out)


def gaussian(n, r):
    """Gaussian polynomial [n choose r]_q as a coefficient list (Pascal recursion)."""
    return list(_gauss(n, r))


def A_B_r(B, r, N=None):
    """A_{B,r}(q): sum of q^{j_1+...+j_r} over r labels in [B] with gaps >= 2."""
    if r == 0:
        out = [1]
    elif 2 * r - 1 > B:
        out = [0]
    else:
        g = gaussian(B - r + 1, r)
        out = [0] * (r * r) + g
    if N is not None:
        out = (out + [0] * (N + 1))[:N + 1]
    return out


def A_B_r_brute(B, r):
    from itertools import combinations
    out = [0] * (B * r + 1)
    for S in combinations(range(1, B + 1), r):
        if all(S[i + 1] - S[i] >= 2 for i in range(r - 1)):
            out[sum(S)] += 1
    return out


def D_coeffs(M, N, B=None):
    """List D[r] = q-series of [(-z)^r] D (or D_B), up to r <= M and q^N."""
    D = []
    for r in range(M + 1):
        if B is None:
            s = inv_q_pochhammer(r, N)
            s = [0] * (r * r) + s
            s = s[:N + 1] + [0] * max(0, N + 1 - len(s))
        else:
            s = A_B_r(B, r, N)
        D.append(s[:N + 1])
    return D


def reciprocal(M, N, B=None):
    """G[m] = [z^m] 1/D(z,q) (or 1/D_B) up to q^N."""
    D = D_coeffs(M, N, B)
    G = [[1] + [0] * N]
    for m in range(1, M + 1):
        acc = [0] * (N + 1)
        for r in range(1, m + 1):
            sign = -1 if r % 2 else 1          # (-z)^r contributes (-1)^r
            prod = poly_mul(D[r], G[m - r], N)
            # G = -sum_{r>=1} (-1)^r D_r G_{m-r}
            for n in range(N + 1):
                acc[n] -= sign * prod[n]
        G.append(acc)
    return G, D


def remainder_series(K, M, N, B=None):
    """P[m] = [z^m] E_K (or E_{B,K}) for 0 <= m <= M, up to q^N."""
    G, D = reciprocal(M, N, B)
    P = []
    for m in range(M + 1):
        acc = [0] * (N + 1)
        for r in range(0, min(K, m) + 1):
            sign = -1 if r % 2 else 1
            prod = poly_mul(D[r], G[m - r], N)
            for n in range(N + 1):
                acc[n] += sign * prod[n]
        if m == 0:
            acc[0] -= 1
        if K % 2:
            acc = [-x for x in acc]
        P.append(acc)
    return P


# ---------------------------------------------------------------- words

def roof_set(c):
    """Non-final roof positions of a word (1-based)."""
    m = len(c)
    out = []
    suffix_max = 0
    for i in range(m - 1, 0, -1):            # i is 0-based index of c_i, i < m-1
        suffix_max = max(suffix_max, c[i])
        if c[i - 1] >= 2 + suffix_max:
            out.append(i)                     # 1-based position i
    return sorted(out)


def rho_word(c):
    return 1 + len(roof_set(c)) if c else 0


def is_restricted(c):
    return all(c[i + 1] <= c[i] + 1 for i in range(len(c) - 1))


def restricted_words(m, N, B=None):
    """All restricted words of length m and weight <= N (labels <= B if given)."""
    top = N if B is None else min(B, N)
    out = []

    def rec(prefix, w):
        if len(prefix) == m:
            out.append(tuple(prefix))
            return
        rest = m - len(prefix) - 1
        hi = top if not prefix else min(top, prefix[-1] + 1)
        for c in range(1, hi + 1):
            if w + c + rest <= N:
                prefix.append(c)
                rec(prefix, w + c)
                prefix.pop()
    rec([], 0)
    return out


def remainder_from_words(K, m, N, B=None):
    """[q^n] sum over restricted words of binom(rho-1, K), n <= N."""
    out = [0] * (N + 1)
    for c in restricted_words(m, N, B):
        out[sum(c)] += comb(rho_word(c) - 1, K)
    return out


def remainder_dp(K, m, N, B=None):
    """Same as remainder_from_words, via a right-to-left dynamic program.

    State after reading a suffix: (first letter, suffix max, #nonfinal roofs, weight).
    """
    top = N if B is None else min(B, N)
    states = {}
    for c in range(1, top + 1):
        if c <= N:
            states[(c, c, 0, c)] = 1
    for _ in range(m - 1):
        new = {}
        for (f, mx, roofs, w), cnt in states.items():
            for c in range(max(1, f - 1), top + 1):
                if w + c > N:
                    break
                key = (c, max(mx, c), roofs + (1 if c >= 2 + mx else 0), w + c)
                new[key] = new.get(key, 0) + cnt
        states = new
    out = [0] * (N + 1)
    for (f, mx, roofs, w), cnt in states.items():
        out[w] += cnt * comb(roofs, K)
    return out


# ---------------------------------------------------------------- heaps

def commutation_class(word):
    """All words obtained by swapping adjacent letters differing by >= 2."""
    seen = {tuple(word)}
    stack = [tuple(word)]
    while stack:
        w = stack.pop()
        for i in range(len(w) - 1):
            if abs(w[i] - w[i + 1]) >= 2:
                v = w[:i] + (w[i + 1], w[i]) + w[i + 2:]
                if v not in seen:
                    seen.add(v)
                    stack.append(v)
    return seen


def maximal_pieces_of_word(w):
    """Number of maximal pieces of the heap of the word w (definition)."""
    m = len(w)
    return sum(1 for i in range(m) if all(abs(w[j] - w[i]) >= 2 for j in range(i + 1, m)))


def series_list(s, N):
    return (list(s) + [0] * (N + 1))[:N + 1]

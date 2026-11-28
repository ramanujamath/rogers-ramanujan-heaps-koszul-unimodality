"""Exact sparse linear algebra over Q (rows are dicts column -> Fraction)."""

from fractions import Fraction


class EchelonBasis:
    """Incrementally maintained basis with distinct pivot columns.

    `key` orders columns; the pivot of a row is its largest column under `key`.
    With key = monomial order, the pivots of the basis are exactly the leading
    monomials of the span (the initial subspace).
    """

    def __init__(self, key=None):
        self.rows = {}
        self.key = key if key is not None else (lambda c: c)

    def reduce(self, v):
        v = {c: Fraction(x) for c, x in v.items() if x}
        while v:
            p = max(v, key=self.key)
            if p not in self.rows:
                return v, p
            coef = v[p]
            for c, x in self.rows[p].items():
                y = v.get(c, 0) - coef * x
                if y:
                    v[c] = y
                else:
                    v.pop(c, None)
        return v, None

    def add(self, v):
        v, p = self.reduce(v)
        if p is None:
            return False
        inv = 1 / v[p]
        self.rows[p] = {c: x * inv for c, x in v.items()}
        return True

    def __len__(self):
        return len(self.rows)

    def pivots(self):
        return set(self.rows)


def rank(vectors):
    E = EchelonBasis()
    for v in vectors:
        E.add(v)
    return len(E)


def nullspace(conditions, columns):
    """Basis of {t in Q^columns : <cond, t> = 0 for every cond} (conds are dicts)."""
    E = EchelonBasis()
    for cond in conditions:
        E.add(cond)
    # fully reduce to RREF
    piv = sorted(E.rows, key=E.key, reverse=True)
    rows = E.rows
    for p in piv:
        for q in piv:
            if q != p and p in rows[q]:
                coef = rows[q][p]
                new = dict(rows[q])
                for c, x in rows[p].items():
                    y = new.get(c, 0) - coef * x
                    if y:
                        new[c] = y
                    else:
                        new.pop(c, None)
                rows[q] = new
    free = [c for c in columns if c not in rows]
    basis = []
    for f in free:
        vec = {f: Fraction(1)}
        for p, row in rows.items():
            if f in row:
                vec[p] = -row[f]
        basis.append(vec)
    return basis

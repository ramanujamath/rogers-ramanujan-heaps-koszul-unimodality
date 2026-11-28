# Heaps, Koszul syzygies, and unimodality of Rogers–Ramanujan reciprocals


This repository contains the manuscript *Heaps, Koszul syzygies, and unimodality of Rogers–Ramanujan reciprocals* and a set of independent verification programs.

## What the paper is about

Let

$$D(z,q)=\sum_{r\ge0}\frac{(-z)^r q^{r^2}}{(q;q)_r}$$

be the alternating Rogers–Ramanujan series, and let $D_K$ be its truncation after the term $r=K$. The reciprocal $1/D$ counts heaps of pieces on a path, which can be written as words. The signed remainder

$$E_K=(-1)^K\Big(\frac{D_K}{D}-1\Big)$$

has nonnegative coefficients. It counts heaps, each weighted by $\binom{\rho-1}{K}$, where $\rho$ is the number of maximal pieces.

The paper studies the polynomials $P_{K,m}(q)=[z^m]E_K$ and their analogues $P_{B,K,m}$ for labels bounded by $B$.

**Main results.** Put $L=m+K(K+1)$.

- **Bounded labels.** $t^{-m(B+1)}P_{B,K,m}(t^2)$ is the character of an $\mathfrak{sl}_2$-module. This module is a syzygy module in the Koszul resolution of the quadratic dual of
  $$C_B=\mathbb{C}[y_0,\dots,y_{B-1}]\,/\,(\text{all coefficients of }Y(t)^2).$$
  $C_B$ has a quadratic Gröbner basis, so it is Koszul.

  Consequently, $P_{B,K,m}$ is nonzero exactly when $m\ge K+1$ and $B\ge 2K+1$. In that case:
  - its support is exactly $[L,\;Bm-K(K+1)]$;
  - its extreme coefficients are both 1;
  - it is symmetric and unimodal about $m(B+1)/2$;
  - it is a nonnegative sum of nested intervals of powers of $q$.
- **Unbounded labels.** For $m\ge3$ and $K\le m-2$ the coefficients of $P_{K,m}$ strictly increase from degree $L$ onward. For $K=m-1$ there is exactly one exception, at $n=m^2+1$; the remaining length-one and length-two cases are listed explicitly. The proof is a first-letter injection on marked words.
- **Further results.**
  - The first coefficient changed by the label bound is $q^{L+B-2K}$, and its coefficient is exactly 1. This gives a combinatorial meaning to the first $B-2K$ highest-weight multiplicities.
  - Positive expansions indexed by orientations of path forests give rationality, quasipolynomiality and the leading asymptotics.
  - $P_{B,K,m}$ is a principal specialization of a graph-Schur hook. It connects to Kaliszewski's hook formula for chromatic symmetric functions.

## Repository layout

```
manuscript/
  rogers_ramanujan_heaps_koszul.tex   revised manuscript (amsart)
  rogers_ramanujan_heaps_koszul.pdf   compiled PDF
verification/
  heaps.py               shared code: q-series, restricted words, heaps, remainders
  linalg.py              exact sparse linear algebra over Q
  check_heaps.py         Section 2: normal words, roof statistic, Prop. 2.1, Cor. 2.2, Fig. 1
  check_expansions.py    Section 3: edge shuffles (Lemma 3.2), expansions (3.2)/(3.3), Cor. 3.4
  check_support.py       Sections 4-5 numerics: support, symmetry, unimodality, intervals
  check_algebra.py       Section 5: Groebner basis, functional model, A_B, sl_2,
                         exactness of the Koszul complex, syzygy characters
  check_differences.py   Section 6: injection, strict growth, witnesses, onset, stable range
  check_graph_schur.py   Section 7: hook expansion, graph-Schur specialization, Kaliszewski
  run_all.py             runs everything (about 7 seconds)
  run_all_output.txt     output of the last run
AUDIT.md                 audit report and list of changes from the submitted version
```

## Running the checks

The checks need Python 3.9 or later and nothing beyond the standard library. All arithmetic is exact: Python integers and `fractions.Fraction`.

```
cd verification
python3 run_all.py
```

The ranges checked are printed by each script. The algebraic checks compute ranks over $\mathbb{Q}$ exactly. This includes a direct verification that the Koszul complex of $A_B$ is exact for $B\le7$ in low lengths, and that the kernel dimensions of its differentials are the coefficients of $P_{B,K,m}$.

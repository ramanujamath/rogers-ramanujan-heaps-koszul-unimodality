# Audit report

**Manuscript:** *Heaps, Koszul syzygies, and unimodality of Rogers–Ramanujan reciprocals* (Journal of Algebraic Combinatorics submission JACO-S-26-00682)

**Scope:** every numbered statement, worked example and proof in the submitted version. Each statement was checked by hand. Each one is also checked computationally by the scripts in `verification/`, using exact arithmetic throughout.

## Verdict

**No mathematical errors were found.**

All theorems, propositions, lemmas and corollaries hold as stated. The same is true of every worked example:
- Figure 1;
- the term $q^6/(1-q^3)$;
- $P_{5,1,4}$;
- the log-concavity counterexample $P_{4,0,2}$;
- the first differences $1,2,3,5,5,8,8$ and multiplicities $1,2,3,4$.

The changes made are expository: notation clashes, compressed arguments and citation precision.

## Computational verification (summary)

| Statement | What was checked | Range |
|---|---|---|
| (1.3) | $A_{B,r}=q^{r^2}\binom{B-r+1}{r}_q$ against brute force | $B\le12$, $r\le7$ |
| Prop. 2.3 | each commutation class has exactly one restricted word, and #maximal pieces $=1+\lvert\mathrm{Roof}\rvert$ | all heaps on $[B]$, $B\le5$ (2321 heaps) |
| Prop. 2.1 | series definition of $E_K$, $E_{B,K}$ equals the roof-weighted word sum | $K\le4$, $m\le7$, $n\le40$, $B\le8$ and $\infty$ |
| Cor. 2.2 | $D((1-u)z,q)/D(z,q)$ | $m\le6$ |
| Lemma 3.2 | heaps per orientation equal $\Omega(a,O)$, and maximal pieces equal sinks | 117 (content, orientation) cases |
| Thm. 3.1 | expansions (3.2) and (3.3) equal the series | $K\le3$, $m\le6$; $B\le7$ |
| Cor. 3.4 | denominator divides $(q;q)_m$; leading asymptotic constant | numerically to $n=1500$ |
| Thm. 4.1, Thm. 5.4, Cor. 5.5 | nonvanishing criterion, exact support, extreme coefficients 1, symmetry, unimodality, interval decomposition | $B\le14$, $K\le4$, $m\le7$ (270 polynomials) |
| Lemma 5.1 | $\Delta^2 g$ functionals kill the ideal, are independent, and have the right count | $B\le7$, $r\le3$ |
| Lemma 5.2 | the initial ideal for the stated weight order is exactly $(y_i^2,\,y_iy_{i+1})$ | $B\le7$, degrees $\le5$ |
| Prop. 5.3 | relations (5.7) span $\ker\mu$; $\dim(A_B)_m$ by weight equals #restricted words | $B\le8$; $B\le6$, $m\le4$ |
| §5.3 | $[e,f]=h$; $e$ and $f$ preserve $R$ | $B\le8$ |
| (5.6) | character of $\mathrm{Sym}^r\mathrm{Sym}^{B-2r+1}\mathbb{C}^2$ | $B\le11$ |
| Thm. 5.4 | **Koszul complex of $A_B$ exact**; $\dim K_r=A_{B,r}$; $\dim\ker d_K$ by weight equals $P_{B,K,m}$ | $B\le7$, low lengths (see output) |
| Prop. 6.1, Cor. 6.2 | the injection, the two boundary classes, formula (6.1) | $m\le7$ |
| Thm. 6.3 | strict growth; all witness words of the proof; formulas (6.3)–(6.5) | $m\le9$, $n\le80$; witnesses $K\le7$ |
| Thm. 6.4 | difference nonnegative, first term exactly $q^{L+B-2K}$ | 133 cases |
| Cor. 6.5 | stable multiplicities equal boundary counts; $\mu_\beta$ formula | 103 cases |
| (7.1) | hook expansion and graph-Schur specialization | $m\le5$; $B\le8$ |
| §7.2 | Kaliszewski overlap: $[s_{(K+1,1^{m-K-1})}]X_{G_\nu}=\prod\nu_j!\sum_H\binom{\rho-1}{K}$, computed from proper colourings | 92 cases, $\lvert\nu\rvert\le6$; the conjugate hook fails, so the hook orientation stated in the paper is the correct one |

The Koszul-complex check was also tested against a deliberately broken relation set. Exactness then fails, so the test is sensitive.

## Notation clashes fixed

1. **$R(c)$.** It denoted a number, $1+\#\{\dots\}$, in (6) of §2, and a set of positions in §6. It is now split into the set $\mathrm{Roof}(c)$ of non-final roof positions and the number $\rho(c)=1+\lvert\mathrm{Roof}(c)\rvert$, matching $\rho(H)$ for heaps.
2. **$d$.** It denoted $B-1$ in §5 and $B-2K$ in Theorem 6.4. The latter is now $\beta$.
3. **$J$.** It denoted both the gap set $J\subseteq[s-1]$ and the monomial ideal in the proof of Lemma 5.2. The ideal is now $\mathcal N$.
4. **$\ell$.** In Lemma 5.1 and its proof, $\ell$ was both the functional and the integer $B-2r+1$. These are now $\varphi$ and $e$.
5. **Variables in §7.** The commuting variables $x$ (clashing with the generators $x_j$ of $A_B$) and the colouring variables $u$ (clashing with the marker $u$ of Corollary 2.2) are now $\xi$ and $\zeta$.

## Expository changes

- **Abstract and introduction.** "Truncating the alternating series in its denominator" is clarified: the truncation $D_K$ multiplies $1/D$.
- **Undefined or loosely defined terms are now defined.** These are:
  - heap and the word picture of heaps;
  - trivial heap;
  - composition;
  - orientation and sink;
  - eventually quasipolynomial;
  - quadratic algebra, quadratic dual, augmentation and Koszul complex;
  - content.
- **Background on Koszul algebras.** A short background subsection (§5.1) states exactly the two standard facts used, (K1) and (K2), with references. The Koszul complex is written with its explicit differential $a\otimes v_1\otimes\cdots\otimes v_r\mapsto av_1\otimes v_2\otimes\cdots\otimes v_r$. This is equivalent to the dual-multiplication description in the submission, and it is what the verification implements.
- **Proposition 2.3.** The confluence argument now names Newman's lemma.
- **Lemma 3.2.** The gluing argument (that independent edge shuffles define a unique heap) was compressed. It is now an explicit induction that removes an end vertex of the path forest.
- **Corollary 3.3 (now 3.4).** The pole-order bound at a root of unity of order $e$ is stated as $\lfloor m/e\rfloor$. The submission gave the weaker uniform bound $\lfloor m/2\rfloor$; either suffices.
- **Corollary 5.5.** The hypothesis "if $p_{L-1}=0$" is automatic by Theorem 4.1 and is now a remark inside the proof.
- **Theorem 6.4.** The proof notes that the second case needs $m\ge K+2$. The word "weight" for the binomial coefficient is replaced by "coefficient", to avoid confusion with $\mathrm{wt}$.
- **Figure 1.** Redrawn in TikZ.

## Citation precision

- **Heap inversion formula.** It was cited as [4, Corollary 4.5] (Krattenthaler's online survey). That numbering could not be confirmed, so the formula is now cited to Viennot [Heaps of pieces I], with the survey as a general reference.
- **Koszul facts.** The two standard facts (Gröbner basis implies Koszul for commutative quadratic algebras; $A$ is Koszul if and only if $A^!$ is) were cited only to Iyudu–Shkarin, §1. They are now cited to Polishchuk–Positselski, Chapters 2 and 4 (the book was already in the bibliography), with Iyudu–Shkarin kept as "see also".
- **Feigin–Stoyanovsky.** The submission cited "Theorem 2.2.1 and equation (2.3.2)" of the 1993 preprint hep-th/9308079. These numbers were not independently checked, so the revised text cites the preprint without them. **Please restore them if you have confirmed them.**
- **Kaliszewski's Theorem 1.1** is kept. The overlap it asserts was verified computationally, including which of the two conjugate hooks appears.

## Items for the author

- On the Editorial Manager cover page, the submission abstract has missing spaces, probably from copy–paste. Examples: "polynomialas", "provessymmetry", "unbounded case,an", "determinethe", "positivecombinatorial", "Explicitexpansions", "fixed-lengthquasipolynomiality".
- The AI-use statement now mentions both ChatGPT (as in the submission) and Claude (revision, audit, verification code).
- Code availability now points to this repository instead of "available on request".

## Numbering map (submitted → revised)

- Statements are unchanged except: Corollary 3.3 → 3.4, and Corollary 5.6 → 5.7. These shifts come from numbered examples.
- Equations are now numbered within sections. For example:
  - (8)/(9) → (3.2)/(3.3);
  - (10)/(11) → (4.1)/(4.2);
  - (18) → (5.7);
  - (19) → (5.8);
  - (20) → (5.9);
  - (21) → (6.1);
  - (22)–(25) → (6.2)–(6.5);
  - (26) → (6.6);
  - (27) → (7.1).

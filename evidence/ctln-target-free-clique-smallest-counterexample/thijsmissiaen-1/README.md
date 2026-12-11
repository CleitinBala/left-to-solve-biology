# Certified Determination of the Minimal Counterexample Size (`n_min = 6`) for the CTLN Target-Free Clique Conjecture

## Claim

The minimal number of neurons $n_{\min}$ of a counterexample to the combinatorial threshold-linear network (CTLN) target-free clique conjecture lies in the exact degenerate interval **`["6", "6"]`** (i.e., $n_{\min} = 6$).

- **Lower bound ($n_{\min} \ge 6$)**: No loopless digraph on $n \le 5$ vertices has a nondegenerate linearly stable fixed point whose support is not a target-free clique, at any legal parameters $\delta > 0$, $0 < \varepsilon < \frac{\delta}{1+\delta}$.
- **Upper bound ($n_{\min} \le 6$)**: Independent exact rational verification of Geneson's 6-vertex counterexample (arXiv:2607.21396, Theorem 3.2) at $(\varepsilon, \delta) = (1/100, 29/2500)$ with full support $\sigma = \{1, \dots, 6\}$.

---

## Method

### 1. Exact Reparametrization of the Legal Parameter Region

For any candidate support $\sigma$ of size $m \ge 1$ with non-edge matrix $N \in \{0,1\}^{m \times m}$ ($N_{ii} = 0$, $N_{ij} = 1 \iff v_j \not\to v_i$ for $i \neq j$), the active principal matrix satisfies
$$I_m - W_{\sigma\sigma} = \varepsilon K(\beta, t), \qquad K(\beta, t) = I_m + \beta N + t J_m,$$
where $\beta = 1 + \frac{\delta}{\varepsilon}$ and $t = \frac{1 - \varepsilon}{\varepsilon}$. The legal parameter region $\mathcal{L} = \{(\varepsilon, \delta) : \delta > 0,\; 0 < \varepsilon < \frac{\delta}{1+\delta}\}$ maps bijectively onto $\{(\beta, t) : \beta > 2,\; t > \frac{1}{\beta - 2}\}$, and via
$$u = \beta - 2 > 0, \qquad w = t - \frac{1}{u} > 0,$$
bijectively onto the open first quadrant $(u, w) \in (0, \infty)^2$ (with inverse $\varepsilon = \frac{1}{t+1}$, $\delta = (\beta-1)\varepsilon$).

Because $\varepsilon > 0$ and $\theta > 0$ only scale fixed points and eigenvalues by positive constants:
1. **Clique supports**: If $\sigma$ is a clique of size $m$ with an outside target $k \notin \sigma$ receiving edges from all of $\sigma$, then $x_\sigma^* = \frac{\theta}{m - (m-1)\varepsilon}\mathbf{1}_m$ gives off-support input $\theta + m(-1+\varepsilon)x_j^* = \frac{\theta \varepsilon}{m - (m-1)\varepsilon} > 0$, so a clique with a target is never a fixed-point support. Any counterexample therefore has a **non-clique** support $\sigma$ of size $m \in \{2, \dots, n\}$.
2. **Permittedness reduction**: Writing $C(\beta) = I_m + \beta N$, if $K x = \mathbf{1}_m$ with $x > 0$ then $C x = (1 - t \mathbf{1}_m^T x)\mathbf{1}_m =: a \mathbf{1}_m$ satisfies $a \mathbf{1}_m = C x \ge x > 0$, hence $a > 0$, $C$ is nonsingular (else $z^T C = 0 \implies z^T \mathbf{1}_m = 0 \implies z^T K = 0$), and $C^{-1}\mathbf{1}_m = x/a > 0$. Thus $K(\beta, t)$ is permitted only if $d(u) = \det(C(2+u)) \neq 0$ and $p_i(u) d(u) > 0$ for all $i \in [m]$, where $p_i(u) = \det(C(2+u)[i \leftarrow \mathbf{1}_m])$.
3. **Stability necessary conditions**: $-I_m + W_{\sigma\sigma} = -\varepsilon K$ is Hurwitz-stable iff $P(z) = \det(z I_m + K) = z^m + c_1 z^{m-1} + \dots + c_m$ is Hurwitz-stable. Since $J_m$ has rank 1, each $c_k(u, w) = a_k(u) + (\frac{1}{u} + w) b_k(u) = \frac{\tilde{c}_k(u, w)}{u}$ where $\tilde{c}_k \in \mathbb{Z}[u, w]$ is affine in $w$. Multiplying by positive powers of $u$ gives exact integer bivariate polynomials for:
   - all coefficients $\tilde{c}_k(u, w) = u c_k$ ($k = 1, \dots, m$),
   - the Routh–Hurwitz determinants $\tilde{H}_2 = u^2 H_2$ ($m \ge 3$), $\tilde{H}_3 = u^3 H_3$ ($m \ge 4$), $\tilde{H}_4 = u^4 H_4$ ($m = 5$),
   - for $m = 5$, the Hermite–Biehler discriminants $\tilde{\Delta}_V = u^2 (c_2^2 - 4 c_4)$ and $\tilde{\Delta}_U = u^2 (c_3^2 - 4 c_1 c_5)$. (By the Hermite–Biehler theorem, a degree-5 Hurwitz polynomial $P(i\omega) = U(\omega^2) + i\omega V(\omega^2)$ has strictly interlacing positive real roots of $U(y) = c_1 y^2 - c_3 y + c_5$ and $V(y) = y^2 - c_2 y + c_4$, so both quadratics must have strictly positive discriminants.)

Every one of these polynomials must be **strictly positive** at any legal counterexample $(u, w) \in (0, \infty)^2$.

### 2. Exhaustive Exact Certification for $m = 2, 3, 4, 5$

1. **Complete isomorphism enumeration**: For each $m \in \{2, 3, 4, 5\}$, `run.py` enumerates all lex-minimal canonical loopless digraphs under $S_m$ using exact integer bit-operations (`int` / `numpy.int32`), counts $|\operatorname{Aut}(G)|$, and asserts the Orbit–Stabilizer identity $\sum_G m!/|\operatorname{Aut}(G)| = 2^{m(m-1)}$ (giving 3, 16, 218, and 9,608 canonical digraphs respectively, with $2^{20} = 1{,}048{,}576$ for $m=5$).
2. **Exact polynomial recovery**: Exact integer Bareiss determinants and Faddeev–LeVerrier characteristic polynomials at $u \in \{0, \dots, m\}$ ($t \in \{0, 1\}$) are interpolated via exact `Fraction` Vandermonde inverses (asserting denominator $1$ for every coefficient).
3. **1D exact permittedness refutation ($u > 0$)**: After a coefficient-sign filter, exact square-free Sturm chains on $F(u) = d(u) \prod_i p_i(u)$ isolate all positive real roots over `Fraction` and test one exact rational sample point in every open interval between consecutive roots. For $m = 5$, this eliminates $7{,}827 + 1{,}075 = 8{,}902$ of the $9{,}607$ non-clique digraphs.
4. **2D exact stability refutation ($(u, w) \in (0, \infty)^2$)**:
   - First, if any polynomial in $\{\tilde{c}_k, \tilde{H}_j, \tilde{\Delta}_V, \tilde{\Delta}_U\}$ has all integer coefficients $\le 0$ (and at least one $< 0$), it is strictly negative on all of $(0, \infty)^2$. This certifies all remaining graphs for $m = 2, 3, 4$ and $658$ of the $705$ remaining graphs for $m = 5$.
   - For the remaining $47$ graphs at $m = 5$, the exact Möbius bijection $u = \frac{a}{1-a}$, $w = \frac{b}{1-b}$ maps $(0, 1)^2 \to (0, \infty)^2$ and converts every polynomial (after dividing out trivial positive factors $u^r w^s$) directly into an exact integer 2D Bernstein grid on $[0, 1]^2$. Exact integer de Casteljau midpoint subdivision (additions and bit-shifts only) partitions $(0, 1)^2$ until every sub-box is refuted either by permittedness ($d$ and some $p_i$ have constant opposite signs on the $a$-interval) or by some stability polynomial having all Bernstein coefficients $\le 0$ (with at least one $< 0$). Every one of the 47 graphs closes in at most **9 boxes**.

### 3. Exact Rational Verification for $n = 6$

`run.py` independently verifies Geneson's 6-vertex graph (arXiv:2607.21396, Theorem 3.2) at $(\varepsilon, \delta) = (1/100, 29/2500)$ entirely over `fractions.Fraction`:
- legality $\delta > 0$, $0 < \varepsilon < \delta/(1+\delta)$,
- exact solution $(I_6 - W) x = \mathbf{1}_6$ with direct residual check and $x > 0$ ($\min_i x_i = 15812500 / 564441277$),
- exact characteristic polynomial of $-I_6 + W$ via Faddeev–LeVerrier and strict positivity of all 6 Routh–Hurwitz determinants $H_1, \dots, H_6 > 0$,
- non-clique support ($N \neq 0$) and full CTLN nondegeneracy (nonzero principal and column-replacement determinants across all $2^6 - 1 = 63$ nonempty subsets).

---

## Error Analysis

**Zero numerical approximation error.** Every step in `run.py` — digraph canonicalization, Orbit–Stabilizer completeness verification, Bareiss determinants, Vandermonde polynomial interpolation, Faddeev–LeVerrier characteristic polynomials, Sturm chain root isolation, Möbius Bernstein conversion, de Casteljau subdivision, and the $n = 6$ fixed-point, Routh–Hurwitz, and nondegeneracy checks — is executed exclusively in exact arbitrary-precision Python `int`, exact `numpy.int32` bitmasks, and exact `fractions.Fraction` arithmetic. No floating-point operations are performed anywhere in the proof.

---

## Reproducibility & Runtime

Run on a single CPU core with Python 3.12 + NumPy (no network):
- Total runtime: ~24.3 seconds (well under the 10-minute sandbox limit).
- Final stdout line: `{"interval": ["6", "6"]}`.

## References

- J. Geneson, *A six-neuron counterexample to the target-free clique conjecture*, arXiv:2607.21396 (July 2026).
- C. Curto, C. Langdon, and K. Morrison, *Combinatorial geometry of threshold-linear networks*, arXiv:2301.12638.

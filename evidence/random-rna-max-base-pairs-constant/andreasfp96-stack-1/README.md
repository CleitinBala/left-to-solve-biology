# random-rna-max-base-pairs-constant: certified upper bound ($\beta \le 2167/5000 = 0.4334$)

Problem: https://lefttosolve.com/biology/p/random-rna-max-base-pairs-constant

## Summary

`run.py` certifies a rigorous upper bound on the Nussinov constant $\beta = \lim_{n \to \infty} \mathbb{E}[N(X_n)]/n$ for uniform random RNA strings $X_n \in \{A,C,G,U\}^n$ (allowed pairs $\{A,U\},\{G,C\},\{G,U\}$, minimum hairpin loop length $3$):

$$\beta \le \frac{2167}{5000} = 0.4334$$

This improves on the trivial upper bound $\beta \le 1/2$, beats the problem's upper-bound target ($U < 0.49$), and complements open PR #2 (`0jz-1`, which proves the lower bound $L \approx 0.300295$ while leaving the upper endpoint at $1/2$). Combined with `0jz-1`, the enclosure narrows to $[0.300295, 0.4334]$ (width $\approx 0.133$).

Output interval: `{"interval": ["0", "2167/5000"]}`.

## Method and Error Analysis

Every check in `run.py` uses exact `fractions.Fraction` and Python arbitrary-precision integer arithmetic only (no floating-point arithmetic is used in any bound or decision).

1. **Exponential First-Moment Bound:**
   - Let $\mathcal{S}_n$ be the set of all non-crossing matchings on $\{1,\dots,n\}$ with $j - i - 1 \ge 3$ for every pair $(i,j) \in M$.
   - For uniform $X_n \in \{A,C,G,U\}^n$, each pair $(i,j)$ is compatible with probability $p_{\text{pair}} = 6/16 = 3/8$ (verified by exhaustive enumeration of $\{A,C,G,U\}^2$). Because a matching $M$ uses disjoint positions, the indicator events that each pair in $M$ is compatible are mutually independent, so $\mathbb{P}(X_n \text{ compatible with } M) = (3/8)^{|M|}$.
   - For any parameter $u > 1$, letting $w = \frac{3}{8} u$ and $g_n(w) = \sum_{M \in \mathcal{S}_n} w^{|M|}$:
     $$u^{\mathbb{E}[N(X_n)]} \le \mathbb{E}[u^{N(X_n)}] \le \mathbb{E}\!\left[\sum_{M \in \mathcal{S}_n} \mathbf{1}_{X_n \text{ compat } M}\, u^{|M|}\right] = \sum_{M \in \mathcal{S}_n} \left(\frac{3}{8}u\right)^{|M|} = g_n(w),$$
     where the first step is Jensen's inequality (since $x \mapsto u^x$ is convex) and the second uses $u^{N(x)} \le \sum_{M \text{ compat } x} u^{|M|}$.

2. **Exact Generating-Function Recurrence and Inductive Bound:**
   - Decomposition by whether position $1$ is unpaired or paired with $j = m + 2$ ($3 \le m \le n - 2$) gives $g_0 = 1$ and, for all $n \ge 1$,
     $$g_n(w) = g_{n-1}(w) + w \sum_{m=3}^{n-2} g_m(w) g_{n-2-m}(w).$$
     `run.py` cross-checks this recurrence against brute-force enumeration of all valid structures $\mathcal{S}_n$ for $n = 0,\dots,8$.
   - For $u = 215$, $w = 645/8$, and $z = 9753/100000$, let $S_N = \sum_{n=0}^N g_n(w) z^n$. `run.py` verifies in exact `Fraction` arithmetic that $Y = B/(2A)$ (where $A = w z^2$, $B = 1 - z + A(1 + z + z^2)$) satisfies $Y \ge 1 + z + z^2$ and
     $$1 + z Y + w z^2 (Y - 1 - z - z^2) Y \le Y.$$
   - By finite induction on $N \ge 0$, $S_N \le Y$ for all $N \ge 0$ (since for $N \le 2$, $S_N \le 1+z+z^2 \le Y$; and for $N \ge 3$, $S_N \le 1 + z S_{N-1} + w z^2 (S_{N-1} - 1 - z - z^2) S_{N-1} \le Y$). Because every term is positive, $g_n(w) z^n \le S_n \le Y$, so $g_n(w) \le Y z^{-n}$ for all $n \ge 0$.

3. **Exact Rational Comparison for $\beta \le 2167/5000$:**
   - `run.py` verifies in exact integer arithmetic that $z^{5000} u^{2167} \ge 1$, i.e., $z^{-1} \le u^{2167/5000}$.
   - Therefore $u^{\mathbb{E}[N(X_n)]} \le Y u^{(2167/5000) n}$, giving $\mathbb{E}[N(X_n)]/n \le 2167/5000 + (\log_u Y)/n$ for every $n \ge 1$, and taking $n \to \infty$ yields $\beta \le 2167/5000 = 0.4334$.

## Parameters and Runtime

- Parameters: $u = 215$, $z = 9753/100000$, $p/q = 2167/5000$.
- Dependencies: Python 3.12 standard library only (`json`, `fractions.Fraction`).
- Execution time: under 0.5 seconds on one CPU core with negligible memory.

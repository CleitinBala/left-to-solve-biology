# contact-process-z2-critical-rate-lower-bound: certified lower bound lambda_c(Z^2) >= 191/500 = 0.382

Problem: https://lefttosolve.com/biology/p/contact-process-z2-critical-rate-lower-bound

## Summary

`run.py` certifies in exact integer and `fractions.Fraction` arithmetic that the critical infection rate $\lambda_c(\mathbb{Z}^2)$ of the continuous-time contact process on the square lattice $\mathbb{Z}^2$ (recovery rate $1$, infection rate $\lambda$ per infected nearest neighbour) satisfies

$$\lambda_c(\mathbb{Z}^2) \ge \frac{191}{500} = 0.382, \qquad \lambda_c(\mathbb{Z}^2) \in \left[\frac{191}{500},\, 2\right].$$

This strictly improves the published rigorous lower bound $\lambda_c(\mathbb{Z}^2) \ge 0.362$ of Cho (arXiv:2505.13609, 2025) by $+0.020$. The certified upper bound $\lambda_c(\mathbb{Z}^2) \le \lambda_c(\mathbb{Z}) \le 2$ follows by standard coupling/subgraph monotonicity from $\mathbb{Z} \subset \mathbb{Z}^2$ and the classical Holley–Liggett bound $\lambda_c(\mathbb{Z}) \le 2$ (1978; see Liggett 1985/1995).

Output interval: `{"interval": ["191/500", "2"]}`.

## Method and Exact Verification

Let $\eta \in \{0, 1\}^{\mathbb{Z}^2}$ be the configuration of infected sites, and let $\mu$ be any $\mathbb{Z}^2 \rtimes D_4$-invariant stationary probability measure of the contact process at rate $\lambda = \lambda^* = 191/500$ (in particular, the upper invariant measure $\bar{\nu}_{\lambda^*}$, which inherits full lattice translation and dihedral $D_4$ symmetry from the generator and the all-infected initial measure; see Liggett 1985).

1. **Monomial Generator Identity:**
   For any finite subset $A \subset \mathbb{Z}^2$, let $m_A(\eta) = \prod_{z \in A} \eta(z)$. Applying the Markov generator $\mathcal{L}_\lambda$ directly to $m_A$ gives
   $$\mathcal{L}_\lambda m_A = -|A|\, m_A + \lambda \sum_{x \in A} \sum_{\substack{y \sim x \\ y \in A}} (m_{A \setminus \{x\}} - m_A) + \lambda \sum_{x \in A} \sum_{\substack{y \sim x \\ y \notin A}} (m_{(A \setminus \{x\}) \cup \{y\}} - m_{A \cup \{y\}}).$$
   Stationarity of $\mu$ implies $\mathbb{E}_\mu[\mathcal{L}_\lambda m_A] = 0$ for every finite $A$, and $\mathbb{Z}^2 \rtimes D_4$-invariance implies $\mathbb{E}_\mu[m_B] = \mathbb{E}_\mu[m_{B'}]$ whenever $B, B'$ lie in the same $\mathbb{Z}^2 \rtimes D_4$ orbit. `run.py` independently verifies this generator identity pointwise in exact `Fraction` arithmetic against the raw spin-flip rates on a $4\times 4$ grid.

2. **Exact Farkas Witness on the $3 \times 4$ Window $W$:**
   We work on the $12$-site window $W = \{0, 1, 2\} \times \{0, 1, 2, 3\} \subset \mathbb{Z}^2$ ($|\mathrm{Aut}(W)| = 4$, covering all $85$ $D_4$-orbits of $3\times 3$ test subsets $A$). `run.py` stores:
   - $85$ integer dual multipliers `STAT_COEFFS` $(A, c_A)$ for the test monomials $m_A$ (over common denominator $D = 10^6$), and
   - $837$ sparse $\mathrm{Aut}(W)$-orbit integer weights `ORBIT_WEIGHTS` representing the cylinder test polynomial $G(\sigma) = \sum_{\emptyset \neq B \subseteq W} \alpha_B \mathbf{1}_{B \subseteq \sigma}$ scaled by the exact common integer denominator $L = 4 \cdot q \cdot D = 2 \times 10^9$ (for $\lambda^* = p/q = 191/500$).

3. **Zero-Error Exact Integer Checks in `run.py`:**
   - **Exact Orbit Identity:** Recomputes $\sum_A c_A [\mathcal{L}_{\lambda^*} m_A]$ symbolically as a formal combination of $\mathbb{Z}^2 \rtimes D_4$-canonical orbits and verifies in exact arbitrary-precision integers that summing $\alpha_B$ over all subsets $B \subseteq W$ in each canonical orbit $\mathcal{O}$ matches that exact coefficient on every orbit $\mathcal{O}$ with zero discrepancy. Hence $\mathbb{E}_\mu[G(\eta|_W)] = 0$ for every $\mathbb{Z}^2 \rtimes D_4$-invariant stationary measure $\mu$.
   - **Exhaustive Positivity Over All $2^{12} - 1 = 4{,}095$ Nonempty Bitstrings:** Computes $G_{\mathrm{int}}(\sigma) = \sum_{B \subseteq \sigma} \alpha_{\mathrm{int}}(B)$ for all $4{,}096$ configurations $\sigma \in \{0, 1\}^W$ via exact integer zeta transform (cross-checked against naive subset summation on $50$ deterministic bitstrings including all singletons, pairs, and the all-$1$ configuration), proving $G_{\mathrm{int}}(\mathbf{0}) = 0$ and
     $$G(\sigma) \ge \gamma_{\min} = \frac{31798}{2000000000} = \frac{15899}{10^9} > 0 \qquad \text{for all } \sigma \in \{0, 1\}^W \setminus \{\mathbf{0}\}.$$
   - Because $G(\eta|_W) \ge \gamma_{\min} \mathbf{1}_{\eta|_W \neq \mathbf{0}}$ pointwise and $\mathbb{E}_\mu[G(\eta|_W)] = 0$, we obtain $\mu(\eta|_W \neq \mathbf{0}) = 0$, hence $\mu(\eta(0) = 1) = 0$ and $\mu = \delta_{\mathbf{0}}$. Thus $\lambda_c(\mathbb{Z}^2) \ge 191/500$.

## Runtime and Dependencies

- Dependencies: Python 3.12 standard library only (`json`, `fractions.Fraction`).
- Expected run time: under 1 second on one CPU core with negligible memory.

# ell-graph-suppressors-moran-bd: Exact Suppressor Certification for Orders 6 to 24

Problem: https://lefttosolve.com/biology/p/ell-graph-suppressors-moran-bd

## Result

We rigorously certify that **every $\ell$-graph $\ell_6, \ell_8, \ell_{10}, \ell_{12}, \ell_{14}, \ell_{16}, \ell_{18}, \ell_{20}, \ell_{22}, \ell_{24}$ is a suppressor of selection** under the Birth–death (Bd) Moran process with uniform initialization, i.e. $\Phi_{\ell_N}(r) < \Phi_0(r)$ for all real $r > 1$.

This improves the certified record from $N_{\max} = 10$ (Alcalde Cuesta, González Sequeiros & Lozano Rojo, *PLoS ONE* 2017, PMC5503266) to **$N_{\max} = 24$** (`claim.json`: `{"interval": ["24", "24"]}`), replacing the entire Monte Carlo range ($12 \le N \le 24$) of the 2017 paper with exact computer-algebra proofs. (Per the verification contract, this certifies the partial-progress bound $N_{\max} \ge 24$ and does not settle the conjecture for all $n \ge 2$.)

## Method & Rigor (Zero Floating-Point Arithmetic)

No floating-point arithmetic is used anywhere in `run.py`; every step is exact integer or exact rational (`fractions.Fraction`) arithmetic.

### 1. Exact Symmetry-Reduced Block-Tridiagonal Chain
For $N = 2n + 2$ ($n \ge 2$), $\ell_{2n+2}$ has vertex set $A \cup B \cup \{a, b\}$ with $|A| = |B| = n$, $A \cup B \cong K_{2n}$, $N(a) = A \cup \{b\}$, and $N(b) = B \cup \{a\}$. Vertices in $A \cup B$ have degree $2n$; $a$ and $b$ have degree $n + 1$.

The automorphism group contains $H = (S_n \times S_n) \rtimes \mathbb{Z}_2$ (permuting $A$, permuting $B$, and swapping $(A, a) \leftrightarrow (B, b)$). Any two mutant subsets in the same $H$-orbit have identical fixation probability. Indexing orbits canonically by $(i, j, \alpha, \beta)$ with $i = |S \cap A|$, $j = |S \cap B|$, $\alpha = \mathbf{1}_{a \in S}$, $\beta = \mathbf{1}_{b \in S}$, and $(i, \alpha) \le_{\text{lex}} (j, \beta)$ yields $m = (n+1)(2n+3) - 2$ transient states, partitioned by total mutant count $k = i + j + \alpha + \beta \in \{1, \dots, N-1\}$.

Because each Bd step changes $k$ by at most $\pm 1$, multiplying each harmonic balance equation by $2n(n+1)$ and dividing out its row $\gcd$ yields an exact integer block-tridiagonal linear system:
$$M(r)\,x(r) = b(r), \qquad M(r) = A_0 + r A_1, \quad b(r) = r b_1,$$
with uniform-initialization fixation probability
$$\Phi_{\ell_{2n+2}}(r) = \frac{x_{(0,0,0,1)}(r) + n\, x_{(0,1,0,0)}(r)}{n + 1}.$$

### 2. Independent Full $2^N$-State Verification ($N = 6, 8, 10, 12, 14$)
To eliminate any possibility of an error in the symmetry reduction or transition weights, `verify_full_2n_chain` builds the raw $N$-vertex adjacency list of $\ell_N$ and checks:
- For every $N \in \{6, 8, 10, 12, 14\}$ and three distinct rationals $r \in \{3/2, 5/3, 7/2\}$, lifting the exact `Fraction` reduced solution $x_{\text{red}}$ to all $2^N$ subsets $S \subseteq V$ satisfies **all $2^N - 2$ raw full-graph Bd harmonic balance equations** with exact zero residual (checked in exact integers after clearing denominators), and its uniform single-mutant average matches $P_N(r)/Q_N(r)$. Since $M_{\text{full}}(r)$ is a strictly nonsingular M-matrix for every $r > 0$, zero residual across all $2^N - 2$ states uniquely proves exact equality with the full $2^N$-state chain.
- Additionally, for $N = 6$, the raw $62 \times 62$ system is solved directly from scratch over $\mathbb{Q}$ without any symmetry reduction and verified equal to $P_6(3/2)/Q_6(3/2)$.

### 3. Deterministic Zero-Error Certification of $\Phi_{\ell_N}(r) = P_N(r)/Q_N(r)$
1. **Modular reconstruction:** For distinct primes $p < 1.5 \times 10^9$ (ensuring $(p-1)^2 < 2.25 \times 10^{18} < 2^{63} - 1$, so all NumPy `int64` operations are strictly overflow-free; every matrix-vector product either involves small integer entries of $L_k$ with $\|L_k\|_\infty p \ll 2^{63}$ or accumulates row-by-row with `% p`), `eval_phi_mod_p_batched` computes $\Phi_{\ell_N}(r) \bmod p$ via the block-tridiagonal Thomas algorithm and 2D Montgomery batch inversion, recovers $P_N, Q_N \bmod p$ via Cauchy rational interpolation, and lifts to coprime integer polynomials $P_N(r), Q_N(r) \in \mathbb{Z}[r]$ via CRT and extended-Euclidean rational reconstruction.
2. **Deterministic Cauchy–Hadamard proof of exactness:** By Cramer's rule on the $m \times m$ degree-1 system $M(r)x(r) = b(r)$, $\tilde{Q}(r) = \det M(r)$ and $\tilde{P}(r) = (n+1)\det M(r)\Phi_{\ell_N}(r)$ lie in $\mathbb{Z}[r]$ with degree $\le m$. Thus the discrepancy polynomial
   $$H(r) := (n + 1) P_N(r) \tilde{Q}(r) - Q_N(r) \tilde{P}(r) \in \mathbb{Z}[r]$$
   has degree $\le D := m + \max(\deg P_N, \deg Q_N)$. On the unit circle $|z| = 1$, entrywise $|(A_0)_{ij} + z(A_1)_{ij}| \le |(A_0)_{ij}| + |(A_1)_{ij}|$, so Hadamard's inequality (computed via exact integer `isqrt_ceil`) yields deterministic integer bounds $H_Q \ge \max_{|z|=1}|\tilde{Q}(z)|$ and $H_P \ge \max_{|z|=1}|\tilde{P}(z)|$, hence
   $$\max_{|z|=1} |H(z)| \le (n+1)\|P_N\|_1 H_Q + \|Q_N\|_1 H_P =: B_{\text{coeff}}.$$
   By Parseval's identity, every coefficient $h_d$ of $H(r)$ satisfies $|h_d| \le B_{\text{coeff}}$. For each prime $p$ in our certificate (skipping any dividing $\operatorname{lc}(Q_N)$, $Q_N(r)$, or $\det M(r)$), we verify $P_N(r) \equiv \Phi_{\ell_N}(r) Q_N(r) \pmod p$ at $D + 1$ distinct residues $r = 1, \dots, D+1 \in \mathbb{F}_p$. Since $\deg(H \bmod p) \le D$ has $D+1$ distinct roots in $\mathbb{F}_p$, $H(r) \equiv 0 \pmod p$, i.e. $p \mid h_d$ for all $d$. Once $\prod p > B_{\text{coeff}}$, every coefficient $h_d$ must be strictly $0$, proving $\Phi_{\ell_N}(r) \equiv P_N(r)/Q_N(r)$ identically in $\mathbb{Q}(r)$ with **zero probability of error**.

### 4. Exact Positivity Certificate on $(1, \infty)$
Writing $\Phi_0(r) = r^{N-1} / \sum_{k=0}^{N-1} r^k$ (positive denominator on $r > 0$), we form the exact integer numerator
$$\Delta_N(r) = r^{N-1} Q_N(r) - \left(\sum_{k=0}^{N-1} r^k\right) P_N(r)$$
and substitute $r = 1 + t$ via exact integer Horner shifts. For every even $N \in \{6, 8, \dots, 24\}$:
- $Q_N(1 + t)$ has strictly positive constant and leading terms and **all non-negative coefficients**, certifying $Q_N(r) > 0$ for all $r > 1$;
- $\Delta_N(1 + t) = t \cdot \tilde{S}_N(t)$ where $\tilde{S}_N(t)$ has strictly positive constant and leading terms and **all non-negative coefficients** (Pólya/Descartes certificate, with exact primitive Sturm sequence implemented as fallback), certifying $\Phi_0(r) - \Phi_{\ell_N}(r) > 0$ for all $r > 1$.

## Runtime & Resources
Runs in a single process under `python:3.12-slim` with `numpy==2.2.6` and `mpmath==1.3.0` (only stdlib + NumPy are used), peak memory well below 200 MB, completing all orders $N = 6, \dots, 24$ (including full $2^N$ checks for $N \le 14$) comfortably within the 10-minute / 1-CPU / 2 GB sandbox limit.

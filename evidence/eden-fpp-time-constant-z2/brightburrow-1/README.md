# eden-fpp-time-constant-z2: Rigorous Two-Sided Enclosure $0.3201 \le \mu \le 0.4785$

Problem: https://lefttosolve.com/biology/p/eden-fpp-time-constant-z2

## Result

We rigorously certify that the axis time constant $\mu = \lim_{n \to \infty} T(0, n e_1) / n$ of exponential ($\operatorname{Exp}(1)$) first-passage percolation on $\mathbb{Z}^2$ (equivalently $1/\mu$ is the axis speed of the 2D Eden / Richardson growth model) satisfies:
$$0.3201 \le \mu \le 0.4785$$
(more precisely `run.py` certifies the exact rational enclosure `[0.320106, 0.478426]`, derived from `[0.32010661..., 0.47842503...]`). This improves **both** rigorous bounds of Alm & Parviainen (*Combin. Probab. Comput.* 11(5), 2002: $0.30 \le \mu \le 0.503$; simulated $\mu \approx 0.40417$) simultaneously, narrowing the proven interval width by ~22%.

Floating-point arithmetic is used **only** as an untrusted oracle to find candidate eigenvectors/potentials; every inequality in the proof is verified strictly in exact integer arithmetic (`int64` with explicit overflow guards), exact rational arithmetic (`fractions.Fraction`), and rigorous interval arithmetic (`mpmath.iv` at 50-digit precision).

---

## Part 1: Rigorous Lower Bound ($\mu > 0.3201$)

### 1.1 Chord- and Corner-Penalized Geodesic First-Moment Inequality
Let $\gamma = (v_0, v_1, \dots, v_\ell)$ be a self-avoiding path from $v_0 = 0$ to $v_\ell = n e_1$ with edges $e_k = \{v_k, v_{k+1}\}$ ($0 \le k < \ell$). Because $\tau_e \sim \operatorname{Exp}(1)$ i.i.d. on locally finite $\mathbb{Z}^2$, a finite self-avoiding geodesic attaining $T(0, n e_1)$ exists almost surely. For $\gamma$ to be a geodesic, no shortcut can strictly reduce its passage time:

1. **Short 1-edge chords ($\mathcal{C}_{\le 5}(\gamma)$):** Let $\mathcal{C}_{\le 5}(\gamma)$ be the set of all 1-edge chords $h = \{v_a, v_b\} \in E(\mathbb{Z}^2) \setminus E(\gamma)$ of odd span $3 \le b - a \le 5$. All edges in $\mathcal{C}_{\le 5}(\gamma)$ are distinct and disjoint from $E(\gamma)$. Geodesic optimality requires $\tau_h \ge \sum_{r=a}^{b-1} \tau_{e_r}$ for every $h \in \mathcal{C}_{\le 5}(\gamma)$.
2. **2-edge corner shortcuts ($\mathcal{K}(\gamma)$):** For each interior step pair $(k, k+1)$ forming a $90^\circ$ turn ($d_k \perp d_{k+1}$), let $w_k = v_k + \Delta(d_{k+1})$ be the opposite corner of the unit square. We activate corner $k$ iff:
   - $w_k \notin \{v_j : k - 3 \le j \le k + 5\}$, and
   - $(d_{k+2}, d_{k+3}) \neq (d_{k+1}, -d_k)$ (suppressing the first corner in the unique 4-step pattern `E,N,N,W` where consecutive corners share an off-path edge).

   Now apply a universal dichotomy to each activated corner $k \in \mathcal{K}(\gamma)$:
   - **Case A ($w_k \notin V(\gamma)$):** Both edges $f_{k,1} = \{v_k, w_k\}$ and $f_{k,2} = \{w_k, v_{k+2}\}$ lie outside $E(\gamma) \cup \mathcal{C}_{\text{all}}(\gamma)$. Because $\gamma$ is self-avoiding and `E,N,N,W` is suppressed, all such pairs $(f_{k,1}, f_{k,2})$ across Case-A activated corners are **mutually edge-disjoint**. Geodesic optimality forces $\tau_{f_{k,1}} + \tau_{f_{k,2}} \ge \tau_{e_k} + \tau_{e_{k+1}} =: S_k$, which conditionally given $\{\tau_e : e \in E(\gamma)\}$ has probability $(1 + S_k) e^{-S_k}$.
   - **Case B ($w_k = v_j \in V(\gamma)$):** By the local exclusion check, either $j > k + 5$ (so $h = \{v_k, v_j\}$ is a distant 1-edge chord of odd span $j - k \ge 7$) or $j < k - 3$ (so $h = \{v_j, v_{k+2}\}$ is a distant 1-edge chord of odd span $(k + 2) - j \ge 7$). Every such distant chord $h = \{v_a, v_b\}$ ($b - a \ge 7$) is **disjoint from $E(\gamma) \cup \mathcal{C}_{\le 5}(\gamma)$** and disjoint from all Case-A edges (since both endpoints lie in $V(\gamma)$). Moreover, $h$ can be claimed by at most two activated corners (at $k = a$ and at $k' = b - 2$), whose edge pairs $\{e_a, e_{a+1}\}$ and $\{e_{b-2}, e_{b-1}\}$ are disjoint inside $\gamma[a..b]$ because $b - a \ge 7 \ge 4$. Hence $\exp(-\sum_{r=a}^{b-1} \tau_{e_r}) \le e^{-S_a} e^{-S_{b-2}} < (1 + S_a)e^{-S_a} (1 + S_{b-2})e^{-S_{b-2}}$.

3. **Exact tangent bound & Laplace expectation:** For any $\alpha \in (0, 1)$ and all $S \ge 0$, elementary calculus gives $1 + S \le \frac{e^{\alpha - 1}}{\alpha} e^{\alpha S}$ (convex function with unique minimum $0$ at $S = (1 - \alpha)/\alpha$), hence $(1 + S) e^{-S} \le C(\alpha) e^{-(1-\alpha)S}$ where $C(\alpha) = e^{\alpha - 1}/\alpha$. Conditioning on $\{\tau_e : e \in E(\gamma)\}$, all edges used across $\mathcal{C}_{\le 5}(\gamma)$, Case-A corners, and Case-B distant chords are **pairwise distinct and independent of $E(\gamma)$**, yielding for every $\theta > 0$:
   $$\mathbb{P}(\gamma \text{ geodesic and } T(\gamma) \le t) \le e^{\theta t}\, C(\alpha)^{|\mathcal{K}(\gamma)|} \prod_{k=0}^{\ell-1} \frac{1}{1 + \theta + m_1(k) + (1-\alpha)\, m_2(k)},$$
   where $m_1(k)$ counts chords in $\mathcal{C}_{\le 5}(\gamma)$ spanning edge $e_k$ and $m_2(k) = \mathbf{1}_{k-1 \in \mathcal{K}(\gamma)} + \mathbf{1}_{k \in \mathcal{K}(\gamma)} \in \{0, 1, 2\}$.

### 1.2 Finite-Memory Automaton & Exact Collatz–Wielandt Certificate
Tracking a sliding window of $L = 9$ self-avoiding steps centered at edge $c = 4$ (reduced by vertical reflection $N \leftrightarrow S$, which preserves $\Delta x_c, m_1, m_2, c_{\text{charge}}$) determines $m_1(c)$ and both adjacent corner activations $(c-1, c)$ exactly; `run.py` explicitly asserts both vertical-reflection invariance and corner-handoff consistency across every transition. Dead-end states with no continuation of length $\ge d_{\text{prune}}$ are pruned iteratively (any true SAW can enter a pruned state only in its final $\le d_{\text{prune}}$ steps, contributing at most a constant factor independent of $n$).

For exact rationals $x = 11/4$, $\alpha = 7/10$, $\theta = 3.1602$, `run.py` computes rigorous `mpmath.iv` bounds $L_x^{\text{lo}} \le \ln x$ and $C_\alpha^{\text{hi}} \ge e^{\alpha - 1}/\alpha$, forms exact rational upper-bound row weights $w_{\text{hi}}(s)$, and verifies in exact integer arithmetic that $M_{\text{hi}} V < V$ for a strictly positive integer vector $V \in \mathbb{Z}_{>0}^{8083}$. By the Collatz–Wielandt theorem, $\rho(M) \le \rho(M_{\text{hi}}) < 1$, so the weighted path sum converges and Borel–Cantelli yields $\mu \ge L_x^{\text{lo}} / \theta > 0.3201$.

---

## Part 2: Rigorous Upper Bound ($\mu < 0.4785$)

### 2.1 Monotone Coupled Sliding-Window Strip CTMC ($W = 8, D = 3$)
Restrict Eden growth to the open strip $S_8 = \mathbb{Z} \times \{0, \dots, 7\} \subset \mathbb{Z}^2$ (no wraparound edges), starting from the single infected vertex $(0, 4)$. Let $x_{\max}(t)$ be the rightmost infected column at time $t$, and track only the infected subsets $(m_0, m_1, m_2)$ in columns $[x_{\max}-2, x_{\max}-1, x_{\max}]$ (reduced by vertical reflection $y \leftrightarrow 7 - y$; $1{,}620{,}057$ reachable states). Active transitions are:
- **Front advance:** Each infected $(x_{\max}, y)$ fires its rightward edge to $(x_{\max}+1, y)$ at rate $1$, shifting $x_{\max} \to x_{\max}+1$ (drift $+1$), abandoning column $x_{\max}-2$ permanently, and moving to $(m_1, m_2, \{y\})$.
- **Internal infections:** Each uninfected $(c, y)$ ($c \in \{0, 1, 2\}$) is infected at rate equal to its number of infected 4-neighbors inside $[x_{\max}-2, x_{\max}] \times \{0, \dots, 7\}$ (drift $0$).

Because $x_{\max}(t)$ is non-decreasing and bits inside a column only flip $0 \to 1$, once a column drops behind $x_{\max}-2$ or an edge infects its target, that edge is never activated again. By the memoryless property of $\operatorname{Exp}(1)$, coupling to the same edge weights on $\mathbb{Z}^2$ gives $I_{\text{coupled}}(t) \subseteq I_{\mathbb{Z}^2}(t)$ for all $t \ge 0$ sample-path-wise. Since column $n$ has only 7 vertical edges, $T_{\mathbb{Z}^2}((0,4), (n,4)) \le \inf\{t : x_{\max}(t) \ge n\} + \sum_{k=0}^6 \tau_{\text{vert}}(n, k)$, so $\mu \le 1 / \lambda_{\text{coupled}}$.

### 2.2 Exact `int64` Dynkin / Poisson Superharmonic Certificate
After finding an approximate Poisson potential $v$ by uniformized value iteration, `run.py` rounds $V = \operatorname{round}(\text{SCALE} \cdot v) \in \mathbb{Z}^S$ ($\text{SCALE} = 10^9$), checks an explicit `int64` overflow bound, and verifies in **exact `int64` arithmetic** for every single state $s \in \mathcal{S}$:
$$\text{num}(s) := d(s)\cdot \text{SCALE} + \sum_{s' \neq s} q(s \to s') (V(s') - V(s)) \ge N_{\min} > 0.$$
By Dynkin's formula on the finite-state CTMC (since $V$ is bounded), $\liminf_{t \to \infty} \mathbb{E}[x_{\max}(t)] / t \ge N_{\min} / \text{SCALE}$ (and a.s. by the ergodic theorem on the irreducible chain), proving rigorously that
$$\mu \le \frac{\text{SCALE}}{N_{\min}} < 0.4785.$$

## Runtime & Resources
Runs in a single process under `python:3.12-slim` with `numpy==2.2.6` and `mpmath==1.3.0`, peak memory ~650 MB (under 2 GB limit), completing both certified bounds in ~95 seconds (well under the 10-minute / 1-CPU sandbox budget).

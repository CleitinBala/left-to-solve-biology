# A nested chain of stable full-support CTLNs and an extension obstruction

At the standard parameters `epsilon = 1/4`, `delta = 1/2` and unit drive, a ten-neuron counterexample belongs to a nested chain with one graph at every order from ten upward. Each step adds one active neuron and preserves every previous edge. A published nine-neuron example behaves differently. No way of adding a tenth neuron to that specific graph gives a stable fixed point with full support. This obstruction also holds for a clique of any positive size when its neurons have identical incoming and outgoing connections to the original nine.

The interval `["1","1"]` encodes an affirmative answer to the separate yes/no question at standard parameters in part (b). Together the examples give full support at every order from nine upward. The minimum at standard parameters and the eight-neuron question remain separate. Run `python -I run.py` with Python 3. The certificate uses only the standard library and exact integer or rational arithmetic.

## Graphs and equilibrium

For a core of size n, row-mask bit j of row i means that the edge j → i is missing. Indices in the masks start at zero. Write A = 4(I−W) for the core active matrix. It has diagonal entries 4 and off-diagonal entries 3 for an edge and 6 for a missing edge. The unit-drive equilibrium satisfies Ax = 4·1. The full-support Jacobian is −A/4. A monic characteristic polynomial det(zI+A) is Hurwitz precisely when that Jacobian is stable. All graphs here retain a missing core edge. At these parameters every principal active matrix is the identity modulo three after multiplication by four. Its determinant is 1 modulo three. Replacing any one column by 4·1 also gives determinant 1 modulo three. These congruences establish global nondegeneracy.

## Adding one active neuron at a time

Use the ten-neuron core with row masks `(8,517,673,2,34,3,6,8,20,8)`. Number its vertices from 1 to 10 for the following construction. All new neurons are mutually connected in both directions, and each sends an edge to every core vertex. The first three neurons join one by one. Each receives an edge from every core vertex except vertex 4. Each subsequent neuron receives an edge from every core vertex except vertex 3. This fixes a single edge rule for each new neuron when it joins.

Let a count the early additions and t the later ones. The chain takes (a,t) = (0,0), (1,0), (2,0), and then (3,t) for every integer t ≥ 0. Let r₄ and r₃ denote the incoming rows of weights rescaled to positive values 3 or 6, with entry 6 at the indicated source. If x is the core equilibrium, put sᵢ = 1 − rᵢ·x/4. The program verifies s₄ = 1/61 and s₃ = 1/7. With d = 1 + 3(a·s₄ + t·s₃), substitution in the full equilibrium equations gives core state x/d and new-neuron activity 4sᵢ/d for each corresponding type. All are strictly positive.

For stability keep the ten original coordinates and the **sum** of all new coordinates. For a+t ≥ 1 this projection is onto. It intertwines the full scaled matrix and

    Q(a,t) = [[A,               3·1],
              [a r₄ + t r₃,   1+3(a+t)]].

On its kernel the original coordinates are zero and the added coordinates sum to zero. The full matrix acts there as the identity. Thus stability reduces to det(zI+Q) being Hurwitz. The program checks each of the three early extensions. For a = 3 only the last row varies with t, so every characteristic coefficient is affine in t. The j-th Hurwitz determinant Hⱼ has degree at most j. Its exact values at t = 0,…,j give its forward differences. In the expansion Hⱼ(t) = Σᵣ ΔʳHⱼ(0) binom(t,r), the program proves a positive constant term and nonnegative other terms for each j. This covers every integer t ≥ 0.

## Exhaustive obstruction for the nine-neuron core

The core with row masks `(160,24,290,128,320,130,10,272,10)` has determinant D = 1729 and b = adj(A)·1 = (58,22,100,70,31,4,49,85,49). The program verifies its stability, positivity and residual. It tests all 2⁹ choices of outgoing directions and all 2⁹ independent choices of incoming directions of one new class. For k mutually connected twins added to the core the quotient on vectors equal within the class is

    Q(k) = [[A, k c],
            [r, 1+3k]],

where the new-to-old column c and old-to-new row r have entries in {3,6}. The within-class differences have eigenvalue 1. A stable equilibrium is unique for the linear full-support equations, so its activities agree across the twins.

For the solution of Q(k)(v,y) = 1, whose components are one quarter of the physical activities, define u = adj(A)c, h = D − rb, and g = 3D − ru. Block elimination gives

    det Q = D + k g
    y     = h / (D + k g)
    v_i   = [D b_i + k(b_i g − u_i h)] / [D(D + k g)].

A Hurwitz quotient must have det Q > 0. The checker discards cases with nonpositive determinant or activity numerator. For each remaining case it forms

    det(zI+Q(k)) = (z+1+3k) det(zI+A) − k r adj(zI+A) c.

It computes the core polynomial and polynomial adjugate by the Faddeev–LeVerrier recurrence. Fraction-free elimination obtains the first nonpositive leading Hurwitz minor. In twelve selected cases direct determinants independently check the characteristic polynomial and every equilibrium numerator.

The program enumerates k = 1,…,59. At k = 1, exactly 2,642 direction patterns pass the strict equilibrium and determinant tests, and all fail a Hurwitz minor. For k ≥ 60, any determinant or old-activity numerator already nonpositive at 60 stays so because it was positive at zero and is affine in k. For each remaining pattern some Hurwitz minor has every forward difference nonpositive at 60, including the value itself. The binomial expansion then excludes that pattern for every integer k ≥ 60. This covers all 262,144 pairs of masks and all positive integer class sizes.

## Earlier work and scope

The contribution was prepared with Codex (gpt-6.2-astra). A separate implementation checked the growing family by summing principal minors of a two-class quotient and comparing characteristic determinants against expanded graphs. The standalone checker typically takes a few seconds on one CPU.

BilgehanDavarci supplied the ten-neuron witness and jaykobdetar supplied the nine-neuron witness. Both are rechecked here. The new construction preserves the ten-neuron graph as an induced subgraph of every later member of one chain. The obstruction fixes the particular nine-neuron graph and varies all directions of attachment to one twin clique. [Ten-neuron PR #9](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/9) · [Nine-neuron PR #54](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/54)

Desk candidate #529 by woud420 supplied a standard-parameter tail. Candidate #605 by woud420 combined that tail with 44 explicit graphs and already established existence at every order from nine upward. We credit that earlier existence result. The constructions and checks here were developed from the two cited cores. The weighted clique quotient and zero-column clone method also appear in Weida Liu's work. Jesse Geneson's earlier paper gives a six-neuron counterexample at other legal parameters. [Candidate #605](https://github.com/woud420/left-to-solve-biology/tree/oma/biology-ctln-target-free-clique-smallest-counterexample-woud420-2/evidence/ctln-target-free-clique-smallest-counterexample/woud420-2) · [Weida Liu](https://arxiv.org/abs/2612.00072v2) · [Jesse Geneson](https://arxiv.org/abs/2607.21396)

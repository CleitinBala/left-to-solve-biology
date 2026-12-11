# Independent-drive robustness of CTLN fixed-point supports

The submitted interval **[1,1]** answers the desk’s yes/no question about **existence at uniform drive and the fixed standard weights**. At $(\varepsilon,\delta)=(1/4,1/2)$ and $b=\mathbf1$, the nine-vertex graph in this package has a positive, linearly stable equilibrium on all nine vertices, and its support contains a missing arc. The verifier checks this instance and its nondegeneracy directly. The graph comes from [PR #54](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/54).

The additional results quantify how much the inputs to individual vertices may differ. The nine-vertex graph preserves its complete list of equilibria on the sharp open drive cube of radius $1/5626$. For every size $n\ge9$ an explicit graph preserves its full stable support on a common weight square and an independent drive cube of radius $1/(10^6n)$. For $n\ge53$ we determine its exact full-support radius on a larger weight square. For arbitrary graphs of up to eight vertices, a separate uniform bound preserves every support on the closed drive cube of radius $10^{-6}$.

## Equations and supports

In the dynamics $\dot x=-x+[Wx+b]_+$, a strictly positive shared baseline $\theta$ can be scaled to one by dividing $b$ and $x$ by $\theta$. All stated radii are relative to that baseline and use the infinity norm. Let $N_{ij}=1$ exactly when $j\to i$ is missing, with zero diagonal. Write $J=\mathbf1\mathbf1^T$, $s=1/\varepsilon-1$ and $t=1+\delta/\varepsilon$. Then $A=(I-W)/\varepsilon=I+sJ+tN$. At the standard weights $A=K=I+3J+3N$. Both parameter squares below satisfy the legal-parameter inequality $(t-2)s>1$.

For every nonempty subset $S$ of the nine vertices, the program uses exact integer elimination to check $\det K_{SS}\ne0$ and independently verifies its rational inverse by multiplication. It then builds one linear form per vertex. On $S$ these are the coordinates of $x_S=4K_{SS}^{-1}b_S$. For an inactive $i$, the form is $K_{iS}x_S/4-b_i$, the negative of its incoming pre-threshold input. A strict equilibrium on $S$ requires all nine forms positive. An inactive equality is admissible at a boundary. At uniform input, all forms are nonzero for all 511 systems. This checks the active Cramer numerators as well as all off-support signs. The empty support is impossible under positive drive.

For a row $v$, the minimum of $v b$ on the closed radius-$r$ cube is $v\mathbf1-r\|v\|_1$. On a feasible support the smallest signed distance $v\mathbf1/\|v\|_1$ is the sharp radius for keeping its inequalities strict. On an infeasible support the most negative row, say with distance $-d$, stays violated throughout $r<d$. The program checks all three feasible supports and the 508 other nonempty subsets. The minimum of the 508 exclusion bounds is $1/5626$, attained only by the full set with vertex 6 removed.

| Support (one-based) | Radius for its strict inequalities | Unstable dimension |
|---|---:|---:|
| 4,5,6 | $1/23$ | 0 |
| 4,5,6,7,8,9 | $11/2251$ | 1 |
| All nine | $1/5626$ | 0 |

For the stability count, the active Jacobian is $-K_{SS}/4$ and the inactive diagonal block is $-I$. The verifier computes the coefficients of $\det(zI+K_{SS})$ as sums of principal minors and evaluates the Routh first column from consecutive Hurwitz determinants. All first-column entries are nonzero.

## The first loss of activity

Write $\nu=1729(K^{-1})_{6,:}=(-12,2937,-12,-543,2319,1789,-6969,-3714,4209)$. Its sum is 4 and its absolute sum is 22504. Every coefficient is nonzero, so there is a unique critical corner of the closed cube, namely $b_*=\mathbf1+d/5626$ with $d=(1,-1,1,1,-1,-1,1,1,-1)$. The state there is

$$x_*=(436,144,700,436,198,0,310,538,306)/2813.$$

The full support at that one input becomes $S=\{1,2,3,4,5,7,8,9\}$. All three original supports persist everywhere else on the closed cube. Indeed the two smaller supports have larger radii, the full branch reaches zero only at the specified corner, and the sole candidate that could enter satisfies the next identity. The remaining 507 candidates retain a strict violation on the whole closed cube.

The full branch has $x_6^F=4\nu b/1729$, and the reduced branch has inactive input $h_6^S=\nu b/1789$. These identities hold in all input directions. The program checks the actual row vectors and the determinants 1729 and 1789. At $\nu b=0$ both affine solutions coincide. For $\|b-b_*\|_\infty<9919/7572596$, the eight other coordinates remain positive in both solutions by the same row-norm calculation. In a state neighborhood where these coordinates are positive the full branch is admissible on $\nu b>0$ and the reduced one on $\nu b<0$.

The Routh signs for the two active blocks are `++++++++++` and `+++---+++`. The reduced polynomial has positive coefficients, so its two unstable roots form a nonreal conjugate pair. The equilibrium therefore persists across the boundary and loses stability. This continuation determines the strict branches on both sides. Stability at exact contact and the subsequent trajectories are separate dynamical questions.

## Full-support radius at every order from nine

For any fixed invertible $A$ with $A^{-1}\mathbf1>0$, the sharp open cube preserving full support has radius

$$\rho(A)=\min_i\frac{(A^{-1}\mathbf1)_i}{\sum_j|(A^{-1})_{ij}|}.$$

Once the support stays full its Jacobian $-\varepsilon A$ is independent of the drive. The family’s **weight-square stability** uses the explicit uniform-drive spectral certificate for these same graphs in PR #124. This package rechecks the heterogeneous-drive positivity bounds and computes spectral signs directly for the nine-vertex standard-weight claim. The finite graph data were extracted at build time as the literal `WITNESSES` table of blob `1ec1ecc4e8576ae9d534ed0fc4a4c490851bb935`. The data are embedded in `run.py`. Jean-Michel Bouchard (woud420) supplied the finite graphs and family, building on jaykobdetar’s nine-vertex graph. [Graphs and clique blow-ups, PR #121](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/121) · [Uniform weight-square stability and finite masks, PR #124](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/124)

**Orders 9 through 52.** The program prints the 44 sharp radii at $(s,t)=(3,3)$ with all minimizing coordinates. On $|s-3|,|t-3|\le1/448$, it computes an individual rational lower bound for each graph and checks that each strictly exceeds $1/(10^6n)$. Here is the interval argument. For $L=I+tN$ put $q=\det L$, $P=\operatorname{adj}L$, $u=P\mathbf1$, $v^T=\mathbf1^TP$, $U=\mathbf1^Tu$ and $Q=q+sU$. The rank-one inverse formula gives

$$A^{-1}=\frac{qP+s(UP-uv^T)}{qQ},\qquad A^{-1}\mathbf1=u/Q.$$

The verifier obtains the integer coefficient matrices of $P$ and the scalars of $q$ by the adjugate recurrence. It starts at $P_0=I$, uses $q_k=\mathrm{tr}(NP_{k-1})/k$, $P_k=q_k I-NP_{k-1}$, and checks exact divisibility and termination. All signs of $q,Q,u_i$ used in divisions or positivity tests are resolved strictly. Each sharp row radius has numerator $|q u_i|$ and denominator the sum of absolute entries in row $i$ of $qP+s(UP-uv^T)$. Expanding at $s=t=3$ and bounding each nonconstant term by its absolute value yields the reported rational lower bounds. Each drive cube of the stated closed radius retains strict positivity.

**Orders $n\ge53$.** Expand the seven quotient classes with multiplicities $(1,1,1,3,4,1,k)$, $k=n-11\ge42$. The quotient missing masks are $(24,4,1,32,34,3,1)$. On the closed square $|s-3|,|t-3|\le1/256$ the sharp common open radius is

$$\rho_{\rm square}(n)=\frac{15074361344}{3275780348679\,n-21528043565354}.$$

Its unique worst parameter pair is $s=t=769/256$ and its first vanishing coordinate is the singleton class 2. At standard weights the sharp radius is $7/(1518n-9977)$. For all $n\ge53$, the square-wide formula strictly exceeds $1/(10^6 n)$. These are full-support radii; computing the complete repertoire of the family is a different question.

For the infinite-order argument, let $Z$ be the vertex-by-class indicator matrix, $m=Z^TZ$ diagonal, $C=sJ_7+tN_7$ and $B=I+Cm$. Then $A=I+ZCZ^T$ and $A^{-1}=I-ZB^{-1}CZ^T$. The full uniform-drive activities are proportional to $ZB^{-1}\mathbf1$. The verifier forms the integer polynomials $D=\det B$, $Y_a=D(B^{-1}\mathbf1)_a$ and $H_{ab}=-D(B^{-1}C)_{ab}$ by determinants. A neuron in class $a$ has one diagonal inverse numerator $D+H_{aa}$ and $m_b-\mathbf1_{a=b}$ off-diagonal entries $H_{ab}$ for each class $b$. Thus the denominator for the row-radius ratio is its full row absolute sum including differences within classes, even when individual cells receive different drives.

Every determinant is affine separately in $k$ and $s$, and has degree at most seven in $t$. Dependence on $k$ is confined to one matrix column; the $s$-terms have proportional column vectors even in the Cramer replacements. Therefore two interpolation nodes for each of $k,s$ and eight for $t$ recover the exact polynomial identically. The program expands around $(k,s,t)=(42,3,3)$, encloses coefficients on the entire weight square by rational absolute sums, proves row 2's entry signs are constant, and bounds each competing row’s numerator and denominator. Strict positive coefficient differences in $k-42$ prove all six competitors have larger radii. For row 2 the signs of both derivatives of the resulting ratio are strictly negative everywhere. Evaluating at the upper corner gives the sharp common radius. Choosing each input perturbation opposite the sign of that inverse row attains zero there.

## Uniform lower bound for changes of support in every small graph

Let the external drive be 1+e at each coordinate. At the standard weights, the active equations are Kx=4(1+e), with K=I+3J+3N, J the all-ones matrix and N the missing-edge matrix. For every nonempty principal subset S, K_S is the identity modulo 3. Its determinant, and every determinant obtained by replacing one column by the all-ones vector, are 1 modulo 3. At common drive each such numerator is thus an integer of absolute value at least 1. The change when that column is replaced by 1+e is at most the relative drive radius times the l1 norm of the corresponding row of adj(K_S).

This norm is the maximum absolute determinant when the replaced column has entries ±1. Here is a bound for all dimensions n≤8. For n=1 it is 1 and for n=2 it is at most 12 by direct expansion. For n≥3 put l=n−1 and rotate the remaining l columns by a real orthogonal matrix whose first column is the unit all-ones vector. Absolute determinant is unchanged. In row i let m_i be the mean of the original l entries, all in [3,6]. The new first column in this block has entry √l m_i. The other l−1 columns have total squared norm at most l Σ_i [(3/2)²−(m_i−9/2)²]. Indeed each row variance is at most (6−m_i)(m_i−3), from the pointwise inequality (x−3)(x−6)≤0.

Write u²=Σ_i(m_i−9/2)²/n. For u≤1/2 the column of means has norm at most 5√(nl) by the triangle inequality, and the remaining total squared norm is at most (9/4)nl. For u≥1/2 the bounds are 6√(nl) and 2nl. The replaced sign column has norm √n. Hadamard's inequality and the arithmetic-geometric mean inequality bound the square of the determinant by the larger of 25 n²l [(9/4)nl/(n−2)]^(n−2) and 36 n²l [2nl/(n−2)]^(n−2). Exact rational comparison puts both strictly below 10^12 for each n=3,…,8. The function verify_small_graph_drive_bound checks these comparisons exactly.

It follows that every principal Cramer numerator keeps its sign throughout the closed box |e_i|≤10^-6. This also covers off-support inputs. For i outside S, replace column i of the principal matrix for S∪{i} by the drive. Its determinant is det(K_S) times the off-support input, by the Schur complement and the active equations. Consequently every small graph has the same fixed-point supports as at common drive, with the same stability, since the Jacobian restricted to a fixed support does not depend on the drive. The empty support is impossible under these positive drives. The nine-neuron witness retains its full positive stable support since 10^-6 < 1/5626. Combined with the verified exclusion at common drive, nine still is the smallest order admitting a counterexample when arbitrary independent drives are allowed in this explicit box. This is a sufficient bound. Its optimality across all graphs of up to eight vertices remains open. [Independent common-drive exclusions](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/222)

## Replay

Run `python3 -I run.py`. The verifier uses only the Python standard library and performs exact integer and rational checks. It emits the support classifications, the small-graph bounds, the 44 finite radii and the tail formula before printing the official interval on its final line. The family stability certificate and small-order uniform-drive exclusion cited here are the only imported mathematical results from earlier submissions. The nine-vertex uniform-drive existence calculation is self-contained.

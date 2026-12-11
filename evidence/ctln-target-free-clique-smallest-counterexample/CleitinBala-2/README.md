# Stability boundaries of a nine-neuron threshold-linear circuit

Fix ε = 1/4, drive θ = 1, and use the directed graph in [biology pull request 54](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/54). The full-support equilibrium is strictly positive and linearly stable on the open component (δ₋, δ₊) containing δ = 1/2. Exact rational enclosures for the two boundary values are

| Boundary | Strict lower bound | Strict upper bound | Condition at the boundary |
| --- | --- | --- | --- |
| δ₋ | 0.409777669488914 | 0.409777669488915 | The first equilibrium coordinate vanishes |
| δ₊ | 0.502567280658789 | 0.502567280658790 | The eighth Hurwitz determinant vanishes |

The two enclosures specify separate algebraic numbers. Values strictly between those numbers satisfy both conditions. Run `python -I run.py` with Python 3 and assertions enabled to reproduce this result, the second parameter slice, and the two-dimensional check. The script uses the Python standard library. Its final interval [1,1] records a yes on the challenge's separate standard-parameter existence question, part (b).

## Two weights varying together

On the ray δ = 2ε, the open connected stability interval containing the standard pair has its lower ε endpoint strictly between 0.243917629889105 and 0.243917629889106. Its upper ε endpoint lies strictly between 0.253454443315870 and 0.253454443315871. At each endpoint the eighth Hurwitz determinant reaches zero.

Let t = 1 + δ/ε and s = 1/ε − 1. The checker also certifies strictly positive, stable full support throughout the closed rectangle 2.76 ≤ t ≤ 3.001 and 2.985 ≤ s ≤ 3.02. Both standard coordinates equal 3. The model parameters corresponding to any point in this rectangle are ε = 1/(1+s) and δ = (t−1)/(1+s). The whole box satisfies the legal inequality (t−2)s > 1. On the smaller box 2.995 ≤ t ≤ 3.001 with the same s limits, every one of the 511 nonempty principal systems and every corresponding uniform-input column-replacement determinant is nonsingular.

For these checks use A = (I−W)/ε = I + sJ + tN. The equilibrium solves Ax = (1/ε)·1. The program uses the constant 4 on the right-hand side when checking the signs of the Cramer numerators. Multiplication of the input by the positive scalar 1/(4ε) gives the actual equilibrium and preserves all signs. Each characteristic coefficient has degree at most one in s because J has rank one. Thus H_k has degree at most k in s, and the bound k(k+1)/2 in t from the fixed-ε calculation still holds. Interpolating on a full rectangular integer grid recovers the bivariate polynomials in powers of (t−3) and (s−3). For the ray set t=3 and isolate the two H_8 roots by sign variations. For the rectangle the checker bounds each polynomial on each entire subbox using rational interval Horner evaluation.

For the stronger test on all subsets, write B = I+tN on each subset and denote by C_j the determinants obtained by replacing column j with ones. Multilinearity gives det(B+sJ) = det(B) + s Σ_j C_j. Each C_j is independent of s because subtracting s times the replacement column from all other columns cancels sJ. The program bounds these polynomials in t. It checks that the determinant has the same strict sign at both s faces for the whole t interval, which covers all intermediate s by affinity.

## Model and exact conditions

Number vertices from 0 to 8. The missing-edge matrix `N` has row masks `[160,24,290,128,320,130,10,272,10]`, where bit `j` of row `i` is one precisely when the directed edge from `j` to `i` is missing. Let `J` be the all-ones matrix and set `t = 1 + 4δ`. The legal region at ε = 1/4 is `t > 7/3`.

Write `A(t) = 4(I−W) = I + 3J + tN`. The equilibrium satisfies `A(t)x = 4·1` and its active Jacobian is `−A(t)/4`. Define `X_i(t)` as the determinant after replacing column `i` of `A` by `4·1`. The monic characteristic polynomial `det(sI+A)` has descending coefficients `c_0 = 1, c_1, …, c_9 = det(A)`. For `1 ≤ k ≤ 8`, let `H_k` be the determinant of the `k` by `k` matrix with zero-based entry `c_(2j−i+1)` in row `i`, column `j`, taking out-of-range coefficients as zero. Routh–Hurwitz gives strict stability exactly when `H_1, …, H_8` and `det(A)` are positive, since `H_9 = det(A) H_8`. Cramer's rule then gives positivity exactly when every `X_i` is positive. The support includes every vertex, so there are no off-support inequalities. The missing edges establish that this support is a nonclique.

## Isolation and maximality

On `2639/1000 < t < 3011/1000`, the program counts exact sign variations of `(1+z)^d p((a+bz)/(1+z))` for each test polynomial `p` of degree `d`, where `a` and `b` denote the interval endpoints. This maps positive `z` bijectively to the stated `t` interval. Descartes' rule proves zero roots for all test polynomials except `X_0` and `H_8`. For each exception it proves exactly one simple root. All tests are positive at `t=3`. The sign of `X_0` at the left endpoint and that of `H_8` at the right endpoint are negative. Thus the component ends on both sides, with coordinate loss on the left and loss of strict stability on the right. Exact bisection in δ gives the displayed bounds. Equivalently the lower endpoint is the root of `1−2t+4t²−5t³+5t⁴−4t⁵+t⁶` from `X_0/4`; the upper endpoint is the root defined by the `H_8` determinant above, both using `t=1+4δ`.

All polynomials are reconstructed from integer determinant samples by finite differences. Each `c_h` is a sum of order-`h` principal minors and has degree at most `h` in `t`. Each term of `H_k` has degree at most `k(k+1)/2`. The Cramer numerators have degree at most eight. The script checks integrality of every interpolated coefficient. Elimination uses fraction-free Bareiss arithmetic with exact division. The two maximal-component claims concern the full-support equilibrium. The stronger all-subset calculation covers the smaller closed box specified above.

## Prior work

Builds on PR #54, jaykobdetar-1, which gives the graph and its exact check at δ = 1/2. PR #121 establishes existence at larger orders at the fixed standard parameters. The calculations here keep the graph fixed and vary the weights. They do not decide the minimum number of neurons. [PR #54](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/54) · [PR #121](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/121)

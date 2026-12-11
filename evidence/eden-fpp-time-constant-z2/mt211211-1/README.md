# A lower bound of 0.324781 for the axial Eden time constant

For independent mean-one exponential edge times on the square lattice, let μ be the almost-sure limit of the passage time from the origin to (n,0), divided by n. We prove μ ≥ 0.324781. The upper endpoint 0.503 in the submitted interval comes from Alm and Parviainen's published bound. The computation improves the lower endpoint 0.3235 of desk candidate #898. [Published bound](https://doi.org/10.1017/S0963548302005266) · [Problem](https://lefttosolve.com/biology/p/eden-fpp-time-constant-z2) · [Candidate #898](https://github.com/woud420/left-to-solve-biology/tree/c975bbdbfe3a1fb3b62dd6056a267af34941c4c1/evidence/eden-fpp-time-constant-z2/woud420-2)

## Charging overlapping shortcuts

Fix a self-avoiding path with vertices p₀,…,pₗ and edge times t₀,…,tₗ₋₁. Condition on all its edge times. If this path is a geodesic, each subpath is a geodesic. At a right-angle turn starting at pₖ, write w for the opposite corner of the unit square and Sₖ = tₖ + tₖ₊₁. Include the turn when w is absent from the indices [k−5,k+7]. Use only turns for which this range is available.

Suppose first that w is outside the entire path. Group the included turns using this same w. On the index set of path vertices adjacent to w, draw an arrow k → k+2 for each such turn. Every index has indegree and outdegree at most one, and indices increase. Thus each nontrivial component is a chain k,k+2,…,k+2h. Its first and last vertices are distinct neighbors of w. Going between them via w costs the sum of two independent exponential edge times. For the path to be a geodesic this cost must exceed or equal the sum S of the segment times Sⱼ along the chain. Consequently the conditional probability of this necessary event is

    (1+S) exp(−S) ≤ ∏ⱼ (1+Sⱼ) exp(−Sⱼ).

The inequality follows by expanding the product of the nonnegative factors 1+Sⱼ. Distinct components for one w have disjoint endpoints. Components for different w also use disjoint edges, because each such edge has exactly one endpoint on the path and its other endpoint identifies w. Their necessary events are therefore conditionally independent. This argument retains the corners that an edge-disjoint selection drops where two consecutive turns use the same shortcut edge.

## Chords and vertices elsewhere on the path

A chord between pᵢ and pⱼ is an off-path lattice edge with i<j and j−i≥3. Its conditional probability of costing at least the intervening path time is exp(−∑ₕ₌ᵢʲ⁻¹ tₕ). Distinct chords and all external component edges above are disjoint.

If an included turn's w is a path vertex pⱼ later than k+7, assign the first two times of the chord (k,j) to this turn. If w occurs before k−5, assign the last two times of the chord (j,k+2). These cases exhaust on-path w because of the eligibility test. Each chord supplies at most one such pair at either end. Its span in these cases is at least nine by lattice parity, so the two pairs are disjoint. The exponential on an assigned pair is bounded above by (1+Sₖ) exp(−Sₖ).

For each central edge the code counts every visible chord across it. On a chord of span greater than seven it skips the first two terms if its later endpoint is the possible opposite corner at the earlier end, and skips the last two on the reverse test. This reserves every possibly assigned pair even if the corresponding corner is ineligible. Dropping other unseen exponential penalties also increases the bound. Hence multiplying the retained chord penalties by the turn factors above bounds the conditional geodesic probability from above.

## From the local weights to a bound on μ

Use the positive tilts x=342/125 and θ=3099/1000. Weight a step with horizontal displacement d by xᵈ and its time t by exp(−θt). The window has fifteen steps, with zero-based central edge 7. Let m count the retained chord penalties at that edge plus the number of incident included turns, and put z=1/(1+θ+m). Each corner polynomial 1+tₖ+tₖ₊₁ has three expansion choices. A single bit records whether the preceding corner chose its right time. With A=1 if the new corner is included and A=0 otherwise, the exact local matrix (incoming bits in rows, outgoing bits in columns) is

    xᵈ [ z(1+Az)      Az   ]
       [ z²(1+2Az)    Az²  ].

Indeed, integrating tʲ exp(−t/z) gives j! z^(j+1). The bit flags of consecutive windows agree. Appending each direction that avoids all current vertices includes every continuation of an actual self-avoiding path. Forgetting earlier vertices enlarges the sum. Reflection in the horizontal axis preserves all weights. The code counts each available direction, including multiplicity when children coincide, so each actual path is represented once its initial word and orientation are specified.

Write M for the resulting nonnegative transfer matrix on window/bit pairs. At the ends of a finite path only a bounded number of steps fall outside the central-edge sequence. Choose the qualifying corners incident to the central edges and the chord debits calculated there. Boundary steps carry the ordinary exponential density and at most two corner-polynomial factors per time, so each boundary integral is bounded by a fixed constant (moments through degree two suffice). Their horizontal tilt is at most x¹⁴. Initial bit weights and the last local matrix, which needs no outgoing continuation, are likewise bounded uniformly. There are finitely many starting windows. For a path of length at least fifteen with h central edges this bounds its length class, after summing paths, by a constant times the sum of entries of M^(h−1). Shorter paths contribute finitely.

The checker produces a strictly positive integer vector v with Mv<v. In finite dimension, the maximum component ratio is strictly less than one, so the weighted geodesic sum over all lengths is finite. For any c<log(x)/θ, a path ending at (n,0) by time cn contributes a tilt of at least exp(n(log x−θc)). A union bound over the geodesics gives a summable upper bound for P[T(0,(n,0))≤cn]. Finite geodesics exist almost surely for exponential edge times (for example, the union bound on paths of length l with bounded total time is summable by a sufficiently large exponential tilt). Borel–Cantelli yields μ≥log(x)/θ.

## Reproduction and credits

Run `python3 -I run.py` with NumPy. The script enumerates 3,208,299 reflection representatives and checks 6,416,598 strict inequalities. Floating point proposes the vector. The checker rounds each rational transfer coefficient **up** to a multiple of 2⁻²⁴, bounds all integer products and sums before performing signed 64-bit arithmetic, and checks every component. Finally it uses 48 positive rational terms of 2 atanh((x−1)/(x+1)) to bound log(x) from below and rounds down to six decimals.

The geodesic tilt and local-chord method build on @brightburrow's PR #47. The distant-chord reservations build on @psmcbat-debug's candidate #355. The corner-polynomial matrix builds on @woud420's candidates #676 and #898. This contribution supplies the common-opposite-corner chain argument, includes overlapping turns, and implements a fifteen-step certificate. [PR #47](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/47) · [Prior transfer certificate](https://github.com/woud420/left-to-solve-biology/blob/c975bbdbfe3a1fb3b62dd6056a267af34941c4c1/evidence/eden-fpp-time-constant-z2/woud420-2/run.py)

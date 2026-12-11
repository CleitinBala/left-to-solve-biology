# Three- and four-contact bounds for axial exponential first-passage percolation

For independent mean-one exponential edge times on the square lattice, the certificate gives **μ(e₁) ≥ 0.328402**. Here μ(e₁) is the almost-sure limit of T(0,ne₁)/n. The upper endpoint 0.503 comes from Alm and Parviainen (2002). Desk candidate #1140 (the original version of PR #179) gave 0.32776. Candidate #1174 then raised that to 0.328260 by charging a single constant for a whole long gap. This revision uses information about the third and fourth contacts with the same lattice vertex, and increases the transfer window to seventeen steps. [Published bounds](https://arxiv.org/html/1412.5924#S2.SS1) · [Original PR #179 certificate](https://github.com/retiredrats/left-to-solve-biology/tree/2a76f303beaea7b5f7a7774cdb8e737bc705b0bb/evidence/eden-fpp-time-constant-z2/retiredrats-1) · [Candidate #1174](https://github.com/woud420/left-to-solve-biology/tree/63195e726dd2c2563de9bf529582e085a107fb1e/evidence/eden-fpp-time-constant-z2/woud420-5)

## Counting a detour

Condition on the edge times of a fixed oriented self-avoiding path. A *contact* with a lattice vertex w is a visit to a neighbor of w. If the path is a geodesic, the elapsed time between any two contacts cannot exceed the sum of their two edge times to w. Consecutive contacts two steps apart give a square turn when w lies outside the path. Consecutive contacts four or more steps apart give a longer gap. For each central path edge the program sees nine vertices on each side of its midpoint. The mathematical estimates below specify the weights applied to that edge.

## A center outside the path

A center has at most four contacts. Write their cumulative path times as a₁ < ⋯ < aₖ and their independent exponential spoke times as Zᵢ. All shortcut inequalities hold exactly when the intervals [aᵢ−Zᵢ,aᵢ+Zᵢ] intersect pairwise, equivalently when they have a common point. For any subset of k contacts the probability of this event is

    (k/2) ∫ exp(−Σᵢ |v−aᵢ|) dv.

Indeed, assign the largest left endpoint to its unique attaining interval. Integration over its position v gives the integrand times the number of aᵢ ≥ v. Subtracting k/2 from that multiplier gives half the derivative of the exponential integrand away from the contacts, whose integral is zero.

Write F(x)=2−exp(−x), K(x)=exp(−x)(1+x), and A(x)=(1−exp(−2x))/2. Thus 1 ≤ F(x) ≤ 1+x and A(x) ≤ F(x)−1. Strip the factor exp(−S) from the probability, where S is the total elapsed time between first and last contact. For two contacts the remaining bracket is 1+S. For three contacts with gaps s,t it is

    H(s,t) = 1 + (1−exp(−s)) + (1−exp(−t)) ≤ F(s)F(t).

For four contacts with gaps s,t,u it is

    B(s,t,u) = exp(−t)[1+2t+A(s)+A(u)].

These formulas follow by splitting the displayed integral at the ordered contact times. For four contacts the following bounds **all include the additional factor K(t)** for the middle gap.

* With no adjacent linked square turns, B ≤ K(t) F(s)F(t)F(u). Indeed (1+t)F(t) ≥ 1+2t by (1+t)exp(−t) ≤ 1. The remaining endpoint terms are bounded by F(s)−1 and F(u)−1.
* For two consecutive linked square turns of times s,t followed by a remaining gap u, B ≤ K(t) H(s,t) F(u). After cancelling exp(−t), use (1+t)H(s,t) ≥ 1+2t+A(s) and F(u) ≥ 1+A(u). Time reversal gives the result when the linked pair is last.
* If all three gaps are linked square turns, retain the bracket J=1+t+(1−exp(−s))+(1−exp(−u)) for the chain. Then B ≤ K(t)J, since (1+t)J ≥ 1+2t+A(s)+A(u).

These cases incorporate every eligible turn and longer gap. Gaps omitted from the window computation may be treated as individual gaps in the analytical bounds and then dropped because exp(−s)F(s) ≤ 1. A square turn belonging to a multi-turn chain is represented by H or J as above. An isolated square turn normally has the bracket 1+s. When a window centered on that turn sees a third distinct neighbor of w, it can instead use F(s). Both edges of the turn read the same seventeen-vertex turn-centered window, even though they occur in different transfer rows. Distinct external centers use disjoint sets of spokes, since a spoke has exactly one path endpoint.

### Paying for longer gaps

For an ordinary long gap of total time S, take K(S) ≤ C₂ exp(−S/2) with C₂=607/500, the envelope in #1174. The maximum of (1+S)exp(−S/2) is 2exp(−1/2); the checker bounds this constant with a rational exponential series. If a third contact is visible at the position where the fee is charged, the preceding inequalities permit exp(−S)F(S). With y=exp(−S/2), its ratio to exp(−S/2) is 2y−y³. This has maximum √(32/27), strictly less than C₃=1089/1000. The checker verifies this last comparison by squaring rational numbers.

For a gap with indices i<j of length d, the edges h whose seventeen-step window contains both endpoints satisfy max(i,j−9) ≤ h ≤ min(j−1,i+8). The algorithm uses the half-rate envelope on even d=4 through 14. Each visible edge of time τ contributes exp(−τ/2), and the earliest such edge pays the fee once, determined by i=h or j=h+9. For an external center every such interior window sees the same gap; a missed fee at a finite path's initial boundary is absorbed in the boundary constant below. Length-16 gaps retain the safe per-edge product K(τ), using 1+Στ ≤ ∏(1+τ).

Finally, if the central edge has two contacts in the *strictly interior* left half of its window and two in the strictly interior right half, the corresponding gap is certainly the middle gap of four. Its extra factor K(t) can be bounded by the product K(τ) over just the edges where this test succeeds. All four neighbors have already occurred strictly inside the window with both their path neighbors visible, so the absent w cannot occur anywhere on the path, including at an endpoint. This last test applies even when some of the four contacts are separated by long gaps.

## A center elsewhere on the path

The window may miss an actual visit to w. Suppose a new gap runs from path indices i to j, with central edge h inside it. If w occurs after the window, the chord from vertex i to w spans h. If w occurs before the window, use the chord from w to vertex j. The geodesic requires its exponential time to exceed the total path time between its endpoints. Assign τₕ to that chord. The resulting exp(−τₕ) is at most either exp(−τₕ/2) or K(τₕ), and both possible long-gap fees are at least one. The bracket F used on a marked singleton is also at least one. A middle-gap bonus is charged only for a provably external center.

No chord time is used twice at one h. The ordinary direct-chord test sees both endpoints in the window, whereas the new assignment has exactly one there. The outside endpoint uniquely determines the center, and consecutive contacts determine at most one straddling gap at h. The baseline also reserves two edge times at a chord end for an eligible square turn whose opposite corner is the other end. At the unseen end those two times cannot contain the central edge. At the seen end a turn directed into the gap toward h would visit another neighbor of w two steps later (or earlier from j), contradicting consecutiveness and the required gap of at least four. A turn directed away from the gap uses edges outside it. Thus each chord only pays for disjoint path-edge times. Distinct chords are independent given the path times.

## Transfer and arithmetic

The transfer enumerates all 23,233,339 seventeen-step self-avoiding words modulo vertical reflection. Appending a step checks for a collision against all eighteen current vertices. Forgetting older vertices gives a superset of the genuine path continuations. Row multiplicities count every allowed direction, including two directions going to the same reflected state. The central edge carries the horizontal weight x^Δ and time weight exp(−θτ), with x=269/100 and θ=7533/2500.

The inherited turn transfer expands the bracket of a chain as one plus a sum of terms. A singleton of time s contributes s. At an end of a longer chain it contributes 1−exp(−s), and internally it contributes s. For an endpoint of time s=a+b the expansion is (1−exp(−a))+exp(−a)(1−exp(−b)). Two flags cover the two turns meeting the central edge. They remember whether a term has been chosen for that chain, or a choice still owes a factor at the next edge. The older-turn output is always 0 or 1, so the following current flag never has value 2. Six flag pairs suffice, and the program checks alignment of old/new turn flags between successive windows. Each ordinary visible chord debits the time it spans, with its first or last two terms reserved when needed for a distant eligible turn. For a distant on-path corner the old turn's assigned exponential factor is bounded by the turn-chain factor, whose bracket is at least one.

If b product factors cover the current edge, its integral acquires exp(−bτ)(1+τ)^b. Each half-rate envelope adds 1/2 to the rational exponential rate. Its fee multiplies the step coefficient only at the anchor edge. Expanding the polynomial and the at most two factors 1−exp(−τ) gives exact rational moments via ∫₀^∞ τᵏ exp(−qτ) dτ = k!/q^(k+1). Single-precision iteration proposes a six-component trial vector for each word. The final check converts the trial vector blockwise to integers on a dyadic grid and rounds every nonnegative rational matrix coefficient **up** to a multiple of 2⁻²⁴. It verifies Mv<v using bounded integer arithmetic on all 139,400,034 real rows. The dummy row has zero vector and represents absent transitions.

Thus the weighted sum over path lengths converges. At either end of a finite path only eight edges lie outside the central-edge computation. One may sum over every initial and terminal flag, overcounting the nonnegative expansion. The missing edges give a uniform finite factor: at most sixteen horizontal tilts bounded by x, finitely many choices of directions and omitted gap fees (each missed anchor lies within a seventeen-step window of an end), and polynomial moments of bounded degree against an exponential density. For T(0,ne₁) ≤ cn the union bound over paths is therefore at most C exp(θcn) x^(−n). Summing in n and using Borel–Cantelli gives μ(e₁) ≥ log(x)/θ. The first 48 positive terms of the atanh series for log(x) certify the displayed decimal from below.

## Reproduction and attribution

Run `python3 -I run.py` with NumPy 2.2.6. It rebuilds the graph, all detour counts, the rational moments and the integer certificate from scratch.

The tilt, turn-chain bookkeeping and 15-step implementation are adapted from woud420's #1068, which builds on brightburrow's PR #47, psmcbat-debug's #355, woud420's #676/#898/#980 and mt211211's #909 (PR #151). The first version of PR #179 added the longer-contact rule. This revision builds on the ordinary long-gap envelope in woud420's #1174. Its new ingredients are the simultaneous third-contact bounds for isolated turns and long gaps, the extra middle-gap constraint with a four-contact certificate, and a six-flag seventeen-step transfer. [PR #47](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/47) · [PR #151](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/151)

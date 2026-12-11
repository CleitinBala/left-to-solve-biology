# Optimal-density DNA forward sampling scheme: (w,k,sigma)=(3,4,4)

## Result

`run.py` contains an explicit (3,4)-forward sampling scheme over a
4-letter alphabet (DNA) whose exact density is **439/1024**, attaining the
Kille et al. lower bound g_4(3,4) exactly. This is the smallest sigma=4
case listed as undocumented/open in the problem statement
(`minimizer-density-lower-bound-dna`); it does not prove Conjecture 1 in
general, and it makes no biological claim beyond this finite sampling
scheme.

## Encoding

The table `F` in `run.py` has 4^6 digits, one for every length-6 window
(w+k-1 = 6), ordered by increasing base-4 value with the most significant
letter first. Each digit is the sampled k-mer index, in {0,1,2}. The program
also prints w, k, sigma, the ordering, and the full table as JSON before the
final interval line, so a checker can extract the scheme mechanically.

## Verification (exact, no floats, no trust in the search)

The program enumerates all 4^7 = 16384 length-7 contexts S. For each one it
asserts the forward condition f(S[:6]) <= f(S[1:]) + 1. A context is charged
when the right window samples a different k-mer than the left window; under
the forward condition that is exactly f(S[1:]) + 1 > f(S[:6]). It counts
7024 charged contexts and asserts equality with the bound identity
sum_{p|7} M_4(p) ceil(p/3) = M_4(1)*1 + M_4(7)*3 = 4 + 2340*3 = 7024,
where M_4(7) = (4^7-4)/7 = 2340. Hence the density is
7024/16384 = 439/1024 exactly, computed with `fractions.Fraction`. There is
no numerical error to analyse: the enumeration is exhaustive over the finite
context set and every comparison is integer or exact rational. Runtime is
well under a second, standard library only, no network.

## How the table was found (not part of the certificate)

A CP-SAT feasibility model (OR-Tools 9.15.6755) with one integer variable
per window, one Boolean per context, the forward and charging constraints,
and the necessary optimality conditions that each of the 2340 primitive
rotation orbits of length-7 contexts has exactly 3 charged contexts. The
solver output was then discarded as evidence and only the table kept; the
exhaustive check above is the certificate.

## References

Kille, Groot Koerkamp, McAdams, Liu, Treangen, "A near-tight lower bound on
the density of forward sampling schemes", Bioinformatics 41(1), btae736
(2025; advance access Dec 2024), doi:10.1093/bioinformatics/btae736.
Problem page and verification contract accessed 2026-12-10:
https://lefttosolve.com/biology/p/minimizer-density-lower-bound-dna

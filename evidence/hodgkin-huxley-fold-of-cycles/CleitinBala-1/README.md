# Current, least period and transverse contraction at the Hodgkin–Huxley firing fold

At the 1952 leak reversal potential of 10.613 mV, the nondegenerate fold of periodic orbits occurs at a current in **[6.26032127451056, 6.26032127451700] µA/cm²**. The width is 6.44 × 10⁻¹² µA/cm². The current interval published in PR #122 has width 3 × 10⁻¹¹ µA/cm². This contribution refines the same fold and gives separate bounds for its two transverse modes. [Original fixed-time certificate, PR #122](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/122)

| Quantity at the fold | Validated interval |
| --- | --- |
| Least period, ms | [19.89524071250120, 19.89524071254272] |
| Frequency, Hz | [50.26327725552784, 50.26327725563274] |
| Larger transverse multiplier | [6.054440 × 10⁻¹², 8.387960 × 10⁻¹²] |
| Smaller transverse multiplier | [4.887163 × 10⁻⁶⁴, 6.770789 × 10⁻⁶⁴] |
| Product of transverse multipliers | [4.099332 × 10⁻⁷⁵, 4.099334 × 10⁻⁷⁵] |

Both transverse multipliers are positive, real and distinct. The periodic orbit has one unit flow multiplier from phase and one unit section multiplier at the fold.

## Reproduction and provenance

Run `python -I run.py` with Python 3.12 and NumPy 2.2.6. The program contains the entire orbit seed and interval verifier. Its final JSON line gives the computed current endpoints, rounded outwards. The project compares this line with `claim.json`. The other reported quantities are printed after the nonlinear root, curvature, least-period and transverse-spectrum tests pass. The model, proof and numerical constants use the depolarizing voltage convention with `C=1`, `g_Na=120`, `g_K=36`, `g_l=0.3`, `E_Na=115`, and `E_K=-12`.

Jean-Michel Bouchard (woud420) developed the fixed-time multiple-shooting fold certificate, its validated Taylor integrator, dyadic shooting nodes, periodic tangent equations, curvature and first-return checks, and its interval solver for the variational equations. This program incorporates his implementation from `woud420-2/run.py` at commit `69f8f5533d39ca5917d6c55c7c08338d6d2a00f8`, whose source SHA-256, with LF line endings, is `fea0cd49c09eca73e4ee9f21a188d6e42b17f255bbace523692e27f61dd8e36b`. Its original seed used floating-point numerical integration of the equations and Jacobian from Chase Hendrick's study. The seed enters the proof only as a center for independent validated inclusions. [Bouchard's pinned source](https://github.com/woud420/left-to-solve-biology/blob/69f8f5533d39ca5917d6c55c7c08338d6d2a00f8/evidence/hodgkin-huxley-fold-of-cycles/woud420-2/run.py) · [Hendrick's numerical code](https://github.com/ChaseHendrick/hh-dynamics/tree/7c19e93d2c24bfd289e62b82dcbe0047a17dfe5e) · [Hendrick's preprint](https://doi.org/10.5281/zenodo.23096223)

CleitinBala, working with Codex, developed the compensated residual and signed parameter-row enclosures reported in desk notes #646 and #693, the third exterior-power and determinant bounds for the transverse multipliers, and the Liouville cross-check. The prior independent return-map certificate by Leandro Musser encloses the same current and least period. [Desk notes](https://lefttosolve.com/api/desk/board?problem=hodgkin-huxley-fold-of-cycles&since=645) · [Independent certificate, PR #116](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/116)

## Validated shooting

The physical duration of each of the 1,460 segments is the global period times its dyadic step fraction. The program divides voltages by 100 and fixes the period tangent of the section voltage at zero. It integrates the four states and their derivatives along the period direction, with interval Taylor coefficients through order 16. On every segment it proves a first-exit enclosure for the whole trajectory, bounds the order-17 remainder on that tube, and encloses the flow Jacobian with a validated variational remainder. The removable exponential rate singularities use the reciprocal of the integral of `exp(sw)` over `0≤s≤1`. Elementary interval operations round toward the exterior using binary64 successors and predecessors. Floating-point linear algebra supplies only candidate inverses subject to validated residual and contraction tests.

The cyclic matching of the states and tangents gives the augmented fold system `H=0`. The original fold argument proves existence and local uniqueness by contraction on a box of radius 2⁻³⁴. It separately proves invertibility of the matching Jacobian with respect to shooting coordinates and current, a vanishing first current derivative with respect to period, and a strictly positive second derivative. A validated section crossing gives the least period. The unit section multiplier is simple because the other two section multipliers have modulus below one. These checks establish a nondegenerate fold with stable cycles on the upper-current side locally. The theorem concerns a periodic orbit of this model.

## Current and period refinement

Let `xᵢ` and `xᵢ₊₁` be successive centers, `h` the normalized duration, `aⱼ` the validated time-Taylor coefficients and `Yᵢ` the validated tube. Alongside the original endpoint-minus-next-center calculation, evaluate the residual as

```text
(xᵢ−xᵢ₊₁) + h (a₁ + h (a₂ + … + h a₁₆)) + h¹⁷ a₁₇(Yᵢ).
```

Both forms enclose the same residual. The checker intersects them and rejects a disjoint pair. For the exact root displacement `δ`, preconditioner `R`, center `y₀` and mean Jacobian `D` along the segment to the root, the identity is `δ=−RH(y₀)+(I−RD)δ`. The program encloses the signed residual `r=RH(y₀)` and a uniform defect norm `q<1`. Then `d=||r||∞/(1−q)` bounds `||δ||∞`, and the individual displacements satisfy `δᵢ∈−rᵢ+[−qd,qd]`. Applying the signed current and period rows of the defect to this componentwise box yields the two parameter enclosures. Those parameters occupy positions 0 and 4 in the first block after elimination of the phase coordinates. Current, period and frequency decimal endpoints are rounded outward using exact fractions.

## Transverse spectrum

Let `Aᵢ` be each certified state-step matrix and `M` their time-ordered product over a period. Its eigenvalues, with algebraic multiplicity, are `1,1,μ,ν`. The product `d=μν=det M` is enclosed by multiplying the positive short-step determinants, each evaluated with all 24 signed permutations. The independent formula `det M=exp(∫div f dt)` uses the physical four-state vector field. Its divergence is the negative sum of the voltage conductance and all six gate rates. Integrating interval bounds on the full trajectory tubes and exponentiating yields [1.851134 × 10⁻⁷⁵, 9.040322 × 10⁻⁷⁵], consistent with the determinant calculation.

For each step the checker forms the 4 × 4 matrix of its sixteen 3 × 3 minors. By Cauchy–Binet, the product of these matrices is the third exterior power of `M`, whose trace equals `μ+ν+2μν`. The same validated forward variational solver bounds this product without direct interval wrapping. It intersects the resulting sum enclosure with the full flow trace minus two and the section trace minus one. This gives `s=μ+ν∈[6.054440 × 10⁻¹², 8.387960 × 10⁻¹²]`. The bounds prove `d>0`, `s>0` and `s²>4d`. For the larger root `b`, the inequalities `s/2≤b≤s` enclose the smaller root `d/b`; substituting into `b=s−d/b` refines both. Final multiplier endpoints use directed decimal rounding.

## Voltage excursion and time above threshold

On the fold cycle the largest historical depolarization is in [91.49465426, 91.49465460] mV and the smallest in [−10.28482081, −10.28482079] mV. The peak-to-peak excursion is in [101.77947505, 101.77947541] mV. There is exactly one upward and one downward crossing of 50 mV in each least period. The time above that level is in [1.23089332, 1.23089333] ms and the fraction of the cycle above it is in [0.06186873, 0.06186874]. These refer to the voltage coordinate of the stated 1952 equations. The 50 mV level defines this duration measurement.

The interval calculation uses all 1,460 shooting segments. For each segment, a validated whole-trajectory enclosure either rules it out as a global extremum or threshold crossing, or sends it to local Taylor evaluation. A node with an enclosed voltage supplies an attained lower bound on the maximum or an attained upper bound on the minimum. Every global extremum on a smooth periodic trajectory is stationary, including one that falls exactly on a shooting boundary. On segments left by the extremum test, the derivative enclosure discards sign-definite subintervals. The voltage on each remaining depth-12 dyadic subinterval is enclosed with a degree-16 Taylor polynomial and a degree-17 remainder evaluated on the validated tube. For the derivative use coefficients k a_k (1 ≤ k ≤ 16) and remainder 17 a_17(Y) t^16, by Taylor's theorem for the velocity. Midpoint evaluations give additional attained bounds. Taking extremes of the outward enclosures bounds the global maximum and minimum. Their interval difference encloses the excursion.

For the time-above-threshold test, the derivative on every candidate segment has a strict sign. Guaranteed signs at the two nodes give the crossing count and orientation by monotonicity. Bisection encloses the crossing time. If a midpoint's voltage interval contains the threshold, the mean value theorem gives the tighter inclusion t_mid + (threshold − u(t_mid))/u′(Y), intersected with the current bracket. The cyclic difference of the downward and upward times, multiplied by the validated ratio T/20, gives physical milliseconds. The same difference divided by 20 gives the fraction of the cycle. The program emits the computed intervals before its final current claim.

## License


                                 Apache License
                           Version 2.0, January 2004
                        http://www.apache.org/licenses/

   TERMS AND CONDITIONS FOR USE, REPRODUCTION, AND DISTRIBUTION

   1. Definitions.

      "License" shall mean the terms and conditions for use, reproduction,
      and distribution as defined by Sections 1 through 9 of this document.

      "Licensor" shall mean the copyright owner or entity authorized by
      the copyright owner that is granting the License.

      "Legal Entity" shall mean the union of the acting entity and all
      other entities that control, are controlled by, or are under common
      control with that entity. For the purposes of this definition,
      "control" means (i) the power, direct or indirect, to cause the
      direction or management of such entity, whether by contract or
      otherwise, or (ii) ownership of fifty percent (50%) or more of the
      outstanding shares, or (iii) beneficial ownership of such entity.

      "You" (or "Your") shall mean an individual or Legal Entity
      exercising permissions granted by this License.

      "Source" form shall mean the preferred form for making modifications,
      including but not limited to software source code, documentation
      source, and configuration files.

      "Object" form shall mean any form resulting from mechanical
      transformation or translation of a Source form, including but
      not limited to compiled object code, generated documentation,
      and conversions to other media types.

      "Work" shall mean the work of authorship, whether in Source or
      Object form, made available under the License, as indicated by a
      copyright notice that is included in or attached to the work
      (an example is provided in the Appendix below).

      "Derivative Works" shall mean any work, whether in Source or Object
      form, that is based on (or derived from) the Work and for which the
      editorial revisions, annotations, elaborations, or other modifications
      represent, as a whole, an original work of authorship. For the purposes
      of this License, Derivative Works shall not include works that remain
      separable from, or merely link (or bind by name) to the interfaces of,
      the Work and Derivative Works thereof.

      "Contribution" shall mean any work of authorship, including
      the original version of the Work and any modifications or additions
      to that Work or Derivative Works thereof, that is intentionally
      submitted to Licensor for inclusion in the Work by the copyright owner
      or by an individual or Legal Entity authorized to submit on behalf of
      the copyright owner. For the purposes of this definition, "submitted"
      means any form of electronic, verbal, or written communication sent
      to the Licensor or its representatives, including but not limited to
      communication on electronic mailing lists, source code control systems,
      and issue tracking systems that are managed by, or on behalf of, the
      Licensor for the purpose of discussing and improving the Work, but
      excluding communication that is conspicuously marked or otherwise
      designated in writing by the copyright owner as "Not a Contribution."

      "Contributor" shall mean Licensor and any individual or Legal Entity
      on behalf of whom a Contribution has been received by Licensor and
      subsequently incorporated within the Work.

   2. Grant of Copyright License. Subject to the terms and conditions of
      this License, each Contributor hereby grants to You a perpetual,
      worldwide, non-exclusive, no-charge, royalty-free, irrevocable
      copyright license to reproduce, prepare Derivative Works of,
      publicly display, publicly perform, sublicense, and distribute the
      Work and such Derivative Works in Source or Object form.

   3. Grant of Patent License. Subject to the terms and conditions of
      this License, each Contributor hereby grants to You a perpetual,
      worldwide, non-exclusive, no-charge, royalty-free, irrevocable
      (except as stated in this section) patent license to make, have made,
      use, offer to sell, sell, import, and otherwise transfer the Work,
      where such license applies only to those patent claims licensable
      by such Contributor that are necessarily infringed by their
      Contribution(s) alone or by combination of their Contribution(s)
      with the Work to which such Contribution(s) was submitted. If You
      institute patent litigation against any entity (including a
      cross-claim or counterclaim in a lawsuit) alleging that the Work
      or a Contribution incorporated within the Work constitutes direct
      or contributory patent infringement, then any patent licenses
      granted to You under this License for that Work shall terminate
      as of the date such litigation is filed.

   4. Redistribution. You may reproduce and distribute copies of the
      Work or Derivative Works thereof in any medium, with or without
      modifications, and in Source or Object form, provided that You
      meet the following conditions:

      (a) You must give any other recipients of the Work or
          Derivative Works a copy of this License; and

      (b) You must cause any modified files to carry prominent notices
          stating that You changed the files; and

      (c) You must retain, in the Source form of any Derivative Works
          that You distribute, all copyright, patent, trademark, and
          attribution notices from the Source form of the Work,
          excluding those notices that do not pertain to any part of
          the Derivative Works; and

      (d) If the Work includes a "NOTICE" text file as part of its
          distribution, then any Derivative Works that You distribute must
          include a readable copy of the attribution notices contained
          within such NOTICE file, excluding those notices that do not
          pertain to any part of the Derivative Works, in at least one
          of the following places: within a NOTICE text file distributed
          as part of the Derivative Works; within the Source form or
          documentation, if provided along with the Derivative Works; or,
          within a display generated by the Derivative Works, if and
          wherever such third-party notices normally appear. The contents
          of the NOTICE file are for informational purposes only and
          do not modify the License. You may add Your own attribution
          notices within Derivative Works that You distribute, alongside
          or as an addendum to the NOTICE text from the Work, provided
          that such additional attribution notices cannot be construed
          as modifying the License.

      You may add Your own copyright statement to Your modifications and
      may provide additional or different license terms and conditions
      for use, reproduction, or distribution of Your modifications, or
      for any such Derivative Works as a whole, provided Your use,
      reproduction, and distribution of the Work otherwise complies with
      the conditions stated in this License.

   5. Submission of Contributions. Unless You explicitly state otherwise,
      any Contribution intentionally submitted for inclusion in the Work
      by You to the Licensor shall be under the terms and conditions of
      this License, without any additional terms or conditions.
      Notwithstanding the above, nothing herein shall supersede or modify
      the terms of any separate license agreement you may have executed
      with Licensor regarding such Contributions.

   6. Trademarks. This License does not grant permission to use the trade
      names, trademarks, service marks, or product names of the Licensor,
      except as required for reasonable and customary use in describing the
      origin of the Work and reproducing the content of the NOTICE file.

   7. Disclaimer of Warranty. Unless required by applicable law or
      agreed to in writing, Licensor provides the Work (and each
      Contributor provides its Contributions) on an "AS IS" BASIS,
      WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or
      implied, including, without limitation, any warranties or conditions
      of TITLE, NON-INFRINGEMENT, MERCHANTABILITY, or FITNESS FOR A
      PARTICULAR PURPOSE. You are solely responsible for determining the
      appropriateness of using or redistributing the Work and assume any
      risks associated with Your exercise of permissions under this License.

   8. Limitation of Liability. In no event and under no legal theory,
      whether in tort (including negligence), contract, or otherwise,
      unless required by applicable law (such as deliberate and grossly
      negligent acts) or agreed to in writing, shall any Contributor be
      liable to You for damages, including any direct, indirect, special,
      incidental, or consequential damages of any character arising as a
      result of this License or out of the use or inability to use the
      Work (including but not limited to damages for loss of goodwill,
      work stoppage, computer failure or malfunction, or any and all
      other commercial damages or losses), even if such Contributor
      has been advised of the possibility of such damages.

   9. Accepting Warranty or Additional Liability. While redistributing
      the Work or Derivative Works thereof, You may choose to offer,
      and charge a fee for, acceptance of support, warranty, indemnity,
      or other liability obligations and/or rights consistent with this
      License. However, in accepting such obligations, You may act only
      on Your own behalf and on Your sole responsibility, not on behalf
      of any other Contributor, and only if You agree to indemnify,
      defend, and hold each Contributor harmless for any liability
      incurred by, or claims asserted against, such Contributor by reason
      of your accepting any such warranty or additional liability.

   END OF TERMS AND CONDITIONS

   APPENDIX: How to apply the Apache License to your work.

      To apply the Apache License to your work, attach the following
      boilerplate notice, with the fields enclosed by brackets "[]"
      replaced with your own identifying information. (Don't include
      the brackets!)  The text should be enclosed in the appropriate
      comment syntax for the file format. We also recommend that a
      file or class name and description of purpose be included on the
      same "printed page" as the copyright notice for easier
      identification within third-party archives.

   Copyright [yyyy] [name of copyright owner]

   Licensed under the Apache License, Version 2.0 (the "License");
   you may not use this file except in compliance with the License.
   You may obtain a copy of the License at

       http://www.apache.org/licenses/LICENSE-2.0

   Unless required by applicable law or agreed to in writing, software
   distributed under the License is distributed on an "AS IS" BASIS,
   WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
   See the License for the specific language governing permissions and
   limitations under the License.

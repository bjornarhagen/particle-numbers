# 557 · Can classical output powers look like a Bell violation?

Use the actual signals of [553](../553-coherent/),
both radii and all 225 times. Read both arms
with fixed linear filters, with no mode
shape calibration. Keep every output.
This tests the observable giving a large
CHSH expression. The simulation has no
spacelike separation or binary clicks.

## Two filters

On the arm index use X and Y as in
[547](../547-settings/), the sum and
difference at phases 0 and 3π/2. On each
arm let S shift half a ring. Mark the
central half π/2<θ<3π/2 by J=+1 and the
rest by J=−1. Split the power at the two
boundaries equally between the two opposite
assignments, as separate channels.

S and J anticommute in either assignment.
Use B₀=(S+J)/√2 and B₁=(S−J)/√2. In
each opposite site pair put J=+1 first.
Use a rotation with rows (cos β,sin β),
(−sin β,cos β) for β=π/8 or 3π/8.

Enumerate independent fair choices x,y
on identical input fields. Measure four
simultaneous powers P_ab for port labels
a,b=±1. Let T be the total input power.
Check conservation and invariance on
exchanging filter order. Form

    E_xy = Σ a b P_ab / T,
    score = E_00 + E_01 + E_10 − E_11.

## Predictions

Use 553's signed contrast C and put
H=2 Im Σ conj(u_A) J u_B / T with
the same symmetric boundary weights.
Predict arm means (C,0) and spatial means
(C/√2,C/√2) independent of the opposite
setting. Expect E₀₀=E₀₁=1/√2 and
E₁₀=−E₁₁=H/√2. At time 122/16 from
553 predict score √2(1+H)>2 for both
radii. Report all times.

## Controls

1. Shift both arms by half a ring. Expect
   H of the opposite sign.
2. Resolve even and odd modes first. Filter
   them separately and add powers with no
   coherent recombination. Predict score √2.
3. Give each side only its own marginal
   powers. Compare each + fraction with
   an independent uniform number on [0,1]
   to generate a sign. Sum exact weights.
   Predict score √2 C².
4. Use the same marginal powers but one
   shared uniform number independent of
   settings. Predict 2−2|C|(1−1/√2)≤2.

Require unchanged one-filter marginals
in each control. Explain which information
separate local readings lack and why even
arbitrary local binary rules with standard
setting and sampling assumptions have a
different bound.

## Output

Save tests.csv for mode 0, 450 rows.
Save controls.csv for modes 1 through 4
as listed, 1800 rows. Use increasing mode,
then radius 12 and 24 and increasing step
l=0,…,224 within each. Save

    mode,R,l,a0,a1,b0,b1,e00,e01,e10,e11,score

Use three integer labels then signed
marginal means, correlations and score
in units of 10⁻⁷ rounded to nearest.
Check 553's total and contrast against
the prior table. Use both NumPy solvers
from 553 at both resolutions, propagating
both arms. Compare amplitudes through
the filters with independent formulas.
Seek energy and charge drift below 10⁻⁵,
power, order and marginal discrepancies
below 10⁻⁸, and refinement changes and
agreement within .0002 at the sharp
spatial boundary. Compare unrounded
fine-grid scores to two. Report any
threshold-sensitive cases.

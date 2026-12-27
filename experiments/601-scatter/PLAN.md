# 601 · Can a single blank receiver see the outgoing twists?

Use [595's moving phases](../595-kernel/).
At zero receiver amplitude the carrier
travels exactly. Even the second and
fourth coefficients of C² agree. Test
the first remaining response and the
ordinary blank C=1 at rest.

## Launches

Use the length-96 ring, smooth
positive bump

    θ(r)=.5 exp(4−1/[z(1−z)])   for 0<z=(r−d)/w<1

and zero otherwise. Use d=w/2, widths
w=1/8 and 1, signs ρ=±1, receiver
C=ε at rest for ε=1/16,1/8,1/4,1/2,1.
Also compute limiting coefficients
at ε=0. For the carrier position and
velocity take the value and derivative
at t=0 of

    V = exp(i[θ(x−t)+ρ θ(−x−t)])/4.

Keep 595's fixed equations. Observe
only the center. Write τ=t/w. For a
local computation to τ=3 use the
smaller periodic domain |x/w|≤8.
The central backward cones lie within
it and do not wrap around either ring.

## Predictions

1. The two intensities agree at the
   center through τ=.5. Predict
   I_+>I_− and C_+²<C_−² at τ=1,1.5,2
   for w=1/8, including ε=1. Test the
   same signs on the wider pulse and
   later times. Record reversals.
2. Predict the oriented differences
   have leading orders ε⁴ and ε⁶.
   Compare normalized differences

       J = (I_+−I_−)/(εw)⁴
       K = (C_−²−C_+²)/(εw)⁶.

   Expect nonzero limits at τ=2 and
   a factor near four reduction in
   their absolute deviations from
   the limit from ε=1/8 to 1/16.
   Seek ratios between 3.5 and 4.5.
   This scan uses repeated launches.
   One calibrated observation at
   ε=1 only needs one launch.
3. For ε=1 freeze the midpoint of
   the two receiver readings C² at
   τ=2 separately for each width.
   Test that threshold at τ=2±1/64
   and 2±1/8. Compute worst signed
   margins over each triple of times,
   including nominal. Test additive
   errors of 10⁻¹²,10⁻⁹,10⁻⁶ and
   report the allowable precision.
   Seek failure from drift of the
   common background.
4. On the narrow pulse compare K
   at τ=2 to the proposed bounds
   10B and 180B where

       B = [∫₀¹ (1.5−z)² sin θ(d+wz) dz]²/4096.

## Reproduction and challenges

Work with normalized unknowns that
remain regular at ε=0. Resolve the
carrier as a real component and two
imaginary components, one for each
initial lobe. Their outgoing backgrounds
cannot meet the other lobe's perturbation.
Use exact difference equations for
the two launches. Derive the scaling
and include receiver backreaction.
Compare to independent sum and
difference equations and a separate
direct unscaled ε=1 calculation.

For both widths save 54 rows each
in tests.csv keyed by

    den code t64

in ascending order, with den=1/w,
code=16ε, t64=64τ from
32,64,96,120,127,128,129,136,192.
Append J,K. Save 18 controls.csv
rows at ε=1 by den,t64, appending

    plus minus marginPlus marginMinus

for C² readings and signed distances
from the nominal threshold. Assign
the smaller nominal side to the
corresponding sign. Round real values
to units of 10⁻¹⁴.

Use NumPy Fourier and finite differences
at two resolutions each. Require J,K
agreement to 10⁻⁵ times max(10⁻⁴,
absolute value), controls within 10⁻⁹
absolute and ε=1 direct readings at
the finer resolution within 10⁻⁹.
Start at 64 and 128 cells per pulse
width. Check the early zeros on the
observation mesh to 10⁻⁷ in J,K.
Disclose any sensitivity at smaller
gaps. Include misses.

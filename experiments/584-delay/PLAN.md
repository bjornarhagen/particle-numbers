# 584 · When does free flight reverse the record?

[582](../582-quartic/) puts the release
quartic X higher on the matching signs.
In [581](../581-output/) it is lower by
T=18 on the rounded [574 launch](../574-coincidence/).
Find the changes of ordering. Can a
finite contact see the change, and is
the momentum signal aligned with it?

## Fixed schedule and predictions

1. Use 581's two launches, release at
   q from 574, remove the old signal
   and let the carrier evolve freely.
   Sample at q and all multiples of
   1/128 in [14.375,22]. With I=|v|²,
   compare both products for

       X = ∫ I² dx
       X′ = 2∫ I I_t dx
       K = −∫ I_t I_x dx / 3.

   Use matching minus opposite for all
   gaps. Expect a downward crossing of
   ΔX by 18. Seek other crossings and
   compare ΔK there. Predict it is
   nonzero at the ΔX crossing. Report
   the sign brackets, roots estimated
   by linear interpolation, and ΔX′.
   Sampled signs cannot count all
   continuum zeros.
2. At q and all multiples of 1/64 from
   14.375 through 18 prepare 581's
   receiver without any observation
   of the incoming fields. Couple at
   g=2 for h=1/16 and 1/8 in separate
   branches. At switch-off compare

       A = E_C/(2h²)
       B = P_C/h⁴.

   Predict A and B sample X and K
   of the free carrier at T+h/2 up
   to O(h²). Derive the midpoint law
   and compare maximum absolute errors
   with the start-time prediction
   separately for A and B, including
   gaps. Expect smaller errors at
   midpoint on each uniform grid.
   Exclude q from the midpoint test
   since q+h/2 is off that grid.
   Predict a transverse first ΔX
   reversal shifts earlier by h/2
   with residual below h/4. Report
   sign changes in ΔA and ΔB including
   any missed predictions.
3. Freeze 581's exploratory rule

       S = 4E_C+19P_C
       answer +1 for S ≥ .001045
       answer −1 otherwise.

   Expect perfect answers for h=2
   at the twelve noninteger quarter
   times T in (18,22). Try to break
   it at T=18.5,19.5,20.5,21.5 with
   h=2±1/64. Report margins and any
   errors with all weights unchanged.

## Tables and checks

In tests.csv use one row per time,
ordered by n=128T with n=0 reserved
for q. Columns

    n Xplus Xminus Kplus Kminus dXplus dXminus

where dX denotes the derivative. In
controls.csv use one row per contact
time and duration ordered by n,d
with d=64h. Columns

    n d Aplus Aminus Bplus Bminus
    Splus Sminus answerplus answerminus

Store S and its answers even on short
contacts. Round real values to units
of 10⁻¹⁴. Classify before rounding.

Use both solver families from 581,
two grids each with steps aligned to
the new clock after the fractional
release. Require discrepancies below
10⁻⁸ absolute, equal decisions and
consistent brackets. Require relative
drift below 10⁻⁵, second-contact
energy and momentum balance errors
below 10⁻⁸ after accounting for W,
and edges below 10⁻⁷ at |x|≥42.
The latest observation is before 25
and initial support radius is 17.
Report misses. This is a numerical
delay test on the rounded pair.

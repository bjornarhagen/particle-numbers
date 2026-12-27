# 556 · Can a detector read the relative sign of two moving pulses?

In [551](../551-packets/) conjugating the
signal leaves every detector reading
unchanged. Add a phase reference in the
**signal** field itself. If the reference
and signal swap sign together the detector
should still be blind. Flipping only one
sign changes the encounter. Can we use
that to read a two-input parity with one
intensity measurement?

## Setup

Keep the equations, interval, sample grid
and detector launch of [551](../551-packets/PLAN.md)
with g=2, strength b=1/16,1/32,1/64 and
readout at t=20. Use its bump f and put

    z=x+9−a/4,    w=x−9,    σ,ρ ∈ {−1,+1},
    u=exp(.7i [σ f(z) + ρ f(w)]),
    u_t=.7i [−σ f′(z) + ρ f′(w)]u.

The first pulse travels right, the
reference left. The offset a controls the
relative arrival time. Use a=−4,−1,0,1,4
in that order. At launch the two supports
remain disjoint. No initial interference
or input-dependent change to the probe
is permitted. Keep g constant.

## One-site calibration

Let I(x)=|v(x,20)|²/b². On the shared
grid x=−48+j/8 use the 369 detector sites
j=0,…,368 (x≤−2). Calibrate **only** on
the two runs b=1/16, a=0, σ=+1 with
ρ=±1. Select the least site index
maximizing the absolute intensity
difference. Put the threshold at their
midpoint. Orient the comparison so that
the positive-product calibration input
receives sign +1. Give +1 in a tie.
Do not adjust this site, threshold or
orientation in any test. Record the
margin as the signed distance to the
threshold, positive when the input gets
the right sign. This rule presumes the
probe strength is known.

## Predictions

* For |a|≤1 predict correct σρ using
  the one-site rule at every b and a
  margin over .001 in I units. Use the
  full-unit position shifts |a|=4 as a
  challenge, without assuming success.
  Count the sign-reversed copies of the
  calibration pair separately from new
  conditions.
* At a=0, σ=+1 compare the two ρ choices
  on the left using the same discrete norm
  as 551. Put M=‖v₊−v₋‖ and
  N=‖|v₊|²−|v₋|²‖. On halving b from
  1/32 to 1/64 predict ratios between
  1.8 and 2.2 for M and between 3.5 and
  4.5 for N. As b tends to zero predict
  a nonzero leading response in v/b and
  I. In a separate check solve the zero
  probe-strength equations for W=v/b
  and compare the signed profile difference
  I₊−I₋ there to that at b=1/64. Seek
  relative error below .15 over the left
  window, using the limiting norm.
* Predict v and v_t unchanged everywhere
  when σ and ρ are both reversed. Verify
  u and u_t conjugate. Deduce what the
  full detector history could reveal
  about either input individually when
  the other sign is unknown and equally
  likely. Explain what supplies the
  relative phase and why the signal
  intensities can respond.

## Controls at a=0

1. Omit the reference in u and u_t.
2. Change only its launch velocity so
   the reference travels right with the
   other pulse. Both now follow x−t in
   the zero-probe solution.
3. Keep the incoming reference but set g=0.

Use both nominal signs even when the
reference is absent. Controls 1 and 3
should give M=N=0. In control 2 predict
zero leading response as b tends to zero
and at b=1/64 a normalized intensity
difference N/b² less than one tenth
the corresponding main result. A zero
leading term alone does not exclude
weaker records.

## Output and verification

Use tests.csv for 60 mode-0 rows and
controls.csv for 36 rows with mode numbers
as above. Order by mode, increasing
denominator, a, σ then ρ. Columns are

    mode,den,a,sigma,rho,site,orientation,threshold,
    intensity,margin,answer,field,power

Use integer site index and ±1 orientation
and answer. Save threshold, intensity I at
that site, margin, field=M/b and power=N/b²
in units of 10⁻⁷ rounded to nearest. Form
both profile norms between the two ρ
choices at the specified σ. Use unrounded
values for classifications.

Reproduce with both solvers of 551. Use
actual v in one and W in the other with
|v|²=b²|W|² everywhere in the evolution,
including the signal force. Check energy,
boundary and symmetry as in 551. Require
drift below 10⁻⁵ in relative energy and
boundary disturbance below 10⁻⁷ at |x|≥40,
and symmetry error below 10⁻⁸. Compare
refinements in space and time in each
method and expect normalized outputs
to agree within 10⁻⁵ with identical site
and signs. Report any misses.

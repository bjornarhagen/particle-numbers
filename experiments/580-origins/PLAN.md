# 580 · A change of origin with uncertain launches

[579](../579-moment/README.md#a-different-bit-from-a-change-of-origin)
used the moment K of [573](../573-centroid/)
and energy and momentum A,B normalized by
absolute charge. One linear combination
gave a bit for the sign product after
release. Now test transfer of that bit.

## Trials and forecasts

Use all six launches from [568](../568-shared/),
including the original calibration. Keep
the first sign positive and change the
second. For each launch and product use
q=103/8,104/8,…,124/8. Compute A,B,K at
release. By 573 the same values could
be read at t=16. Check this by explicit
free propagation from both extreme q
values for each launch and sign.

* Score S=K−3A+9.68B+6.6026. Predict
  matching signs for S>0 and opposite
  otherwise. Require the calibrated
  launch to pass and predict at least
  one miss on the other launches.
* For identical q and launch parameters
  compare the scores of both signs.
  Does S₊>S₋ still hold if the absolute
  threshold fails? Predict this weaker
  test will pass more widely. A pair
  ordered this way admits some threshold
  specific to that launch and q.
* Seek **any** affine score in A,B,K
  positive for every matching case
  and negative for every opposite one.
  This includes every shift of space
  and clock origins. Predict no common
  score for the pooled data. Also ask
  whether some projection orders every
  corresponding pair strictly. A
  successful fitted score on this grid
  has no held-out guarantee.

Repeat both separation questions within
each n, shift, launch and clock tick to
locate the source of a possible failure.
Use exact integer or rational geometry
on displayed readings. For a failure
seek a witness of up to five observations
whose opposite convex hulls intersect.
For paired ordering seek a positive
combination of up to four pair differences
giving zero. For either answer test how
much independent perturbation of every
coordinate preserves it. Aim to tolerate
at least 10⁻⁶ on a pooled obstruction.
This is a numerical test of the waves,
without a continuous error certificate.

## Computation and replay

Use 573's two Fourier and two scaled
finite difference grids with 128 then
256 steps per time unit. Require
coordinate changes and free drift
below 10⁻⁶, relative energy and charge
drift below 10⁻⁵ and edge errors below
10⁻⁷ at |s|≥40. Check the fixed decisions
and ordering independently, flagging
any disagreements. Verify positive
scores by substitution, obstructions by
exact linear algebra and the stated
radii by independent arithmetic. Replay
every row by default with optional
--details. Preserve failed predictions.

In tests.csv use the six launch settings
in the order of 568, then increasing
tick=8q (132 rows).

    den,a,signal,reference,tick,Aplus,Bplus,Kplus,Aminus,Bminus,Kminus,Splus,Sminus

Round A,B,K to 10⁻¹⁰. Compute the two
scores on these rounded inputs in
10⁻¹² units.

In controls.csv use these columns

    scope,key,paired,size,plus,minus,ordered,separable,u,v,w,b,i,j,k,l,m,radius

Use scope,key=(0,0) for all data. Use
scope 1,2,3,4 for n, a, one-based
launch number, tick respectively.
Use their values as keys. Sort by
scope, key, paired (0 then 1), 68 rows.

Give the number of pairs in size.
Count correct fixed decisions by sign
and strict pair orderings in plus,
minus, ordered. For separable=1
give integer coefficients u,v,w,b
on the displayed A,B,K and a constant
one. With paired=1 use coefficients on
the differences and b=0. Otherwise
give an obstruction via one-based
tests.csv row numbers i through m,
negated for opposite signs, unsigned
for pair differences. Fill unused
columns with zeros. Give a sufficient
perturbation radius per coordinate
in units of 10⁻¹⁰. Zero means no
positive allowance reported. No claim
of an optimal radius.

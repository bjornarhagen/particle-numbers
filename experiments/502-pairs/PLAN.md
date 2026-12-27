# 502 · Can two cleverly placed probes replace three?

Two opposite sites sometimes lose a turn.
The ripple that fools them can look quite
different elsewhere. Can choosing another
separation always prevent this?

## Predictions

Work with [457's smooth launch errors](../457-nodes/).
Write θ=x/R where x is physical distance and R=5/2.
Let d=ψ′ be the derivative in x of the added
phase. Take arbitrary sites with angular
separation 2a along the shorter arc. Put
angular zero at their midpoint, so 0≤a≤π/2.

Seek a finite list of cosine polynomials

    d(θ)=Σ bⱼ cos(jθ),         1≤j≤6,
    ψ(θ)=R Σ bⱼ sin(jθ)/j.

The notation d(θ) gives the physical derivative
as a function of the angle. We predict that
for **every** a, some polynomial on the list
will have

    d(−a)=d(a)>.202,                                       (1)

and exp(iλψ) will meet all four derivative
bounds for every −1≤λ≤1. The threshold for
matching neighboring counts in slope is .2.
The extra margin is for the wave estimates.

If this works, we predict ambiguity for
**every pair of positions** in each of the
following separate experiments.

* [499](../499-array/) at its stated detector
  error, even if a deterministic rule picks
  the second site using the first reading.
* Exact early brightness at the time of
  [471](../471-early/) and [472](../472-ceiling/),
  exact first half-brightness time as in
  [473](../473-trigger/), exact cubic exposure
  as in [480](../480-shutter/), the two exact
  crossing times with unknown clock rate of
  [481](../481-ratio/), and the exact first
  peak height of [482](../482-height/).
  Use fixed sites for these exact comparisons.

Each claim concerns the data specified there.
The matched launches may be different for
different measurements. We do not predict
an identical continuous trace or claim a
lower bound for all possible sensors.

## Why this would be enough

For n and n+1 compare +λψ and −λψ, respectively,
with 0≤λ≤1. Let k=n/R. At either point the
slopes p,p′ are

    p=k+λd(a),       p′=k+.4−λd(a).

Both lie in [k,k+.4]. Their difference starts
at −.4 and ends above .004. All these phases
are odd about the midpoint. Thus within each
launch reflection followed by conjugation
preserves the initial field and velocity up
to one constant unit phase. The equation
preserves this symmetry by uniqueness.
Brightness is identical at the two sites at
all times. This replaces the half-turn
rotation used for opposite cameras.

### A derivative at one instant

For the scalar in [499](../499-array/PLAN.md)
apply the construction to the sites translated
by +T in physical distance. Use λ=.2/d(a).
By (1) of 499 both sites in both launches can
report m(k+.2), since .000345<.0005. This
number does not depend on the separation.
Choose n first. Given a deterministic rule,
its first site and that common first reading
determine a second site. The construction
for those two sites is therefore consistent
with both observations. This argument allows
even a hypothetical ability to choose a second
location on the same snapshot. No symmetry
of the measured derivative itself is assumed.

### Six brightness measurements

For each comparison below use exact positions.
It suffices to prove an order reversal at
one site. The two exact readings at that site
then agree for some λ by continuity. Within
each launch the other site has the same
brightness history by reflection. The
continuous dependence follows from the
bounded force comparison of [456](../456-ripple/)
for each fixed count. The first crossings
are strict and the heights are maxima over
compact intervals after time rescaling.

1. Take n≥10⁶ and N=2n. In [471](../471-early/PLAN.md)
   the absolute slope derivative of the early
   model exceeds 1.35/N and has constant sign.
   Since .004×1.35>114/N, the two errors of
   57/N² cannot prevent reversal.
2. For [472](../472-ceiling/PLAN.md) take n=1
   and N≥10⁶. The difference in squared slopes
   is 1.2 times their difference. The magnitude
   of the decreasing model derivative in squared
   slope exceeds 2.25/N². Use
   .004×1.2×2.25>128/N with the 64/N³ errors.
3. For [473](../473-trigger/PLAN.md) take n≥10⁶.
   With exact first time t the estimate A/t−D
   differs from p by at most 10t≤.00002.
   Twice this is below .004.
4. For [480](../480-shutter/PLAN.md) take n≥10¹².
   The model 1/2+C/p² has derivative magnitude
   above 1.99 C/k³. Use
   .004×1.99 C>440000 for the two errors.
5. For [481](../481-ratio/PLAN.md) take n≥10⁶.
   Use its notation and **perfect** measurements.
   With h=1/p<.00000251, |ptᵢ−q*α|≤37h³ gives
   |eₐ|,|eᵦ|<.00024 since α≥π/8.
   In the formula for rYᵦ use |H|<1.32, D<1.63,
   Dᵦ<1.53 and Eᵦ<1.1. Then |r|<.00050
   and the inverted slope error is below
   .00032. The estimates exchange order,
   hence agree for some λ. At agreement the
   ratios agree by strict monotonicity of
   the inversion. One change of clock rate
   matches both timestamps at both sites.
6. For [482](../482-height/PLAN.md) take n≥10⁶.
   Its first peak model derivative is above
   1.55/k². Use .004×1.55>2200/k with
   the two 1100/k³ error bounds.

## Search and independent checks

This is a search for witnesses. The coefficients
and subintervals are **not** predicted in advance.
Try one or more harmonics with signed amplitudes
in thousandths of a slope unit. Start by probing
profiles numerically on a dense grid, adjusting
the coefficients to cover gaps in z=cos a.
Retain rational coefficients and rational closed
subintervals covering [0,1]. Report the chosen
list and how it was found. The search is exploratory.
The score is whether a small finite list passes
the two exact polynomial certificates below.
If some gaps persist, identify them. Do not
interpret failure to find profiles as a proof
that two sites suffice.

For every chosen d verify (1) on its interval
and the launch limits on the **whole** ring.
Use z=cos θ for the latter. Remove the phase
factor exp(iλψ) from each derivative. For λ=1
the real and imaginary parts are as in
[475](../475-zero/PLAN.md#check-the-whole-launch).
For other λ replace d and its derivatives by
λ times themselves. It suffices to use λ from
0 to 1 since a change of sign conjugates the
field. For each order j use the Bernstein
coefficients in λ of degree j of this complex
vector polynomial. If the modulus of each
coefficient stays below .25, every λ obeys
the bound by convexity. Squared coefficient
lengths are polynomials in z.

* For tests.csv use rational polynomial arithmetic
  to bound the maxima of these squared norms on
  [−1,1], and a lower bound for d on its selected
  interval. Use Bernstein coefficients on a
  subdivision in z.
* For controls.csv use an independent expansion
  of the phase derivatives by the product rule
  in Fourier coefficients. Bound the same
  quantities at rational points and between
  them by a second derivative estimate. Both
  routes must give strict bounds and full
  coverage. Include the interval and profile
  for each row. Preserve failed bounds if the
  proposed certificates fail.
* Check the numerical margins above by rational
  inequalities. Neither route simulates the
  wave. The argument imports the stated
  continuous bounds for the six measurements.

The script generating the tables will invoke
the second program for its control bounds.
The checker will verify both tables without
writing on replay.

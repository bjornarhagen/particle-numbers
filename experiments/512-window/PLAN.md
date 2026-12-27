# 512 · Can the marker move earlier?

Keep [510's smooth ring and single camera](../510-quarter/PLAN.md)
with n≥10⁷, R=5/2, k=n/R, S=πR and continuous
error ≤.1/n². Choose the **known** time T and
marker F=exp(−T/2) before observing the wave.
No reading of the clock is required. From
launch wait for .04, .10, .04. Keep the maximum
from .10 to .04. Repeat from waiting for .10.
At the first maximum l strictly below F save
it and the preceding h. Use 510's d,f,r from
these heights. Only these two heights and the
known marker reach the reader.

## Targets

* Predict recovery for **every T from 3.90
  through 3.94**, including the quarter lap
  T=S/2. Seek a wider interval and try 3.80
  as a stretch target. All guarantees must
  apply without an upper count cutoff.
* Predict that slope alone cannot decide at
  the quarter lap. Also predict that phase
  alone cannot distinguish both neighbors.
  We mean separate overlap of the allowed
  residuals, without requiring a common pair
  of heights in either control.
* Predict failure at the golden mark T=S(3−√5)/2.
  Use [500's single-site construction](../500-placement/PLAN.md)
  as a known negative control. There the
  heights themselves can coincide.
* Predict that the candidate interval below
  has width at least two by T=3.98. This
  would leave that time open for this method.

## Two possible directions

Start with 3≤T≤3.98. At the camera x put

    Δ(t)=[ψ(x+t)−ψ(x−t)]/2,     q=Δ′,    D=q(T).

Because Δ(0)=Δ(S)=0 and |q|≤.25, |Δ(T)|<.982.
Use the [sharpened height bounds in 510](../510-quarter/README.md)
through time four. With K=4·10⁶ use

    b(T) = 7600/K + .016 exp(T/2+.000001),
    E(T) = π b(T)/1.570795² + 5.71/(4K),    ε=.000002.

Predict |r−k−D|<E(T) and πf−kT within ε of
Δ(T) modulo π. Repeat the selection and
peak estimates with m the nearest integer
to kT/π. In particular m−1 through m+1
have centers within 5.71/k of T and all
required swings end by T+7.4/k<4. Allow a
sharper E if independently justified.

List N≥10⁷ with |d_N|≤.25+E(T), d_N=r−N/R.
Require E(T)<.15 to guarantee at most two
candidates. Let p_N be πf−NT/R reduced to
[−π/2,π/2). Require |p_N|<.983. At neighboring
counts, lower minus higher, d_N differs by
.4 and p_N differs by T/R or −(S−T)/R.

For t=T and t=S−T respectively set a_N=p_N
and a_N=−p_N. In the second case use the
reversed q(S−s) in place of q(s). Its
integral to t is −Δ(T) and its value there
is D. For each branch find λ≥0, possibly
different, with

    |∫₀ᵗ q + λ q(t)| ≤ B(t),
    M(t,T) = .2t + λ(.2−E(T)) − ε − B(t) > 0.

Then require |a_N+λ d_N|<.2(t+λ) for both
branches. The true count passes both. For
one branch the two candidate expressions
differ by exactly twice the cutoff, so at
most one count survives.

## Bound and verify

Seek explicit linear bounds as in [507](../507-spacing/)
and [511](../511-margin/). Use ∫₀ˢ q=0,
|q|,|q′|≤.25, |q″|≤17/64 and |q‴|≤.29.
Try the additional |q‴−.135q′|≤.27 if useful.
One approach subtracts μ∫₀ˢ q and bounds
the integral outside a fixed subinterval
[t−a,t+b] by the length times .25 times
the absolute coefficient. Inside, Taylor
expand about the left end after subtracting
weighted evaluations of q and its derivatives
at fixed offsets from t. Bound each evaluation,
the moments and the integrated absolute
remainder kernel. Then B is affine in t,
and the convexity of E gives a rigorous
lower bound for M from both endpoints of
each interval. Other bounds or subdivisions
are allowed if verified on the full interval.

Use exploratory numerical optimization to
choose weights. Freeze rational coefficients
in the scripts. Verify the final inequalities
by rational enclosures with standard Python.
The independent check should recompute the
bounds by another route and replay all rows,
with extra reporting under --details. State
any post-plan improvements separately. Keep
failed forecasts and unresolved cases.

## Tables

In tests.csv use 78 rows, one per hundredth
from [3.20,3.21] through [3.97,3.98]. Write

    left,right,slope,direct,reverse,certified

Use times in hundredths and give margins
.15−max E, min M(T,T), min M(S−T,T) as
certified lower bounds rounded down in
units of 10⁻⁸. Mark certified only when all
three lower bounds are strictly positive.
These rows check sufficient conditions
for all launches in an interval.

In controls.csv give four rows in order

    case,margin,overlap

Report the following quantities rounded down
in units of 10⁻⁸ and whether positive.

1. At S/2 the excess of .208 over .2 for
   spacing. Use 510's second harmonic.
2. There the excess of 510's Z₀ over π/4
   for phase. Use 510's odd harmonic example.
3. At the golden marker use 500's unperturbed
   a₀ and D. Report D−(.2−E(T)), checking
   Δ(T)=T/(2R). This tests the obstruction to
   the direct bound for every λ. Cite 500 for
   the separate actual height construction.
4. At 3.98 report E(3.98)−.15 using the
   original formula above.

These controls check different obstructions.
Only the third uses prior evidence of common
heights at the prescribed noise level.

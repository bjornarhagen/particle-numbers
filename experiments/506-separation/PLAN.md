# 506 · How close can the two cameras be?

Use the two heights at each camera from
[500](../500-placement/PLAN.md). Keep its
count range n≥10⁷, error model, exact processing
and launch family with no frequency limit.
Change only the last cutoff. Put R=5/2,
k=n/R, α=(3−√5)/2, β=πα, T=Rβ.

From the spacing at site one keep the candidates
of (1) in 500. Using the aligned mean g of the
two phase estimates, keep a candidate N when

    π dist(Nα−g, integers) < β/2.

Return an answer only if exactly one remains.
The spacing step gives at most two adjacent
integers including the true count. Their phases
differ by β modulo π. It therefore suffices to
get the true phase strictly within β/2.

## Predictions

* Predict success for every actual separation
  of at least **65°** on the shorter arc. The
  first derivative estimate of 500 alone needs
  about 70° even with this new cutoff. Use
  higher derivatives of the launch to do better.
* Predict a permitted smooth ripple at **55°**
  which forces rejection of the true count even
  with perfect measurements. Also predict two
  different counts can give exactly the same
  aligned mean g modulo one there.
* Try to narrow the gap. The choices of bounding
  functions and example profiles will be made
  after the plan, by exploratory search. Report
  the resulting rigorous margins and any failed
  forecast. Neither negative prediction concerns
  every rule using the four original heights.
  In particular the exact spacings themselves
  may give more information.

## A bound on all larger separations at once

Let the sites be at physical positions ±a about
their midpoint. Thus their separation in radians
is 2a/R. Let L=πR and put

    h(x)=4ψ′(x),   H(x)=[h(x)+h(−x)]/2,    F(t)=∫₀ᵗ H(x) dx.

The phase ψ is real, smooth and periodic with
period 2L. Each of the first four derivatives
of exp(iψ) in physical distance has length ≤1/4.
Hence |h|≤1 and F(L)=0. At physical site x
write Δₓ=[ψ(x+T)−ψ(x−T)]/2. For 0≤a≤T,

    M(a)=(Δₐ+Δ₋ₐ)/2=[F(T−a)+F(T+a)]/8.

From [500](../500-placement/PLAN.md#why-the-spacing-matters)
the error of the aligned estimate of πnα
modulo π, after subtracting M(a), is below
.35/k. The alignment there uses |Δₓ|≤.75
and works at every separation. In particular
we need |M(a)|+.35/(4·10⁶) < β/2.

If a₀≤a≤T then

    8M(a) ≤ T−a + F(T+a) ≤ T−a₀+F(T+a₀).                  (1)

The second inequality uses H≤1 on the extra
interval. Negating the phase gives the same
upper bound on −8M. For a>T use [500's bound](../500-placement/PLAN.md#why-an-adjacent-count-cannot-also-pass)
R max(π−2a/R,π−2β)/8 = R(π−2β)/8.

## Certifying an upper bound without sampling launches

Write v=T+a₀. We need an upper bound on F(v).
It suffices to bound the contribution of a
single slope h averaged with its reflection.
By differentiating exp(iψ) and removing the
unit factor we have

    |h′|≤1,   |h″−h³/16|≤1,   |h‴−(h³)′/8|≤1.              (2)

The last two come from the imaginary parts
of the third and fourth derivatives times
four. The reflected slope h(−x) also satisfies
(2). The mean of H is zero on [0,L].

For any real λ put w=1 on [0,v] and 0 on
(v,L], then subtract λ everywhere. Choose
piecewise polynomial test functions P,K,Q
supported inside (0,L), continuous with K
continuously differentiable. Then

    F(v) ≤ ∫₀ᴸ [ |P| + |K+Q′| + |Q| + |B|/64
                          + |w−K″+P′+3B/64| ] dx,            (3)
    B=K−Q′.

Indeed subtract ∫P h′+K h″ from ∫w h and
integrate by parts. This leaves the weight
w−K″+P′ on h. In the subtracted integral
write ∫K h″ as ∫(K+Q′) h″+Q h‴. Apply (2)
and integrate the last cubic derivative by
parts, leaving ∫B h³/16. Now
|h³−3h/4|≤1/4 on [−1,1]. Apply the same
argument to the reflected slope and average
before using the zero mean. All integrations
are over [0,L].

Also allow jumps of K′ with K still continuous,
adding the absolute jump sizes to (3). For
jumps of P use the same convention with the
absolute jump. If both jump together their
cost is the magnitude of the jump of P−K′.
We may use the exact cubic maximum over
|h|≤1 instead of the last two absolute values
in (3), or choose a different linear
approximation with certified remainder.

We will search for test functions numerically,
keeping coefficients and break points rational
for the final checks. For irrational endpoints
use explicit enclosures and account for any
change of v by |F(v)−F(v′)|≤|v−v′|. To
integrate absolute values rigorously we may
subdivide intervals and bound each polynomial
by Bernstein coefficients or by its derivatives.
The finite optimization need not be globally
optimal. Only the final upper certificate matters.

## Looking for a failure of this rule

Try even h given by a short cosine series in
x/R with zero constant term and rational
coefficients. Verify the original **four**
derivative bounds of exp(iψ) on the entire
circle. Also check all amplitude scalings from
zero to one for the comparison below. We can
use [502's convexity method](../502-pairs/PLAN.md#search-and-independent-checks)
on the amplitude, then exact polynomial bounds
on cos(x/R). Compute the phase shift by summing

    M(a)=(R/4) Σⱼ cⱼ sin(jβ) cos(ja/R)/j,
    h(x)=Σⱼ cⱼ cos(jx/R).

If M(a)>β/2+.35/(4·10⁶), (4) of 495 forces the
true count to fail the final phase test at
this separation. Here M(a)≤.75<π/2. With
an even slope both cameras see the same
brightness by reflection and conjugation
about their midpoint.

### A common phase on adjacent counts

Take the Fibonacci count n=1,134,903,170
and n+1. Write e=nα−m, m=433,494,437.
By [455](../455-onlytime/) we have |e|<.45/n.
For positive and negative scalings of the
example on the lower and upper launches,
respectively, vary the magnitude of the
shift through β/2. Target the common value
e+α/2 of g modulo one. In a small neighborhood
of β/2 both cameras pick the same last high
peak m on both launches. Indeed for shifts
within .01 of β/2,

    .58 < π((n+s)α−m) + (−1)ˢ |M| < .62,    s=0,1.

By the speed bound of [495](../495-opposite/PLAN.md#how-the-phase-determines-peak-heights),
the mth center is at least .58/(kₛ+.25)
before T and the next at least (π−.62)/(kₛ+.25)
later, where kₛ=(n+s)/R. Thus the height
errors of order kₛ⁻² in (2) there cannot
affect the choice. The exact heights vary
continuously with the amplitude by continuous
dependence and taking a maximum over a compact
phase interval. By (4) there the phase errors
are at most .35/kₛ. Hence a shift interval
extending more than this far on each side
of β/2 gives an exact match of g by continuity,
adjusting the two amplitudes independently.

## Checks before scoring

Write upper certificates to tests.csv and
example certificates to controls.csv. Include
65° and 55° respectively and the best verified
additional placements from the search. Record
signed margins against β/2 including the
finite-count error. Use exact bounds on all
derivative norms and all comparisons. Document
the final functions and units in the guide.
Use two independent standard Python calculations,
with rational bounds and separate trigonometric
enclosures or reductions as needed. Verify
every entry by default with extra reporting
under --details. The scripts need no wave mesh.

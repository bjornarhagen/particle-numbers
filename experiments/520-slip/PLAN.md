# 520 · Can the stored pair correct one counter error?

Use [515's measurement](../515-stride/README.md#rule-and-tradeoff)
with γ=1/2 and n≥10⁷. The quarter-lap marker
is F=exp(−T/2), T=πR/2, R=5/2. At the first
strictly low peak, save the next peak as b
and set

    m=floor(20√[π/(1−b/F)]).

Allow the counter to choose the return g steps
later for the second report b′, with g=m−1,
m or m+1. The two reports are genuine peak
measurements. The discrepancy is confined
to this local count after b. The reader knows
the model and both heights including the
exact b used in the floor. It receives no
other information unless explicitly stated.

## Predictions

1. For every n≥10⁷, exact brightness
   measurements can give identical b,b′
   at n and a different count n+q. This
   holds for true gaps m,m+1 and separately
   m−1,m. The starting ripple may differ.
   At n=10⁷ predict q=176 in both examples.
2. If the reader knows a count interval of
   width 175 or less, even the full allowed
   continuous brightness error n^(−3/2)
   permits correction of every such counter
   error. Try to prove this sharp uniform
   width by combining it with prediction 1.
3. If the starting ripple is identically
   zero and the measurement exact, the pair
   suffices without any prior interval.

## An exact collision

Put k=n/R. Choose the time u after T for
the first stored peak's target height by
the parity of n. With j its intended return
number put A=π(j−n/2).

| n | j | A | ku |
| --- | --- | --- | --- |
| even | n/2+1 | π | π+.005 |
| odd | floor(n/2)+2 | 3π/2 | 3π/2 |

Use b=F exp(−u/2). Determine m from b.
Choose h in {−1,0} and put g=m+h. Let q be
the nearest even integer to n/g, breaking
ties upward. Compare counts Nₛ=n+sq for
s=0,1. Write Kₛ=Nₛ/R. Put

    d=(2g+1)π/(K₀+K₁),    b′=F exp(−(u+d)/2),
    Dₛ=(g+s)π/d−Kₛ.

Then D₀=−D₁ and |Dₛ|≤.2 by rounding q.
The desired indices are jₛ=j+sq/2 and
jₛ+g+s. The required phases at T+u and
T+u+d differ by Dₛ d, small enough for
a permitted ripple.

For each count take independent parameters
v,w in [−8/k,8/k]. Interpolate the angle
shift by solving

    Δ(T+u)   = A−Kₛu + v,
    Δ(T+u+d) = A−Kₛu + Dₛ d + w,
    Δ(T+y)   = α cos(.4y) + (5/4)β sin(.8y).

This comes from ψ(θ)=α sin θ−(5/4)β sin(2θ)
at angular position θ relative to the camera.
Try to verify |α|<.006, |β|<.201 throughout
the parameter box. Check the four physical
derivative bounds for exp(iψ).

Use [510's peak bound](../510-quarter/README.md#a-smaller-error-through-time-four)
to put the **true** brightness maxima on
opposite sides of the target reports on
opposite faces of the box. Establish that
the first retained index jₛ really is the
second low for all these parameters, including
earlier comparisons and detector gates.
Use continuity and the [box argument in 509](../509-singletons/PLAN.md#why-a-fixed-point-exists)
to conclude that both targets are hit
simultaneously for some allowed ripple on
each launch. This concerns actual maxima,
not phase center heights. The chosen targets
fix m in advance. Intermediate parameters
in the argument need only evaluate the two
fixed return indices.

## Guarantees to try to break

For each possible gap g recompute the two
cuts in [515](../515-stride/PLAN.md#prediction)
with that gap. Show these still admit the
truth for the true gap and at most one count
for each gap. In particular prove the more
specific bounds

    19.8√k < g < 28.32√k + 1.

The spacing estimates Rr for adjacent gaps
are separated by more than 176.5 turns.
The first cut should force counts on
different branches to differ by at least
175. For difference exactly 175 try excluding
the pair by the angular cut, using the high
frequency discrepancy forced on at least
one branch. Thus a sufficiently short known
interval should isolate the true turn count
and the true gap.

With zero ripple and exact peaks the second
low index is floor(N/2)+2. For speed K=N/R
and B equal to 2π for even N or 3π/2 for
odd N define

    Z=F exp(−B/(2K)),
    L(N)=Z(1+.55/K²),   U(N)=Z(1+2/K²).

Show the true height is between these.
Try to prove the intervals disjoint for all
different counts of the same parity and for
different parities among the count candidates
from the three possible gaps.

## Checks before computation

Take n=10⁷,10⁷+1, then Fibonacci numbers
of indices 36,37,51,60 with F₁=F₂=1. For
each take h=−1,0 in that order. Give twelve
rows in tests.csv with columns

    n,h,m,q,b,bprime,D

Round b,b′ down in units of 10⁻⁴⁰. Give
D₀ rounded down in units of 10⁻¹².
Check the two index pairs, q and the slope
condition, coefficients over the interpolation
boxes, actual peak bounds and signs. For
the Fibonacci bases predict n+q always
outside the Fibonacci list.

For the same rows give controls.csv with

    n,h,g,short,long,bare

Here g=m+h. Apply 515's cuts to the same b,b′
using gaps g and g+1 respectively. Give the
two resulting counts as short and long,
using zero if no unique answer. Predict n
and n+q in that order. For bare give

    n^(3/2) [L(n+q)−U(n)]

rounded down in units of 10⁻¹². Predict
this is between .05 and .065 on every row.
This last comparison removes the ripples
and checks how far apart the first reports
must be for those counts.

Use two standard Python implementations with
rational or integer bounds. One can check
the interpolation by determinants, the other
by direct difference estimates. Verify the
constants for the general proofs and all
rows. Use the unrounded targets in decisions,
leave unresolved comparisons open and report
forecast misses. Replay by default and give
extra reporting under `--details`.

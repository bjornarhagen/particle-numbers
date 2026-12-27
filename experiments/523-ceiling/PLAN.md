# 523 · Can any single split correct √m counting errors?

Use [519's three genuine peaks](../519-split/PLAN.md),
quarter marker T=πR/2, R=5/2, F=exp(−T/2),
n≥10⁷ and the local wait

    m=floor(20√[π/(1−b₀/F)])

from the second low b₀. Permit **any**
deterministic choice 1≤q<m from b₀ and the
known settings. Retain b₁ and b₂ after actual
waits q+e₁ and m−q+e₂ respectively, both
positive. Only the three heights reach the
reader. No earlier counting mistakes occur.

Predict different counts can give **exactly
the same three heights without sensor noise**
when |e₁|,|e₂|≤√m−1. Seek this for every
square m=t² with integer t≥1000, for any
split at the chosen b₀. This is an upper
bound on correction for this measurement.
It does not fix the optimal leading constant
or cover a decision about q using other data.

## Two proportional pairs of actual waits

Set k₀=m²/400 and prescribe

    b₀=F exp(−π/k₀).

Verify that it gives exactly m by the floor.
After q is known choose integers 0<u<h with

    |h q/m−u|<1/t,     2≤h≤t.

Use the first h from 1 to t with an integer
u within that strict distance, taking the
smaller u in a tie. Existence follows by
dividing [0,1) into t equal intervals for
the t+1 fractional parts of j q/m.
If this gives u=0 or h instead, replace
the pair by h=t+1 with u=1 or t respectively.
Use d=floor(m/h) and actual waits

    (d+i)(u,h−u),     i=0,1.

Predict the two waits on each launch differ
from q,m−q by at most t−1 each. Try
|q−m u/h|<t/h and max(u,h−u)≤h−1 in
the ordinary case. Treat the two replacement
cases directly.

## Three common exact heights

Let W=(d+1)h and set

    J=2 floor[(1−1/t)m²/(320 W)],
    nᵢ=J(d+i)h,   kᵢ=nᵢ/R,   L=πR/J,
    y₀=2π/k₀,     y₁=y₀+Lu/h,     y₂=y₀+L.

For each launch use the return with index
nᵢ/2+2 and the next two indices selected by
the actual waits. Aim to hit all three
targets bⱼ=F exp(−yⱼ/2) at the true peaks.
At target time T+yⱼ the required phase shift
for the corresponding phase center is the
same for all j, namely

    δ=2π(1−kᵢ/k₀).

As in [509](../509-singletons/) interpolate
three phase shifts and use continuity. Write
k=kᵢ and κ as in [510](../510-quarter/PLAN.md).
Allow the shift at each T+yⱼ to vary as

    δ−2κ(T)/k + vⱼ,       |vⱼ|≤2000/(km).

The −2κ(T)/k term compensates the leading
discrepancy between an actual peak height
and the damping at its center. Try a phase
ripple at angular distance θ from the site

    ψ(θ)=sin θ [a−b cos θ+c cos² θ].

At T+y, the camera shift is cos(y/R) times
the quadratic in sin(y/R) with coefficients
a,b,c. Bound its three interpolation data
by divided differences. Use the **full**
spacing as well as the minimum single
spacing in bounding the second difference.

Check the physical derivative bounds on
exp(iψ), the detector gates and the location
of the second low for all needed parameters.
Use [510's refined peak estimate](../510-quarter/README.md#a-smaller-error-through-time-four)
to force opposite signs relative to each
target on the two corresponding box faces.
Seek exact solutions by [509's fixed point
argument](../509-singletons/PLAN.md#why-a-fixed-point-exists).
No estimate of the true peak may be used as
a substitute for the peak in an exact match.
If necessary increase the sufficient t floor
and retain the missed forecast. If exact
overlap fails, check the smaller claim with
515's permitted n^(−3/2) sensor errors.

## Checks before calculation

Use standard Python and independent rational
or integer verification. Verify scalar bounds
on the entire range, all rows and rounding.
Keep unresolved cases and report any changes
from the proposed construction. Check by
default and use `--details` for extra output.

In tests.csv take t=1000,2000,10000,10⁶.
For each use q=1,t−1,t,t+1,floor(m/3),
floor(m/2),floor(m(√5−1)/2),m−1 in order.
Write

    t,q,h,u,d,J,n0,n1,max_change,b0,b1,b2

where max_change is the largest absolute
counting error in either leg on either
launch. Give all three exact targets rounded
down in units of 10⁻⁴⁰. These are targets
from the existence proof. The reader uses
the unrounded values.

In controls.csv check the integer wait
construction separately at every t from 2
through 45 and every q=1,…,m−1. Give one
row per t with fields

    t,splits,ordinary,edge,max_change

where ordinary and edge count the ordinary
and replacement cases. Predict maximum
change exactly t−1 in each row.

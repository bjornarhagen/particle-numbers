# 511 · Narrowing the angular gap at the original precision

Keep the four heights, n≥10⁷ and absolute
errors at most .1/n² as in [500](../500-placement/).
Use the [joint reader of 507](../507-spacing/)
on the unresolved side of its 60° guarantee.
[505](../505-overlap/) constructed indistinguishable
reports up to 56.7°. We predict a guarantee
from **59°**. As a more ambitious second
forecast try **58°**. A failed certificate
at an angle does not show ambiguity there.

## Tighten the spatial bound

Keep R, k=n/R, α, β, T, h, S, A, D and the
even part q of the ripple slope from [507's
plan](../507-spacing/PLAN.md). Write d=ψ′ using
physical distance. From |d″|≤17/64 and
|d|≤1/4 we have

    |d′|² ≤ (17/32)(.25−|d|).

Indeed choose the direction moving toward
the nearer extreme and take a step |d′|/(17/64).
Taylor's inequality gives the claim. The fourth
derivative constraint gives

    |d‴−6d²d′| ≤ .25.

Consequently |d‴|≤.29. Maximize
36x⁴(17/32)(.25−x) on [0,.25] at x=.2
and take the square root, below .04. This
bound on the third derivative passes to q.

Optionally use smaller bounds for correlated
derivatives during the search. For example
|d‴−c d′| can be bounded via

    .25 + max |6x²−c| min(.25,√[(17/32)(.25−x)])

on the same interval. A linear derivative
inequality holds for the even part too.
Alternatively integrate 2(d³)′ against the
remainder kernel as in [506](../506-separation/),
retaining the endpoint and any jump terms.
Document and verify any extra inequalities used.

## Tighten the spacing bound

Use [the improved error from 507](../507-spacing/README.md#a-sharper-estimate-after-the-tests).
At both centers around the marker we have
exp(−tⱼ/2)≥exp(−1.5)>.22313. Both kd and kρ
in 495's spacing notation exceed 1.57079
by ρ≥π/[2(k+.25)] and |d−ρ|<.188/k².
Here d in kd denotes peak spacing, not ψ′.
Hence in the bound replacing d by ρ use

    π/[2(1.57079)²] < .63663.

For the slope error this gives

    E < 1.27326[2740/k+.1/(6.25×.22313)]+1.375/k.

We expect to use d₀=.1078 in 507's test (3).
Verify the margin against .2−E before using it.
If necessary lower d₀ and report the change.
Use .59998 for the right side, still allowing
.35/k on the phase inside the inequality.

## Checks before the search

Search for endpoint certificates on a short
interval reaching h=1.309. Use the multipliers
of [507](../507-spacing/PLAN.md#search-for-rigorous-bounds-on-the-joint-quantity)
and rational verification as there. Use
linear interpolation in the actual separation
with the extra term from that plan. Try finer
sampling of the slope constraints and of the
third derivative in the numerical search. Vary
the multiplier of D and the endpoint grid.
Only the verified certificates matter. No
claim about the optimum of the search is made.

Report the lowest certified separation found
to tenths of a degree or finer. Include a
control removing the improvement in the
spatial third derivative bound, restoring
11/32 on the same witnesses. Predict the
control will fail to certify at least the
first interval. Use its failure to quantify
the role of the stronger inequality without
drawing conclusions about other witnesses.

Use standard Python. Save tests.csv and
controls.csv for the two independent checks.
For each interval give both physical endpoints,
both weights on D, an upper bound on the left
of (3) in 507 for the improved and original
spatial bounds, and their respective slacks
below .59998. Use integer columns, outward
bounds and state the scales in the guide.
Check the numerical constants, both tables
and the coverage by default, with additional
reporting under `--details`. Keep any misses.

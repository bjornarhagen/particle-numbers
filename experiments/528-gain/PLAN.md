# 528 · Unknown gain on both retained heights

Use [515's square-root rule](../515-stride/)
at n≥10⁷ with its launch, quarter-lap mark
F=exp(−T/2), T=πR/2, R=5/2, and continuous
observation. The only change is an unknown
positive **constant gain G per launch**.
If I(t) is the raw brightness, the camera
now sees

    G I(t)+noise(t),     |log G|≤c/n,   |noise(t)|≤n^(−3/2).

The additive error is continuous. Apply
the same .04, .10, .04 gates and use F
directly on this signal. Store the peak b
after the first strictly low peak. From
that identical stored b compute

    m=floor(20√[π/(1−b/F)]).

Wait m more genuine returns with no counting
error and store the last height b′. Only b
and b′ reach the reader. The camera does
not calibrate from launch or a trough.
Different possible launches can have
different gains.

## Predict recovery at two floors

Test c=.060 for every n≥10⁷ and c=.075
for every n≥10¹⁰. Define

    x=−2 log(b/F),     x′=−2 log(b′/F),
    r=mπ/(x′−x),       P=rx.

List integers N above or equal to the
given count floor and passing |r−N/R|<.4.
If P>5.62 keep only even candidates.
Otherwise keep only candidates with

    dist(P+Nπ/2, πℤ)+λ|r−N/R| < π/4+.2λ,

where λ=1.2772585. Predict the reader
recovers n in either case.

The log difference cancels the gain. In
P it should cost at most 2c/R plus a
small remainder. Use [512's inequality](../512-window/README.md#a-bound-that-uses-the-slope)
at t=T in both directions to charge

    |Δ(T)|+λ|D| ≤ B,
    B=(T−2.68+1.5394029+.1366614)/4+.110005,

where D=Δ′(T). Check the gates, index
selection and the estimates from 515 with
k=n/R, including dependence on the floor.

At phase center tᵢ for report bᵢ use
the error

    k^(3/2) |−2 log(bᵢ/F)−(tᵢ−T)+2 log G|.

At b and b′ respectively try bounds 3.62
and 3.70 for the smaller count floor, 3.61
and 3.62 for the larger. Seek phase errors
below 2c/R plus .002 or .000060 respectively.
Use P≤5.62 to force m/√k>21.14 and
sharpen the frequency error.

## Seek ambiguity at larger gains

After freezing, search for a ripple of the
form

    ψ(θ)=Σ aⱼ sin(jθ)/j

at angular position θ relative to the site.
Seek Z=ψ(π/2) above .706 with D=ψ′(π/2)/R
above .093. Verify admissibility on the
full ring by two routes as in [505](../505-overlap/).

Compare each even n≥10¹² to n+1. Write
s=0,1, σ=(−1)ˢ, N=n+s, K=N/R. Use
opposite ripples σψ and give both launches

    r₀=k+.2,    W=7π/4,    x=W/r₀,    b=F exp(−x/2),
    m as above,     d=mπ/r₀,    b′=F exp(−(x+d)/2).

Use index floor(N/2)+2 for b. With
H=π/4−Z, Q=.2−D try

    log Gₛ=σ[H+Q(x+d/2)]/[2(K+σD)].

Predict c=.10 suffices for indistinguishability
of the two reports. Try for .090 too. Give
actual per-launch sensor budgets, peak
indices and selection. The two additive
errors may differ at the two peaks.

## A candidate formula for the limiting coefficient

Let U be the closure in the plane of the
pairs (Z,D)=(Δ(T),Δ′(T)) from allowed
smooth launches. Compare n+s for s=0,1,
allowing both parities of n. Let Aₛ equal
3π/2 on the odd count and either π or 2π
on the even count. Try minimizing

    (R/2) maxₛ |Aₛ−X−Zₛ|

over X∈[π,2π] and (Zₛ,Dₛ)∈U subject to

    |.4+D₁−D₀| ≤ 2 E(X),
    E(X)=4√[X/(2π)] / [20π F R^(3/2)].

Predict that the minimum c⋆ is the limiting
coefficient. Below it no two sufficiently
large counts can share reports. Above it
arbitrarily large counts can share reports.
Leave equality open. This is a variational
description, not necessarily a numerical
evaluation. Treat endpoint X explicitly.
Try using the limits of kx and m/√k for
necessity. For sufficiency seek strict
inequalities, then realized smooth profiles
and gains analogous to the example above.

## Checks before scoring

Use two separate standard Python routes with
rational or integer bounds. Check the full
positive and negative certificates including
between grid points. A numerical search
may supply coefficients only. Verify all
rows, margins and rounding. Keep misses
and unresolved comparisons. Check by default
and support extra output with `--details`.

In tests.csv give one row for each predicted
recovery floor, in order, with

    n,c,spacing,phase,even,joint

Give c in thousandths. For spacing give
the certified bound on |r−k−D| at P≤5.62,
phase the bound on error in P including
gain, even the margin 5.62−3π/2−B−phase,
joint the margin π/4+.2λ−B−phase−λ·spacing.
Use the error constants above and

    spacing=(sum of log bounds)(1+.25/k)/(3.14·21.14)
            +.25(6.4/k+45/√k)

at the stated count floor. Give both error
bounds rounded up, the two margins down
in units of 10⁻⁹. Predict positive margins
in both rows.

In controls.csv take the first even Fibonacci
number above each of 10¹²,10¹⁴,10¹⁶. Give

    n,m,b,bprime,Z,D,gain,cost

with the two common reports rounded down
in units of 10⁻⁴⁰ and Z,D rounded down in
10⁻⁹. Give the largest N|log Gₛ| rounded up
in 10⁻⁹. For cost give the upper bound

    F (R+1/k)^(3/2) [ |Q| πm/(4√k)+300/√k ]

on the needed sensor fraction rounded up
in 10⁻⁹. Predict each cost below one.
All decisions use unrounded values.

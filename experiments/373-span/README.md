# 373 · An exact growth rate and the price of looking locally

**A camera looking three units to each side of
the dip can decide the fate of a turn from one
signed velocity reading.** With the normalized
reading below and error up to 1% of the kick
size bound, a report of +.20 in those units
guarantees survival for sufficiently small
kicks. A report of −.20 guarantees loss.
At +.18 two different kicks can give the same
report and opposite outcomes.

We also settled the one exact slope left open
in [372](../372-tangent/). At **−11.375 the
turn goes**.

## Take a local reading

Start at the [stationary one-turn dip Q](../355-dip/)
on the continuous ring of length 8π. Put the
shortest arrow at zero pointing along the
positive real axis. Use any fixed positive
damping. Give the wave a velocity v with
known bound ‖v‖₂≤ε around the entire ring.
Keep the starting shape exactly Q.

1. Choose a radius R. Use the growing direction
   p given by [formula (2)](PLAN.md#the-negative-eigenvalue-and-its-direction).
   Restrict it to |x|≤R and normalize that
   piece to have L² norm one.
2. Integrate the dot product of this weight
   with v in the window. Divide by ε. The
   assumed total error in the result, including
   the weights, is at most .01.
3. Require the magnitude to clear the upper
   bound in the middle column by a **fixed
   positive margin** as ε shrinks. Positive
   keeps +1 forever without a zero. Negative
   leads to a zero and eventual winding zero.

| R | Cutoff for the reported magnitude | Cutoff with a prior bound on the full projection |
| ---: | ---: | ---: |
| 1 | .655674 to .655683 | .653278 to .653287 |
| 3 | .194618 to .194631 | .194437 to .194450 |
| 5 | .057241 to .057275 | .057228 to .057261 |
| 8 | .015893 to .016045 | .015893 to .016045 |

Both [cutoffs](windows.csv) first fell below
.02 at R=8 among the twelve tested integer
radii. [Study 369](../369-mode/) used a
different weight and scale and allowed changes
in starting shape. The [general rule](PLAN.md#what-can-the-visible-interval-tell-us)
here also covers those changes. The table is
for velocity kicks only.

## Why two cutoffs?

The full signed projection is F=⟨p,v⟩ with
p normalized over the whole ring. Let d be
the L² norm of p on the unseen part. A local
reading spends some of the squared size budget
and leaves the rest available to the unseen
velocity. Put all that remaining velocity
along p or against it on the exterior to
realize the two extreme values of F. This
gives the first cutoff, d+.01. It decides
when the report alone forces a strict sign
for F. At equality zero is possible.

For example, at R=3 and a report of +.18,
take the same visible velocity in both
experiments, pointing along the normalized
local weight with norm .18 ε. Use the whole
remaining budget outside. Choosing the two
opposite exterior directions gives opposite
signs even **without** a reading error.

Now suppose we already know |F|≥κ ε. How
large must κ be for a guaranteed decision on
every such kick? It must exceed the second
cutoff. Then simply take the sign of the report.
At R=1, κ=.654 suffices. At κ=.65 even a
nonlinear sensor can fail. This comparison
allows one scalar reading whose change is at
most the L² size of the change in visible
velocity, with the same error allowance.
The [impossibility proof](PLAN.md#a-sharp-guarantee-over-a-whole-class-of-launches)
exhibits opposite kicks whose possible reports
overlap for every such sensor.

The fixed margin in step 3 matters. It keeps
|F| above a fixed positive multiple of ε,
so [366](../366-escape/) applies. An arbitrarily
small strict excess suffices to prove a linear
sign alone.

## A formula on the ring

The squared arrow length ρ=|Q|² moves between
two values A and B. Its equation gives a third
root C>B. Write j for the current, the signed
area of the parallelogram spanned by Q and Q′.
The crucial observation is that the spatial
operator M preserves the span of two fields,

    f Q,      (iQ′+(j/C)Q)/f,      f=√(C−ρ).

Thus a [two-by-two matrix](PLAN.md#verify-the-closure)
gives the exact growing direction on the ring.
With H=(A+B)/2 and D=(B−A)/2, the magnitude
of the negative eigenvalue is

    y = √(H²+3D²)−H.

For damping γ the growth rate solves
λ(λ+γ)=y with λ>0. The [new bounds](roots.csv)
at γ=1/2 give

    .450805807 < y < .450807051,
    2.143829897 < 1/λ < 2.143837732.

For inward kicks with the required projection
the first zero time is log(1/ε)/λ plus a
bounded error. The logarithm is natural.

The same formula for the direction gives
[both thresholds](PLAN.md#the-two-exact-tangent-thresholds)
for kicks ±ε(iQ+sQ′). These have **zero**
projection F. The quadratic effect in 372
gives loss when −z₂<s<−z₁ and survival for
slopes strictly outside [−z₂,−z₁]. We found

    .071715470 < z₁ < .071715996,
    11.379019620 < z₂ < 11.379108687.

Thus 11.375 lies between the two numbers.
For this slope s=−11.375 the first zero time
has twice the leading coefficient, as in 372.
The two exact boundary cases remain open.

## Earlier results on the same spatial operator

[Brihaye and Tomaras, sections 2.3 and 3.3](https://arxiv.org/pdf/hep-th/9810061#page=12)
studied the same static energy on a circle of
circumference 2πL in their notation. Our dip
has their L=4 and type III with one oscillation
in length and one turn, m=n=1. They conjectured
one negative mode in this case.

[Gallay and Hărăguş, Proposition 3.2](https://www-fourier.univ-grenoble-alpes.fr/~gallay/nls-big.pdf#page=16)
proved one simple negative eigenvalue and two
zero modes for a full family of profiles over
one period of their length. To compare, use
their variables W(x)=exp(ipx)Q(2kx), with
their k=π/(8π)=1/8 and p=2π/(8π)=1/4 here.
Their W is our stationary profile up to a
shift and rotation. For a perturbation use
the same phase and coordinate change. The
derivative becomes 2k∂z+ip, giving their
operator directly from M with unchanged
eigenvalues. Their nonlinear stability theorem
concerns Schrödinger evolution. Here the
damped wave uses the sign and rate from 366.

## Reproduce

Run `python run.py 373` or
`python -B experiments/373-span/check.py --details`.
The [driver](span.py) uses polynomial coefficients
and integer square roots. The [checker](check.py)
uses a substitution grid and bisection. Both
bound the exterior integrals using [elementary
functions](PLAN.md#bounds-by-elementary-functions).
All forecasts passed. The root table uses
billionths, the window table millionths.

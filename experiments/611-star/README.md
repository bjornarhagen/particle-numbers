# 611 · A sign test at equal launch energy

**The two inputs can produce a
parity signal in a blank receiver
even with equal launch energies and
no direct link between them.** For
negative coupling a zero threshold
on the receiver intensity rate works
at the first two returns. By the
fourth it can give the wrong sign.

The [609 triangle](../609-product/)
had an interaction between the input
sites. Its launch energy already
contained a product term. Here the
only links are from each input to
the receiver. As in 609 we study
spatially uniform fields. Separation
is in the interaction graph.

## What the preparation guarantees

Write Uᵢ=1−yᵢ², xᵢ=yᵢ−1. The matrix
G has unit diagonal, G₁₂=G₂₁=0,
and G₁₃=G₂₃=−k with symmetric
counterparts. Keep the [596](../596-rhythm/)
equations

    y″ = y ∘ (G U),   E = ‖y′‖²/2 + Uᵀ G U/4.

Here ∘ denotes componentwise product
and E is energy per unit length.
With inputs √(1+2as), √(1+2at)
for s,t=±1, receiver at 1 and zero
velocities, U=(−2as,−2at,0).
Each input supplies a² energy.
The interaction contributes zero.
Hence the total 2a² is independent
of the labels. G remains positive
for √2 |k|<1.

All four preparations remain
different. One could read |s+t|
with a nonlinear measurement of
both inputs. The test here uses
only the sign of −U₃′ at a scheduled
time. One affine threshold on the
linear state cannot classify parity.
The sum of any such score over the
two matching inputs equals the sum
over the two opposite inputs, even
with this square-root encoding.

## Two frequencies return, one does not

Set e=−sign k and k=−3e/(5√2).
Let c=3/5, g=ec and ω=2/√5.
Use coordinates u=(x₁+x₂)/√2,
d=(x₁−x₂)/√2 and b=x₃.
In the linearization (u+eb)/√2
and (u−eb)/√2 have frequencies
2ω and ω. The antisymmetric mode d
does not reach the receiver linearly.
Its frequency is √2. At multiples
of T=2π/ω the symmetric velocities
return to zero, including the
contribution from the quadratic
terms of the launch.

Use time τ and angle θ=ωτ.
At first order write x=aL+O(a²).
Reuse u,d,b for the components of
L. Write A=cos(2θ), B=cos θ,
M=(s+t)/√2. Then

    u = M(A+B)/2,   b=eM(A−B)/2,
    d = (s−t) cos(√(5/2) θ)/√2.

The quadratic force
Q(L)=−G(L²)−2L ∘ (G L) has components

    Qᵤ = −(3u²+3d²+2gub)/√2−g b²
    Q_b = −3b²−g(u²+d²)/√2−2gub.

The predicted y₃′/a² at mT is the
integral from 0 to 2πm of

    [e(A−B)Qᵤ + (A+B)Q_b]/(2ω).

This follows by projecting on the two
symmetric modes, whose velocity
propagators at the return give A
and B. For equal inputs the numerator
is a cubic in A,B. Only AB² has
nonzero average. Its coefficient
is (6/5)(1+e/√2), and its integral
is mπ/2.

For opposite signs d²=2cos²(√(5/2) θ)
and u=b=0. Using h=√10,

    ∫[0,2πm] cos(jθ) cos²(hθ/2) dθ
      = h sin(2πm h) / [2(h²−j²)]

for j=1,2. Substitution gives

| Inputs | Limit of y₃′(mT)/a² |
|---|---|
| Matching | 3πm(1+e/√2)/(10ω) |
| Opposite | −(5e/12) sin(2πm√10) |

For e=1 the first pair of coefficients
is about +1.798816 and −.354962.
Their unequal magnitudes matter.
The output gives a **sign** product.
It includes a common offset as well
as a coefficient multiplying st.
The [plan](PLAN.md) records an
exploratory midpoint estimate before
the time evolution tests.

At e=−1 both coefficients are
positive at the first return,
about .308628 and .354962.
The zero threshold fails. A
calibrated level between the two
can work in the weak limit.
The opposite response stays bounded
and oscillates with m. Squaring a
pure antisymmetric input drives a
constant term and a second harmonic.
Neither frequency matches a positive
symmetric frequency in this equal-arm
star. In fact 2√2 exceeds even the
higher frequency for √2 |k|<1.
There is no resonant buildup from
this input at quadratic order.

## Finite-amplitude sign bound

Take 0<a≤10⁻⁵ and the first two
returns. Use Euclidean norms. The
exact initial displacement differs
from a(s,t,0) by at most .72a² since

    √(1+2as)−1−as = −2a²/(1+√(1+2as))².

Let l be the linear motion from
the exact launch. Up to time 14.06
including clock error, use ‖G‖=1.6
and the [609 decomposition](../609-product/)
into Q and the cubic R. As long as
‖x‖≤1.5a,

    ‖Q(x)+R(x)‖ ≤ 4.8‖x‖²+1.6‖x‖³ < 11a².

The displacement propagator for a
force has norm ≤1/ω<1.12. Thus

    ‖x−l‖ ≤ 12.32τ a²,
    ‖x−aL‖ ≤ (.72+12.32τ) a².

Since ‖L‖≤√2 these bounds improve
the initial assumption, precluding
a first exit. The velocity propagator
has norm at most one. Replacing
the force by a²Q(L) costs at most

    [14.4(.72+12.32τ)+5.4] a³

pointwise in the force, by the
quadratic difference bound and
the cubic norm. Integrate through
14.06 to get a velocity error below
18000a³. At either return the third
component of l′ vanishes. Clock
error ≤a/100 costs at most .0481a²
since ‖x″‖≤3.2·1.5a+11a²<4.81a.

All limiting magnitudes for
m=1,2 and both e exceed .30.
For example 2π(√10−3) lies between
1 and 1.025. Use sin z≥z−z³/6
on that interval and on the interval
reflected about π/2 after doubling.
The matching bound follows directly
from the formula. The combined
velocity error is below .229a².
Hence |U₃′| exceeds

    2(1−1.5a)(.30−.229)a² > a²/8.

Even this much additive error preserves
the predicted sign. For negative k
both returns classify all four
launches. Positive k still fails for
opposite inputs.

## Why perturbing the couplings hurts

Let the actual coupling be k+αa
and read at mT+βa. The first-order
frequency changes are −e√2 αa/(2ω)
and e√2 αa/ω in the fast and slow
symmetric modes respectively.
Expanding their linear velocities
adds the term

    (s+t)(mT α+2kβ)

to the displayed limit for y₃′/a².
The quadratic force integral changes
continuously. Opposite inputs suppress
this leading leakage. On matching
inputs the coupling error accumulates
with m, whereas a fixed time offset
costs the same to leading order.

## Numerical challenge

At nominal negative k the first two
returns gave correct labels at every
tested amplitude. The table gives
the minimum −st U₃′/a² over the
four signs.

| a | First | Second |
|---|---:|---:|
| .00001 | .70992 | .74356 |
| .0001 | .70992 | .74356 |
| .001 | .70992 | .74360 |
| .01 | .70980 | .74722 |
| .05 | .70544 | .82995 |
| .1 | .67601 | 1.02079 |

The second gave a larger raw margin
in all six tests. At a=10⁻⁵ the third
gave .06886 and the fourth −.67143.
Waiting longer can spoil the answer
even at weak amplitude.

Among [the challenges](controls.csv),
all failed signs were matching pairs.
Each choice |α|=1/4 broke one matching
answer at either return, and |β|=2
did so at the first. At a=.01 even
α=1/8 with both inputs negative
failed at both returns. For this
case the first-return limiting
velocity coefficient was +.04261
while the finite one was −.00835.

## Independent checks

Run `python star.py` and
`python check.py --details` with
standard Python. The Fourier-mode
calculation above is an analytical
prediction. The driver integrates the
nonlinear correction to the exact
linear launch with RK4 at 1024 and
2048 steps per period. Its maximum
relative energy drift fell from
1.53 × 10⁻⁸ to 9.52 × 10⁻¹⁰.
The replay integrates the full
normalized fields with degree-16
Taylor series at 64 and 128 steps
per period. Energy drift was below
5.34 × 10⁻¹⁵. It recomputes the
force projections separately. Scaled
refinement changes stayed below
2.81 × 10⁻¹⁰ in the replay and
differences between methods below
8.19 × 10⁻⁹. All 384 [nominal rows](tests.csv)
and 192 challenges agreed on labels.
Only the analytical bound covers a
continuous interval of errors.

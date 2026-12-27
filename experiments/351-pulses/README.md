# 351 · One pulse or two inside each mark?

**One pulse gives zero permanent turns. Two
give one permanent clockwise turn.** The difference
holds in continuous space from time 7π onward.

On a ring divided into **72 blocks**, give the wave
a push in the same 16 blocks as [171](../171-split/).
In one trial put a single pulse across each marked
block. In the other put two copies side by side,
each half as wide. This gives the same energy,
the same push averaged over each block and the
same distribution of velocities over the ring.

At time **7π**, about 21.99, the [recorded
bounds](decisions.csv) give the following tests.
Bounds here are rounded up for display.

| Pulses per mark | Turns | Energy at most | Error norm Y at most |
| ---: | ---: | ---: | ---: |
| 1 | 0 | .059726 | 1.33 × 10⁻¹⁰ |
| 2 | −1 | .802847 | 1.06 × 10⁻¹⁰ |

The [full verification](#how-to-check-the-result)
checked all the traveling cells and reproduced
the 1,010 layer records and 34,368 terminal
coefficients. The [default audit](check.py)
relies on the saved maxima and terminal polynomials.

## Why one time suffices

The arrows can change their number of turns only
by passing through zero. On this ring of length
8π, [any curve that does so](../156-persist/PLAN.md#a-radial-barrier-on-the-shorter-ring)
costs more than .939 in energy. Damping only
reduces energy. Each wave
therefore keeps its count **forever from 7π on**.
This includes the reading at time 24 in 171.

The [settling result](../170-settle/) also applies.
The specified initial velocities have two
continuous derivatives, the damping is positive,
the ring is longer than 25 and the checkpoint
energy is below .939. In the limit the first wave
points in one fixed direction everywhere.
The second makes one clockwise turn at
constant rate, with radius √(15/16). Both velocities
approach zero. The theorem leaves the final
overall orientations unspecified.

## Checking a continuous wave with a finite table

The edges of a pulse travel both ways around the
ring. As in [349](../349-diamonds/), follow those
lines to divide space and time into diamonds.
The [first program](trial.cpp) proposes a polynomial
inside each diamond by giving its values at a
specified set of points. The [second](certify.cpp)
takes only these samples and the cell labels.
It checks the shape, the initial conditions,
every shared edge and the error in the wave
equation. It includes errors between samples,
including the high frequencies created by cubing
the polynomial. The verifier uses its own setup
for all required constants and checks every
cell even if the proposed solution happens to
fit the sample points exactly.

The [proof](PLAN.md) turns these bounds into Y,
which includes errors in the arrows, their speeds
and their spatial derivatives. Everywhere the
arrow error is at most 5Y. At the last time the
test encloses each short piece of the true curve
and the line segment joining its reference
endpoints in a disk that misses zero. Straightening
the curve therefore preserves the count. The
energy test integrates the full polynomials and
allows for the error in all three components.

The two launches require 290,880 cells. The
[1,010 layer rows](layers.csv) save the maxima
and the propagation of the bounds. The [final
traces](endpoint.csv) give the coefficients
for all 288 pieces of each curve and both
derivatives, with exact polygon vertices in
the rows for mode zero. The [table definitions](PLAN.md#evidence-and-adversarial-checks)
specify the units. Divide entries with suffix
128 by 2¹²⁸.

## Why one prediction missed

Of the [ten tests](PLAN.md#predictions-and-limit-of-the-claim)
the only miss in the saved bounds is the tighter
energy target of .8 for two pulses. This can be
explained retrospectively. There is still energy
to lose before the wave reaches its limiting
twist, whose energy is 31π/128, about .761.

In fact the same bounds also give a **lower**
energy estimate at the checkpoint. Let J be the
integral average in the [last diagonal test](PLAN.md#the-common-cut-at-time-7π).
The stored rounded-up square root exceeds .2527.
Rounding costs less than 2⁻¹²⁸. Replacing the
lower estimate h₋ for the cell width by the exact
h reduces the norm by a factor no worse than
h₋/h>1−2⁻¹²⁰. This follows since only the squared
derivative terms have the factor 1/h². All
remaining errors in this norm add up to at most

    2d₁/h₋ + 9d₀ + 6Y < 10⁻⁸.

The reverse triangle inequality gives a true norm
above .2526. Thus the two-pulse energy is
at least 4π(.2526)²>.8. Improving just the upper
estimate at 7π cannot rescue that forecast.

## What starts to change first?

This is an additional calculation after scoring.
It explains an early difference without deciding
the later turn count. A narrower pulse has a
steeper slope. Write v for the real push, so
the initial velocity is i v. Let G be the spatial
mean of (v′)². For one pulse per marked block
of width h_b=π/9,

    G₁=(16/72)·27²·(40/7)/h_b².

The factor 40/7 is the integral of the squared
derivative of the unit pulse. On either half the
absolute derivative is 60s²(1−s)² with s twice
the distance to the nearer end. For a split
at fraction λ in (0,1), stretching the two
copies gives G=G₁/[λ(1−λ)]. So equal halves
**quadruple** G.

Use brackets for the mean over the ring. Let Δ
mean split minus single and γ=1/2. As time t
increases from zero at any fixed split,

    ΔE(t)        = γ·8π·ΔG t³/3 + o(t³),
    Δ⟨|u|²⟩      = −ΔG t⁴/3 + o(t⁴),
    Δ Re⟨u⟩      = ΔG t⁶/90 + o(t⁶),
    Δ Im⟨u⟩      = ΔG t⁷/4  + o(t⁷).

So the split wave first loses less energy and
its mean squared radius grows more slowly. Even
a measurement that averages the arrows over the
whole ring eventually sees this early difference.

To derive these terms put u=1+X+iZ. For the
first few orders the wave equation gives

    Z = t v − γ t²v/2 + t³(v″+γ²v)/6 + o(t³),
    X = −t⁴v²/12 + o(t⁴).

These expansions and their first time derivatives
with one order less follow from the traveling-wave
integral after multiplying by exp(γt/2). The
initial velocity is C², so integrating v over
[x−t,x+t] gives the cubic term from v″. The
real force starts with −Z², since X=O(t⁴) by
the integral equation with zero real data.
The imaginary nonlinear force starts at order
t³. Damping gives the remaining displayed terms.

All moments of v alone agree. Integration by
parts gives ⟨v v″⟩=−G. The first two differences
now follow from E′=−γ·8π⟨|u_t|²⟩ and the
expansion of the squared radius. In the mean
real equation the force is

    −2X−3X²−X³−(1+X)Z².

Subtract the two means. The leading difference
is ΔG t⁴/3. In the imaginary equation the force
is −(2X+X²+Z²)Z. The first difference comes from
the cubic via

    ⟨v²v″⟩=−2⟨v(v′)²⟩=−21G.

Indeed on each rising or falling half, replacing
s by 1−s preserves the squared slope and exchanges
the unit pulse with one minus that pulse. The
mean v weighted by the squared slope is 27/2−3.
Thus the imaginary force difference starts at
21ΔG t⁵/2. Integrating the two mean equations
twice gives the last two coefficients.

There is an important limit on this explanation.
As the split tends to an endpoint G diverges.
Yet the velocity approaches the single pulse
in mean square. A strict energy and winding
checkpoint persists under small changes in this
norm by continuous dependence. Thus even splits
with arbitrarily large G eventually give
zero turns. The early expansions need a fixed λ.

## How to check the result

Use standard Python with assertions enabled.
The quick audit needs no compiler.

    python -B experiments/351-pulses/check.py --details

For a complete rerun use `python run.py 351`.
It creates a separate build with the [mask](../160-binary/masks.csv)
and the [trial solver](../349-diamonds/solver.hpp).
In that build run `python -B check.py --replay --details`
for the independent comparison. To check the
saved tables directly instead, run the
following from an empty writable scratch folder,
replacing the path by your checkout.

    python -B /path/to/particle-numbers/experiments/351-pulses/check.py --replay --details

Both complete computations need a C++17 compiler
with signed and unsigned 128-bit integers and
arithmetic right shifts, such as GCC or Clang.
Set `CXX` to choose the compiler executable.
The [driver](pulses.py) reserves two executable
names in the working folder and removes its
binaries on exit. Each pass streams the cells
between programs, without keeping the raw stream.
Allow considerably longer than the quick audit.

The full replay uses different formulas for the
constants, integer products, endpoint integrals and
winding. It compares every saved field. It reuses
the trial solver and most verifier code. It also
checks rejection of damaged inputs, including
broken edges and shifted terminal vertices.
These checks still require review of the proof
and the implementation.

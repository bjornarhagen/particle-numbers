# 624 · How much can one exposure reveal?

**One blank receiver can recover
1,022 bits of relative signs from
one exposure.** The inputs are a
restricted train of 1,024 prepared
pulses. Every ideal word has exactly
the same initial intensity. A finite array
reads one bit per aperture after
neighboring pulses overlap. The
decoder needs no examples of the
possible words.

The price includes alignment and
about 1.68·10⁻¹⁰ absolute intensity
precision. The time windows, spatial
windows and error margins below
include motion of both fields. This
is an analytical guarantee in the
classical model.

## The launch and its costs

Use the length 96 ring with one
complex carrier v and one real
receiver C. Regard v as a vector
in a plane. Read U=C².

    □=∂tt−∂xx,     F=1−2C²−16|v|²,
    □v=F v,       □C=(1−C²−2|v|²)C.

Start both at rest, C=1 and v=f.
Use even n≥1024 cells of width
ℓ=96/n. Ideal cell j contains
one signed pulse, along the first
axis for even j and the second for
odd j. Write σⱼ=±1 and eⱼ for the
chosen unit axis. In local cell
coordinates let

    f(x)=wⱼ φⱼ(x/ℓ−j−sⱼ)/n,
    |wⱼ−σⱼ eⱼ|≤η,      |sⱼ|≤1/16.

Take η=1/500 for the main result.
The ideal launches use exact arrows,
identical shapes and zero shifts.
A common orthogonal change of frame
is immaterial. For ideal lists it
identifies exactly the independent
global flips of the two axes. Fix
the signs of cells zero and one to
choose a representative of each
of the 2^(n−2) classes. For perturbed
launches the goal is the **encoded**
class, without recovering the errors.

Each φⱼ convolves the indicator
of [1/4,3/4] with an arbitrary
smooth probability density bounded
by 64, supported in [−1/64,1/64].
For instance, smooth a uniform
density on [−1/128,1/128] by a
probability bump of radius 1/128.
The pulses are between zero and
one. Each has integral 1/2, support
within 17/64 of its cell center
before shifting, and a plateau of
width 15/32. Thus

    15/32 ≤ νⱼ=∫ φⱼ² ≤ 1/2,     ∫ |φⱼ′|² ≤ 128.

Indeed the derivative is the
difference of two disjoint translates
of the density, each of squared
integral norm at most 64.

Put a=(1+η)/n. The blank costs zero
free field energy. The total launch
energy including interaction uses
[604's positive conserved energy](../604-resolution/README.md#uniform-bound-for-arbitrary-signs)
with squared vector norms. Hence

    E=∫ (|f′|²/2+|f|²/2+4|f|⁴)
     ≤ 64(1+η)²/96+96(a²/2+4a⁴).

This is below .681 even at η=.01.
The field energy stays bounded as
n grows. Preparing n choices of
direction with pulse widths and
position tolerances of order 1/n
is a separate cost. The model gives
no device for doing it. The apparatus
also needs a calibrated intensity
baseline, start cue and spatial grid.

For the ideal lists every local
intensity derivative at launch is
identical across words. Two cells
of the same parity have disjoint
supports at distance at least
(2−34/64)ℓ. Before time 47ℓ/64
each backward cone meets at most
one pulse on each axis. Separate
flips of the axes align the data on
each cone. Finite propagation proves
exact blindness of the whole movie
up to that time, even for a different
initial receiver common to the trials.

## From a wave to a finite reading

Let D be the zero-data wave integral,
half the spacetime integral over a
backward cone, and let

    V(x,t)=[f(x−t)+f(x+t)]/2,     u=C−1.

On t≤.15 with |f|≤a≤.001,

    |v|≤1.02a,     |v−V|≤.513at²,     |u|≤1.07a²t².

To prove these, bootstrap the first
bound and |u|≤.001. Then |F|≤1.005,
so D(Fv) costs at most 1.005·1.02
times at²/2. This improves the first
bound. As

    □u=−(C+C²)u−2C|v|²,

the supremum of |u| through t is
at most (t²/2) times 2.004 times
that supremum plus 1.001·1.02²a²t².
Solving gives the last estimate and
closes the bootstrap by continuity.

Now |□u+2|V|²| is at most a²t²
times

    2.004·1.07 + 2·1.001·2.02·.513 + 2·1.07a² < 4.23.

The integral of the time square
under D is t⁴/12. From U=1+2u+u²
we obtain, with all spatial integrals
over [x−t,x+t],

    |(1−U)−(t/2)∫|f|²−|∫ f|²/4| ≤ .72a²t⁴.

Indeed 4D(|V|²) integrates the
two squared fronts and their dot
product over half the square in
left and right launch coordinates.
The Jacobian is 1/2. The first two
terms yield (t/2)∫|f|², the mixed
term yields |∫ f|²/4. This short-time
estimate will also work for unequal
pulse heights.

### A three-pulse comparison

Place a sensor at each chosen cell
center. Allow **any** nonnegative
average of U of total weight one
within ℓ/8 of the center and within
ρℓ of the nominal time 3ℓ/2. Use
ρ=1/32. The proof allows ρ≤3/64.
These radii include alignment errors
and the exposure widths together.
We assume passive sensing and no
further perturbation by the sensors.

The backward interval at each
point of this window contains the
complete pulses j−1,j,j+1 and no
others since

    1/8+ρ+1/16+17/64 ≤ 1/2.

Use cyclic indices. Put τ=t/ℓ,
Q=(ℓ/n)². Throughout this window
the normalized deficit is

    (1−U)/Q = (τ/2) Σ νᵢ |wᵢ|² + |Σ wᵢ|²/16 + R,
    |R| ≤ .72(1+η)²(3/2+ρ)⁴ℓ².

The sums use these three cells.
The squared vector sum in the
ideal geometry is 5 if σⱼ₋₁σⱼ₊₁=1
and 1 otherwise. The central vector
is perpendicular to the other two.
The sum changes by at most 3η in
norm, so its squared value changes
by at most 18η+9η².

Every pointwise bound survives
averaging. Allow a further arbitrary
absolute intensity error Q/50 per
aperture. Compare the measured
deficit to (23/18)Q. Larger means
equal signs. The two sufficient
margins in units of Q are

    M₁=23/18−3(3/2+ρ)(1+η)²/4−(1+E)/16−B−1/50,
    M₅=45(3/2−ρ)(1−η)²/64+(5−E)/16−23/18−B−1/50,

where E=18η+9η² and B is the
displayed bound on |R|. Both margins
are smallest at the smallest n.

## What can be lost?

Take the n products as edges joining
cells two apart. They form two
cycles, one on each parity. Starting
with a chosen sign on each cycle,
multiply by the products along a
path to recover every sign. This
uses O(n) work with a constant
amount of running state in path
order, besides input and output.
No enumeration of templates is
necessary. This reader processes
new words by a known rule. It does
not learn that rule or infer an
unrestricted carrier.

* One missing edge in each cycle
  leaves two paths, so n−2 binary
  readings suffice. Even an adaptive
  scheme whose only observations
  are bits needs at least n−2 in
  the worst case, by counting its
  possible transcripts.
* With e erased edges on a cycle
  there are max(1,e) components.
  Two erasures in that cycle leave
  a relative sign ambiguous. Flipping
  one component preserves the other
  recorded products. This is a limit
  on the binary decoder. Finer analog
  values could carry other information.
* With every aperture present one
  wrong bit can be detected. The
  product around a cycle must be
  positive. Two neighboring edge
  flips from changing one input
  show why an unknown single error
  cannot always be corrected.

Ten times the allowed intensity
error **does** defeat even an analog
reader confined to the given windows.
Use ideal launches with a common
shape and the same sensor weights.
Each normalized deficit changes
across words by at most 1/4+2B,
below 2/5 for the main settings.
Pointwise midranges of the two
movies can therefore be supplied
under error Q/5. The ambiguity
survives averaging or adaptive
choice of weights within the windows.

### Could another receiver improve the exponent?

For a fixed energy budget, fixed
time horizon and worst-case bounded
errors in pointwise intensity, the
n⁻⁴ scaling is sharp. Take n a
multiple of four. Use identical
ideal shapes and assign each block
of four the signs (a,b,−a,−b) with
independent a,b=±1. This gives
2^(n/2−2) classes. The primitive
P(x)=∫₀ˣ f returns to zero after
each block. Each component stays
within 48/n².

Apply [604's two cancellations](../604-resolution/README.md#why-opposite-pairs-cost-two-more-powers)
component by component. To spell out
the extension, each v component
satisfies the same scalar equation
with F=1−2|C|²−16|v|². The energy
bound on first derivatives holds
for each, and F derivatives use sums
of the same products, so the line
integral bounds still hold. The
first cancellation for each component
uses only its own primitive and
those bounds on F. In the second
cancellation, |v|² is a sum of two
squares without mixed terms. Add
the two estimates for

    D[C(vᵢ²−(fᵢ(x−t)²+fᵢ(x+t)²)/4)].

The squared fronts are common to
all sign lists, so the same final
receiver comparison gives diameter
O(n⁻⁴). The constants are uniform
over smooth receiver launches of
bounded initial free energy, even
complex receivers. Thus in this
subfamily a larger order of noise
cannot be tolerated uniformly
by changing receiver. This statement
gives scaling, without determining
the optimal constant. Changing the
equations, measuring derivatives or
increasing budget with n can fall
outside the argument.

## Checks and scale

The [80 budgets](tests.csv) give
margins after noise, rounded down
to 10⁻¹² in units Q. All primary
predictions passed. Here ρ=1/32,
η=1/500. The displayed margins
are further rounded down.

| Cells | M₁ | M₅ | Bits for raw intensity |
| ---: | ---: | ---: | ---: |
| 1,024 | .005059 | .006128 | 33 |
| 1,536 | .024465 | .025533 | 35 |
| 2,048 | .031257 | .032325 | 37 |
| 4,096 | .037806 | .038874 | 41 |
| 8,192 | .039443 | .040512 | 45 |

For example, with 1,024 cells we
have ℓ=.09375, nominal time .140625
and allowed error Q/50≈1.676·10⁻¹⁰.
The last column uses a uniform
analog-to-digital converter with
2ᵖ bins on [0,2) and midpoint
rounding error ≤2⁻ᵖ. It allows
rounding alone to spend the noise
budget. A one-bit comparator still
needs the stated absolute accuracy.
No energy or noise model for a
physical sensor is assumed.

Eleven of the 80 tested budgets
were inconclusive. For example at
n=1,024 a time radius of 3/64
loses the guarantee even at η=0.
This loss of a bound alone does
not prove ambiguity. The [42
controls](controls.csv) all agreed
with the erasure predictions on
small graphs. They test the binary
operation separately from the
minimum n in the field proof.

The [driver](aperture.py) uses the
margin and cycle formulas. The
[checker](check.py) checks the wave
constants, enumerates endpoints of
the uncertainty intervals in raw
units and tests all short sign lists
modulo the two flips. Both are exact.
The continuous bounds depend on
the derivation above.

    python run.py 624
    python -B experiments/624-aperture/check.py --details

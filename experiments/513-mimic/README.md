# 513 · Most early markers can hide a turn

**One camera can receive the same pair of
heights from counts n and n+1 at every fixed
marker from just above 0° through 88.59°.**
This also works from **90.93° through 103°**.
The degrees specify how far the wave travels
around the ring by the reference time T. The
camera uses a brightness mark F=exp(−T/2).
It sees neither time nor return number.

Use [510's camera](../510-quarter/PLAN.md#predictions-and-rule)
with continuous brightness error at most .1/N²
on each launch of count N. At each fixed mark
the example works for **all sufficiently large n**.
In particular, take any sufficiently large
Fibonacci number and its successor n+1. Their
Fibonacci labels differ. Any decision based
only on the last high peak and first low peak
can be wrong on one of those launches.

The [proof](PLAN.md) takes n≥2.5·10²³ max(1,1/τ),
where τ is the distance in radians from the
mark to the nearer of 0° and 180°. This large
floor lets us use a single [wave bound](../490-ripples/PLAN.md#which-of-the-two-peaks-stops-the-count)
even for the later marks. The construction
can change both the starting ripple and the
measurement error with count and mark. It
does not give simultaneous matches at several
marks or equality of exact peaks.

## What changes near a quarter lap?

An extra turn shifts the predicted phase by
the marker angle modulo π. We split that
shift evenly between the two starting ripples.
This puts the two peak pairs in about the same
place. To match the **spacing** of the peaks,
the slopes of the ripples at the mark should
also differ by close to .4. At a quarter lap
the phase shift is largest, leaving little
room for that slope difference.

The [construction](PLAN.md#how-to-shift-both-peaks)
works even if a phase center would fall
exactly on the mark. A common small change
keeps the high and low reports on opposite
sides. A separate adjustment of opposite
signs shares the spacing error equally between
them. This gives two explicit common reports.
The [error bound](PLAN.md#comparing-the-true-heights)
compares each with its true maximum. Constant
offsets through the peak windows, joined when
brightness is low, give continuous admissible
errors. The count floor makes the earlier peak
comparisons and the .04 and .10 gates stable.

| Marker | Allowed coefficient b in b/N² | Sufficient b at **right endpoint** |
| --- | ---: | ---: |
| (0°, 45°] | .1 | .078934539 |
| [45°, 88.59°] | .1 | .099991675 |
| 90° | .112 | .111958338 |
| [90.93°, 103°] | .1 | .024487561 |

At **90°** this adjacent-count example meets
the .125 target. It misses the extra .105
target. [514](../514-tolerance/) gives a
stronger obstruction there using counts two
apart. At .1 the quarter-lap reader of 510
still works. This experiment gives no verdict
inside (88.59°, 90°) or (90°, 90.93°). The
upper endpoint 103° keeps the peaks safely
above the upper detector gate.

## How we searched and checked

The [single sine controls](controls.csv)
pass the two tests through 50°. At 60° the
required noise is too high. At 70°, 80° and
90° the derivative is also too large. These
results and all three interval targets match
the forecasts.

For harder angles we used a numerical search
like [505](../505-overlap/). Eliminate the
first coefficient by setting U=τ/2 at one
angle. Vary the remaining coefficients by a
quasi-Newton search, penalizing violations
of slope and derivative targets on a grid.
We selected the lists and endpoints after
exploration. Their reach may improve further.
The search supplies examples only. Both checks
start from the integer lists in [mimic.py](mimic.py)
in trillionths.

### From a grid to the full interval

For the first interval use P(v)=sin v.
The scale τ/(2 sin τ) and the slope deficit
.2(1−τ cot τ) increase with τ, while F
decreases. We separate these factors on
three pieces split at .5 and .65 radians.
The largest first derivative is below .223.
Direct product bounds cover the higher ones.

For each longer list, check both signs in

    1.000001 U > τ/2,
    U[b exp(5β/4)/6.250001 − 10⁻⁷] > ±(π/4)(.2 U − τV/2).

These imply the required scale and noise
bounds. The sums of |aⱼ| jᵖ for p=0,1,2
are below 1.1, 2 and 6 respectively. Hence
the second derivatives of both differences
in β are below 5 in magnitude by the product
rule. Between nodes spaced h apart, linear
interpolation costs at most 5h²/8. The
driver uses 1024 intervals and the checker
900 for each nontrivial range.

For the four derivatives of the unit phase,
use [505's scaling proof](../505-overlap/README.md#why-testing-the-largest-scale-suffices)
with maximum scale 1.000002. It includes
the small count-dependent changes. The
two routes check angular positions on 8192
and 8000 intervals per half ring respectively.
The costs from interpolation are below
.00001 by the component curvature bounds.
The length at each node is below .24998.

### Arithmetic and replay

The driver uses 505's fixed point rotations
in units of 10⁻¹⁰⁰. [The checker](check.py)
extracts the lists without importing the
driver. It uses cosine polynomials in units
of 2⁻³⁶⁰, with

    sin(jτ)/j = sin(τ) T′ⱼ(cos τ)/j²

for the Chebyshev polynomial Tⱼ. The
[505 rounding bounds](../505-overlap/README.md#rounding-and-replay)
apply to these lists of the same length.
The additional exponentials use 160 terms
after the constant, with tail bounded by
21·3¹⁶¹/161! and accumulated floor error
under 10⁸ units. With U>.1 in all evaluated
ratios, the final guards 10⁻⁴⁵ and 10⁻⁴²
cover these errors. Both routes agreed on
the [four regions](tests.csv) and nine
controls. The first run stopped on a float
at the zero endpoint. Both scripts now use
an exact rational zero there.

Run from this folder with standard Python.
The driver writes the two CSV files. The
checker only reads them.

    python3 -B mimic.py
    python3 -B check.py --details

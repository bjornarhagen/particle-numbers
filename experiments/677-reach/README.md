# 677 · Any allowed answer from zero

**Keep the wait fixed. Keep the starting winding zero.
Allow only frequencies from −K through K. At any wait outside
integer multiples of π, every integer from −K through K is
a possible later winding.** At the excluded waits zero always
stays zero. This sharpens [674](../674-closure/).

The final number is chosen when constructing a witness.
This is a test of how much the starting number forgets.
It gives no shortcut for computing an unknown answer.

See the [short proof and worked example](proof/NOTE.md), the [Lean statement and replay](proof/) and the [separate Lean proof with matching launch observations](../../followups/shared/). Lean checks the qualitative free range. The numerical margins and the cubic estimate below are separate arguments.

## Why a larger answer is impossible

We use the free motion U(t) zʲ=exp(−ij²t) zʲ on z=exp(ix).
It keeps the same band. Multiply the final curve by zᴷ.
This adds K turns and gives a polynomial of degree at most
2K. Factor it into linear factors. Each z−r contributes one
turn if |r|<1 and none if |r|>1. A root on the circle
makes the reading undefined. Subtracting K gives the bound.
This is the polynomial [argument principle](https://ocw.mit.edu/courses/18-04-complex-variables-with-applications-spring-2018/44f1db513a6a17d655abe0b6ff7748fc_MIT18_04S18_topic11.pdf).

## Constructing every answer

Use the constant 1 for zero. For any other desired answer
σk choose 1≤k≤K and σ=±1. Let

    a = |sin t| > 0,       h = |sin(k²t)|
    η = a/(400k)
    e = 1/4 if h < 4η, 0 otherwise.

The trick is to design the final ellipse and run the
equation backwards. Prepare

    u₀(x) = 1/2 + exp(ik²t) [cos(kx) + i σ η sin(kx)]
                + e exp(it) cos x.

At the common read time the phases cancel, leaving

    u(x,t) = 1/2 + cos(kx) + e cos x + i σ η sin(kx).

Scale the imaginary coordinate by 1/η. In these coordinates
we have a unit circle traversed σk times with a horizontal
displacement at most 3/4. Shrink the displacement continuously
to zero. The radius stays at least 1/4 throughout, so the
turn count is σk. Restoring the original scale leaves at
least η/4 clearance.

### The launch has zero turns

First omit the sine from u₀ to get an even function V.
It retraces its path, giving winding zero provided it stays
away from zero. It suffices to show |V|≥2η. Restoring
the sine then costs at most η and cannot change winding.

**Usual case.** For h≥4η the repair term is absent.
V traces a line segment through 1/2 at angle k²t.
The whole line stays at distance h/2 or more from zero.

**Near a return.** For h<4η the line argument fails.
Here k≥2. The extra cosine of frequency one costs no
increase in the band.

* Where |cos x|≥1/(5k), the absolute imaginary part of V
  is at least a/(20k)−h > 16η.
* Else x is within π/(10k) of an odd multiple x₀ of π/2,
  since sin d≥2d/π up to π/2. Thus cos(kx) differs from
  the integer cos(kx₀) by less than π/10. Also cos(k²t)
  lies within h² of either +1 or −1. The real part of V
  lies within π/10+h²+1/(20k) of a half-integer. This
  leaves more than .13 clearance since h<.01. In particular
  the clearance exceeds 2η.

So every launch has winding zero, with a nonzero margin.
The same argument works with a common plane partner by
absorbing its known shift as in 674. The band above is for
the freely evolving wave with no shift.

### What failed without the extra mode?

At k=2 and t=π/2 both side frequencies have already returned.
With e=0 the proposed launch already winds σ2 times.
It cannot serve as a zero-winding witness. The same defect
occurs at every exact return k²t in π times the integers.
The added cosine keeps the launch on the correct side.
The [controls](controls.csv) compare both treatments in
32 signed cases. The uncorrected attempt failed in all 32.

## How much information was missing?

A lossless fixed-width summary of a zero-winding input that
predicts this one known future reading needs at least
⌈log₂(2K+1)⌉ bits. Precomputing and storing that answer
attains the count and moves all the work into the encoder.
This is a statement about distinguishable answers. The
appropriate summary for a future choice of partner can
be much larger, as [675](../675-masks/) demonstrates.

These are distinct waves. One specified wave always evolves
deterministically. Preparing frequency k needs spatial
resolution, with mean squared derivative at least k²/2.
In our units the unnormalized Fourier coefficients have
bounded total magnitude, at most 7/4. The field margin
can shrink with k or as t approaches a return.
For example combined input coefficient error in absolute
sum below η/16 and clock error below η/(32k²) cost
at most η/16+(7/4)η/32 < η/4 at the output. This uses
|exp(iu)−1|≤|u|. The supplied phase k²t must be set with
corresponding care. The construction has no fixed-resolution
guarantee at arbitrarily large K. Positive rescaling changes
no winding in the free equation.

## Separate check with a weak nonlinear force

The theorem above uses exact free propagation. Can even a
weak interaction destroy [675's two-sine split](../675-masks/)?
Use [208](../208-leak/)'s equation on the already combined
wave in the amplitude units of 675,

    i uₜ = −uₓₓ + g |u|²u,     0≤g≤1/500.

Write R for the sum of absolute Fourier coefficients.
The nominal start 1+i s(2 sin x+sin 2x) has R=4. Allow
a launch error of at most .01 in this sum norm, so R₀≤4.01.
The free propagator preserves the norm and convolution
bounds the cubic term by R³. The integral equation gives

    R(t) ≤ R₀ + g ∫₀ᵗ R(v)³ dv
         ≤ R₀ / √(1−2gtR₀²).

For the second inequality compare the right side of the
first with the solution of y′=g y³. Local existence in this
norm follows by contraction of the integral map on a bounded
ball for a short time. On a ball of radius M the cubic has
Lipschitz constant 3M². The bound permits continuation while
its denominator stays positive.

Up to t=π/2+1/32<1.61 the comparison solution starting at
4.01 stays below 4.25. Integrating its derivative bounds
the nonlinear correction by 4.25−4.01=.24. Add .01 launch
error and at most 6/32 for the nominal free wave's timing
change. The sum .4375 lies below the proven radius .48.
Straight interpolation therefore preserves each signed answer.
The initial winding also stays zero. This bounds the solution
of the equation directly. It does not use a simulation or
extend the full-band theorem to g>0. Normalizing u would
require rescaling g.

## Checks

The [plan](PLAN.md) specifies the times and comparators.
The [driver](reach.py) recursively encloses each arc in a
disk using a first derivative bound. Disks exclude the
origin with the stated margin, so endpoint angle increments
suffice. The [checker](check.py) advances Fourier coefficients
and tests chord distance using a second derivative bound.
Linear interpolation error on a segment of width d is at
most d² max|u″|/8. It counts signed ray crossings on the
polygon. The programs also check the cubic allowances by
rational arithmetic in two forms.

Both calculations agreed on all [136 targets](tests.csv)
and 64 controls. Of the nonzero launches 38 used the repair,
including six near returns outside the exact controls. The
mesh checks are floating-point tests. The result for all K
and all t rests on the inequalities above.

    python run.py 677
    python -B experiments/677-reach/check.py --details

[Topic guide](../../SHADOWS.md) · [Sources and methods](../../SOURCES.md#study-677)

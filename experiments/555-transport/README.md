# 555 · Make the input waves travel together

**The six extra bits per doubling in
[549](../549-mixing/) are avoidable.**
Leave its reference at rest and send both
data bands around the ring together. All
products contributing to one output now
travel in phase to leading order. This
lets us wait longer and measure a larger
signal.

The price includes setting a different
velocity for every frequency and applying
a complex scale factor at each output. We
still require precise positions and timing.
We give sufficient bounds for this scheme
and make no claim of optimality.

## The mechanism

Use [549's two lists and notation](../549-mixing/README.md#putting-the-multiplication-into-the-dynamics).
For length L≥2 the two bands start at
2L and 8L. Each ternary digit is divided
by L. With constant reference one the
launch is f. Keep [the damped equation](../540-tail/PLAN.md)
and take

    u(0)=f,    uₜ(0)=−fₓ−(f−1)/4.

Write U=exp(t/4)u, ωₙ=n/(5/2) and compare
the actual U to

    V(t)=exp(t/4) + Σₙ≠₀ fₙ exp(−iωₙt) exp(inθ).

The first term is the exact isolated
reference. The others are the free
translations of the scaled data. The two
fields U,V have identical initial values
and derivatives. In the actual equation

    Uₜₜ=Uₓₓ+F(U,t),
    F(U,t)=(17/16)U−exp(−t/2)|U|²U.

Replacing U by V in the source gives,
at output n=10L+r, 0≤r≤2L−2,

    F(V,t)ₙ=−2 Cᵣ exp(−t/4−iωₙt)/L².

As in 549 only the two input bands minus
the reference can reach this target. For
each contributing triple i+j−k=n we have
ωᵢ+ωⱼ−ωₖ=ωₙ. The factor is independent
of which digits supplied that product.
Cᵣ is the ordinary integer convolution.

Integrate the source using the free sine
kernel and remove the damping scale. The
leading answer in u at time h is
−Cᵣ Jₙ(h)/L² with

    Jₙ(h)=2 exp(−h/4) ∫₀ʰ sin(ωₙ(h−s))/ωₙ
                        · exp(−s/4−iωₙs) ds.

This factor depends only on known settings.
Take M=32L complex measurements yⱼ at
nominal angles θⱼ=2πj/M. Decode by rounding

    Dᵣ=−L² Re[meanⱼ yⱼ exp(−inθⱼ) / Jₙ(h)].

## A lower bound on the response

Write aₙ=min(h,1/ωₙ) and w=ωₙh. For
0<h≤1/32 we claim

    |Jₙ(h)| ≥ .70 h aₙ.

For w≤1, rotate the integral by w/2
and bound the real part below. The phase
factor contributes at least cos(.5),
the sine kernel at least (h−s) sin(1)
and the damping at least exp(−h/2).
Their integrated bound exceeds .70h².

For w≥1 first omit both damping factors.
In units of h/ωₙ the magnitude is

    |1 − exp(iw) sin(w)/w|.

When 1≤w≤π/2, the real part is at least
1/2 and the absolute imaginary part
sin²(w)/w is at least 2/π. For the latter
bound the derivative has the sign of
2w cos w−sin w, decreasing on this
interval, so use the endpoints. The
magnitude exceeds .80. On [π/2,π] the
real part is at least one. Beyond π it
is at least 1−1/(2π). Restoring damping
changes the normalized integral by at
most 2(1−exp(−h/2))≤h.

## Control of leakage in the continuum

The remaining proof uses the actual
integral equation. We do not truncate
frequencies. The discrete mean on the
ideal grid reads the sum of all Fourier
coefficients at indices equal to n
modulo M. The leading source F(V,t)
lies between −9L and 18L, so only n
itself contributes in that residue.

Let ‖Z‖ sum the absolute Fourier
coefficients of Z. Write [Z]ⱼ for the
corresponding sum within residue j and
[Z]∗ for the maximum over all residues
other than zero. These bounds also work
with individual indices in place of
residues. A product is bounded by the
convolution of these nonnegative sums.

### Size of the solution

Use times up to 1/32. As in [549](../549-mixing/README.md#a-uniform-bound-on-the-unmeasured-modes),
the integral equation adds the sine
kernel applied to F to the free solution.
Here that solution translates the data
and has reference 1+t/4. The ball ‖U‖≤3.1
is invariant and contractive. Indeed on
this ball ‖F‖<34 and F is Lipschitz with
constant below 30. Use

    3+t/4+17t² < 3.1,    15t² < 1.

For the ideal launch [U]₀≤1+t/4+17t²<1.03.
Also [U]∗≤1.01/L. To verify the latter,
suppose it holds up to time t. For a
nonzero residue, at least one of the
three factors in the cubic must be in
a nonzero residue. Split according to
the first such factor. Sum the other
two indices freely, keeping any earlier
ones in residue zero. This gives

    [F(U,t)]∗ ≤ (17/16 + 3.1² + 1.03·3.1 + 1.03²) 1.01/L < 16/L.

The sine kernel now gives [U]∗≤(1+8t²)/L
strictly below the claimed bound, closing
the estimate by continuity. The same
bounds hold for individual nonzero modes
by the identical argument. V satisfies
the bounds on U directly.

### Difference from the translated input

Put Z=U−V. The source for V itself is
just the constant exp(t/4)/16 in the
free wave equation. Thus ‖Z‖≤18t².
At either residue ±n, every frequency
has absolute value at least n≥10L. Hence

    max([Z]ₙ,[Z]₋ₙ) ≤ min(8t²/L, 4t/L²).

Indeed integrate 16/L with kernel bounded
by the elapsed time or by (5/2)/(10L).

There is a second useful bound on ‖Z‖.
For individual modes 1≤|j|<L the estimate
16/L on the source and kernel bound
(5/2)/|j| give in total 80Ht/L with
H=Σ 1/j for j=1,…,L−1. For |j|≥L use
‖F‖<34 and kernel bound (5/2)/L to get
85t/L. At the actual zero mode the
cubic triples containing a nonzero
index cost at most

    (3.1²+1.03·3.1+1.03²) 1.01/L < 15/L.

Subtract the scalar reference equation.
The terms depending on U₀ alone have
Lipschitz constant below 5 there, so
the maximum zero-mode error up to t is
at most (15t²/(2L))/(1−5t²/2)<8t²/L
for positive t. Adding gives

    ‖Z‖ ≤ 86(1+H)t/L.

### Output source error

Expand the difference of the cubics
as three products with one factor Z or
its conjugate. If both other factors
are in residue zero, we use the bound
on Z at n or −n above. If at least one
other factor is in a
nonzero residue we bound their joint
contribution at any fixed residue by
1.01(3.1+1.03)/L, using the same
first-nonzero split. Consequently

    [F(U,t)−F(V,t)]ₙ
      ≤ (17/16+3·1.03²) max([Z]ₙ,[Z]₋ₙ)
        + 3·1.01(3.1+1.03) ‖Z‖/L
      ≤ min(260t²/L, 1110(1+H)t/L²).

This deals also with arbitrarily high
modes generated later by the cubic.

## Two waits that work at every length

Set

    h₁=1/(24√L),    h₂=1/(4096(1+H)),
    a=min(h,5/(24L)),    G=ha/L².

Allow a common timing error |t−h|≤a/(128L).
Then t≤βh with β=1.004 and t<1/32 for
either h. The sine kernel at the target
residue is bounded by βaₙ. Integrate
the two source bounds separately. After
dividing by |Jₙ(h)|/L², the error at
the first wait is at most

    260 β⁴ L h₁²/(3·.70) < .22.

At the second wait it is at most

    1110 β³ (1+H) h₂/(2·.70) < .20.

The leading term uses Jₙ(t) instead of
Jₙ(h). For intermediate times z,
|Jₙ′(z)|≤2z+z²/4≤2.02h by differentiating
the integral. With |Cᵣ|≤L and a≤aₙ the
resulting error is at most 2.02/(128·.70),
below .023.

The response per unit Cᵣ is at least
.70G. Include three more errors.

* Combined initial error in the Fourier
  norms of u,uₜ at most G/32. The same
  ball still holds. The change in U at
  any site up to time t costs at most
  (1+t/4)G/(32(1−15t²)) < 1.05G/32.
* Angle error at most G/(1024L) per
  site. Translating the ideal solution
  through δ changes its free part by
  at most 27L|δ| in norm. The contraction
  bound increases this to at most
  27L|δ|/(1−15t²)<28L|δ| for δ≠0.
  Compare with the perturbed solution
  at the moved positions.
* Further complex error at most G/16
  at each reading.

Altogether the error, even before taking
the real part, is bounded by

    .22 + .023 + (1.05/32+28/1024+1/16)/.70 < .45.

If Jₙ carries additional relative complex
error bounded by b=1/(64L), division by
the perturbed factor gives an error at
most (.45+bL)/(1−b)<.5. Thus the reader
still rounds to the right integer.

### Large lengths

The second delay is useful well beyond
the numerical tests. For L≥2²⁴,

    4096(1+H) ≤ 4096(2+log L) ≤ 24√L,

using the natural log and monotonicity of
√L/(2+log L). Thus h₂≥h₁≥5/(24L) there.
At that delay the complex readout budget
is

    G/16 = 5 / (24·16·4096 L³ (1+H)).

Since log L≤H≤1+log L, this is of order
1/(L³ log L). The first delay alone gives
order L^(−7/2) for L≥25. Both statements
are sufficient budgets for this design.

## What the numerical controls rule out

All 48 [trials](tests.csv) at h₁ decoded
correctly. The largest observed error
was .103 to three decimals, or .110 with
the extra calibration perturbations. Here
we varied timing, preparation, readout
and positions together using the specified
signs. These cases sample only a small
part of the error set in the proof.

The [controls](controls.csv) separate what
the velocity, delay and calibration do.
For L=128 and two lists of ones, the
correct middle entry is 128. The old
reader divides by the square of the delay.

| Launch | Delay | Reader | Middle | Wrong out of 255 |
| --- | --- | --- | ---: | ---: |
| 549 | 549 | Old | 128.000 | 0 |
| 549 | h₁ | Old | 65.144 | 254 |
| 549 | h₁ | New | 74.745 | 253 |
| Moving | h₁ | Old | 54.075 | 254 |
| Moving | h₁ | New | 127.997 | 0 |
| Moving | h₁ | J multiplied by 1.01 | 126.730 | 155 |

The old launch contains both directions
of free travel. With both signs present,
even triples reaching the same frequency
can have different time dependence.

Keep just the first half of the ones in
one list and the last half in the other.
Swap the two lists. The convolution must
be identical, including a middle answer
of 64. At h₁ the old launch and reader
gave 32.126 and 33.019. To make the first
round to 64 a multiplier must be at least
1.97657. To make the second round to 64
it must be below 1.95345. The new launch
and reader gave 63.999 in both orders.
This numerical counterexample tests a
common real rescaling of that one score.
It leaves more general decoding open.

## Where precision and work go

If the entire sensor budget goes to nearest
rounding in two real coordinates, the
smallest sufficient fractional bit count
is ceil(log₂(8√2/G)). The [pulse control](PLAN.md#disentangle-the-changes)
should return a one at the first index.

| L | Bits in 549 | Bits here at h₁ | First at 24 bits | First at sufficient bits |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 23 | 16 | 1 | 1 |
| 8 | 35 | 22 | 1 | 1 |
| 32 | 47 | 28 | 1 | 1 |
| 128 | 59 | 35 | 8 | 1 |

At L=128 we used 4,096 complex samples.
Reading them at 35 fractional bits with
three additional bits including sign
costs 311,296 bits. More generally the
reader still takes a transform of 32L
samples. An ordinary digital convolution
can use length 2L transforms. The change
in precision offers no demonstrated
advantage over the digital algorithm.

* **Preparation.** The largest possible
  pointwise velocity now grows linearly
  with L. For positive inputs the imaginary
  parts add at zero angle, and the general
  Fourier bound is 10.8L+.5. The combined
  absolute launch tolerance is G/32.
  Allocating it evenly to 4L+2 complex
  coefficients costs order G/L accuracy
  in each, even when a velocity coefficient
  is of order one.
* **Geometry and time.** Our allowed angle
  error is G/(1024L), which at h₂ above
  2²⁴ scales as 1/(L⁴ log L). The absolute
  clock error then scales as L⁻². We have
  not traded away the need for a phase
  reference or precise waveform control.
* **Computation.** One can also budget
  finite precision for the projection.
  Each measured complex value has magnitude
  below four. Rounding both components of
  each phase weight at step ≤G/512 adds
  less than G/128 to the mean error with
  exact integer products and accumulation.
  Keeping the two input fractional widths
  added together plus ceil(log₂ M)+5
  integer bits suffices for that sum.
  There are just M distinct grid phases
  to compute or tabulate. The extra
  numerator error costs at most 1/(128·.70)
  in the .45 bound. Even including the
  stated relative error in J the total
  remains below .5. A final exact rational
  comparison can round the result. Calibration
  constants and phase weights must still
  be generated accurately.

## Numerical verification

The [driver](transport.py) subtracts the
known free motion in U and solves for
the residual with Fourier collocation on
64L sites. Refining RK4 from 32 to 64
steps changed the smooth scores by less
than .000028. The [checker](check.py)
uses the original damped equation and
expands in normalized time on 128L sites.
Its degree 32 and 40 scores changed by
less than 5·10⁻¹⁶. The driver integrates
the exponentials in J in closed form.
The checker expands the integral in powers
of h. Both materialize raw samples in the
rounding controls. The decoded integers
there were stable on refinement and all
96 rows agreed to the last displayed unit.
This is numerical evidence for the listed
examples. The second delay h₂ is supported
by the analytical argument alone.

    python run.py 555
    python -B experiments/555-transport/check.py --details

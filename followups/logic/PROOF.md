# Proof of the wire guarantee

This proof concerns the synchronous mathematical model in
[the report](README.md). It separates the wave evolution
from the driven receiver and its wiring. Code paths and
failure tests appear in the report. All clocks and masks
are fixed independently of the data.

## 1. What enters the receiver

Take N=256. The two inputs are circular arrays of nonzero
complex numbers. The winding of a polygon through the samples
is the sum of its shortest directed phase steps, in turns.
Require degree x or y in {0,1} and every step at most .49
turn in absolute value. This describes the **samples**.
It implies nothing about unresolved behavior of an unknown
field between them.

A fixed ramp r multiplies node j by exp(2πi rj/N). An input
ramp of ±1 therefore adds exactly ±1 to degree since
.49+1/256 < .5. Normalize the two arrays to unit directions
pointwise and multiply them as an outer product, one per
axis of the periodic square. Every row in the first direction
is a rotated copy of the first array. Every column in the
second direction is a rotated copy of the second. Call their
post-ramp degrees a,b.

At a site take the direction as u in [0,1) turns. On either
positive edge let v be the raw difference of these fractions,
c=−round(v), p=v+c. Reject an antipodal tie. Then p is the
shortest step. Since the raw differences telescope, c and p
have the same sum over a period. Neither sensor sums a row.
The two-channel current G starts at N c for the cut sensor,
or N p for the step sensor. Its spatial mean is (a,b).
Memory R starts at zero.

## 2. Fixed update and error budget

Use L with weight 1/2 at the site and 1/8 on each of four
periodic neighbors. At every tick use the same assignment

    Gnew = L G
    Rnew = L R + Gnew/M

with M=16384. Consequently Gₙ=LⁿG₀ and Rₙ=(n/M)Gₙ by
induction. Full steps depend only on their own coordinate,
so L then reduces exactly to the three weights 1/8, 6/8,
1/8 along that coordinate. The same reduction need not
hold for cuts.

The eigenvalues on Fourier modes (j,k) are

    1 − [sin²(πj/N)+sin²(πk/N)]/2.

They are nonnegative. Apart from the constant mode their
maximum is 1−γ, with γ=sin²(π/N)/2. A channel has Euclidean
norm ≤N² at launch. Orthogonal projection away from its mean
does not increase the norm. Each site thus differs from its
component of (a,b) by at most N² exp(−γn). At n≥524288
this is below 4.71·10⁻¹³. The corresponding memory error
is below 1.51·10⁻¹¹, since n exp(−γn) is already decreasing.

At one fixed junction write α=2πRₓ, β=2πRᵧ, B=32 and D=B⁻².
The complex sample is

    Z = D − (2−cos α−cos β) + i (Gₓ sin α+Gᵧ sin β)/B.

The ring holds M consecutive samples in increasing time order
beginning at the common first tick. It can be filled by a
shift register. The older contents are overwritten. For
component error e in G and f in R the complex output error
is at most 4πf + 2e/B + 4πf for |a|,|b|≤B. Settling alone
thus costs less than 4·10⁻¹⁰. This is an exact arithmetic
estimate. Extra errors need their own budget.

The simulation in [gates.py](gates.py) propagates the
sensed grid by these eigenvalues. Its mode omission threshold
is 10⁻²⁴ at the starting tick, independent of input. The
omitted current at a site is at most N²·10⁻²⁴ in exact
arithmetic by the same norm bound. Multiplication by n/M
bounds the memory omission. The much larger early-time
transients are included when testing a shorter wait. The
literal programs do not project onto modes.

## 3. Why a ring gives the right answer

For all the guaranteed gates here |a|,|b|≤2. The ideal
uniform contact as a function of θ=2πn/M is

    Z(θ) = D−H + i J
    H = Σ (1−cos(kθ)),       J = Σ k sin(kθ)/B

with two terms k=a,b, counting duplicates. The terms are
unchanged by reversing a sign. With both zero the contact
is the constant D. Otherwise the positive real crossings
occur exactly at simultaneous returns kθ=0 modulo 2π.
Indeed H<D requires each active cosine to be close to +1.
If both 1 and 2 are present, sin(2θ)=2 sin θ cos θ
has the same sign as sin θ there. Thus J can vanish
there only at a simultaneous return. Its derivative there
is (a²+b²)/B>0. Count these upward crossings. The result
is one when an absolute frequency is 1, two when the
nonzero absolute frequencies are all 2. This is precisely
gcd(|a|,|b|) with the additional convention gcd(0,0)=0.

We need a guarantee for the **sampled** curve too. First
|Z|≥D. This holds directly for H≥2D. Otherwise the sine
terms have the same sign when nonzero, as above. Thus

    J² ≥ D Σ sin²(kθ) ≥ D(2H−H²)
    |Z|² ≥ (D−H)² + D(2H−H²) ≥ D².

Here sin²(kθ)=2h−h² for h=1−cos(kθ). The same inequalities
include constant terms and repeated frequencies.

## 4. Direct transfer and closure

The following bound allows any starting angle and a complex
error of magnitude ≤D/8 at **each** retained sample including
settling error. A fixed output ramp is applied to both ideal
and perturbed samples, so it preserves the magnitude of
their difference. We handle it after bounding the raw steps.

Take consecutive samples spaced by δ≤2π/256, including the
last edge back to the first. The ideal second derivative
has magnitude at most a²+b²≤8 because each term contributes
a vector with length at most k². Linear interpolation differs
from a twice differentiable curve by at most sup|Z″| δ²/8.
This follows by integrating the second derivative against the
linear interpolation error kernel, whose absolute integral
is u(δ−u)/2 for position u within the edge. Linear interpolation
of sample errors costs another D/8. Hence the perturbed
chord and the straight deformation from the ideal arc
stay at radius

    r ≥ 7D/8 − δ² > .000252.

This proves equal degree. We also need a step bound because
downstream ramps can cause wrapping. Use the worst spacing
δ₀=2π/256 in the following estimates.

* If H≥2D at both endpoints, both noisy samples are in
  the left half-plane. Cauchy–Schwarz gives |J|≤√(16DH).
  The ratio of absolute imaginary part to absolute real
  part is at most (√(16DH)+D/8)/(H−D−D/8), largest at
  H=2D. Thus the two arguments differ along the short
  route by less than .453 turn.
* Otherwise at one endpoint H≤2D. There |H′|≤√(16H)
  and |J′|≤8/B, so |Z′|≤√(32D+(8/B)²). The noisy chord
  length is at most

      ℓ = δ₀√(32D+(8/B)²)+4δ₀²+D/4 < .010169.

  A straight segment of length ℓ staying at least r from
  zero subtends at most 2 arctan(ℓ/(2r)). For a perpendicular
  foot inside the segment this follows by concavity of
  arctangent on the positive axis. For a foot outside,
  the angle is at most arctan(ℓ/r), also sufficient.
  The bound here is less than .485 turn.

A fixed output ramp of −1 therefore reduces the degree by
exactly one, with step below .485+1/256<.49. The proof
applies at full ring size M and to any of the 64 choices
of every 64th sample. It also works without the ramp.
Consequently the guaranteed outputs below are valid inputs
to another gate. No intermediate counting or reconstruction
is needed.

| Gate | a | b | Output ramp | Result |
| --- | --- | --- | --- | --- |
| NAND | x−1 | y−1 | 0 | 1−xy |
| NOT | x−1 | 0 | 0 | 1−x |
| OR | x | y | 0 | max(x,y) |
| AND | x+1 | y+1 | −1 | xy |
| Source XOR | −1,2,−2,1 respectively | 2 | −1 | 0,1,1,0 |

The last row requires the distinct source calculation in
section 6. All other rows accept arbitrary wires in section 1.
By induction a finite acyclic network of these wire gates
works with exact copies, synchronized stages, fresh or reset
receivers and the stated total per-stage contact error.
A new stage can tolerate different errors from the last.
An arbitrary phase error at an **input** is a different
matter. For example .002 turns per vertex preserves the
pre-ramp degree and avoids aliasing even after the input
ramp, since .49+.004+1/256<.5. A uniform absolute error on
arbitrarily small input amplitudes has no such guarantee.

### How much can NAND be coarsened?

For NAND a nonconstant ideal contact is an ellipse

    D−c+c cos θ + i (c/B) sin θ,       c=1 or 2.

After an invertible affine rescaling, counting turns about
zero becomes enclosing the point (1−D/c,0) in a regular
polygon on the unit circle. The worst offset places the
normal of an edge along the positive horizontal axis.
For all offsets and c=1,2 the exact requirement is
cos(π/n)>1−D/2. Equality would put the origin on an
edge. The cutoff is n>100.526…, so 101 uniform points
suffice and 100 do not. For divisors of M, 128 is the
first safe size by this **ideal degree** test. This
does not replace the 256-site noisy interface proof.

## 5. What the single product cannot do by winding alone

Suppose the only access to the original product at π/2
is through its degree w. Consider circuits with fixed
integer constants, adding degrees (resolved pointwise
products), sign reversal and the settled receiver operation
on degrees. The output parity of each stage is a function
of its input parities. Addition becomes XOR modulo 2,
negation leaves parity alone, and gcd is odd precisely
when either argument is odd. This includes the zero pair.

Consequently two initial degrees of equal parity always
have equal final parity. For the original product ++ and
−− give −1 and +1. NAND would require 1 and 0. AND would
require 0 and 1. Neither can be obtained in this restricted
circuit, nor can the circuit recover one original sign.
This proof does **not** cover inspecting the original phases,
applying another shape-dependent evolution, new detectors,
or taking the signs on separate ports.

There is a related sampling trap. Putting two arbitrary
wire directions on the same axis multiplies them and adds
their phase steps only modulo one. If there is no wrap,
a two-turn partner and output ramp −1 give

    gcd(x+y,2)−1 = XNOR(x,y).

Adding one input turn changes XNOR to XOR in this formula.
But give each wire a first step of .4 turn and distribute
its remaining degree evenly over the other 255 steps. Each
input is valid. The product loses one turn on the first
edge even with the extra +1 ramp. All remaining steps stay
small. The corrected shortcut now gives XNOR. In the
two-axis NAND construction the two big steps never add on
a single edge.

## 6. Independent source checks

The two input factors in [the report](README.md) are called
Aₛ and Bₕ. Here x is the marked angle in radians and
φ has cosine 4/5 and sine 3/5. The two sign ports have
independent inputs. The special launch is the product
Aₛ Bₕ. All of these start nonzero at degree zero.
Each factor has real part 1 and sign-independent magnitude.

For the eleven-mode product, [check.py](check.py) multiplies
the two complex coefficient lists in integer units and
checks all 11 indexed squares and all 21 nonperiodic
autocorrelations, including their complex parts. The
numbers fit exactly in the significand of binary64.
Negating only the lowest coefficient preserves the squares
and fails the lags. These checks apply to the original
special launch. Separate input conversion is a new operation.

The free multiplier exp(−ij²π/2) is 1 on even j and −i
on odd j. For the product put

    l = 3s cos x,     m = 8s cos(2x+φ),     n = 6h cos(3x+φ).

Then the evolved product equals

    1−ln+l+n + i(m+mn).

An independent route uses half the sum of antipodal
samples minus i times half their difference. All three
computations agree, including explicit coefficient
propagation. As a direct source of **separate** wire
inputs, the additional common mask is

    E(x) = 1 + (7/8) sin x − i cos x.

Its real part is at least 1/8. Multiply either Aₛ or Bₕ
by E, then evolve that product to π/2. For Bₕ the answer
can be read by hand. With n as above and r=7/8, it is

    (1+n) + (n−1) cos x + i r (n−1) sin x.

The imaginary part vanishes for n=1, giving real part 2,
or at 0 and π, giving 2n(0) and 2. The only negative-ray
crossing occurs at zero when h=−1. Its imaginary derivative
is negative, so it contributes +1. Any r in (0,1) works
for this port. For Aₛ the coefficient matters.

### Exact arithmetic and transfer to 256 points

[certify.py](certify.py) constructs the real and imaginary
integer coefficient lists for the three product types by
convolution and the exact odd-mode phase. For the mask
parameter k/16 its coefficients at −1,0,+1 in units
1/32 are i(k−16), 32, −i(16+k). Let V₁ and V₂ bound
the sums of mode magnitudes weighted by |j| and j².
These control the first two spatial derivatives, with
V₂ also bounding the time derivative. Integer square
roots rounded up give conservative sums.

In each quadrant evaluate the polynomial at

    z = i^quadrant (d+ij)/(d−ij),      j=0,…,d,      d=16384.

The angular speed per index is at most 2/d. The exact
modulus at each left endpoint must exceed the reported
floor by more than 2V₁/d. Thus its full arc and chord
fit into a disk missing the origin with at least that
floor. The polygon has the same winding. The program counts
oriented real-ray crossings by integer comparisons. A common
positive denominator does not change the tests. These are
continuous results, independent of the FFT or root solver.

| Product | Degree for signs in report order | Floor | V₁ | V₂ |
| --- | --- | ---: | ---: | ---: |
| Aₛ Bₕ | −1,+2,−2,+1 | .40 | 230 | 900 |
| E Aₛ | 0,1 | .25 | 55 | 215 |
| E Bₕ | 0,1 | .25 | 55 | 215 |
| Weaker E with r=1/2, Aₛ | 0,0 | .13 | 55 | 215 |
| Weaker E with r=1/2, Bₕ | 0,1 | .13 | 55 | 215 |

For δ=2π/256, replacing the continuous field by straight
chords costs at most V₂ δ²/8. Thus the product chords stay
more than .332 from zero, the primary converter chords
more than .233. Use ℓ≤V₁ δ in the same segment-angle
bound as section 4. Steps are below .463 and .40 turns,
respectively. These bounds hold for every grid origin.
There is ample room for a free wait error of 10⁻⁴. It
moves the product by at most .09 and the converters by
at most .0215. With the same derivative bounds the
resulting steps are still below .49 and the degrees persist.

### Dependence on the receiver and hardware

The proof uses exact arithmetic except for specified sample
errors. Uniform stale memory is not erased by averaging.
It adds a phase offset unless it is a whole number of turns.
Uniform current bias is carried into memory and multiplied
by elapsed time divided by M. Reset, gain, coupling,
normalization and angular resolution are real requirements
of the mathematical interface. No claim here bounds the
physical energy, provides a passive reset, or builds an
autonomous apparatus.

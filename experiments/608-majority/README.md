# 608 · Three waves vote and a fourth receives the result

**At one time all three intensities
give the majority vote. The dissenting
vote is still visible in the velocities.**
A fourth wave permanently linked to
just one of them can receive either
that site's original vote or the
majority. Which it shows depends on
when we look.

These statements hold with explicit
tolerances in the nonlinear model.
They require a designed coupling,
prepared inputs and a timed intensity
comparison. The dynamics supplies no
latch or reset. For related work in
physical devices see [Talmelli et al.
on spin-wave majority logic](https://arxiv.org/abs/1908.02546).
Here we study the equations of
the [596 triangle](../596-rhythm/).

## Encoding and cost

On a periodic line of length L take
real fields y, with the fourth
initially at 1. Write Uᵢ=1−yᵢ² and
take G with diagonal 1, off-diagonal
−k among the first three and −ℓ
between 1 and 4. Other entries vanish.
Use k=3/22 and **constant** ℓ.

    yᵢ,tt − yᵢ,ss = yᵢ (G U)ᵢ,
    E = ∫ (|y_t|²/2 + |y_s|²/2 + Uᵀ G U/4) ds.

At ℓ=0 the fourth wave decouples.
Call this matrix G₀. Its eigenvalues
are 8/11 for the first three moving
together, 25/22 twice for differences
between them and 1 for the fourth.
G differs by −ℓJ with J exchanging
components 1 and 4 and zero elsewhere.
Thus G stays positive even for the
largest test load .1. The conserved
energy controls gradients and fourth
powers as in [596](../596-rhythm/README.md#what-energy-can-protect),
giving continuation for smooth data.

Start at rest with yᵢ=1+a sᵢ for
the first three, sᵢ=±1. The bits use
the two sides of **the same** well,
read by the sign of yᵢ²−1. With
z=(s₁,s₂,s₃,0) and powers taken
componentwise, launch costs

    E = L a² (2z+a z²)ᵀ G (2z+a z²)/4.

This counts ideal uniform field energy.
Input control, timing and detection
are extra. No switching work is added
after launch. Spatial errors below
have bounded amplitude but can carry
large gradient energy.

## Why all three agree

Set y=1+a x. At zero load in the
linear limit the uniform solution is

    m = (s₁+s₂+s₃)/3,
    ω₀ = 4/√11,    ω₁ = 5/√11,
    xᵢ⁰(t) = m cos(ω₀t) + (sᵢ−m) cos(ω₁t),
    x₄⁰(t) = 0.

At T=π√11/2 the mean has completed
one cycle and differences have completed
one and a quarter. At the four sample
times this gives

| Time | Position xᵢ⁰ | Velocity |
| --- | --- | --- |
| T | m | −ω₁(sᵢ−m) |
| 2T | 2m−sᵢ | 0 |
| 3T | m | ω₁(sᵢ−m) |
| 4T | sᵢ | 0 |

Two votes for + and one for − give
three pluses at T, two minuses and
one plus at 2T, three pluses at 3T,
then the original votes. For either
split, all three signs at 2T oppose
the original sign at each site.
Unanimous votes keep their signs at
these four times. Every tabulated
position has magnitude at least 1/3.

Reading any one intensity at T thus
corrects one bad vote in a repeated
bit. Fixing s₃=−1 gives AND on the
other two. Fixing s₃=+1 gives OR.
The threshold at intensity one
implements the binary decision.

### Finite amplitude

Hereafter use a=.001, with ℓ either
0 or .001. The exact scaled equation is

    x_tt − x_ss + 2G₀ x = F(x) = 2ℓJx + N(x),
    N(x) = −a G x² − 2a diag(x) G x − a² diag(x) G x².

Use Euclidean norms. On |x|≤2,
‖G‖≤1.138, so

    |N| ≤ 1.138(12a+8a²) < .0137,
    |F| < .018.

For uniform inputs the impulse response
of the linear part has norm ≤1/ω₀<1/1.2
by orthogonal diagonalization. Its
derivative has norm at most one. With
ℓ=0 the deviation from x⁰ stays below
.0137·21/1.2 < .24 up to 4T<21. This
closes the assumed bound, since
|x⁰|≤√3 and √3+.24<2, precluding a
first exit. Also yᵢ²−1=a xᵢ(2+a xᵢ)
has the sign of xᵢ. Hence all four
sign predictions hold. At T the
velocity error is below .0137T<.072.
For a split vote the one dissenting
site has speed near 4ω₁/3, twice the
other two speeds near 2ω₁/3.

With either load, through time 6.5
the same argument gives

    |x(t)−x⁰(t)| ≤ .018 t/1.2 = .015 t.

This includes the fourth wave's effect
on the first. Again √3+.015·6.5<2.

### Spatial errors, all three sites

Allow smooth initial y and y_t
errors up to 1.5·10⁻⁶ each at every
point in each field, including the
fourth. In scaled variables the two
vector errors have norm ≤.003 each.
On the same ball the Lipschitz constant
of F is below .017. Indeed its
Jacobian is

    2ℓJ − a diag(G(2x+a x²))
      − 2 [diag(1+a x) G diag(1+a x) − G].

The maximum absolute row sum of G
is below 1.274. The Jacobian norm is
at most 2ℓ+(1.274+2·1.138)(4a+4a²).

Use the spatial supremum of the
Euclidean vector norm. In a linear
eigenmode of frequency ω the response
to initial velocity f is

    S(t)f(s) = ½ ∫_{−t}^t J₀(ω√(t²−r²)) f(s+r) dr

with periodic extension. To verify
this kernel expand [J₀ in powers](https://dlmf.nist.gov/10.2#E2)
of t²−r². The jth coefficient is
(−ω²/4)ʲ/(j!)². Applying ∂tt−∂rr
to the jth power gives 4j² times
the preceding power. Inside the
cone this cancels the mass term.
On the two characteristics the kernel
is constant, so the moving boundary
terms cancel under the same wave
operator. At t=0 the integral vanishes
and its derivative is f. The response
to initial position is ∂t S.

The real [Bessel integral](https://dlmf.nist.gov/10.9#E1)
gives |J₀|,|J₀′|≤1. The full matrix
kernel is orthogonally diagonal at
each displacement, with ω<1.51.
Thus ‖S(t)‖≤t and
‖∂t S(t)‖≤1+π·1.51 t/2.
The latter includes endpoints and
uses ∫_{−t}^t t/√(t²−r²) dr=πt.

Let M be the maximum position
difference from the homogeneous
solution through h≤5.3. Duhamel's
formula gives

    M ≤ .003(1+π·1.51 h/2+h) + .017 h² M/2.

The right side is below .1 when
M=.1. Thus M stays below .1, and
√3+.015·5.3+.1<2 keeps both solutions
in the ball. For |t−T|≤.05 the
ideal linear position differs from
m by at most

    (1.21·.05)²/2 + (4/3)·1.51·.05 < .103.

Subtract .103+.015·5.3+.1 from 1/3.
The remainder exceeds .05. This
proves the majority sign on each of
the first three fields **everywhere**
even with absolute intensity error
.00008, since a·.05·(2−2a)>.00008.

## A fourth wave hears two answers

Use ℓ=.001 and homogeneous launches.
Write D=x₄, driven by just one site
according to

    D″ + 2D = 2ℓ x₁ + N₄.

On |D|≤.03, |x|≤2 bound the nonlinear
term by

    3a D² + a²|D|³ + ℓa(4+4|D|+4a|D|) < 7·10⁻⁶.

With D initially blank at rest the
forced response has speed below
6.5·.004007 < .0261 through t=6.5.
The position bound .0261/√2 < .03
closes the estimate. Drive instead
with 2ℓ x₁⁰ alone to get

    D₀(t)/ℓ = P(t) m + Q(t) (s₁−m),
    P = (11/3) (cos(ω₀t)−cos(√2 t)),
    Q = (22/3) (cos(√2 t)−cos(ω₁t)).

Indeed each zero-start forced solution
for cos(ωt) uses the difference of
cosines divided by 2−ω². Integrating
the difference of the two drives,

    |D−D₀|/ℓ ≤ (.015 t²+.007 t)/√2 < .49.

* At T, cos(√2 T) lies between .4 and
  .55. Hence 1.65<P<2.2 and Q>2.93.
  All three cases give s₁ D₀/ℓ>1.65.
  For a unanimous vote use P. For
  agreement in a split use (P+2Q)/3.
  Even for dissent (4Q−P)/3 suffices.
* At T*=6π/(ω₁+√2), between 6.44
  and 6.46, Q vanishes by the cosine
  identity. Now cos(√2 T*)<−.94
  and cos(ω₀ T*)>.04. This gives
  |D₀|/ℓ>1.19 with the majority sign.

An additional time error of .01 costs
at most .261 in D/ℓ. Both signs survive
with margin above 1.19−.49−.261=.439.
Hence the fourth intensity can have
absolute error 5·10⁻⁷. For input
(−,+,+) it gives a minus at T and a
plus at T* under these tolerances.
This compares two passive readings,
with no extra forcing by the reader.

The larger spatial tolerance above
was for sites 1–3. A direct extension
for D is possible with **smaller**
spatial errors. Take 10⁻⁹ per field
in both y and y_t. Replace .003 by
2·10⁻⁶ and h by 6.5 in the M bound.
At M=.00008 the right side is smaller
than M. Since .00008/ℓ=.08, even
the remaining margin .359 in D/ℓ
gives an intensity gap larger than
5·10⁻⁷.

## What the gate lacks

The split and unanimous readings
have different amplitudes. After a
split the outputs have large, unequal
velocities on the scale a. A direct
connection to another such triangle
would change the dynamics and would
start from different inputs than
assumed here. The small load works
by phase cancellation in a separate
oscillator. Its output scales like aℓ
and comes without gain, regeneration
or fan-out guarantees.

In the finite-dimensional homogeneous
system [Liouville's theorem](https://people.tamu.edu/~abanov/courses/P302/2021_Fall/LectureNotes.pdf#page=141)
preserves phase volume. The divergence
vanishes since ẏ=p is independent
of position and ṗ independent of p.
No open set can be compressed into
arbitrarily small phase volume by
letting the dynamics run. Position
agreement at selected times is fully
compatible with reversibility.

## Numerical attempts to break it

For (−,+,+), a=.001 and ℓ=.001
the scaled fourth position moved from
−.0039173520 at T to +.0012573648 at
T*. At T* site one itself was at
+1.29607 in scaled coordinates, while
sites two and three were near −.61267.
The fourth site's answer differed from
the instantaneous majority. This is
a record of earlier motion.

All eight sign triples passed all
scheduled tests at all sampled loads
for a=.001,.01,.05,.10 and in the
linear limit. At a=.25 the counts
of passing triples fell sharply.

| Test at a=.25 | Number of triples passing |
| --- | --- |
| All three unloaded signs at T,2T,3T,4T respectively | 2, 2, 1, 1 |
| All three loaded signs at T | 2 |
| Fourth reads first input at T | 8 |
| Fourth reads majority at T* | 6 |

Each loaded count was the same at
ℓ=.001,.01,.1. The large-amplitude
(−,+,+) test with ℓ=.001 gave
D≈−.00081133 at T*, a wrong answer.
These failures meet the [prediction](PLAN.md).
The wider passes are evidence at
the tested points only.

[Tests](tests.csv) and [controls](controls.csv)
use the plan's integer encodings.
Zero amplitude denotes the scaled
linear limit. Drift is |E/E(0)−1|
at each readout. All such values
round to zero at 10⁻¹⁰ resolution.
[RK4](majority.py) uses physical
steps ≤1/256. The [checker](check.py)
expands the force into a cubic and
extrapolates drift-kick-drift using
1–4 subdivisions of steps ≤1/32,
polynomial in squared step size.
Its maximum drift was below 5·10⁻¹⁴
and unloaded linear deviation below
2.65·10⁻¹⁴. The largest discrepancy
from either table was below 6.47·10⁻¹⁰.
Every checked normalized intensity
difference |xᵢ(2+a xᵢ)| exceeded .00162.

The checker also uses rational
arithmetic for proof constants, with
π/4=atan(1/2)+atan(1/3) by tangent
addition and alternating series bounds.
It brackets square roots by squaring
and uses short Taylor inequalities
for cosine and sine after subtracting
multiples of π/2.

    python run.py 608
    python -B experiments/608-majority/check.py --details

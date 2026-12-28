# 674 · When is winding enough?

**On the whole free ring, an integer can replace the wave
exactly at waits that are multiples of π.** At every other
fixed wait, three frequencies suffice to break this rule.
When the **product** has at most two occupied frequencies,
the sum works at every wait. These are results about a particular operation and readout.

## The interface

Walk once around the ring. At position x plot the complex
value A(x) as a point in the plane. P(A) counts its signed
turns around the origin. It is undefined if the curve touches
the origin. Use nonvanishing inputs and outputs, with no
restriction on intermediate zeros. A continuous curve cannot
change its winding without one.

Use [201's free equation](../201-movies/) in dimensionless
time. Write z=exp(ix). Any finite sum of integer powers of z
is allowed. Define

    U(t) zʲ = exp(−ij²t) zʲ
    F(A,B) = U(t)(A B).

The product is a prescribed operation as in
[58](../58-multiplication/). It represents a phase imprint
when B=zᵐ. With B=1 the test uses free evolution alone.
P is always the same winding. Does a rule f exist with

    P(F(A,B)) = f(P(A),P(B)) ?

A rule exists exactly when every pair of inputs with the same
two labels has the same answer. Necessity follows by substitution.
For sufficiency assign each attainable pair its common answer.
The positive results below also keep the readout defined.

## Two cases where addition is exact

During pointwise multiplication phases add. So do their total
changes around the circle. This explains P(A B)=P(A)+P(B)
without any dynamics.

* At t=lπ, integer l, the mode factor equals exp(−ijlπ)
  because j²−j is even. The whole curve just moves by lπ
  along the ring. This holds for every product. At each such
  tick one can add another winding and discard the shape.
* At **any** t, if A B has support on just modes p and q,
  then U(t)(A B) equals the original product displaced by
  (p+q)t and multiplied by exp(ipqt). Substitute either
  frequency to check. This also covers single modes.
  Repeated plane partners preserve this restriction.

Two frequencies in each input do not suffice. Take A=B=1+z/2.
Each winding is zero, but the product has three frequencies.
At π/2 its image is 1−iz+z²/4. The roots are i(2±2√2).
Exactly one lies inside the unit circle, so the final winding is one.
Check the product again at each step of a chain.

The powers p,q do not need to be known to predict the answer
in the second case. Adding a general partner can destroy the
two-mode restriction. There is no assertion that arbitrary
products stay in it.

## The smallest failure in the evolved field

Take c=√(8/5) and put

    A = zⁿ [c + exp(−is)(1.5z + .5/z)],    B = zᵐ.

Apart from the carrier zⁿ, the curve is a rotated ellipse
with center c. Its axes have lengths 2 and 1 from the center,
since 1.5z+.5/z = 2 cos x + i sin x. It winds positively once
if the origin lies inside and zero times outside. Undo the
rotation and divide the long coordinate by two. The inside test is

    c² (cos² s /4 + sin² s) < 1.

With this c it reduces to cos(2s)>0. Equality gives a zero,
so we never turn a tie into an integer. After multiplication
write L=n+m. Factoring out zᴸ exp(−iL²t) replaces x inside
the brackets by x−2Lt and s by s+t. Thus

    P(A)       = n + [cos(2s)>0]
    P(F(A,B))  = n+m + [cos(2s+2t)>0].

For n=m=0 two initial ones split.

| s | Launch | After π/4 | After π/2 | After 3π/4 | After π |
| ---: | ---: | ---: | ---: | ---: | ---: |
| −π/8 | 1 | 1 | 0 | 0 | 1 |
| +π/8 | 1 | 0 | 0 | 1 | 1 |

The same m shifts both answers equally. Initial powers in every
mode agree. So do mean density, integrated current and kinetic
energy, the sums of those powers weighted by 1, j and j².
Initial intensity profiles are reflections of one another.
[675](../675-masks/) gives a different pair with exactly the
same intensity at every labelled site.

For **every** t outside π times the integers take
s=−t/2+π/4. The two cosine tests are sin t and −sin t.
Compare against a plane wave with the same initial winding
and the same B. The plane keeps its label plus m, the ellipse
changes its bonus by one. No single number-only rule can work.
The one- and two-mode result proves minimality in the number
of occupied modes **in the product**. [677](../677-reach/)
strengthens this to an exact range of possible answers.

## How hard is it to break?

Allow c to change by 1/40 and the common read time by 1/32.
At the five table columns the absolute cosine in the test is
above .64, with the original sign. For example the lower bound
cos(π/4)−1/16 exceeds .64. In the rescaled circle the squared
distance of the center from zero is

    c² (5−3 cos(2s+2t))/8.

For a positive cosine this is below .9² using c<1.29.
For a negative cosine it exceeds 1.1² using c>1.239.
Undoing the rescaling cannot shrink distances. Hence even an
additional uniform complex error below .1 at a reading cannot
change its integer. This is a sufficient margin for the table,
not a uniform tolerance over all t in the theorem.

The [plan](PLAN.md) preceded the runs. All [810 main
readings](tests.csv) agreed. The smallest sampled radius in
the driver was .161867. The independent value on a different
mesh was .161869. The [400 controls](controls.csv) include
the flip construction, two frequencies and many-mode products.
Replacing j² by j translated both curves and lost the split.
At the deliberately excluded boundary the cancelling point
is z=(−1−2i)/√5 in the ellipse coordinates.

The [driver](closure.py) multiplies the Fourier sums, propagates
each coefficient and adds local angle changes. The
[checker](check.py) removes rotations and translations and
counts oriented crossings. Both compare a bound on the spatial
derivative times the mesh spacing to the distance from zero.
Each sampled arc and its chord then lie in a common disk
missing zero. The numerical checks use ordinary floating point.
The time classification follows from the formulas.

    python run.py 674
    python -B experiments/674-closure/check.py --details

[Topic guide](../../SHADOWS.md) · [Sources and methods](../../SOURCES.md#study-674)

# Proofs and checks for one shared observation class

See [the report](README.md) for the three finite examples,
their formulas and the comparison of waits. Everything below
uses the initial wave after all preparation. No later partner
or change of observer is allowed.

## 1. What equality means

Write z=exp(ix) and f(x)=Σ aⱼ zʲ for −K≤j≤K. The jth mode
evolves by the multiplier exp(−ij²t). On a curve avoiding
zero, W counts counterclockwise turns minus clockwise turns.
Every state in a class has W(0)=0. A reported later answer
requires a nonvanishing field at that time. Intermediate zeros
are allowed. They must occur if the integer changes.

In addition to every indexed |aⱼ|² require equality of

    Cₗ = Σ aⱼ₊ₗ conjugate(aⱼ),    −2K ≤ l ≤ 2K.

Terms outside the band are zero. These are **all** coefficients
of the real function |f(x)|². Equality for l≥0 suffices because
C₋ₗ is the conjugate of Cₗ. In particular no unmeasured rotation
or reflection of the marked ring is allowed in this test.
The sums of the powers with weights 1, j and j² agree.
A common normalization by the positive root of C₀ changes
no winding. A global phase never matters.

## 2. The two extremes are incompatible

Let L and R be the actual lowest and highest occupied indices.
They are shared by the class and do not change under this
evolution. Multiply the field by z⁻ᴸ. The result is an
ordinary polynomial P of degree D=R−L with nonzero ends.
By factoring into linear factors, each root inside the unit
circle adds one turn and each outside adds zero. A boundary
root prevents a reading. Thus

    W = L + number of interior roots, with multiplicities.

For both −K and +K to be possible, the support must reach
both ends, so L=−K and R=K. The product of all root radii is
|a_L|/|a_R|. It is fixed by the power data even after evolution.
For +K every radius must be below one. For −K every radius
must be above one. They cannot both happen. Equal end
magnitudes exclude **both** extremes. For K>0 this gives
at most 2K answers in general and at most 2K−1 for full
support with equal end magnitudes. No assertion that either
bound is always attained is needed.

The constant K=0 case gives just 0. At K=1 even one occupied
end missing permits at most two frequencies, which merely
translate and rotate. With all three present, the first
and last magnitudes alone do not force equal ends. The next
argument proves the sharp class bound there.

## 3. At most two answers through K=2

We first describe all candidates of one fixed initial
brightness. Define P* by reversing coefficients and
conjugating. The brightness determines P P* because it
equals zᴰ |P|² on the circle. No root is zero or on the
unit circle. Its 2D roots come in pairs

    rⱼ uⱼ,    uⱼ/rⱼ,       0 < rⱼ < 1,    |uⱼ| = 1.

Choose one root of each pair for P. Repeated pairs can be
labelled arbitrarily. This accounts for every possibility,
since the other member goes to P*. Fix the leading coefficient
by global phase and its measured magnitude. A choice is then
a unique polynomial, though some choices may fail the data.
This is the usual reciprocal-root description in
[one-dimensional phase retrieval](https://arxiv.org/pdf/1604.04493#page=5).

Let S contain the indices chosen inside. The zero winding
constraint fixes |S|=−L. The two measured end magnitudes fix

    product of rⱼ over S,

because the product of all chosen radii is
(Π over S of rⱼ)²/(Π over all j of rⱼ).
When two valid choices differ by a single exchange i↔j
we have rᵢ=rⱼ. Exchanging identical roots changes nothing.

**Degrees zero through two.** For |S|=0 or D there is
one polynomial up to phase. At D=2 with two genuinely
different choices the radii r₁,r₂ must coincide. Each
polynomial has end ratio one. There is one inside root
initially and neither extreme is possible later. This
also proves that K=1 allows only one defined later answer
per class. A constant wave attains that bound.

**Degree three.** Three distinct choices would have to
single out three different directions as the unique inside
root or unique outside root. All three rⱼ must agree. Let
V=u₁+u₂+u₃. The coefficient just below the leading term,
divided by that leading term, fixes the modulus of the
sum of the chosen roots. This sum is a fixed nonzero
multiple of V plus a fixed nonzero multiple of the singled
out uⱼ. Unless V=0, a fixed real projection of all three
distinct unit vectors would be required, which is impossible.
For V=0 they form an equilateral triangle. The choices
then differ by rotation of the roots. That is translation
of the ring up to global phase. It commutes with free
evolution and cannot change later winding. We use this
symmetry only to compare outcomes after imposing equality
in the original coordinates.

**Degree four at K=2.** Here L=−2, R=2, |S|=2. Write the
actual roots as Rⱼ uⱼ, where Rⱼ is either rⱼ or its reciprocal.
The two coefficients next to the ends determine both

    |Σ Rⱼ uⱼ|    and    |Σ uⱼ/Rⱼ|.

The first follows from the sum of roots. The second follows
from the sum of inverse roots after conjugation. Consider
exchanging i and j as above, with distinct uᵢ,uⱼ. For the
two swapped terms the modulus of their sum stays the same,
since the two real weights exchange. Subtract the squared
moduli before and after. With l,m denoting the remaining
two indices, the difference vector uᵢ−uⱼ is perpendicular
in the real plane to both

    Rₗ uₗ + Rₘ uₘ,       uₗ/Rₗ + uₘ/Rₘ.

One of Rₗ,Rₘ exceeds one and the other is below one.
The coefficient matrix is invertible, so **each** of
uₗ,uₘ lies on the line perpendicular to uᵢ−uⱼ.

Take three choices representing three distinct polynomials
and draw their inside pairs as edges on four vertices.
There are only three shapes.

* A star has one common inside index. Its direction must
  be perpendicular to two independent chords between the
  three distinct exchange directions. Impossible.
* A triangle has one common outside index. The same
  argument applies to the three distinct directions.
* A path gives choices {a,b}, {c,b}, {a,d}. Exchanging
  a and c forces b,d to lie on one diameter. They are
  distinct directions because exchanging them also changes
  the polynomial, with equal underlying radii. Hence they
  are opposite. Exchanging b and d likewise forces a,c
  opposite. Rotation through π now takes {c,b} to {a,d},
  preserving their entire winding histories.

This rules out three distinct later answers, including in
the presence of repeated roots. The path argument compares
the two choices {c,b} and {a,d}, irrespective of whether
the rotation would preserve data for some unrelated wave. If more than three choices
were available we could still select any three with
different answers and get the same contradiction.
Study 675 reaches two at K=2. The seven-mode example reaches
three at K=3. Hence **three is the smallest bandwidth K
allowing three answers at some common wait**.

## 4. What the two programs certify

[verify.py](verify.py) constructs the products in the report
by Gaussian integer convolution. All arithmetic used for
the tests and tables is integer. The CSV stores coefficients
as real and imaginary pairs in ascending mode order, divided
by the column scale. The tick is in units π/4. The program
checks powers and every unwrapped lag. As a negative control
it negates the lowest coefficient. This keeps all powers
but must break at least the outer lag.

**Curve certificate.** Split each quadrant into d steps.
Within one quadrant use z=(d+ij)/(d−ij), j=0…d, then rotate
to the desired quadrant. The angular speed per unit j is
at most 2/d. The polynomial is evaluated with a common
positive denominator. The phase factors at π/2 are exact.
At π/4 put q=10¹² and p=floor(q/√2) by integer square root.
Use p/q for each needed component of magnitude 1/√2.
Let S be the sum of |Re a|+|Im a| over all coefficients
and V the same sum weighted by |j|, in physical units.

Every left endpoint must have approximate modulus above

    floor100/100 + 2S/q + 2V/d.

The last two terms cover rounding and motion along the
whole arc. The true arc and the chord between approximate
endpoints lie in one disk that misses zero, which also
gives the claimed uniform lower radius. Signed crossings
of the positive real ray by that polygon give the exact
integer. We double d if necessary. The radius floors were
selected for verification after looking at candidate waves.

**Polynomial certificate.** [check.py](check.py) uses direct
expanded coefficients, independent lag sums and ordinary
polynomial roots. NumPy supplies only candidate disk centers.
For π/4 the checker instead gets integers u,v by a Pell
recurrence, verifies |u²−2v²|=1 and brackets u/√2 within
v±1. After multiplying coefficients by u the resulting
coefficient errors are bounded by twice the corresponding
Gaussian integer one-norm.

For every proposed center C/D with D=10¹⁰ use radius
128/D. Multiply P((C+128y)/D) by D raised to the polynomial
degree. On |y|=1 the magnitude of the linear term must
strictly exceed the sum of all other term magnitudes plus
the entire coefficient error budget. The program uses
the larger absolute component as a lower bound on modulus
and the sum as an upper bound. Rouché's theorem therefore
puts one actual root in the disk. Integer tests require
pairwise disjoint disks, each wholly inside or wholly outside
the unit circle, with as many disks as the degree. This gives
a separate winding certificate for all 28 entries. It needs
no angular grid and no assumed accuracy of the root finder.

**Exhausting the examples.** For each first launch invert the
disks by z↦1/conjugate(z). All original points have modulus
above 1/4, so differences grow by at most 16 under this
map. Rounding reciprocal centers to the same lattice costs
less than two more lattice units. The inflated radius is
therefore (16·128+2)/D. The checker requires all original
and reciprocal disks to be disjoint and away from the unit
circle. This proves that each of the 2K root pairs in
these examples is distinct.

For each choice of K inside roots it multiplies the selected
linear factors, fixing the original leading coefficient.
Given approximate coefficient a with one-norm error A and
approximate root z with error Z, the product error is at most

    A (|z|₁+Z) + |a|₁ Z.

The error of a sum is bounded by the sum of errors. A final
coefficient a with error A can change squared modulus by at
most A(2|a|₁+A). A single measured power strictly outside
that bound eliminates the candidate. All these checks use
integer numerators. The remaining counts are 2, 4 and 4.
The explicit distinct launches already attain those counts,
so this proves completeness without assuming that passing a
necessary comparison by itself is sufficient.

**Timing and precision.** In the eleven-mode example V₂,
the sum weighted by j² instead of |j|, is at most 1,103
from the coefficients in the CSV. Use the looser bound 3,750. This bounds the maximum
time derivative at every point. A timing error at most
1/20,000 and combined coefficient error at most .1 in sum
of absolute values cost less than .288 at readout, below
the .4 floor. An arbitrary perturbation may destroy exact
equality of the input data. The bound protects the answers.
The same principle applies to the other tables.

## 5. Arbitrarily many answers at one fixed time

The following is a lower bound on the number of distinct
outcomes **within a single class**. We do not count separate
classes or assume that these witnesses exhaust their class.
The envelope is designed once, independent of the signs.

For n≥1 let d=2ⁿ−1 and M=3d. Take n signs sⱼ, j=0,…,n−1.
Make a list J of length d containing 2ʲ copies of j, in
increasing order. With i starting at zero, set

    yⱼ = π/(3·9ʲ)
    xᵢ = iπ/d + y_{J[i]}/M
    L(x) = Πᵢ sin(x−xᵢ)
    H(x) = Πⱼ (1 + 2i sⱼ sin(M 9ʲ x))
    f(x) = (2+L(x)) H(x).

Here i in 2i is the imaginary unit. The xᵢ are distinct,
ordered and in (0,π). The continuous real envelope is at
least 1. Every factor of H stays in the right half-plane.
All 2ⁿ waves are nonvanishing with zero launch winding.

### Checking the entire observation class

Each sign disappears from |H|² because the factors have
squared moduli 1+4 sin²(M 9ʲ x). Thus every point of
|f(x)|² is common to all the launches. This identity of
finite trigonometric polynomials proves equality of all
unwrapped autocorrelations, including lags not resolved by
any finite test mesh.

The possible frequencies of H have the form

    M Σ εⱼ 9ʲ,     εⱼ ∈ {−1,0,1}.

These sums are distinct because the highest differing term
outweighs twice the sum of all smaller powers. Each term
thus has one origin and modulus 1. Multiplication by 2+L
copies its fixed spectrum into bands of radius d around
these frequencies. The separation is at least M>2d, so
none of the copies overlap. Every indexed power agrees.
The actual bandwidth is

    Kₙ = d + M (9ⁿ−1)/8.

Both endpoints are present. The total squared norm and
free kinetic energy are identical across the entire sign
family. They need not be bounded as n increases.

### Reading the signs by free evolution

At π/2 the free multiplier is 1 on even modes and −i on
odd modes. Even and odd parts are half the sum and half
the difference of antipodal values. All M 9ʲ are odd and
d is odd. Therefore

    H(x+π) = conjugate(H(x)),      L(x+π) = −L(x).

Use the explicit continuous argument

    Θ(x) = Σⱼ arctan(2sⱼ sin(M 9ʲ x)),     β = Θ−π/4.

Then Θ(x+π)=−Θ(x) exactly. Substituting the two antipodal
values in the even and odd split gives

    U(π/2) f = √2 |H| [2 cos β + i L sin β].

The positive factor has no effect on winding. A zero is
possible only if L=0 and cos β=0 at the same position.
The positions with L=0 are exactly xᵢ and their antipodes.

At xᵢ put j=J[i]. The arguments of the sines inside H are

    M 9ʰ xᵢ = 3i 9ʰ π + 9ʰ yⱼ.

The first term here uses integer index i. For h>j the
sine vanishes. At h=j the arctangent is (−1)ⁱ sⱼ π/3.
The total absolute contribution from h<j is at most

    Σ_{h<j} 2π 9^(h−j)/3 < π/12.

In fact even the infinite sum of the bounds equals π/12
and each finite sum is smaller. Thus at xᵢ

    sign Θ = (−1)ⁱ sⱼ,       π/4 < |Θ| < 5π/12.

These strict inequalities exclude endpoint zeros at every
gate and its antipode. Away from the gates nonvanishing
already follows from L≠0.

### Counting turns without a fine sampling assumption

Continuously clip Θ to [−5π/12,5π/12], interpolating
linearly between old and clipped phase. The gate values
are unchanged. Elsewhere the curve cannot hit zero because
L≠0. This deformation preserves winding even when the
original phase goes around many times between gates.

Now β is between −2π/3 and π/6. The only negative real
axis crossings occur at zeros of L with Θ<−π/4. There is
exactly one per antipodal pair. At this point sin β<0,
so the crossing contributes sign L′ there. A downward
crossing of the negative real ray is positive. On the
first half sign L′(xᵢ)=(−1)ⁱ by the ordered product.
The derivative reverses at the antipode. Choosing the
negative-phase member therefore contributes

    −sign L′(xᵢ) sign Θ(xᵢ) = −s_{J[i]}.

Adding contributions gives the promised result

    W(π/2) = −Σⱼ 2ʲ sⱼ.

All 2ⁿ odd numbers from −d through d occur once among
these launches. The signs encode a binary choice, the
envelope supplies the weights, and the same free law
acts on all the waves. A different sign never triggers a
change of apparatus. The original plan considered a simpler
envelope. The weighted gate positions were introduced
during the investigation to separate all sign strings.

For n=1,2,3 the bands are 4, 93 and 1,918. The last
already costs 3,837 Fourier slots for eight answers in
a dense representation. The construction has no uniform
precision guarantee. The product L can be extremely small,
and a large derivative can put a crossing inside a tiny
interval. Because Kₙ < 18ⁿ for all n, embedding the example
in any larger allowed band gives at least
2^floor(log₁₈ K) answers for K≥18. The proof gives a
lower bound, with no assertion of optimal scaling.

The separate FFT diagnostic in [check.py](check.py)
applies the actual mode phases to spatial samples at two
resolutions for n=1,2,3. It reproduces the predicted sets.
This is a check on the formula. Sampling alone would give
no proof about intermediate angles. The argument above
handles the entire continuous circle.

## 6. Other waits

At t=mπ, exp(−ij²t)=exp(−ijmπ). A translation preserves
winding, giving only zero for this task. At t=π/2 modulo π
the previous calculation applies. At π/4 the seven-mode
class has three answers. The same small classes can lose
all their differences at other times.

**Dilation.** Replacing f(x) by f(r x) for a positive
integer r keeps equality of both observations, inserts
zeros between occupied frequency labels, multiplies
winding by r and replaces the effective wait t by r²t.
For a specified n the finitely many constructed outputs
stay nonzero throughout some common open time interval
around π/2. Hence for any fixed irrational t/π one can
choose the same r for the whole family so that r²t falls
in this interval modulo π. This uses
[Weyl's polynomial equidistribution theorem, Theorem 1.31](https://bpb-us-e1.wpmucdn.com/sites.northwestern.edu/dist/b/6693/files/2024/08/Minicourse_Evanston_DL_lecture_notes_current.pdf#page=12)
for the polynomial (t/π)r². It proves unbounded class
outcomes as the band grows, without a useful cost estimate.
For a reduced rational t/π=p/(2ᵃ b) with b odd and a odd
and positive, take r=b·2^((a−1)/2). The effective wait
is then an odd multiple of π/2. This does not classify
all other rational clocks.

**A second construction with independent blocks.** The
alternative plan using products also works when the clock
can be chosen once for the whole class at each size. Take
n distinct primes pⱼ>100000, Q their product, rⱼ=Q/pⱼ.
Use one of the four eleven-mode examples fⱼ in each factor
of Π fⱼ(rⱼ x). The frequencies Σ kⱼ rⱼ with |kⱼ|≤5
are distinct. Reduce an equality modulo pⱼ to identify
kⱼ. Hence powers agree, and the common brightness follows
by multiplication. Choose one integer m by the Chinese
remainder theorem with

    m rⱼ ≡ (pⱼ−1)/2 mod pⱼ.

At t=πm/Q all cross phases are 1 since Q divides every
rⱼ rₗ for j≠l. The factors evolve separately at effective
times πm rⱼ/pⱼ, within π/(2pⱼ) of π/2 modulo π.
The margin in section 4 protects their four answers.
Their total winding is Σ rⱼ Wⱼ, distinguishing all 4ⁿ
choices by the same modular argument. The common bandwidth
is 5 Σ rⱼ. This is an existence argument with costly
frequency scales. No computational advantage follows.

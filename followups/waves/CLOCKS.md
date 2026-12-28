# Which clocks can hide an arbitrarily large interval?

[Lean verification of the qualitative result](../shared/) uses a different construction. The estimates and the choice of frequencies in this note remain written arguments.

**Every wait except an integer multiple of π.** More precisely,
fix a real wait t first. If t is a multiple of π the only
answer is zero. Otherwise, for any positive integer N there
is a finite K and **one class** of zero-winding launches
with exactly the same pointwise brightness and signed mode
powers whose later windings include every integer from
−N to +N. Both ends of the band can be occupied. There are
no zeros at either read.

This extends the more explicit constructions in
[sections 5 and 6](PROOFS.md#5-arbitrarily-many-answers-at-one-fixed-time).
It gives no good bound on the bandwidth or the precision
needed. The interval is inside the allowed band. For a
fixed K>0 the obstruction to having both −K and +K still
applies. The class can depend on t and N.

## The idea

Design a common wave that would pass through zero at
several places on the **final** circle. Use it only as a
template. The actual inputs receive small imaginary
ripples with hidden signs. The ripples preserve equality
of the launch observations and move each would-be zero
to one side or the other. One sign controls one group
of these zeros. Groups of sizes 1, 2, 4 and so on let
the signs specify any count in an interval.

All the ingredients are fixed at launch. Evolving the
wave needs only the usual free multiplier. Working backward
from a desired final geometry is part of the design.

## 1. A template with controllable zeros

Write z=exp(ix), U_t for the evolution, and a=exp(2it).
The case a=1 is translation, already settled. Assume a≠1.
Take d=2ⁿ−1 arbitrarily large with η=aᵈ≠1. This is possible
because consecutive values of d are relatively prime
(the next is twice the previous plus one). In particular
if two such consecutive powers of a equalled 1, then a=1.

Choose an unbounded increasing sequence of positive
integers m for which

    exp(2imt) → a,      exp(−im²t) → ρ,     |ρ|=1.

For a root of unity take m congruent to 1 modulo twice
its order. In general there are arbitrarily large positive
powers of a tending to 1. For example, take differences
of widely separated exponents whose powers converge to
the same point by compactness. Add 1 to the exponents
of these returns and take a subsequence for the second
limit. No quantitative recurrence assumption is needed.

Start with d evenly spaced sites zₗ=exp(2πi l/d). Set

    F(x) = (zᵈ−1)(1+bz),        E = U_{−t} F,
    c = exp(i d²t),
    E(x) = c zᵈ−1 + b exp(it) z (c η zᵈ−1).

We choose a small complex b once. At b=0 the d roots
of E are equally spaced points r with c rᵈ=1. For a
small b their relative displacement to first order is

    Δr/r = −b exp(it) r (η−1)/d + O(|b|²).

The real part determines inward or outward motion. Choose
the direction of b away from the finitely many rays with
zero real first variation for any r. Also avoid b zₗ real
at every site. Exactly (d−1)/2 or (d+1)/2 points lie in
each of the two open semicircles defined by this test.
Reverse the ray if needed to put w=(d−1)/2 roots inside.
For sufficiently small nonzero b this count holds, E has
no boundary roots and its winding is w. The extra root
when b≠0 escapes to infinity as b tends to zero. Equivalently,
on a circle of radius 2 the perturbation is smaller than
the unperturbed polynomial, so just d roots stay there.

## 2. The response to one hidden sign

First consider E multiplied by 1+iε cos(mx), with real ε.
Expanding (k±m)² in each mode gives at the read

    U_t(E cos(mx)) =
      exp(−im²t) [exp(imx) F(x−2mt) + exp(−imx) F(x+2mt)]/2.

At a simple site xₗ where F(xₗ)=0, divide the first-order
perturbation i U_t(E cos(mx)) by F′(xₗ), the derivative
with respect to x. Its imaginary part is

    Rₗ(m) = Re[Dₗ(m) exp(im xₗ)]/2,
    Dₗ(m) = exp(−im²t) F(xₗ−2mt)/F′(xₗ)
          + conjugate(exp(−im²t) F(xₗ+2mt)/F′(xₗ)).

The oscillating exponential outside Dₗ is important. We
will set its angle separately at every site by choosing
a large m and moving the sites slightly.

Check first that the limiting Dₗ, called Aₗ, is nonzero.
At the evenly spaced sites F′(xₗ)=i d (1+b zₗ). Substitution
gives, with u=b zₗ,

    Aₗ = (η⁻¹−1)/(i d) · [
            ρ (1+u/a)/(1+u)
          − conjugate(ρ) (1+conjugate(u)/a)/(1+conjugate(u)) ].

If ρ has a nonzero imaginary part, the bracket at b=0
is already nonzero. Choose |b| sufficiently small. If ρ
is real, the bracket is

    ρ (1/a−1)(u−conjugate(u)) / |1+u|²,

nonzero by our choice of ray. This covers every wait
under consideration, including π/2.

## 3. One common choice of all the sites and frequencies

Partition the d sites into groups of sizes 2ʲ for j from
0 to n−1. Each group has its own sign sⱼ in {−1,+1}.
For a site in group j choose a target unit complex number
vₗⱼ giving Re(Aₗ vₗⱼ)=|Aₗ|. For each of the other columns
k choose vₗₖ with Re(Aₗ vₗₖ)=0. These are just aligned
and perpendicular directions in the plane.

Allow the site angles to vary in small disjoint open
intervals about the starting positions. Now F means

    F(x) = (1+bz) Πₗ (z−exp(i xₗ)),      E = U_{−t} F.

The initial count w is unchanged and E is nonvanishing
for all sufficiently small moves by continuity. The
formula for Dₗ(m) remains valid with this new F. Its
dependence on the site positions and the two unit phase
parameters is continuous near our configuration since
the derivatives are nonzero. Thus we can shrink the
intervals and go far enough along the sequence that,
uniformly over the allowed moves,

    |Dₗ(m)−Aₗ| < |Aₗ|/(8n)   at every site.

Choose m₀,…,mₙ₋₁ from that tail in order. At step k require

    mₖ > 2(d+1 + Σ_{j<k} mⱼ).

Also require that every remaining interval covers more
than a full turn when multiplied by mₖ. Each interval
can now be shrunk independently to a nonempty open
subinterval where

    |exp(i mₖ xₗ)−vₗₖ| < 1/(8n).

The earlier requirements persist on the smaller intervals.
After these finitely many steps take one xₗ in each.
All signs use **exactly these same sites and frequencies**.

The real part in each column differs from its target by
less than |Aₗ|/(4n). Thus for any sign string, at each
site in group j,

    sign Σₖ sₖ Rₗ(mₖ) = sⱼ.

The inequalities give strict dominance over all other
columns. The phase settings come from the common template.
The only remaining input choices are the n signs.

## 4. A root crossing adds one to the integer

Consider the finite family

    Hₛ(x) = Πⱼ (1+i ε sⱼ cos(mⱼ x)),
    Gₛ(x) = E(x) Hₛ(x).

The initial winding is w because every new factor stays
in the right half-plane. At the read the expansion is

    U_t Gₛ = F + ε Tₛ + O(ε²),
    Tₛ = i Σⱼ sⱼ U_t(E cos(mⱼ x)).

At a simple root, solve in the complex angle variable.
The new zero has angle

    xₗ − ε Tₛ(xₗ)/F′(xₗ) + O(ε²).

Since |exp(ix)|=exp(−Im x), this zero moves inside
the circle for a **negative** imaginary part of Tₛ/F′
and outside for a positive one, when ε>0 is small.
This proves the sign rule at every site. All expansions
are at fixed finite frequencies. There are finitely many
sites and sign strings, so one positive ε works for all.

For clarity, multiply by z raised to M=Σ mⱼ. At ε=0
this polynomial has M zeros at the origin, d simple
boundary roots and the root −1/b outside. On small circles
around the origin and each site, and on a circle just
outside radius one but short of |1/b|, the perturbation
can be made strictly smaller than the old modulus.
The root counts persist by Rouché's theorem. Therefore
no other roots enter the count. Subtracting M leaves

    W(U_t Gₛ) = Σ_{j with sⱼ=−1} 2ʲ.

## 5. Launching the actual waves at winding zero

Use fₛ=z⁻ʷ Gₛ. This is the same frequency shift for every
launch. Direct substitution gives

    U_t(z⁻ʷ Gₛ)(x) = exp(−iwx−iw²t) (U_t Gₛ)(x+2wt).

The common translation in this identity is a consequence
of the multiplier. No coordinate change is applied to the
measurements. The starting winding is now zero. The final
integers are exactly −w through d−w among the sign strings,
including the requested interval for w≥N. For example,
at π/2 we can take n=3. The three signs then label
groups of 1, 2 and 4 sites. Subtracting w=3 from the
count gives the eight consecutive integers −3 through +4.
This is a different family from the explicit odd integers
in section 5 of [the first proof](PROOFS.md).

To occupy both symmetric band edges, take the common factor
z⁻ʷ E, of support within [−d−1,d+1], and fill any missing
endpoint there with a sufficiently small nonzero coefficient
**before** multiplying by Hₛ. All initial and final fields
already have a positive minimum over the compact circle and
the finite family. This common adjustment can therefore
preserve every count and nonvanishing condition.

The brightness of the resulting common factor is multiplied
by Πⱼ (1+ε² cos²(mⱼ x)), independent of every sign. This
also proves equality at **every** autocorrelation lag. Each
multiplication copies the previous spectrum to frequencies
shifted by 0, −mⱼ and +mⱼ. The central copy has weight
1 and the other two each have weight i ε sⱼ/2. The
separation inequality keeps these three copies disjoint. Hence each signed mode power is
exactly common and the final band is K=d+1+M. The only
inequalities involving approximation in this proof select
strictly open regions with the desired integer counts.
No approximate equality of the observations is used.

This gives an existence proof over finite waves. Large
frequencies can force tiny ε, very precise preparation and
short time tolerances. It does not give a uniform noise
budget or an optimal bandwidth. The coefficients were
designed with knowledge of the clock.

## 6. A finite check at π/3 and a failure at larger amplitude

This example uses the same idea with two individual sites,
two different ripple shapes and no asymptotic choices.
Set ω=i√3, ζ=−(37+5ω)/38, and let s,h independently be ±1.

    F = (z−1)(z−ζ)(1+z/4)
    E = U_{−π/3} F
    B = z⁻¹ E + z⁻²/65536
    f = B (1+i ε s cos(7x+π/6))
          (1+i ε h √3 sin(49x+π/6))

The factors shift the five base modes into disjoint bands.
The launch support reaches −58 and +58. The two ideal
sites are at 1 and ζ, which has angle close to π+π/14.
The two side frequencies are both 1 modulo 6, so their
shift and evolution phase in the response formula match.
The second site is displaced from π to change which ripple
has the stronger response. These values were selected
during exploration.

| s | h | Launch | After π/3 at ε=1/256 | After π/3 at ε=1/64 |
| ---: | ---: | ---: | ---: | ---: |
| +1 | +1 | 0 | −1 | −1 |
| +1 | −1 | 0 | 0 | 0 |
| −1 | +1 | 0 | 0 | 0 |
| −1 | −1 | 0 | +1 | 0 |

Each ε column is a **separate** common observation class.
The three-answer pattern survives the finite choice 1/256
and fails at 1/64. Large responses can spoil an argument
based only on first derivatives. No completeness claim
about other possible launches for these data is needed.

Run `python3 -B third.py` in this directory with
NumPy and assertions enabled. [third.py](third.py) uses
pairs of integers with ω²=−3 and a common denominator.
The six phase factors at multiples of π/3 are exact.
It checks all 117 powers, all 233 brightness lags and
both readings for each of eight launches. The launch
modulus exceeds 0.1. The read modulus exceeds 0.001
for the smaller ε and 0.0001 for the larger.

The contour certificate uses three arcs of 120 degrees.
In each arc use z=(1+uω)/(1−uω) rotated by a cube root
of unity for 0≤u≤1. Its angular speed is at most 2√3<4.
An interval of width 1/d moves the wave at most

    (4/d) Σ |j| (|Re aⱼ| + 2 |Im aⱼ|/√3).

If the left endpoint modulus exceeds this bound plus the
claimed floor, the entire curve segment and its chord lie
in a disk away from zero. Otherwise subdivide. The signed
ray count is therefore exact, as in [the earlier
certificate](PROOFS.md#4-what-the-two-programs-certify).
A separate floating calculation expands the trigonometric
form at 256 points, checks the coefficients, and counts
all 116 polynomial roots numerically. The integer contour
calculation supplies the proof. Run [third.py](third.py) for the checks.

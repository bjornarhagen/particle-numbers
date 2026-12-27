# 466 · Can a known limit on ripple frequency rescue brightness?

One sine ripple allows [six fixed cameras](../461-sixsites/).
An unknown smooth ripple can [fool all six](../463-masking/).
Suppose we know only the highest allowed frequency d of
the **added angle**. All sine and cosine terms from one
through d may be present with unknown amplitudes.

We predict **100d equally spaced brightness readings
suffice** for all sufficiently large starting counts n.
With upper count N, allow absolute errors η/N² in each
normalized brightness, for some η>0 depending only on d.
The argument gives a very large sufficient count floor
and a very small η. We claim neither is close to optimal.

## What goes into the picture

Keep [457's wave, unit launch, push and smoothness
bounds](../457-nodes/PLAN.md#what-to-look-for). Write
θ=x/R in radians, R=5/2, γ=π(3−√5)/2 and T=Rγ.
At launch the phase is nθ+ψ(θ), with ψ a real
trigonometric polynomial of degree at most d≥1. Its
constant term is immaterial. The first four derivatives
of exp(iψ) in physical distance must have magnitude ≤1/4.
Assume exact camera positions and time. Use

    J=exp(T/2)|u(T,x)|²,    k=n/R,
    Δ=[ψ(θ+γ)−ψ(θ−γ)]/2.

Then Δ has degree ≤d, mean zero and |Δ|≤T/4<.75.
Reduce nγ modulo π **once for the whole ring** to
q in [−π/2,π/2]. Set z=q+Δ and f=z−c/k with

    A=exp(−T/2),    B=1+5(1−A)/16,
    c=−1+17T/32−3(1−A)/4.

Here .222<A<.224, 1.242<B<1.244 and 0<c<1/64.
By [457, equations (1) and (2)](../457-nodes/PLAN.md#what-the-camera-sees),

    J=cos² f + H/k² + E,
    H=B cos² z − A sin² z cos² z /4 − c S sin z cos z,
    |S|≤1/2,      |E|≤81001/k³.                               (1)

Indeed shifting by −c/k in cos² gives the two terms
c sin(2z)/k and −c²cos(2z)/k² with error below 1/k³.
S is the sum of the two incoming phase slopes in physical
distance. Its bound suffices. In particular

    |H|<1.262,     |H−B|≤1.31|z|.

## The basic reason

Suppose the same readings fit a Fibonacci count and
an outsider. Their wave numbers are k and h respectively.
Write g for the outsider's counterpart of f. Put

    K=min(k,h),   a=K/k,  b=K/h,   u=Kf,   v=Kg,
    P=(u−v)(u+v),      C=B(a²−b²).

Use bars for averages around the ring. By the [Fibonacci
gap](../452-native/PLAN.md#why-fibonacci), k|q|<.566
on the list and h|sin q|>2.2 off it. Thus for K≥10⁸,

    |ū|<.582a,       |v̄|>2.18b,
    ū²−v̄² < C−.90.                                            (2)

The last line uses max(a,b)=1. These are the **squares
of the means**, which are fixed by the counts.

Here is the compactness argument. A preliminary estimate
below rules out h≥3k and bounds P uniformly. For h<3k
both factors have means of magnitude greater than .14.
They must then both stay bounded for fixed d. Otherwise,
normalize each by its largest absolute value. Their product
tends uniformly to zero along a sequence. By compactness
of the unit sphere of this finite-dimensional space, two
nonzero trigonometric polynomials would have zero product.

If no positive allowance and count floor worked, we could
take K tending to infinity and η tending to zero in these
collisions. Pass to limits of u,v,a,b. By (1), the
boundedness of u,v and sin x=x+O(x³), we get

    (u−v)(u+v)=C

at every camera in the limit. This is a trigonometric
polynomial identity, since 100d>4d. A zero product would
force one zero factor, impossible by the means. For a
nonzero constant product both real factors are constant.
Indeed a nonconstant real trigonometric polynomial has
a nonzero positive highest frequency, and the highest
frequencies add under multiplication. Constants violate
(2), whose gap remains at least .90 in the limit.

## Preliminary estimate and the angle branch

For the estimates below even the following relaxed
comparison suffices. For the Fibonacci candidate require
|Δ|≤.75001 only at the cameras. Allow any slope term
there bounded by .008|sin z cos z|.
Keep Δ a mean-zero trigonometric polynomial of degree
at most d. In comparing (1) for the two counts allow
total reading discrepancy 3η/N² with η≤.0001.
Require K≥10⁸.

At every site |f|<.751. By (1),

    K² |sin² f−sin² g| < 3.

The original common reduction gives |g|≤π/2+.751.
If |g|≥.8, its distance from πℤ is at least .8.
But sin(.8)>.71 and sin(.751)<.69 by the Taylor
bounds through degrees three and five. Hence |g|<.8
on the grid with that same reduction. No choice of
individual angle branches at different sites is needed.

Now sin² f−sin² g=sin(f+g)sin(f−g), with |f±g|<π/2.
Each sine divided by its argument lies between 2/π
and one, using one at zero. Therefore |P|<8 at the
cameras. If h≥3k, the Fibonacci H is above .62 since
1.242(1−.751²/2)²−.224/16−.004>.62.
The outsider's H contributes at
most 1.262/9 on this scale. Subtracting the errors
in (1) and the reading allowance gives

    P ≥ K²(sin² f−sin² g) > .47

at every site in this case.

To transfer both statements between cameras, let M be
the maximum of |P| on the entire circle. For complex θ
with imaginary part y the bound is M exp(2d|y|).
To see this multiply the Laurent polynomial by the
2d-th power of exp(iθ) and use the maximum modulus
principle inside the unit disk. Reverse the powers for
the outside. On a circle in θ of radius 1/d about any
real angle, the second Taylor coefficient is therefore
bounded by e²d²M. Thus |P″|≤15d²M. At an extremum
the nearest camera differs in value by at most

    (15/2)d²M [π/(100d)]² < .0075M.

Consequently M<9. When h≥3k this makes P>.4
everywhere. Then u has constant sign and |ū|>√.4,
contrary to (2). This finishes the preliminary step.

## One explicit guarantee

For integer d≥1 take

    L=100d,   Q=65·16ᵈ,   ρ=1/(1000·16ᵈ),
    ε=ρ/[8(4d+1)L^(2d)],    η=ε/100,
    K₀=(10⁶+10Q²)/ε.

Require K≥K₀. These constants also suffice for a finite
decision rule given below.

**Bound the factors.** For a trigonometric polynomial
of degree at most d multiply by exp(idθ) to obtain
an ordinary polynomial. Define its size as the absolute
leading coefficient times the product over roots r of
max(1,|r|). This size multiplies for products. The
maximum absolute value on the circle is at most 4ᵈ
times the size by the triangle inequality. Conversely
the size is at most that maximum. Replace each factor
z−r with |r|<1 by 1−conj(r)z. On the circle the
modulus stays unchanged, and the new constant term
has magnitude equal to the size. Take the mean.

Thus the two uniform norms of u±v have product at
most 16ᵈM. Each is above .14 by (2) and h<3k.
Each is therefore below Q, so |u|,|v|<Q. By (1),
at every camera

    |P−C| ≤ 2Q⁴/(3K²)+2·1.31(Q+.016)/K+162002/K+3η < ε.       (3)

Here |x²−sin²x|≤x⁴/3. The second term bounds the
two changes from H to B. There is no slope estimate
required beyond |S|≤1/2.

**Force a nearly constant product.** The Fourier
coefficients of P−C have magnitude at most ε since
the grid separates all frequencies −2d through 2d.
On the complex annulus 1/L≤|z|≤L this bounds the
Laurent polynomial P−C by ρ/8. If |C|≤ρ then
M<2ρ, contradicting .14²<16ᵈM.

Otherwise P has no zero in the annulus. Each factor
u±v has constant sign on the unit circle. For either,
the ratio of its largest to smallest absolute value
is at most

    [(L+1)/(L−1)]^(2d) ≤ exp(4d/(L−1)) < 1.05,

since every root of the ordinary polynomial is inside
the smaller circle or outside the larger. If C>0,
the product of means is positive. Yet |v̄|>|ū|.
If C<0 the magnitude of that product is at most
1.05²(|C|+ρ/8)<|C|+.90. This contradicts (2).

## A finite reader

The mathematical test is to ask whether any Fibonacci
launch fits. Here is a finite, expensive version that
avoids solving the wave equation. For each Fibonacci
count in the promised range enumerate all 2d real
sine and cosine coefficients of Δ on a mesh of step
η/(100dN²) between −2 and 2. Take exact multiples
of the step. Each true coefficient has magnitude ≤1.5
and nearest rounding changes Δ by at most η/(100N²).
Skip any candidate with |Δ|>.75001 at a camera.

Let H₀ be H with S=0. At every camera require

    |report−cos² f−H₀/k²|
      ≤ [.008|sin z cos z|+81001/k]/k² + 2η/N².

Accept if any candidate meets all tests. This is
equivalent to allowing independent slope terms in H
of magnitude at most .008|sin z cos z| instead of the exact
term. The preceding bounds |H|<1.262, |H−B|≤1.31|z|
and H>.62 near the Fibonacci branch still hold
for this relaxation. Indeed the last term costs
at most .004 or .008|z| as needed. We allow exact
real arithmetic and comparisons. Mesh rounding costs
at most three times the angular rounding by differentiation,
including the change in the allowance. True Fibonacci
launches thus pass. A false positive would imply the
relaxed collision just excluded.

## Tests before scoring

Check the general estimates by rational inequalities
and stress the observation on two harmonics. We will
not enumerate the enormous mesh. Let j_d be the first
index with Fⱼ/R≥K₀. In `controls.csv` give eight rows
for d=1,…,8,

    d,sites,j,bits,noise

Give L, j_d, the least b with 2⁻ᵇ≤η, and the least
b with 2⁻ᵇ≤η/(2Fⱼ)². Predict j_d>75 and each
increase in bits at least 19.

Use d=2,4,6,8, j=j_d and j_d+1, then l=1,2,3,
in order. Set t=l/4. Take n=Fⱼ against N=2n,
with no ripple at N. Write p=k(nγ−πFⱼ₋₂). Use
[463's matching shift](../463-masking/PLAN.md#what-shift-is-needed)

    D=c−p+sign(p)√[3B/4+(4p−c)²/4],
    Δ=(D/k)[(1−t)cos(dθ)+t cos(dθ/2)].

To obtain ψ replace each cosine of order r by the
sine of the same order divided by sin(rγ). By 463
the phase and its first four spatial derivatives
are bounded by 4d⁵/k using |D|<2. Check that
this meets the smoothness condition.

Use the leading center from [463, (1)](../463-masking/PLAN.md#what-shift-is-needed)
for the difference k²(Jₙ−J₂ₙ),

    G(θ)=B−(p+kΔ−c)²−[B−(4p−c)²]/4.

Its error bound is (9/8)81001/k. Check the argument
limits in 463. On the uniform d/2-site grid, G=0.
Predict that even the pure outsider's exact readings
fit the Fibonacci launch with noise η/N². This means
the scaled error bound stays below η/25.

In `tests.csv` give the 24 rows

    d,j,l,D,first,second

Give D, G(2π/d) and G(π/d) rounded down in units
of 10⁻¹². Both sites appear on the 100d grid.
Predict first above 1, second above 1.9, first
smaller than second exactly for l=1,2. Include
the full error in each comparison. These are
checks of a specific pair of profiles. Only the
proof addresses all competing launches.

Use two independent standard Python routes. One
uses recurrence, direct phase reduction, Machin's
formula, integer roots and exponential series.
The second uses Fibonacci matrix powers and the
alternating Fibonacci error, arctangents of 1/2
and 1/3, root bisection and reciprocal exponential.
Check the squared gaps a second way by differencing
from the matched value. Use rational bounds, certify
all signs and floors, retain misses and leave
insufficient precision or disagreement open.
Compare every row by default and give more detail
under `--details`.

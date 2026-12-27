# 604 · Exact identity at finite resolution

**At any fixed intensity resolution
an exponential number of different
states can look the same.** The
states stay separated in gradient
norm and have bounded energy. Even
the complete |C|² movie from every
receiver with a given energy budget
can be uniformly close on a fixed
time interval. This explains a cost
of the exact theorem in [599](../599-fronts/).

There are two sharp rates in this
construction. Here n is the number
of signed cells.

| Family | Largest intensity gap |
|---|---|
| All signs | Order n⁻² |
| Opposite signs within each pair | Order n⁻⁴ |

The upper bounds hold on every
fixed time interval, uniformly in
the allowed receiver. The lower
bounds use only the blank C=1 at
rest for a time at most 1/32.
For the second family **every**
inequivalent pair attains a gap of
the indicated order somewhere in
that movie.

## Many separated launches

Use the smooth shape φ of the
[plan](PLAN.md) with 0≤φ≤1,
integral 1/2 and support strictly
inside [0,1]. Divide the ring of
length 96 into n cells of width
ℓ=96/n. In cell j=0,…,n−1 put

    f(x) = σⱼ φ(x/ℓ−j) / n,    σⱼ = ±1.

Start the carrier v at f with zero
velocity. It stays on a real axis.
Allow a real or complex receiver C
with arbitrary smooth initial data.
For each comparison the receiver
preparation is identical. Use the
fixed equations, with □=∂t²−∂x²,

    □v = F v,       F = 1−2|C|²−16v²,
    □C = (1−|C|²−2v²) C.

The signs cannot change any launch
derivatives of local intensity or
energy. Near each point the data
agree up to one sign, so the same
is true for a short time locally.
Carrier momentum and charge are
both zero. Global sign is the only
equivalence on the 2ⁿ patterns,
leaving 2^(n−1) classes.

Write L=∫₀¹ |φ'|². Then ∫|f'|²=L/96.
For two words differing in h cells
the squared L² distance of their
gradients, minimized over O(2), is

    (4L/96) min(h,n−h)/n.

Indeed maximizing the cross term
aligns or reverses the common axis
according to the majority agreement.

For n=2m take opposite signs within
each consecutive pair. This leaves
m bits. Greedily retain words at
distance at least m/4 from all
earlier retained words and their
complements. A maximal set covers
all binary words by two balls per
retained word. A ball contains at
most

    Σ[j≤m/4] binom(m,j) ≤ 3^(m/4) (1+1/3)ᵐ

by the binomial theorem. Thus at
least (3^(3/4)/2)ᵐ/2 words remain
with squared distance at least L/96.
This is a direct greedy packing
argument.

## Uniform bound for arbitrary signs

Assume n≥2. Bound the initial free
receiver energy by B, including
half the squared velocity and
gradient and the potential
(1−|C|²)²/4, integrated around
the ring. The conserved coupled
energy uses the same derivative
terms for both waves and potential

    [(1−|C|²)/2−v²]² + 3v⁴ + v²/2
      = (1−|C|²)²/4 + (|C|²−1/2)v² + 4v⁴.

At launch ∫|C|²≤96+2√(96 B).
Thus a common upper bound on
coupled energy is

    E = B + L/192 + 48 + √(96 B)/2.

At every time ∫v²≤2E and
∫(1−|C|²)²≤8E by the square form.
Each first derivative has L² norm
at most √(2E). By taking a point
of at most mean square and integrating
the spatial derivative we can use
the common pointwise bound

    R = √(1 + √(8E/96) + 2E/96) + √(192 E)

for both fields. These loose
constants are independent of n,
the signs, the receiver profile
and time.

Let D denote the zero-data wave
integral of a source, half its
spacetime integral on the past cone.
Work on the periodically extended
line even for times beyond one
turn. For a bound g(s) at time s
the integral costs at most
∫₀ᵗ(t−s)g(s) ds. Put

    H = 1+18R²,    J = 1+3R².

The free wave from f has magnitude
at most 1/n. Iterating v=v_free+D(Fv)
with |F|≤H therefore gives

    |v| ≤ cosh(√H t)/n.

For two sign lists write Δ for
the difference between launches.
The map C↦(1−|C|²)C is J-Lipschitz
on this ball. Bound the two sources
2C v² separately. Iteration of the
receiver difference with zero data
and the intensity bound 2R|ΔC|
gives for t≤T

    | |C₁|²−|C₂|² |
      ≤ 8 R² cosh²(√H T) [cosh(√J T)−1] / (J n²).

This tends to zero even at T=α log n
for 0<α<2/(2√H+√J). This estimate
does not locate the actual time of
separation.

## Why opposite pairs cost two more powers

For the paired family let P(x)=∫₀ˣ f.
It is periodic and

    sup |P| ≤ σ = 48/n².

The small primitive is the key to
two cancellations. Use the coordinates
a=x−t,b=x+t on a past triangle
l≤a≤b≤d, d−l≤2T. Here D integrates
with weight 1/4 in da db.
Below write X≲Y if |X| is bounded
by Y times a polynomial in 1+T with
coefficients depending only on E.
In particular integrating over a
segment of length ≤2T keeps such a
bound. Put Z=cosh(√H T).

**Derivative costs.** On every line
of fixed b,

    C_a(a,b) = C_a(a,a) − (1/4) ∫[a,b] □C(a,s) ds.

The launch value is half the
difference of spatial and time
derivatives. Its L¹ norm on intervals
of length ≤2T is polynomially bounded
by the periodic L² energy estimate.
The source is bounded pointwise.
Thus ∫|C_a| da≲1 at fixed b, with
the same bound along the launch
diagonal. Likewise ∫|C_b| db≲1 at
fixed a. These bounds apply also
to v and by the product rule to F.
Finally C_ab=−□C/4 is uniformly
bounded. No separate bound on second
spatial derivatives is assumed.

**First cancellation.** Set

    V(a,b) = [f(a)+f(b)]/2,    r = v−V.

Then r=D(FV)+D(Fr). Integrating by
parts in a for f(a), and b for f(b),
gives |D(FV)|≲σ. Each boundary
term contains P and the derivative
terms use the estimates above.
Iteration gives |r|≲σ Z. To handle
the derivative of this tail, write

    A(a,b) = ∫[a,b] F(a,s) ds,
    r_a(a,b) = −f(a) A(a,b)/8 + e(a,b),
    |e| ≲ σ Z.

Indeed r_a is −1/4 times the integral
of Fv on that segment. The f(s)
term integrates by parts and the r
term uses its new bound. Also
|A|≲1 and ∫|A_a| da≲1 at fixed b.
For the latter use

    A_a = −F(a,a) + ∫[a,b] F_a(a,s) ds

and reverse the order of integration
for the absolute value bound. The
corresponding b derivative of r has
the same structure with the leading
sign reversed and the other edge
integral.

**Second cancellation.** Put
S=[f(a)²+f(b)²]/4. This term is
identical for all sign choices.
We claim

    |D[C(v²−S)]| ≲ σ² Z².

There are three types of terms.

1. The term Cr² already satisfies
   this by the first cancellation.
2. For C f(a) r integrate by parts
   in a. Boundary terms and the
   term with P C_a r are bounded
   by a polynomial times σ² Z. In
   P C r_a the error e costs the
   same. For the remaining term
   P f(a) C A use P f=(P²/2)' and
   integrate by parts again. The
   derivative of C A has controlled
   L¹ norm. This gives two factors
   of σ. Reflecting the triangle
   gives the estimate for C f(b) r.
3. For C f(a) f(b) first integrate
   in a. The diagonal term contains
   C(b,b)P(b)f(b). Apply the same
   square primitive identity and
   use the initial spatial derivative
   bound. The other edge contains
   P(l) C(l,b) f(b), which integrates
   by parts in b. For the interior
   term P(a) C_a(a,b) f(b), integrate
   in b at fixed a. Both boundaries
   now carry two primitives and use
   the L¹ bounds for C_a at b=d
   and b=a. The interior term uses
   only P(a)P(b) C_ab.

This proves the claim. Although
the waves backreact, we have applied
it separately to the actual fields
in each trial. In the receiver
difference the shared source term
−2S ΔC changes the Lipschitz bound
to at most J+1/n²≤H. The remaining
source difference after applying D
is already bounded by the claim.
Iteration thus gives

    | |C₁|²−|C₂|² | ≲ σ² Z³.

In particular any T=α log n with
0<α<4/(3√H) still gives vanishing
diameter for this family. The proof
allows a receiver trying to follow
the oscillations, for example
C(x,0)=1+f(x) matching one candidate
exactly in its fine structure. Its
gradient energy stays bounded and
the characteristic estimates still
apply. Trying to amplify that pattern
by a factor n would violate the
fixed budget.

## Matching lower bounds

Start the real receiver at C=1 at
rest. Set u=C−1. On 0≤t≤1/32
the following estimates hold for
each sign list.

    |v| ≤ 2/n,    |v−V| ≤ 20 t²/n,
    |u| ≤ 5 t²/n².

To verify them, start with |u|≤1/10
and |v|≤2/n. Then |F|≤20, giving
the second estimate and improving
the first. Also

    □u = −(C+C²) u − 2 C v².

The supremum of |u| through t is
at most (t²/2) times 2.31 times
that supremum plus 8.8 t²/(2n²).
Solving gives the last estimate
and improves |u|≤1/10. Continuity
closes both initial bounds.

The residual □u+2V² is bounded by

    (2.31·5 + 2·1.1·3·20 + 2·5/4) t²/n².

Here we used |v²−V²|≤60t²/n².
The wave integral of s² at time
t is t⁴/12. Hence

    |u+2D(V²)| ≤ 13 t⁴/n²,
    |C²−1+4D(V²)| ≤ 33 t⁴/n².

In the difference between two
launches the two squared single
front terms of V² cancel. The
product term integrates over half
a square. The resulting leading
term in Δ(C²) is

    −(1/4) Δ[(∫[x−t,x+t] f)²]

with absolute error ≤66 t⁴/n².
If the base covers q complete cells
with equal signs in one launch and
alternating signs in the other for
even q, the two absolute integrals
are t/n and zero. Here t=48q/n.
Thus the intensity gap is at least

    (1/4−66t²) t²/n².

For n≥3072 choose q=2⌊n/3072⌋
to compare constant and alternating
signs on that many cells. Then
1/64<t≤1/32, giving the first
matching lower bound. For **any**
two inequivalent lists, some adjacent
sign product differs. Otherwise
propagating from one initial sign
would give the same list or its
negative. Use the corresponding
two cells with t=96/n, giving the
second lower bound, at least
1710/n⁴. These bounds use a known
space and time coordinate on the
movie.

## What this means for observation

With a pointwise adversarial error
budget δ>0, take n large enough
that the diameter bound is below
2δ. For any chosen receiver all
members can produce a common noisy
movie, for example the pointwise
midrange. Even repeated or adaptive
preparations cannot guarantee correct
identification if errors can be
chosen afresh within that budget.
With independent random noise,
averaging might help. The result
also leaves open other observables,
derivative-sensitive norms or growing
energy budgets. It does not defeat
exact identification.

This question comes from the
precision costs in [599](../599-fronts/)
and the problem of measuring the
signal under noise.
Run `python3 resolution.py` then
`python3 check.py --details`.
The [driver](resolution.py) checks
pairwise distances and squared
base integrals. The [checker](check.py)
uses covering balls, reconstruction
from adjacent products, and sums
over opposite-sign rectangles. The
[12 code examples](tests.csv) kept
up to 64 words. The [28 controls](controls.csv)
gave minimum scaled lower bounds of
about .000181 and 1710. They check
the finite calculations. The uniform
upper bounds rely on the argument
above.

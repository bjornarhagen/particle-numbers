# 525 · Fibonacci approximations set a counting limit

**With a fixed golden split, the sharp scale
of tolerable counting mistakes is the cube
root of the nominal wait.** The critical
multiplier is about .552032071474.
Below it every sufficiently large count
can be read. At the multiplier itself, two
different counts can give exactly the same
three peak heights without any sensor error.

Keep [519's detector](../519-split/).
It waits until the first reported high point
below the quarter-lap mark and stores the
following one, b₀. Let

    m=floor(20√[π/(1−b₀/F)]),    F=exp(−5π/8),
    α=(3−√5)/2,                  q=floor(αm).

Count q more returns to store b₁ and a further
m−q to store b₂. Allow independent net errors
in each wait, in either direction. Each stored
height must be a genuine peak measurement,
with continuous brightness errors up to
n^(−3/2). Use the same stored b₀ in the reader.

Why does Fibonacci enter? A counting mistake
changes the fraction of the wait completed at
the middle peak. Two different mistakes can
give very close fractions only if some integers
approximate α especially well. Here consecutive
Fibonacci numbers provide the two parts of
such a fraction. The starting counts themselves
have no required Fibonacci property.

The choice of split matters. With q near √m,
[522](../522-many/) gives a larger scale √m
for tolerable errors. That split fraction
shrinks as the wait grows.

## A finite reader

Use n≥10⁷ and write

    M=m^(1/3),    µ=α(1−α)=√5−2,    ρ=√5 µ/2,
    c⋆ = 3µ/(2 ρ^(1/3)),         K=floor(c⋆ M−3−240/M).

Up to K net errors per part are safe, including
**at least eight per part** from ten million
turns. For any fixed multiplier below c⋆,
K eventually exceeds that multiplier times M.

1. Set xⱼ=−2 log(bⱼ/F) and f=(x₁−x₀)/(x₂−x₀).
2. For each integer pair e₁,e₂ in [−K,K],
   set a=q+e₁ and w=m+e₁+e₂. Keep the pair
   when |wf−a|<71/m.
3. With the unique pair, use r=πw/(x₂−x₀)
   and x=x₀ in [515's two cuts](../515-stride/PLAN.md#prediction)
   to get the starting count.

The [bounds of 522](../522-many/README.md#why-the-rounding-works)
give 19.98√k<m<28.32√k with k=n/(5/2).
Thus M>34. Using .552<c⋆<.553 gives K≥8
and 2K<.001m. Both actual waits are positive
and 19.90√k<w<28.44√k. The phase and gate
estimates there depend on this range and on
the existence of the intermediate peak. They
give |wf−a|<2.45/√k<71/m at the true pair
and guarantee step 3 once w is known.

### Why a second pair cannot pass

Suppose two pairs survive. Their integer
determinant satisfies

    |D|=|a′w−aw′| < 71(w+w′)/m < 150.

If w′=w then a′=a since w>150. Take w′>w
and define h=w′−w, u=a′−a and v=h−u.
Thus |u|,|v|≤2K. Write δ=u−αh and
η=αm−q. Expanding,

    D=mδ+hη+u e₂−v e₁.

Therefore |δ|<(150+4K+4K²)/m<.38 for
M≥34. Both u and v are positive since
α>.38 and 1−α>.38. We can replace the
two errors in the last two terms by the
midpoint of the two pairs without changing
their sum. The midpoint coordinates have
absolute values at most K−u/2 and K−v/2.
Thus

    m|δ| < 150+h+Kh−uv.                                      (1)

The two roots of z²−3z+1 differ by √5.
Consequently δ(δ−√5 h) is a nonzero
integer and |δ|≥1/(√5 h+|δ|). This first
forces h>.65M. Otherwise (1) would imply

    1 < [150/M²+(.553+1/M)·.65] [√5·.65+.38/M],

whose right side is below one at 34 and
decreases thereafter.

Next use uv=µh²+µhδ−δ² and the reciprocal
bound 1/(a+b)≥1/a−b/a² for positive a,b.
After dividing (1) by h we obtain

    K > m/(√5 h²)+µh
        −1−.38µ−.38m/(5h³)−(150+.38²)/h
      > m/(√5 h²)+µh−3−240/M.

The terms on the last line depending on h
have their minimum at h³=m/ρ, with sum c⋆M.
This contradicts the definition of K.

## How Fibonacci numbers make a tie

Let λ=1−α and take any even j with h=Fⱼ≥1000,
where F₁=F₂=1. Use the two smaller Fibonacci
numbers u=Fⱼ₋₂ and v=Fⱼ₋₁, so h=u+v. The
recurrence gives Δ=αh−u=λʲ. Indeed the
signed errors at consecutive indices have
ratio −λ by λ²=1−λ. The quadratic identity
above gives

    Δ(√5 h+Δ)=1,       .44 < hΔ < 1/√5 < .45.

Take d₀=floor(ρh²). Try both d=d₀ and
d=d₀+h, setting m=dh+v. Choose whichever
gives the larger fractional part η=αm−q.
The second trial advances αm by αh²,
equal to hΔ modulo one. Since .44<hΔ<.45
at least one fractional part exceeds .39.
This saving from rounding q will matter at
the critical multiplier.

Compare actual waits d(u,v) and (d+1)(u,v).
Put B=q−du. Their errors relative to the
same nominal waits are

    (−B, B−v)    and    (u−B, B).

The largest absolute change is B. Indeed

    B=dΔ+αv−η,        v=(1−α)h+Δ,

so B/h≥(.263−1/h²)·.44+.236−1/h>.34,
and 2B>v>u.

### Why equality suffices

Set z=m/h³. Then .26<z<.27 and
|z−ρ|≤1/h+1/h². Since d≤zh²,

    B < (µ+z/√5)h + 1/h − η.

The line µ+z/√5 is the tangent to
g(z)=c⋆ z^(1/3) at z=ρ. On [.26,.27],
|g″|=2c⋆/(9 z^(5/3))<2. Hence

    B < c⋆ M + h(1/h+1/h²)² + 1/h − η < c⋆ M.

Thus these errors are already allowed at
the critical multiplier. The ratios B/M
converge to c⋆ since z tends to ρ, η is
bounded and hΔ tends to 1/√5.

### The exact peak heights agree

The two sets of waits have precisely the
form covered by [523's common-height
proof](../523-ceiling/README.md#common-heights-for-proportional-waits).
Here m≥10⁶, 1≤u<h≤√m and d=floor(m/h)
because 0<v<h. In that part of 523 the
quantity t=√m need not be an integer.
Use the even integer

    J=2 floor[(m²−m√m)/(320(d+1)h)].

The two counts Jdh and J(d+1)h grow
without bound. The common first height
sets m by the exact floor, hence also q.
The three reported heights are simultaneous
true maxima for the corresponding launches
by 523's interpolation and fixed point proof.
No brightness error is needed.

For example, [the first pair](controls.csv)
uses h=2584 and waits proportional to
**987 and 1597**. At m=4,553,753,789 the
largest change is 914. The counts
129,602,209,980,486,144 and
129,602,283,522,500,832 can give the same
triple. In the last example B/M is within
.000005 of the limiting multiplier.

## Any other fixed irrational split

For fixed irrational 0<β<1 there are
arbitrarily large integers h with
|hβ−u|<1/h for some integer u. Apply the
[interval argument in 518](../518-band/README.md#why-irrational-angles-also-give-overlaps)
to β. For large h, 0<u<h. Put m=h³,
d=h² and q=floor(βm). Then |q−du|<h+1.
The other leg of d(u,h−u) has the opposite
error since the total equals m. Increasing
d by one changes each error by at most h−1.
Both pairs therefore fit a budget of 2M,
even below the predicted 3M. Apply 523 again.
This gives a general upper bound. Some
irrationals may admit much smaller budgets
for ambiguity on a subsequence.

## Verification

All predictions passed. The [determinant
checks](tests.csv) are for the integer split
alone. The first m is a conservative bound
below the detector range proved above.

| m | q | K | Smallest absolute determinant |
| ---: | ---: | ---: | ---: |
| 39600 | 15125 | 8 | 761 |
| 40000 | 15278 | 8 | 774 |
| 100000 | 38196 | 17 | 559 |
| 1000000 | 381966 | 49 | 943 |
| 1000000000 | 381966011 | 548 | 7347 |

[The driver](golden.py) enumerates differences
u,v, using symmetry to take u≥0. At fixed
difference the determinant ranges about
mu−qh with radius K(|u|+|v|)−|uv|, and the
two extremes are attained at the corners of
the error rectangle. Every checked interval
avoided zero. [The checker](check.py) instead
fixes h≥0. Outside the two integers bracketing
qh/m the absolute determinant is at least
m−4K², larger than the observed minima.
It checks the nearest cases at the four
corners. For h=0 it uses m−2K directly.

The [six Fibonacci comparisons](controls.csv)
use exact integer formulas or guarded radical
estimates. Fractional parts round down and
B/M up in trillionths. The driver brackets
radicals by steps of 10⁻⁶⁰. Here m<10¹⁷,
h²<10¹² and cube root arguments exceed .26,
so even after scaling by m the errors are
below the 10⁻³⁰ guards. The checker uses
integer powers, c⋆³=243√5/20−27, and exact
floor comparisons. Both check the hypotheses
of the analytic argument. The common peaks
are obtained by existence as in 523.

Run in this folder with standard Python.

    python3 -B golden.py
    python3 -B check.py --details

## A deduction after the tests at the optimal split

Changing the split changes the answer.
**A deterministic choice from m alone works
at exactly half the square root of m** for all
sufficiently large counts. [523's upper bound](../523-ceiling/README.md#a-deduction-after-the-tests-about-the-best-split)
rules out any larger fixed multiplier under
the same sensor allowance, even if the
choice can use b₀ directly. The construction
here may need enormous counts.

For this section only, put K=floor(√m/2)
and assume K≥10¹². This eventually holds
by the lower bound on m. Put s=m−4K².
Let p₀ be the nearest integer to s/(2K)−1,
breaking ties upward, and define

    Wₚ = s−2K(p+1).

Since 0≤s<8K+4, we have −1≤p₀≤3 and
|Wₚ₀|≤K. Choose

    x = 200                         if |Wₚ₀|>100000,
        Wₚ₀+500(500+p₀)+750        otherwise.
    q = K+x.

Both branches have 200≤x≤360000.
Use [the determinant reader](#a-finite-reader)
with this q,K. In particular, the first
actual wait is at least 200. The total w
is still between .999m and 1.001m, so the
same estimates give |wf−a|<71/m at the
true waits and recover n once w is known.

The idea is to move the nominal first wait
a little above the maximum counting error.
This keeps the first actual wait away from
zero. It also lets us avoid near coincidences
of two possible fractions.

### Why these offsets work

Write a,b for actual waits, so

    x≤a≤2K+x,    m−2K−x≤b≤m−x.

Suppose another pair a+u,b+v passes the
same ratio test. Order the pairs so u≥0.
As before |D|<150 for D=ub−va.
If u=0, distinct pairs give |D|≥a≥200.
If u≥2, then

    D≥2(m−2K−x)−2K(2K+x)>150.

Thus u=1 and v>0. Put

    r=2K−v,    j=a−2K,    p=j−r.

Here r≥0. From av>m−2K−x−150 and v≤2K
we get j>−1−(x+150)/(2K), hence j≥−1.
Also j≤x. Using a≤2K+x in the same product
inequality gives

    r < (2Kx+2K+x+150)/(2K+x) < x+2,

so r≤x+1. Since b and b+v both fit the
second range we have b=m−2K−x+z for
0≤z≤r. Substitution gives

    D=Wₚ−x+r(r+p)+z.

Therefore |Wₚ|<150+x+(x+1)²<K. Only p₀
can meet this bound. In the first branch
x=200 would force |Wₚ₀|<100000, impossible.

In the other branch substitute its x.
For r≤500 the largest possible D is at most
−250 since r(r+p₀+1) is increasing for r≥0.
For r≥501 the smallest possible D is at
least 251+p₀≥250. Thus no distinct pair
can pass. This establishes the endpoint
without simulation. The count floor is a
sufficient bound only.

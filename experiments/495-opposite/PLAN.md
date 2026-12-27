# 495 · Can two opposite cameras recover the Fibonacci label?

[488](../488-marker/) watched one point and
used the two return heights on either side of a
brightness marker. A ripple can move a return
by much more than the Fibonacci gap. Try two
cameras on opposite sides. They might even
choose **different returns** as their last
peaks above the marker.

## Reading four heights

Use [457's evolution and launch](../457-nodes/PLAN.md)
with n≥10⁷, R=5/2, k=n/R. Require a smooth
real starting phase error ψ with the first
four derivatives of exp(iψ) bounded by 1/4
in physical distance x. Also require

    ψ(x+πR)+ψ(x) = constant.

This allows arbitrary combinations of odd
angular harmonics within the derivative budget.
Take two cameras a half turn apart and supply
the exact marker

    α=(3−√5)/2,    T=πRα,    F=exp(−T/2).

At each camera separately observe raw brightness
I=|u|² continuously from launch, with continuous
report error at most .1/n². Each can use its
own strictly increasing continuous clock covering
the required returns. As in 488, wait for .05,
then .15 and back to .05 using first hits. Keep
the largest report between .15 and the next .05.
Repeat from the wait for .15 until a peak l is
strictly below F. Save l and the preceding peak h.

With exact arithmetic, for a height b set

    w=b/F−1,     v(b)=w−w²/2.

At **each** camera compute

    d=v(h)−v(l),     f=v(h)/d−d/2.

Label the two results by subscripts 1,2. Put

    p=nearest integer to f₁−f₂,
    Q=8 dist((f₁+f₂−p)/2, integers)/(d₁+d₂).

Predict **Fibonacci exactly when Q<1**.
There are no timestamps, upper count bound
or return numbers in these calculations.
We still watch roughly .382n returns per
camera. Accuracy depends on the unknown n.
The golden angle enters via F.

## How the phase determines peak heights

At one camera set

    Δ(t)=[ψ(x+t)−ψ(x−t)]/2,    z(t)=kt+Δ(t),
    A=exp(−t/2),    c=−1+17t/32−3(1−A)/4,
    B=1+5(1−A)/16,    κ=B−c/2+1/16.

Then |Δ′|,|Δ″|≤.25, using the first derivative
of exp(iψ) and the imaginary part of its second
derivative after removing the phase. In particular
|Δ(T)|≤.75. The other camera sees −Δ.
Let m be nearest to nα. Write tⱼ for z(tⱼ)=jπ,
Aⱼ=A(tⱼ) and Hⱼ for the true maximum on
|z−jπ|≤π/2. The reader never uses m or j.
For m−1,m,m+1 the centers are within 5.5/k
of T since 1.5π+.75<5.47. All swings through
m+1 finish by T+7.1/k<3 using 2.9999<T<2.99999.

Write J=I/A, s=sin z, r=cos z and
S=ψ′(x+t)+ψ′(x−t). From [457](../457-nodes/PLAN.md#what-the-camera-sees)
on 0≤t≤3,

    D=B r²−(ks−cr)²+c²s²−A s²r²/4−c S s r,
    |k²(J−1)−D|≤81000/k.                                     (1)

Here |c|≤1 and |S|≤.5. Hence |J−r²|≤(k+3)/k².
The noisy report differs from A r² by less
than 1.02/k. Each swing starts and ends below
.05, and reaches above .15 since A>.222.
On a descending half A r² decreases. On a
rising half A changes by a factor below 1.001.
Thus the report cannot make an extra .05 to
.15 climb on the descent or go from .15 back
to .05 on the rise. The excluded ends of each
swing have true and reported values below .151.
The measured maximum hⱼ therefore differs
from Hⱼ by at most .1/n².

### The peak moves a little from the phase center

For y=k(z−jπ), we have
|t−tⱼ|≤|y|/[k(k−.25)] and |A/Aⱼ−1|≤.51|y|/k².
The scaled brightness k²(I/Aⱼ−1) is at least
−.021 at y=0. On the whole swing it is at most

    2.59−2y²/π²+.52|y|.

Use J≤1.01, (ks−cr)²≥(ks)²/2−c²r² and
|s|≥2|y|/(πk) in (1). Thus the maximum
has |y|<6. In this range

    |k²(t−tⱼ)−y|≤1.51/k,
    |k²(A/Aⱼ−1)+y/2|≤.76/k.

Replace ks−cr by (−1)ʲ(y−c(tⱼ)). The cost
is at most (6³/6+6²/2+6.01·17/32)/k²,
below 58/k². After squaring, and replacing
B r² by B(tⱼ), the combined cost is below
870/k². The last three terms in D cost at
most 45/k²+3/k. Now |k²(J−1)|<54 and the
cross term costs at most .51·6·54/k².
Thus k²(I/Aⱼ−1) differs from

    B(tⱼ)−(y−c(tⱼ))²−y/2

by less than 81005/k. This quadratic attains
its maximum κ(tⱼ) at y=c(tⱼ)−1/4. Consequently

    |k²(Hⱼ/Aⱼ−1)−κ(tⱼ)|<81005/k,
    |k²(hⱼ/Aⱼ−1)−κ(tⱼ)|<.093.                              (2)

For the second line use k≥4·10⁶ and add
.1/(R²·.222). As κ lies between .56 and
1.875, we have k²|hⱼ/Aⱼ−1|<1.97.

## From heights to a fraction of one return

For j≤m−1 we have tⱼ<T−.81/k and at
m+1 we have tⱼ>T+.81/k. This uses
π/2−.75>.82. By (2) all the earlier maxima
are above F and the latter is below. Thus
at each site h=hⱼ, l=hⱼ₊₁ for j=m−1
or m. We include a high exactly on F.

Write aᵢ=(T−tᵢ)/2 for these two peaks.
Then |aᵢ|≤2.75/k and

    |k²[v(hᵢ)−aᵢ]−κ(T)| < .094.                            (3)

Indeed 1+w=exp(aᵢ)hᵢ/Aᵢ. Thus |w|≤2.751/k
and |w−aᵢ|≤6/k². In addition to .093, the
costs on the k² scale are at most

    (1.001·2.75³/6+2.751·1.97+.43·5.5+6·5.501/2)/k

from the exponential tail, its mixed term,
the change in κ and the change from aᵢ² to w².
Here |κ′|≤.43.

Put ρ=aⱼ−aⱼ₊₁ and τ=aⱼ/ρ. By the speed
bound π/[2(k+.25)]≤ρ≤π/[2(k−.25)].
From (3), |d−ρ|<.188/k², so 1.57<kd<1.571.
Since h≥F>l, (2) gives aⱼ≥−2/k² and
aⱼ₊₁≤2/k² by taking logarithms. Thus
−2/k<τ<1+2/k.

Let λ=z(T)/π−j=nα−j+Δ(T)/π. Interpolating
z between the centers gives

    π|λ−τ| ≤ [|1−τ|(tⱼ−T)²+|τ|(tⱼ₊₁−T)²]/8 < 3.79/k².

This follows by expanding both values at T,
using |z″|≤.25. If the two signed errors
in (3) are εⱼ and εⱼ₊₁ then

    k²d(f−τ)=κ(T)−(kd)²/2+(1−τ)εⱼ+τεⱼ₊₁.

The spacing correction d/2 estimates the
common shift in both heights from the wave
and its damping. Since 1.29<κ(T)<1.31 the
right side has magnitude less than .174.
Combining both estimates gives

    πk|f−λ| < .35.                                           (4)

## Why the two clocks never need to agree

Here j₁,j₂ are the return indices selected
at the two sites. The difference λ₁−λ₂
equals j₂−j₁+2Δ(T)/π with |2Δ(T)/π|<.478.
By (4) p is exactly j₂−j₁. The adjusted
average (λ₁+λ₂−p)/2 equals nα−j₂.
Taking distance to the nearest integer deals
with either choice of j₂. Its scaled distance
πk dist(nα, integers) changes by less than
.35 in our estimate. The cutoff in those units,

    πk(d₁+d₂)/8,

lies between 1.23 and 1.24. By [452's arithmetic
gap](../452-native/PLAN.md#why-fibonacci)
the true distance is below .566 on Fibonacci
counts and above 2.2 on all other counts.
This proves the prediction.

## Checks before scoring

Use i=36,37,38,39 and r=1,2,3 in order.
Let n=rFᵢ where Fᵢ is a Fibonacci number.
Then m=rFᵢ₋₂ and only r=1 is Fibonacci.
Use sites θ=x/R=0,π and ψ=δ sin(Lθ).
At zero solve ktⱼ+δ sin(Ltⱼ/R)=jπ for
j=m−1,m,m+1. At π multiply δ by (−1)ᴸ.
In the proof above **all local estimates
through (4)** apply even without opposite
signs. Use synthetic reported heights

    hⱼ=Aⱼ[1+(κ(tⱼ)+.04b)/k²].

These are feasible even independently. The
first bound in (2) costs at most .021 on
the scaled height and Aⱼ<.224. Thus the
required absolute changes cost at most
.061·.224/k²<.1/n². Use constant offsets
on the peak measurement intervals, joining
them continuously at low brightness.

### Opposite shifts

Use the following menu a, then b=−1,0,1.

| a | L | δ |
| ---: | ---: | ---: |
| 0 | 0 | 0 |
| 1 | 1 | .6 |
| 2 | 1 | −.6 |
| 3 | 3 | .1 |
| 4 | 3 | −.1 |

These meet the derivative bounds by [492](../492-break/PLAN.md#where-a-small-perturbation-might-matter).
Give 180 rows in `tests.csv`

    i,r,a,b,n,j1,j2,p,score,call,uncorrected,unaligned

Use offsets j₁−m and j₂−m, then p and Q,
with Q rounded **down** in units of 10⁻⁹.
Give three decisions, 1 for Fibonacci and
0 otherwise. Use the whole rule, omit the
subtraction of d/2 at both sites, then restore
it and force p=0. Use unrounded quantities.

* Predict both offsets zero in case 0 except
  at r=3 with odd i, where both are −1.
  At a=1,4 predict (0,−1), at 2,3 predict
  (−1,0). Predict p=j₂−j₁ throughout.
* Predict Q in (.25,.65), (1.60,2.05),
  (3.85,4.35) respectively at r=1,2,3.
  Thus only r=1 passes.
* Predict uncorrected accepts **only** r=2
  at odd i. Predict unaligned accepts **only**
  r=1 at a=0.

### The same shift at both sites

Set b=0 and L=2. Take c=1,2 in order.
At c=1 set δ=.24 and at c=2 set

    δ=−π(nα−m)/sin(2T/R).

Here |δ|<.26 by the Fibonacci error formula
of [455](../455-onlytime/) and sin(2T/R)>.67.
Both are smooth allowed launches by
[471](../471-early/PLAN.md#two-sites-at-opposite-ends).
The second puts z(T)=mπ at both cameras.
Neither has the half-turn sign reversal.
Give 24 rows in `controls.csv`

    i,r,c,n,delta,p,score,call

Use signed δ rounded down in units of 10⁻¹²,
then p, Q and call as before. Predict p=0.
At c=1 predict Q/k in (.12,.14), including
on Fibonacci counts. At c=2 predict Q in
(.09,.13), including on doubles and triples.

Use two independent standard Python routes
with rational enclosures. Driver uses Machin's
formula, integer square roots, Fibonacci recurrence,
direct time iteration, sine and exponential series.
Checker uses arctangents of 1/2 and 1/3,
Fibonacci doubling and the alternating error
formula, bisection of k(tⱼ−T), half-angle
series and reciprocal exponentials. Check
scalar bounds, peak selection, scores, decisions
and rounding. Compare every row by default and
give extra reporting under `--details`.
Leave disagreements or inadequate precision open.
Retain all forecast misses.

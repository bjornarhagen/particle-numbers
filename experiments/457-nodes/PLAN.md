# 457 · Does the Fibonacci flash survive where the ripple cancels?

[456](../456-ripple/) showed how a fixed
ripple can hide every large Fibonacci
count. At two points the leading
disturbance vanished, but the error
bound was larger than the flash.
Here we keep two further orders and
test the wave **at those points**.

## What to look for

Use [452's equation and launch](../452-native/)
on the ring of radius R=5/2. Let
k=n/R, n any positive integer.
Add a fixed real phase ψ, smooth
and periodic in physical position x.
Write p=exp(iψ). Assume

    |p⁽ʳ⁾|≤1/4 for r=1,…,4

in x, including for every n if the
profile varies. Keep the initial
field eⁱᵏˣ p(x) and its velocity
−5/4 times that field. Set

    α=(3−√5)/2,    T=πRα,    J(t,x)=exp(t/2)|u(t,x)|²,
    Δ(t,x)=[ψ(x+t)−ψ(x−t)]/2.

At T report Fibonacci if J>1.
The two returning parts sample
the original ripple at x±T.
Predict the following.

* If p(x+T)=p(x−T), the rule
  works for **all n≥1,000,000**.
  Even if Δ is within .25/n radians
  of an integer multiple of π,
  k²(J−1) exceeds .5 for Fibonacci
  and is below −2.8 otherwise.
* At exact equality, the limiting
  worst scaled margin of [455](../455-onlytime/)
  is unchanged. Equal incoming
  slopes are unnecessary. We also
  predict an example where the
  brightness itself provably changes.
* For ψ=δ sin(x/R), 0<δ≤1/4,
  scanning for the **brightest**
  point gives false positives on
  twice every sufficiently large
  Fibonacci term. It can be too
  easy to find a bright point.

All these statements concern
the count at launch. Knowing
where the ripple cancels is extra
information. A periodic continuous
ψ always offers at least one such
point because Δ has mean zero.

## Approximate the moving field

Put y=exp(t/4)u and keep 0≤t≤3.
Use

    A=exp(−t/2),    C=17/16,       F(t,y)=Cy−A|y|²y,
    c=−1+Ct/2−3(1−A)/4,
    P=(1−c²)/2+(5−6A)/32.

Then y_tt−y_xx=F(t,y), y_t=−y at
launch. We construct W approximating
y with uniform error below 35,700/k³
for k≥100. Write

    ε=1/(ik),       W=eⁱᵏˣ Σⱼ eⁱʲᵏᵗ Σ_{l=0}³ εˡ w_{l,j}.

Use σ=+1,−1, pσ=p(x+σt), with
p′σ the spatial derivative. Set
Lⱼ=j∂t−∂x, D=∂tt−∂xx. Only
the following entries are needed.

    w₀,σ = pσ/2
    w₁,σ = σc pσ/2
    w₂,σ = −(P pσ+σc p′σ)/2
    w₂,3σ = Hσ = −A pσ² conj(p₋σ)/64
    w₃,3σ = 3σc Hσ−L₃σ Hσ/4

### Why the third harmonic appears

After removing the exponentials
the wave operator is

    (j²−1)/ε² + 2Lⱼ/ε + D.

The order −1 terms vanish since
Lσ pσ=0. Also D pσ=0.
On applying F to the leading
field the common eⁱᵏˣ remains.
At σ the result is (C−3A/4)pσ/2.
At 3σ it is 8Hσ. This gives
exactly the order zero terms of
the wave operator, using 2c′=C−3A/4.

At order one each force coefficient
is multiplied by jc. In the cubic,
the indices add with the conjugated
index subtracted. Conjugating ε
reverses its sign as well.
For σ the wave operator gives

    D w₁,σ+2Lσ w₂,σ = σ(c″/2−P′)pσ
                         = σcc′ pσ.

The two p′σ terms cancel. For 3σ
the result is 2L₃σ Hσ+8w₃,3σ,
as required. This last correction
is needed even though we will drop
order three in the final picture.

At t=0 the sums over j at orders
0,1,2 of the field are p,0,0
respectively since P(0)=−1/32.
For the velocity the order −1 sum
vanishes and the order zero sum
is −p. At order one the time
derivative of w₁ sums to c(0)p′
and the j w₂ sum is its negative.
This checks the launch through
exactly the orders needed below.

### Explicit error for the whole ring

For an array of coefficients write
r for the total number of x and t
derivatives. For each mode bound
the largest absolute derivative of
order r uniformly, and sum the bounds
over modes. The product rule gives
binomial convolution for these
bounds, including for products with
conjugation. Here is a convenient
table for the four arrays.

| l | r=0 | 1 | 2 | 3 |
| --- | ---: | ---: | ---: | ---: |
| 0 | 1 | .25 | .25 | .25 |
| 1 | 1 | .8 | 1.75 | 2.75 |
| 2 | 1.3 | 1.85 | 3 | 5 |
| 3 | 1 | 1 | 1 | 3 |

For example each derivative through
order three, including the value,
of c and P has magnitude at most
one. Use −1≤c≤1, |c′|≤17/32
(keep this for row one),
|c″|≤3/16, |c‴|≤3/32, and the
formula for P. For H the bounds
through order four over both signs
are (1,2,3,5,11)/32 by the product
rule. Then L₃σ/4 costs at most
one extra derivative. Verify the
entries by rational arithmetic.

Remove only eⁱᵏˣ and let the norm
be the uniform absolute bound plus
that of the first spatial derivative.
Time exponentials do not change
either bound. This norm is
submultiplicative. The leading
field costs at most 1.25, the
change in W at most 1.84/k and
the part from orders two and three
at most 3.2/k². Thus after removing
orders zero and one from F(t,W),
the cost times k² is at most

    (C+3·1.25²)3.2 + 3·1.25·1.84² + 1.84³/k.

The remaining wave-operator terms
cost at most 2(3+5)+2(1+3)/k
from D on the last two rows,
plus 8(1+1) from 2L₃σ on the
last row, on that scale. This bounds the
whole residual by 64/k² in the
stated norm. At launch the velocity
error costs at most

    [(2+3)+3(1+1)+(1+1)/k]/k² < 12/k²

in this norm. For the field at
launch use just the absolute error
≤1/k³.

Compare y with W by [the characteristic
formula in 456](../456-ripple/PLAN.md#a-bound-uniform-in-position-and-phase).
The half integral of a carrier
eⁱᵏˣ times an envelope of the stated
norm B on an interval of length
2s costs at most max(1,s)B/k by
parts. Thus all terms from launch
and residual together cost

    [1+3·12+64∫₀³ max(1,s) ds]/k³ = 357/k³.

No derivatives of the unknown
error are used. Since |W|≤17/16,
until the first error of 1/16
the force difference is bounded
by three times the error. The
iteration in 456 multiplies the
last estimate by at most
cosh(3√3)<100. This excludes
the first exit for k≥100 and
gives the claimed uniform error.
The same local existence and
continuation argument applies.

## What the camera sees

Let z=kt+Δ and S=ψ′(x+t)+ψ′(x−t).
Remove the common phase kx plus
the mean of the two incoming
phases. The first three field
terms in real powers of 1/k are

    cos z,      c sin z,
    P cos z+(A/32)cos(3z)
       −(c/2)S sin z
       +i(c/2)[ψ′(x+t)−ψ′(x−t)]cos z.

The last, imaginary part cannot
change brightness through second
order. Define B=1+5(1−A)/16
and s=sin z, w=cos z. Squaring
and using cos(3z)=w(1−4s²) gives

    |k²(J−1)−D₂| ≤ 81,000/k,                                  (1)

    D₂ = B w²−(ks−cw)² + c²s²−A s²w²/4−c S s w.             (2)

Indeed through order two the field
differs from y by at most 35,701/k³,
and both lengths are below 9/8.
The omitted products cost at most
(4+4/k)/k³ by the coefficient table.

### The same gap at an exact node

At T, [452](../452-native/PLAN.md#why-fibonacci)
gives 0<c<1/64, .222<A<.224,
1.242<B<1.244. Also |S|≤1/2.
For n≥10⁶, (1) and the last three
terms in (2) together cost less
than .222, using |sw|≤1/2.
With Δ at most .25/n from πℤ,
k|s| changes by at most .1 from
the pure case.

* On Fibonacci counts k|s|<.666
  and B w²>1.24. Then
  1.24−.682²−.222>.5.
* On the other counts k|s|>2.1
  and 1.244−2.084²+.222<−2.8.

At exact equality p+=p−, on any
sequence with bounded k|s| the
difference from the pure scaled
gap tends to zero by (1) and (2).
When k|s| tends to infinity
the scaled brightness difference
from threshold tends to minus
infinity for both launches.
Thus the limiting worst signed
margin of 455 agrees. These
arguments apply along subsequences
and need no convergence of the
slopes themselves.

## When a brighter point fools us

Use ψ(x)=δ sin(x/R) for fixed
0<δ≤1/4. Its nodes include
x/R=π/2 and 3π/2. Now take
n=mFⱼ with m=1,2 and angular
offset θ=x/R−π/2 in radians.
Let nθ tend to h along one
parity of j. Define

    g=δ sin(πα)/R,      f=π/(R√5),      a=(−1)ʲ m² f.

Then Δ=−δ sin(πα) sin θ.
Subtracting πmFⱼ₋₂ from z leaves
an angle whose product with k
tends to a−gh by [455's recurrence](../455-onlytime/PLAN.md#why-only-two-times-survive).
Changing the signs of s,w together
does not affect D₂. Therefore the
limit of k²(J−1) is

    B−(a−c−gh)².

At the opposite point replace h
by −h. The mean of the two limits
is B−(a−c)²−g²h². Choose h=(a−c)/g.
The first limit becomes B, positive
even at twice a Fibonacci term.
This is also the limiting **maximum**
for either sequence. At maximizing
points k|s| must remain bounded
by (2) and this lower bound, so
the last three terms of (2) tend
to zero and the upper limit is
at most B. The readings at two
opposite sites need not agree.

## A skew ripple

Take ψ(x)=[sin ξ+sin(2ξ)/4]/4,
ξ=x/R. This profile and the pure
sine above satisfy the derivative
bounds. For each r=1,…,4 use
|ψ⁽ʳ⁾|≤[(1/R)ʳ+(2/R)ʳ/4]/4,
retaining the separate bounds
.15, .08, .048, .032. Check
the resulting bounds for p by
the product rule on p′=iψ′p.

Set γ=πα. Take the node 0<ξ<π/2
with r=cos ξ solving

    r+(cos γ)(2r²−1)/2=0.

The left side increases through
zero between 0 and 1/2. Here
Δ=0. The two incoming slopes
differ since their difference is
−sin ξ sin γ(1+2r cos γ)/(2R).
They are not opposites either.
Their sum is

    S=(1−2r²)sin² γ/(4R)>0.

The first discrepancy in (2)
relative to the pure input at the
same count is −c S sin z cos z.
At n=Fⱼ+1 this tends to a strictly
negative value, since z modulo π
tends to γ. The sign becomes
provable even with **both** error
allowances of (1).

## Finite certificates

These are bounds from the field
equation, with no input files.
Use the predicted center D₂ in
(2), recording it in units of
10⁻⁹ rounded down. Use unrounded
intervals to decide signs. Give
+1 if strictly positive and −1 if
strictly negative **after** allowing
the full error in (1). Give zero
if those bounds include zero.

Use δ=2⁻ᵇ at b=2,6,10, then
j=31,…,41, then m=1,2. Keep this
order in `tests.csv`, 66 rows:

    b,j,m,n,node,peak,opposite,mean,s0,s1,s2,s3

Use the sine ripple. Give centers
for θ=0, θ=(a−c)/(gn), that
second site's opposite, and their
two-site mean (the last two
individual readings combined).
Here peak means our proposed
offset, not an optimizer at finite
n. Give the corresponding four
signs. Predict

* node and mean positive at m=1
  and negative at m=2,
* peak positive on all 66 rows,
* opposite negative for m=2.
  At m=1 predict unresolved at
  j=31,32,34 and otherwise positive
  for even j and negative for odd j.

For the skew ripple use j=42,…,50
and n=Fⱼ. Save nine rows to
`controls.csv` in order:

    j,n,slope,node,double,change,s0,s1,s2

Record S in the same 10⁻⁹ units,
the centers at the node for n
and 2n, and the difference of
centers for the skew and pure
inputs at n+1. Use 162,000/k at
that last count for the difference.
Predict the first two signs +1,−1,
then unresolved differences through
j=45 and strictly negative from
j=46. Keep all misses, including
for the unresolved forecasts.

### Two routes

Use independent standard Python
calculations. Verify the coefficient
and residual bounds by rational
arithmetic. The driver evaluates
(2) directly, using Machin's
formula, integer root, exponential
series, the alternating error
αFⱼ−Fⱼ₋₂=(−1)ʲ((√5−1)/2)ʲ,
Taylor bounds for trigonometric
functions, the positive quadratic
root for r and the simplified S.

The checker uses dyadic intervals
with at least 150 bits, root and
node bisection, π from 4 times
the sum of atan(1/2) and atan(1/3),
reciprocal exponential, direct
phase subtraction and small-angle
series followed by doubling. It
forms the three field terms first,
expands brightness from them and
uses the unsimplified slope sum.
In addition, check the cancellations
of the order −1, zero and one
equations and the initial orders
by formal coefficient arithmetic.
Require certified floors, guards
and classifications, including
when the mathematical allowance
straddles zero. If intervals are
too wide or methods disagree leave
the affected claim open. Verify
every row by default, with extra
reporting under `--details`.

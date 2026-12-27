# 612 · Fewer observation sites, worse conditioning

**One receiver and 8B+3 sites suffice
for carrier bandwidth B.** We can
untangle overlapping Fourier bands
from their outer edges. In one family,
lowering the receiver frequency by
just one gives genuinely different
carriers with identical records
through order eight. Their ninth
derivatives give different answers.

The price is precision. For the
decoder here, even an error only in
the seventh derivative can grow
exponentially with bandwidth. The
result concerns exact identification.

## What one launch must determine

Use the same length 96 ring and
[equations as 607](../607-pattern/).
The receiver C starts at rest at a
known positive profile G. Let S=G²,
U=C², and write v for the complex
carrier, regarded as two real fields.
At launch v and p=v_t have Fourier
indices of magnitude ≤B in powers
of z=exp(2πix/96). Put λ=2πi/96.
Read U and its time derivatives up
to order seven at equally spaced
points. Use ordinary time derivatives
for numeric subscripts.

    I=|v|²,  f=1−2U−16I,  □=∂tt−∂xx,
    □v=f v,    □C=(1−U−2I) C.

We want the dot products of v, p
and q=v_x. The entries I,I_t/2,
I_x/2 are immediate from I and I_t.
Let X=q·q, Y=p·p, J=q·p denote
the others. Once recovered they
identify the inputs up to a single
rotation or reflection. This uses
the [analytic continuation argument
of 591](../591-phases/README.md#from-local-data-to-global-orientation).
If v vanishes identically we also use
8|p_x|²=2 I₂,xx−I₄+8 f Y.

## Turning the equations into triangular systems

The compact observables in 607 are

    D=□I/2−f I = Y−X,
    W=D_t−f I_t = 2p·q_x−2q·p_x,
    R=D_tt−f(I_xx+I_tt)+f_x I_x−f_t I_t,
    L=R_t+2 I_xt f_x−I_t f_xx.

Their launch identities are

    R=B₀−4 f X,
    L=B₁+f M+8 f_x J−4 f_t X.

B₀ and B₁ are sums of products of
two carrier fields or their spatial
derivatives. They have bandwidth
n=2B, as do X,Y,J. The other
unknown M has a useful identity.

    M = 2v·p_xx+2p·q_x−4p_x·q−4X_t
      = I_xxt−16q·p_x
      = I_xxt+4W−8J_x.

The second line uses X_t=2q·p_x.
The third uses J_x=q_x·p+q·p_x.
After X is known form

    H₁ = L−f(I_xxt+4W)+4 f_t X
       = B₁+8(f_x J−f J_x).

Let S have degree r>n. Then f has
degree r and known nonzero coefficient
f̂(r)=−2 Ŝ(r). In R look at index
r+j for j descending n,n−1,…,0.
B₀ vanishes there. The only unknown
X coefficient is X̂(j), with multiplier
−4f̂(r). All remaining terms use
X̂(l) with l>j. In H₁ repeat this
procedure. The multiplier of Ĵ(j)
is 8λ(r−j)f̂(r), again nonzero.
Negative coefficients follow from
reality, or from the opposite end
as in the formal tests. Finally
Y=D+X.

### Required samples

Use N=2(r+n)+1 sites. As in 607
recover I₀ through I₅ in order. At
step j use the known lower orders
and initial profile to express Uⱼ₊₂
as a known function minus 4S Iⱼ.
For instance the exact receiver
equation gives

    □U = 2(1−U−2I) U + Δ,
    2U Δ = U_t²−U_x².

Differentiating j times needs U
through j+1 on the right, and the
only new I term is −4S Iⱼ. Thus
we obtain samples of Iⱼ. For j≥2
the next compact observable equals
Iⱼ/2 plus known terms. Interpolate
I, I_t, D, W, R, L in turn as
trigonometric polynomials, undo the
known terms and obtain the next U
derivative. This keeps all spatial
derivatives available for the next
step. We never interpolate the raw
higher derivatives of U.

Indeed the first four compact
observables have bandwidth ≤n and
the last two ≤r+n. This follows
from the identities, with f_t=−16I_t
at launch. Fourier interpolation
at N sites therefore loses no modes.

| Design | Receiver | Frequency | r | Sites |
| --- | --- | --- | --- | --- |
| 607 | G=3+zᴷ+z⁻ᴷ | K=4B+1 | 8B+2 | 20B+5 |
| 0 | G=3+zᴷ+z⁻ᴷ | K=B+1 | 2B+2 | 8B+5 |
| 1 | S=3+zᴴ+z⁻ᴴ | H=2B+1 | 2B+1 | 8B+3 |

Design 1 uses G=√S≥1. It can have
infinitely many harmonics. Its
receiver intensity derivatives are
rational expressions after using the
Δ identity. For positive B the new
designs also work where 607's
isolated bands would overlap.

Put κ=2π/96. The launch gradient
energies of the two receivers are
96κ²K² and at most 96κ²H²/4.
For the latter use G_x=S_x/(2√S).
Both require increasingly fine
spatial control. These costs exclude
the potentials, carrier preparation
and sensors. With fixed derivative
order the Laurent numerators have
O(B) indices and ordinary convolutions
and the two triangular inversions
take O(B²) arithmetic operations,
with O(B) coefficient storage. Dense
Fourier evaluation also fits this
count. Coefficients need not fit
in a fixed number of bits.

## A one-step reduction that fails

In design 1 take H=2B with B≥1,
and prepare

    v=zᴮ−z⁻ᴮ/8,     p=±i v.

Both are periodic and band limited.
I=65/64−(z²ᴮ+z⁻²ᴮ)/8. At launch
the high coefficients cancel from
f, leaving a constant. The two
carriers share v but have opposite
J=±63κB/64. No common orthogonal
map can relate them. Time reversal
exchanges them, so all even orders
of U agree.

To see why even seven derivatives
fail, let A=∂xx+f₀. Here Av=c v,
Ap=c p with c=f₀−κ²B². Since
I₁=U₁=f₁=0, the carrier jets start

    v₂=c v,   v₃=c p,
    v₄=c²v+f₂v,   v₅=c²p+3 f₂p.

These follow in order. Orthogonality
of p and v gives I₃=0 after computing
v₃, hence f₃=0 since U₃=0, and
similarly I₅=f₅=0 after computing v₅.
The receiver identity above therefore
gives U₃=U₅=U₇=0. This holds at
every site, no matter how dense the
observation grid.

At the next two orders

    v₆ = A(f₂v) + terms parallel to v,
    v₇ = 3 A(f₂p) + terms parallel to p.

Hence the only contributions to I₇
are

    6 v·A(f₂p) + 14 p·A(f₂v)
      = (−12+28) J ∂x f₂.

This uses v·p_x=−J. Thus
U₉=−4S I₇=−64 S J ∂x f₂. Its
spatial function is nonzero. Indeed

    f₂ = −2 S_xx + S_x²/S
         − 4(1−S−2I) S − 16 I₂,
    I₂ = 2(1+c) I.

The leading power of S² ∂x f₂ at
index 8B has coefficient 12Bλ,
from 4S²+8IS in f₂. The rational
term becomes a polynomial after
differentiation and multiplication
by S² and reaches only 6B. This
proves the first distinction at
order nine. The same example with
B replaced by h handles every even
H=2h≤2B.

In design 0 with K=B the same
carrier cancels f̂(2B), breaking
the leading division. Yet now
f̂(B)=−12. Write c(x)=f₀(x)−κ²B².
The first two carrier formulas
still hold but at orders four and
five the c² terms become A(cv)
and A(cp). Thus

    I₅ = 2v·A(cp)+10p·A(cv) = 16 J ∂x f₀,
    U₇ = −64 S J ∂x f₀.

So this pair can be separated.
These countertests do not establish
an optimal site count, or settle
all choices of lower frequency.

## Why the shorter design can be fragile

For design 1 with r=n+1,
v=zᴮ+z⁻ᴮ and p=0 consider a single
measurement error

    ΔU₇=−S sin(2nκx)/5.

Its magnitude is at most one. All
earlier readings are exact. Thus
ΔH₁=ΔL=−ΔU₇/(8S)=sin(2nκx)/40.
This lies inside the interpolation
band. The relevant high coefficients
of f are −2 at r and −16 at n,
with nothing else at positive
indices. Put gⱼ=κ ΔĴ(j). The
descending equations give gₙ=0.
At j=n−1 the right side divided by
i is −1/80 and the multiplier of
gₙ₋₁ is −32, giving gₙ₋₁=1/2560.
The scripts test the opposite sign
of the planned disturbance, flipping
all gⱼ and leaving the absolute gain
unchanged. For either sign,

    gⱼ = −8 (n−j−1)/(n+1−j) gⱼ₊₁
    |g₀| = 8ⁿ⁻¹ / [1280 n(n+1)].

The product of the fractions
telescopes. The negative edge
agrees at zero. The corresponding
absolute error in the constant
coefficient is

| B | Error for the given disturbance |
| ---: | ---: |
| 1 | .01592 |
| 3 | 9.313 |
| 5 | 14565 |
| 8 | 1.544·10⁹ |
| 10 | 4.096·10¹² |

Scaling this disturbance scales
the error by the same factor.
For fixed accuracy this example
costs about six additional bits
per increment of B asymptotically.
This is a weakness of this particular
edge decoder. The disturbed data
can violate remaining consistency
conditions, for example Y=0 here
requires J=0. A constrained estimator
could behave differently. The wider
spacing in 607 avoids this recurrence.

## Reproduction and verification

The [driver](edge.py) uses Laurent
primitives from [607](../607-pattern/pattern.py).
It evolves both carrier factors and
the receiver intensity by the wave
equations and the Δ recurrence. It
stores exact fractions with denominator
an integer times a power of S.
Observations expose only the numerator
folded modulo zᴺ−1 with its known
denominator. This is equivalent to
samples because S never vanishes
on the circle. Before interpolation
the correction terms are added and
the remaining powers of S divided
out cyclically. Every compact result
is checked against its grid values.
Every recovered mode is also compared
to direct products of the input.

All [192 tests](tests.csv) passed
at 11,13,19,21,27,29 sites. The
integer values λ=1,…,8 test formal
identities, with conjugation by
reversing the input modes before
differentiation. As in 607 each
time derivative through order seven
has degree at most seven in λ.
The known spatial denominators are
independent of λ. Even in the
triangular equations for J all matrix
entries contain the same single λ
factor. Thus one can clear it once
by solving for λJ. The checksums in
the plan are for these formal values.

In the [60 controls](controls.csv)
the driver uses λ=1,…,10 and replaces
i by 1 **only** in p=±iv, with
opposite multiplier for the conjugate.
Then J for the positive launch becomes
−63Bλ/64. Orthogonality v·p=0 and
the differentiation rules persist,
though p·p becomes −I. The leading
coefficient of S times the positive
minus negative record at its first
difference was

| Design | Order | Index | Coefficient |
| --- | ---: | ---: | ---: |
| 0 | 7 | 5B | −1512 B²λ² |
| 1 | 9 | 8B | +1512 B²λ² |

These are formal checks. The
physical distinction follows from
the separate calculation above.

The [checker](check.py) recomputes
the dot products by sums over mode
pairs. For the controls it uses
ordinary mixed derivatives at the
formal point zᴮ=2, propagating C
divided by its initial value there.
No Laurent division or Δ equation
is used. It checks the first differing
order and the derivative formula
there, and uses the highest powers
in the formulas for the tabulated
coefficient. Both scripts test the
noise recurrence through B=10.
All [forecasts](PLAN.md) passed.

    python run.py 612
    python -B experiments/612-edge/check.py --details

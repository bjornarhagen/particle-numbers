# 589 · Are the ties at different times?

**Yes. The switching work ties first,
the receiver energy next and the
incoming fourth moment last.** At the
receiver energy tie even the two
slopes of that same response have
opposite signs. This is a local
computer-assisted result in the
classical switched model. It applies
to any of 585's exact incoming
collisions in the small rectangle.

Use the [585 rectangle and common
release](../585-reversal/README.md#an-incoming-collision-in-a-smaller-rectangle).
The two products can agree on carrier
energy, momentum and charge. Let T
be the start of [582's contact](../582-quartic/README.md#the-experiment)
with a fresh receiver. Keep the
duration h fixed, 0<h≤2⁻¹⁶. Define

    X(T) = ∫ |v(s,T)|⁴ ds,
    Z(T) = E_C/(2h²),   Y(T) = W/(2h²).

E_C is the energy of the receiver
after separation. W is the work of
switching off the interaction. Turning
it on costs zero for a blank C. A
prime denotes a derivative with
respect to T. Δ denotes matching
minus opposite signs.

As in [586](../586-changes/) the
change concerns a family of experiments.
The free incoming wave is the same
for every T for a given preparation.
We vary when it meets the receiver.
Observing the same separated receiver
later would give a constant E_C.

## Enclosing a true derivative

The free wave v has velocity w. Regard
the real and imaginary parts as two
components with pointwise dot product.
The slope is

    X′ = 4 ∫ |v|² (v · w) ds.

We bound this expression directly.
Differentiating an error bound on X
would give no such guarantee.

Use the [585 free trajectory proof](../585-reversal/README.md#checking-free-evolution),
including the shared coupled solution,
16 launch cells per product and the
[569 arithmetic assumptions](../569-certificate/README.md#what-the-computation-assumes).
Write R for the energy error with
mass λ=9/8. On every step R<.001.
The measured growth bound g<.13
implies the modulus envelope V<.11
since 1+48V²≤λ²+2λg. The position
L² envelope is below .35. The velocity
has norm below .64 by the free energy
bound √.4 on the true solution plus
the error tube.

### Spatial quadrature and stability

The same bounds cover segments to
the spatially truncated polynomials
used below. For position the envelopes
include .001 slack over the candidate,
well above the truncation costs. For
velocity √.4+.001+768·10⁻⁸<.64.
Use the L² gradient bounds for X′
in either the grid or continuum norm,

    L_v = 12·.11²·.64,     L_w = 4·.11²·.35.

Indeed variation of |v|²(v·w) in v
costs at most 3|v|²|w| per unit
pointwise variation. The energy
error contribution is at most
√((L_v/λ)²+L_w²) R < .085 R.

In 585, the sum of L² norms of the
time coefficients above spatial mode
N/4 is below 10⁻⁸ for N=3073. Their
time derivative costs at most 768
times as much, since the polynomial
has degree 12 on a step of size 1/64.
The omitted low array in the position
has norm below 10⁻¹² and is constant
in time within the step. Remove the
high modes so that the spatial degree
of the quartic product is below N.
Its grid sum then integrates exactly.
Pay to restore the modes in both
continuous and grid norms, which agree
on individual input fields. This costs
at most

    2 (L_v + 768 L_w)·1.001·10⁻⁸

including the omitted low part. The
supremum change in position in these
comparisons is below 6·1.001·10⁻⁸
by the trigonometric norm inequality.

### Both parts of each time interval

The [driver](slope.py) forms all 49
coefficients of the grid quartic
against normalized time z∈[0,1]. It
first takes the coefficients of |v|²,
forms their matrix of inner products
and sums along the antidiagonals.
It differentiates this polynomial and
multiplies by 64 to get the slope in
model time. Every monomial zʲ is
nondecreasing. On a subinterval take
the lesser and greater endpoint terms
separately for **each** coefficient
before summing.

If θ=j is the latest release tick in
a cell, T=k/64 occurs at phase
p=1−j/256 in the corresponding free
step. For all of [k/64,(k+1)/64],
use [p,1] on this step and [0,p] on
the next. Enclose all 32 pieces per
sign and row. The [first table](tests.csv)
uses ticks k=960 through 999.

To bound arithmetic error in the
grid slope, take absolute values of
all products before summing. By
Cauchy–Schwarz, the pointwise dot
products still cost at most the
products of the two vector lengths.
Use the sums of coefficient maxima
for two factors and of L² norms
for the other two. The sum of absolute
paths costs at most

    64·48·.11²·.35² < 4.56.

This includes differentiation and
arbitrary endpoint choices per term.
Each product sees fewer than 10,000
roundings, including 3073 spatial
terms, powers, products and sums.
The absolute error under 569's
binary64 assumptions is below 10⁻¹⁰.
Taking minima and maxima does not
amplify this bound even if the
selected endpoint changes. Allow
10⁻⁹ for arithmetic, outward table
rounding and replay differences of
up to two last units at scale 10⁻¹².
With spatial quadrature included,
the total allowance is

    .085 R + 3.5·10⁻⁷.

## How contact changes the slopes

Here t is elapsed time in contact.
Dots indicate differentiation with
respect to the start T at fixed t.
All norms below are spatial L² norms
unless marked otherwise. The coupled
equations are

    C_tt − C_ss = −2J,   J = C I + (C²−1) C/2,
    v_tt − v_ss = F,     F = (1−2C²−16 I) v,
    I = |v|²,           I₀ = I(0).

The initial C is 1 at rest. The
carrier takes its free position and
velocity at T. From [582's positive
combined energy](../582-quartic/README.md#keeping-both-fields-bounded),

    ‖(v,v_s,v_t)‖ ≤ √.4 < .64,   |C−1| ≤ .07t².

The variation bound of 582 gives
sup |v(t)−v(0)|² ≤ (.64t)²/96+1.28·.64t
< .004². Thus |v|<.12 in contact.
Consequently

    ‖I‖ ≤ .077,  ‖I_s‖, ‖I_t‖ ≤ .154,  ‖F‖ ≤ .80,
    ‖J−I‖ ≤ .72t²,   ‖J‖ ≤ .08.

For J−I use √96·.07t² times
.12²+2.01·1.00001/2. For |r|≤h−t
the translated J(s+r,t) differs from
I₀ by at most .154(t+|r|)+.72t²
in norm, below .16h.

One useful projection needs no bound
on second spatial derivatives. Expand
I_tt and integrate the Laplacian
term by parts against I₀. This gives

    |⟨I₀,I_tt⟩|
      ≤ 2 [.12²·.4 + .154·.12·.64 + .12²·.64·.80]
      < .052.

The terms use respectively the sum of
the squared velocity and gradient
norms, the derivative of I₀, and F.
Also X′=2⟨I₀,I_t(0)⟩.

### Accounting for the disturbed wave

Both (v̇,Ċ) and (v_t,C_t) solve the
same linearized coupled equations.
The initial positions of their
difference are zero. The initial
velocities are (0,2I₀). Indeed the
carrier acceleration at contact
equals its free acceleration since
C=1, whereas C starts accelerating
at −2I₀ independently of T.

These derivatives are legitimate here.
The [smooth launch and finite time
solution](../569-certificate/README.md#the-continuous-model)
give differentiable free initial
states in the energy norm. For a
difference quotient in T, subtract
the linearized solution. The cubic
Taylor remainder before division is
quadratic in the state change in
L², using the energy norm to bound
one factor uniformly. The coupled
energy estimate first bounds the
change by O(|δT|) and then gives a
vanishing error in the quotient.

The force Jacobian has norm below
12 on these fields. For example, its
diagonal blocks have norms below
3 each, and the off-diagonal blocks
have norm 4|C||v|<.49. In the energy
norm with unit mass the growth
rate is below 7. Hence the velocity
difference has norm at most
.154 exp(7t)<.155. Integration gives
‖(v̇−v_t,Ċ−C_t)‖≤.155t. Integrating
the C source along characteristics
also gives ‖C_t‖≤.16t, ‖C−1‖≤.08t².
Therefore

    ‖Ċ‖ ≤ .315t,   ‖İ−I_t‖ ≤ .038t,
    ‖J̇−I_t‖ ≤ .36t,    ‖İ‖, ‖J̇‖ ≤ .16.

For the third inequality differentiate
J and use the bound

    1.00001·.038t + .07t²·.154
    + .315t [.12²+(3·1.00001²−1)/2].

Translating I₀ in the inner product
with I_t costs at most .154²|r|.
Using the second derivative projection
and the J̇ estimate gives

    |⟨I₀,J̇(s+r,t)−I_t(s,0)⟩| ≤ .024|r| + .08t.

### From the source to the readouts

Use the [characteristics of 582](../582-quartic/README.md#two-traveling-derivatives).
At t=h define

    A± = −(C_t ± C_s)/(2h),      D = (1−C)/h².

Each A is an average of J(s+r,t)
along r=±(h−t). D is its average
over the cone |r|≤h−t with measure
dr dt/h². Each of A± and D differs
from I₀ by at most .16h in norm and
has norm ≤.08 and start derivative
norm ≤.16. The preceding projection
error averages to at most .052h for
each A and at most .08h for D.

Writing angle brackets for spatial
inner products, we have

    Z = (‖A+‖²+‖A−‖²)/2 + ‖C²−1‖²/(8h²),
    Y = ⟨D, (1+C) I(h)/2⟩.

Differentiate Z. In each squared
norm, replacing A by I₀ in ⟨A,Ȧ⟩
costs .16²h, then use the .052h
projection bound. Differentiate the
potential directly. Thus

    |Z′−X′| ≤ [2(.16²+.052)
                + 2.01·.08·1.00001·.315/2] h < .22h.

For Y′, first ignore (1+C)/2. In
⟨Ḋ,I(h)⟩ the change of I costs
.16·.154h and the projection .08h.
In ⟨D,İ(h)⟩ the change of D costs
.16²h and the projection costs
(.052+.038·.077)h. Reinserting the
factor and its derivative costs at
most .035h²·2·.08·.16 +
.315h·.08·.12²/2 < .001h. Hence

    |Y′−X′| < .22h.

## Resolving the small difference between ties

The slope bounds alone do not tell
us which tie comes first. For that
we need the first corrections to
both contact values.

For Z expand the squared norms of
A± about I₀. The quadratic remainder
costs at most .16²h². In the linear
terms, the two translations have
opposite directions. Their average
projected against I₀ differs from
untranslated I(t) by at most
.154² r²/2 ≤ .012r². To see this,
write the projected centered second
difference as minus the inner product
of first differences of I₀ and I(t)
and divide by two. Translation of J
instead of I costs .077·.72t² < .056t².
Taylor expansion in t of the projected
I(t) has remainder at most .026t².
The averages of t² and (h−t)² are
both h²/3. The linear time term uses
mean t=h/2. Including the potential,

    |Z−X−hX′/2| ≤ [.16² + 2(.012+.026+.056)/3
                     + (2.01·.08)²/8] h² < .10h².

For Y−Z use energy balance. The change
in the isolated carrier energy during
contact equals W−E_C. The extra force
2(1−C²)v gives the exact formula

    Y−Z = h⁻² ∫₀ʰ t² ⟨(1−C²)/(2t²), I_t⟩ dt.

For every intermediate t>0 the first
factor in the inner product differs
from I₀ in norm by ≤.16t+.035t²·.08
<.161t by the D bound with h=t.
Replacing the inner product by X′/2
therefore costs (.161·.154+.052)t.
After integration,

    |Y−Z−hX′/6| < .025h².

In the [controls](controls.csv), expand
the X′ bounds by .22·2⁻¹⁶ each way
for either contact slope. The delta
columns bound either slope difference
between the two signs. XE and EY are
lower bounds obtained by rounding down
the right sides using the upper ΔX′
bound and h=2⁻¹⁶ in

    (ΔX−ΔZ)/h ≥ −ΔX′/2 − .20h,
    (ΔZ−ΔY)/h ≥ −ΔX′/6 − .05h.

All columns after tick are in units
of 10⁻¹² per unit model time.

## Results

Every [prediction](PLAN.md) passed.
On the entire bracket from 974/64
to 977/64 the following bounds hold.
Values are in units of 10⁻⁶ per unit
time and rounded outward.

| Response | Matching slope | Opposite slope | Matching minus opposite |
| --- | ---: | ---: | ---: |
| X | −39.54 to −30.06 | 7.48 to 15.44 | −54.62 to −38.00 |
| Z or Y | −42.90 to −26.70 | 4.12 to 18.79 | −61.33 to −31.29 |

The differences are strictly decreasing.
By [585's endpoint bounds](../585-reversal/README.md#what-the-bounds-imply)
all three are positive at the left
endpoint and negative at the right.
Each has **exactly one** zero here.
The smallest XE and EY bounds are
15.952785 and 5.571908 in the same
units. Thus throughout this bracket,

    ΔY < ΔZ < ΔX.

By the slope bounds the zero times
obey T_Y<T_Z<T_X, with
T_Z−T_Y>.09h and T_X−T_Z>.26h.
For example at T_Z the remaining
ΔX is at least 15.95·10⁻⁶ h and
decreases no faster than 61.33·10⁻⁶.
The local expansions also give
T_Z=T_X−h/2+O(h²) and
T_Y=T_X−2h/3+O(h²) as h tends to
zero. Indeed the slope bounds and
uniform expansions first put the
shifts within O(h), then Taylor
expand ΔX about its simple root.

At the receiver tie W is strictly
lower for matching signs, so by
energy conservation the outgoing
carrier energy also differs when
incoming energies agree. Even across
the entire bracket the difference in
outgoing carrier energy is bounded
above by −2h³·5.57·10⁻⁶ in that case.
At maximum h the guaranteed separation
is only about 4·10⁻²⁰ in raw energy.
The protocol needs extraordinary
resolution to exploit such a bound.
We do not rule out other crossings
outside this neighborhood.

### From discrete starts to continuous starts

The two X slopes have the requested
opposite signs on [964/64,995/64].
Our bounds give opposite Z and Y
slopes on [967/64,990/64]. Outside
these intervals some bounds straddle
zero. This does not establish that
the true slopes change sign there.

An **exploratory** consequence is
stronger than the discrete result of
[586](../586-changes/). Integrate the
contact slope bounds for 1/8 time unit.
For a start k/64 the bound on each
change is the sum of eight consecutive
slab bounds divided by 64. For any
start between k/64 and (k+1)/64 it
is the corresponding convex combination
of these sums since the bounds are
constant per slab. A strict sign on
two adjacent sums extends to every
intermediate start, even if some short
pieces are individually inconclusive.

For every **real** T from 965/64 to
985/64, including the exact receiver
tie, Z decreases for matching signs
and increases for opposite signs on
shifting T to T+1/8. The guaranteed
absolute change exceeds 9.82·10⁻⁸ in
Z. At maximum h this permits independent
raw energy errors of 2.28·10⁻¹⁷ per
reading, over four times the earlier
allowance. The same sign argument
extends one tick farther on each side
with a smaller margin.

Reproduce the extension in this
directory with Python.

```python
import csv
with open("controls.csv", newline="") as f:
    rows = list(csv.reader(f))[1:]
    bounds = {int(t): (-int(b), int(c)) for t, a, b, c, *_ in rows}

def margin(k):
    return min(sum(bounds[j][i] for j in range(k, k+8)) for i in range(2))

print(min((margin(k), k) for k in range(965, 986)))
print([margin(k) for k in (963, 964, 986, 987)])
```

The minimum was 6289593 at k=985,
before dividing by 64. The four
neighboring sums were −3891782,
2701576, 1320302 and −3883009.

The result also survives taking both
readings from **one** carrier, with
two fresh receivers. The argument of
[586](../586-changes/README.md#reusing-one-carrier)
bounds the state error at the second
start by R<13·10⁻¹². Its estimates
only need separated contacts in the
covered time range. For this use we
must compare actual Z values directly,
since adding the entire error of a
short contact to each derivative-based
prediction could lose the margin.

The perturbed wave still has modulus
below .12 throughout contact by the
.004 change bound. Compare the second
coupled solution to a fresh trial
starting at the same time. By the same
unit-mass estimate as for the linearized
equation, its energy norm difference
is at most R₁=1.001R throughout. The
receiver difference starts at zero,
so ‖δC‖≤h R₁. Thus
‖δJ‖≤(1.04h+.24·1.00001)R₁<.25R₁.
Each A changes in norm by at most
.25R₁. Using its norm bound and the
potential estimate,

    |δZ| ≤ (2·.08·.25 + 2.01·.08·1.00001 h/2)R₁
          < 10⁻¹².

This leaves the quoted rounded margin
unchanged. An actual pair of contacts
still needs timing, receivers and
switch work. This argument does not
differentiate a perturbed trajectory
through later contacts.

## Checks

The [checker](check.py) shares the
585 solution and residual proof.
It independently forms the slope
polynomial by multiplying the
coefficients of |v|² and v·w. It
also evaluates those fields first
at four times on each free step in
the target range. It recomputes the
contact margins with exact integer
arithmetic and checks both endpoint
signs in the saved 585 table.

The independent challenge uses
[585's central launch](../585-reversal/README.md#checking-the-computation)
on a spatial finite difference grid
of 24 points per unit with 512 time
steps per unit. At each of 40 slab
midpoints evaluate the slope directly
from the fields. Compare to centered
differences of X, Z and Y using
offsets ±1/8192 and RK4 contacts
of length 2⁻¹⁶ on copies. Check both
expansion remainders as well. These
tests can expose errors, but the
certificate uses the continuous
estimates above.

The largest summed discrepancy between
polynomial coefficients was below
4.30·10⁻¹⁹. The independent slopes
were inside the intervals by more
than 3.37·10⁻⁶ for matching signs
and 3.68·10⁻⁶ for opposite signs.
The direct and centered X slopes
differed by less than 7.82·10⁻¹³.
The numerical maxima of |Z′−X′|/h
and |Y′−X′|/h were below 5.21·10⁻⁵.
The two expansion errors divided by
h² stayed below 4.42·10⁻⁵ and
1.16·10⁻⁵ respectively.

    python run.py 589
    python -B experiments/589-slope/check.py --details

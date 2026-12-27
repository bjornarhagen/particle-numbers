# 446 · Just one early maximum at half weight?

The second short arrow rises, turns
around and returns to its old length.
[443](../443-equal/) confined all the
early reversals to a quarter of a
time unit. Could the arrow have
reversed several times in that window?

We predict **one** maximum. We also
test how closely the two linear
growth rates predict its time,
the time of the return and the delay
between them. We will use 443's
saved errors, with a new estimate on
acceleration. A small velocity error
by itself need not preserve the number
of turning points.

## Setting and forecasts

Take only [440's complete wave](../440-midpoint/PLAN.md#one-complete-motion)
with equal weights, in the clock of
[443](../443-equal/PLAN.md#predictions-and-limits).
On the ring of length 16π,

    u_tt+u_t/2=u_xx+(1−|u|²)u,     u(t,−x)=conj(u(t,x)).

Use Q for the stationary double dip.
Write

    g(t)=u(t,8π)−Q(8π).

This is the gain in length through
t=7. The field at the site is real
and stays **positive** through that
time. We make no statement about
later extrema or arbitrary launch
errors. All conclusions here assume
the complete [440](../440-midpoint/)
checks and [443's full replay](../443-equal/PLAN.md#independent-checks).

From 440 and 443,

* g′>0 through t=3.75, g′<0 on
  [4,7], and g returns to zero
  just once through time 7, at
  t_R in (5.9,6),
* [the initial reading](../440-midpoint/)
  gives 3.19611682·10⁻⁸<g(0)
  <3.19611684·10⁻⁸.

We predict

    −2·10⁻⁸ < g″ < −1.3·10⁻⁸     on [3.75,4].                 (1)

Thus g′ would vanish at just one
time t_V in the whole interval
−∞<t≤7. The gain would be largest
at that time.

[427](../427-drift/coefficients.csv)
gives λ, Λ, δ=Λ−λ and ρ=Λ/λ.
The leading displacement is

    P(t)=exp(λt)[1−exp(δ(t−ℓ))]/32,     ℓ=log(16)/λ.

Its maximum, return and delay occur
at or have values

    t_v=ℓ−log(ρ)/δ,       t_r=ℓ,       t_r−t_v=log(ρ)/δ.        (2)

These statements follow by setting
P′ and P to zero. Predict absolute
errors below .0002 on each time
and below .0004 on the delay.
Separately test errors below 10⁻⁵
for all three, with no dependence of
(1) on the success of those sharper
forecasts. Predict a maximum gain
between 6.7·10⁻⁸ and 6.9·10⁻⁸.

## Start one more derivative in the remote past

We use only the numbers already
controlled in 440. First we work
up to t=0. Take its comparison
field W with the exact constant
and degree-one coefficients and
its finite proposal W₀. Use

    z=exp(λt),     w=exp(δt)−1,     r=2⁻⁸⁰,      S=2¹⁶⁰,
    R=W_tt+W_t/2−W_xx−(1−|W|²)W,
    f=u−W,         v=f_t+f/4,       d=1.3·10⁻²⁰.

The two [coefficient arrays](../440-midpoint/PLAN.md#a-finite-proposal-with-two-small-variables)
are indexed by powers z^j w^k.
Each has sum of sup norms below
1.18. For the spatial derivatives
the sum is below 118 since

    28(4+.17)+2·10⁻²¹<118.

Here finite coefficients have
physical frequencies at most 28,
and 440's bounds (6) on replacing
the constant and first degree are
9·10⁻²² for fields, 2·10⁻²¹ for
their first spatial derivatives.

### The differentiated residual

We claim

    ‖R_x‖∞ ≤ 4·10⁻¹⁸ z².                                     (3)

Repeat [440's residual split](../440-midpoint/PLAN.md#require-a-smaller-residual)
with one spatial derivative. The
degrees j=0,1 still vanish exactly
in R.

1. In (7) there the finite residual
   uses frequencies at most 84. This
   costs at most 84·10⁻²³ after
   division by z². The change of
   rates in the time derivatives
   on the higher coefficients of W₀
   costs at most 28·12000r·.17.
2. For k≥3 in the finite cubic use
   the Fourier absolute sums. At
   least two factors have j≥1. Their
   total with the other factor is
   bounded by 12·.17²+.17³<.36,
   using |q|₁≤4 for the proposed
   stationary field q. Here j≥k
   for the full products. As in 440,
   z |t|³<14 and |w|≤δ |t|. Thus
   the differentiated tail costs at
   most 84·.36·14·(1.73·10⁻⁷)³.
3. For every k together, replacing
   the finite cubic coefficients
   by the comparison ones costs
   at most

       3 [1.18²·2·10⁻²¹ + 2·1.18·118·9·10⁻²²].

   Indeed subtract products by changing
   one factor at a time and apply
   the derivative to each factor.
   This uses the summed sup bounds
   also for the conjugates.

The three allowances sum to less
than 4·10⁻¹⁸. This proves (3).

### Differentiate the forcing integral

Set A(v)=(17/16)v−|v|²v, acting
on the real plane. Then

    (∂t∓∂x)(v±f_x)=−(v±f_x)/4+A(u)−A(W)−R.

On the segment between u and W,
whose lengths stay below 1.2, the
operator norms of the first two
derivatives of A are below eight.
For the second derivative use six
times the length. The bounds of
[440, (9)–(10)](../440-midpoint/PLAN.md#from-residual-to-error)
give

    ‖f‖∞≤55d z²,        ‖v±f_x‖∞≤441d z².

Both f and f_x are continuous with
these representatives. Thus

    ‖∂x[A(u)−A(W)−R]‖∞
      ≤ [8·441d + 8·118·55d + 4·10⁻¹⁸] z² < 10⁻¹⁵ z²

using A′(u) f_x and [A′(u)−A′(W)] W_x.
In the characteristic integral
from −∞ in 440 this is an integrable
bound on the spatial derivative of
the forcing. Characteristic shifts
preserve the sup norm. Differentiation
under the integral and continuity
therefore give

    ‖v_x±f_xx‖∞ ≤ 10⁻¹⁵ z²/(2λ+1/4) < 10⁻¹⁵ z².               (4)

We differentiate **after** passing
to the integral from −∞. There
is no need to assume any second
derivative bound on omitted initial
data at a far negative time.

## Pass through the cut

Let p,b be the field and physical
velocity saved in 440. We check
that each differentiated
characteristic of the error against
this pair has magnitude below
2·10⁻¹⁵ at the cut.

For the stationary part,

    ‖Q_xx−q_xx‖∞ ≤ 10⁻²² + [1+3(1+r)²]r < 2·10⁻²²

by [402, (3)–(4)](../402-branch/PLAN.md#a-contraction-on-the-even-frequencies)
and the equation for Q.

For each exact growing field P_i
and its finite counterpart p_i,
write −y_i for the eigenvalue of
the stationary linearization M_Q.
By [440, (4)](../440-midpoint/PLAN.md#narrow-the-input-errors),

    ‖(M_Q+y_i)p_i‖∞ ≤ E_i/8 ≤ 2.1·10⁻²²/8.

This follows before applying the
L² factor eight in [402, (7)](../402-branch/PLAN.md#the-mode-that-alternates).
Indeed the potential error is below
9r and the parameter error below
20r. The potential in M_Q+y_i has
operator norm below three since
|Q|≤1 and 0<y_i<1. Thus

    ‖(P_i−p_i)_xx‖∞
      ≤ 3·8.4·10⁻²¹+2.1·10⁻²²/8 < 3·10⁻²⁰.

Also |(p_i)_xx|₁≤28·4=112 by the
frequency and derivative bounds.

Apply [440, (6) and (13)](../440-midpoint/PLAN.md#save-the-cut-for-a-later-experiment).
The finite trimmings there have
frequencies at most 28. Thus

    ‖W_xx−p_xx‖∞ ≤ 2·10⁻²² + 28·10⁻²¹ + 449·28²/S
       + (3·3·10⁻²⁰ + 2·112·3·10⁻²²)/32 < 4·10⁻²⁰,
    ‖W_tx−b_x‖∞ ≤ 2·10⁻²¹ + 28·560r·.17 + 28·10⁻²¹
                  < 4·10⁻²⁰.

For the second line time differentiation
on degree one has norm below one.
Changing rates on the finite proposal
costs 560r·.17 before a spatial
derivative. Finally ‖W_x−p_x‖∞
is below 4·10⁻²¹ by 440. Combining
these with (4) proves our claimed
initial bound.

## Continue to time four

Switch to W,R,f,v of the **step
polynomials** of [443](../443-equal/PLAN.md#use-the-same-polynomial-steps-as-395)
for t≥0, using the same definitions
of these errors. The field and
velocity of W start at the pair
p,b, with both agreeing exactly
at subsequent joins. The equalities
of the spatial traces also hold
after differentiation. We need
only steps n=1,…,32 for the new
acceleration bound.

Read yₙ,kₙ,Uₙ from the complete
motion calculations (9)–(10) of
443. On each step these bound the
state norm, characteristic errors
and sup residual respectively.
In particular

    ‖f‖∞≤yₙ,   ‖f_x‖∞≤kₙ,   ‖f_t‖∞≤kₙ+yₙ/4.

All residual frequencies have
magnitude at most 576/8=72 and
Uₙ bounds their absolute sum by
the calculation in 395. Hence
‖R_x‖∞≤72 Uₙ. Since |W|≤2, the
sum of squared Fourier coefficients
is at most four at any time. Thus

    ‖W_x‖∞ ≤ 2 √(Σ_{m=−192}^{192} m²)/8 < 600.

Use the same characteristic integral
as above on each closed step, now
from its start. The spatial derivatives
of the incoming data are continuous
by (4) and induction. The first
and second derivatives of A have
norms at most 12 and 13 for lengths
up to 2+1/32. Put

    c₀=2·10⁻¹⁵,
    cₙ=cₙ₋₁+(12 kₙ + 13·600 yₙ + 72 Uₙ)/8,
    aₙ=cₙ+(kₙ+yₙ/4)/2+12 yₙ+Uₙ.                              (5)

Integrating the differentiated
forcing gives ‖v_x±f_xx‖∞≤cₙ.
The length of the step is 1/8.
The equation for f now gives

    ‖u_tt−W_tt‖∞≤aₙ

including limits from within the
step. Here the derivative of the
original force (1−|u|²)u also has
norm at most 12. These calculations
give continuous u_xx and u_tx. The
equation then gives continuous u_tt
even though W_tt can jump, since
u_xx,u,u_t have matching traces.
Equivalently the continuous second
derivatives obtained in distributions
give classical derivatives.

### The sign of acceleration

Keep 443's numbers

    a=.46645413,     d₀=.00000017206649,    l₀=2.77258872,
    tₙ=(n−1)/8,     τ=8(t−tₙ),      T_j(x)=Σ_{k=0}^j x^k/k!.

Use [443's polynomial](../443-equal/PLAN.md#compare-the-rates-on-the-entire-early-interval)

    Aₙ(τ)=d₀ T₃₅(a tₙ) (l₀−1−a t) T₁₆(aτ/8)/32.

Let pₙ be fit24 in units of 10⁻²⁴,
an upper bound on the absolute sum
of coefficients of W_t(t,8π)−Aₙ.
The difference has degree at most
17 in τ. Thus the absolute error of
its physical time derivative is
bounded by 136 pₙ. This uses the
**coefficient** bound from 443.
Merely bounding the values on a
real interval would not justify
this derivative estimate.

On steps 31 and 32 the negative
physical derivative of Aₙ is

    (a d₀/32) T₃₅(a tₙ)
        · [ T₁₆(aτ/8) − (l₀−1−a t) T₁₅(aτ/8) ].

It lies strictly between 1.39·10⁻⁸
and 1.9·10⁻⁸. Indeed
−.1<l₀−1−a t<.024. For the lower
bound the bracket is at least .976
and T₃₅≥T₇(3.75a)>5.7. For the
upper use 1.1 exp(4a)<1.1·6.7 for
the product after the prefactor.
Bound exp(1.9) by T₂₀ and twice
the next term for the tail.

Thus to prove (1) it suffices to
check at both steps

    aₙ+136 pₙ < 9·10⁻¹⁰.                                     (6)

## Turn slope errors into time windows

Let qₙ be transfer24 in units
of 10⁻²⁴ for n=1,…,56. From (11)
of 443,

    |g′(t)−Aₙ(τ)|≤pₙ+qₙ

through each such step. Define

    s=(l₀−1)/a ∈ (3.75,3.875),      r₀=l₀/a ∈ (5.9,6),
    B(t)=d₀ exp(a t)(r₀−t)/32.

The s and r₀ here refer to the
rounded numbers in 443. They differ
from the linear times in (2).
All Aₙ agree with B′ up to 10⁻²¹.
Indeed T₃₅ and T₁₆ each have error
less than 10⁻¹⁵ here using twice
the next term at 3.5 and .06.
Use both factors below 32 and
|l₀−1−a t|<2.

Since A₃₁ vanishes exactly at s
and the maximum satisfies (1),

    |t_V−s| ≤ (p₃₁+q₃₁)/(1.3·10⁻⁸) =: D_V.                    (7)

Use the mean value theorem on
g′ between t_V and s. It suffices
that they both lie in [3.75,4].

Use 440's opening bounds g₋ and
g₊ on g(0), and put

    H₀=max(|g₋−B(0)|,|g₊−B(0)|),
    Hₙ=H₀+Σ_{k=1}^n (p_k+q_k+10⁻²¹)/8.

Then |g−B|≤Hₙ for 0≤t≤n/8 by
integration.

On [5.9,6] we have g′<−7·10⁻⁸.
Use 443's error in (2) against P′
and its (6) against B′. Here

    −B′ ≥ 14·.97·d₀/32 > 7·10⁻⁸+1.01·10⁻¹⁰,

since exp(5.9a)>14 by the positive
terms through degree six. As
B(r₀)=0, the mean value theorem
on g now gives

    |t_R−r₀| ≤ H₄₈/(7·10⁻⁸) =: D_R.                            (8)

Finally g(t_V)≥g(s) and B(s)≥B(t_V).
Both times are in [0,4]. Hence

    |g(t_V)−B(s)| ≤ H₃₂,      B(s)=d₀ exp(l₀−1)/(32a).        (9)

This last comparison avoids any
need to insert the uncertain time
t_V into a rapidly growing factor.

## Frozen finite checks

Use only [443's steps.csv](../443-equal/steps.csv)
and [427's coefficients.csv](../427-drift/coefficients.csv)
at these paths or with the same names
beside the programs. Check their SHA-256
in this order,

    327c44efdf2471f1cc93695a8d88f1dee1a65d34a1fbc73e2053215ca3cd454b
    cfa9364289d75090d884ec1eb168531144b18d55011ed706c8fc4cf7dfd28406

and their headers, integer fields and
352 and 14 ordered indices respectively.
Use rows 4,5,6,7 of coefficients for
λ,Λ,δ,ρ in units of 10⁻²⁴. Check the
last two by taking the difference
and quotient with the adverse endpoints
and rounding out on this same grid.

For n=1,…,56 take yₙ=complete96/2⁹⁶ and

    Uₙ=(e0+e1+64 e2)/(64 S³),       S=5·2⁹⁶

from steps.csv. Check 0<yₙ<1/32,
0<cap≤2S, nonnegative e0,e1,e2,
fit24≥0 and the exact k96 recurrence
(10) of 443 from k₀ rounded up
on that grid. Here k96 is kₙ·2⁹⁶.
Recheck transfer24 by rounding
(kₙ+yₙ/4)·10²⁴ up to an integer
and require

    slack24=10¹⁴−10¹²−fit24−transfer24>0.

These checks use the existing audit
of the time polynomials in 443.

### Two integer tables

Write `curvature.csv` with fields

    n,u24,c24,a24,perturb24,h24

in increasing order n=1,…,56. Round
Uₙ, cₙ, aₙ, aₙ+136 pₙ and Hₙ upward
in units of 10⁻²⁴. Use zeros for
the three columns c24,a24,perturb24
past step 32. Keep the recurrences
for c and H exact. In H₀ take g₋,g₊
from the strict opening bounds in
this plan. Test (6) using perturb24.
As extra precision forecasts require
yₙ<10⁻¹⁵, kₙ<10⁻¹³, u24<10¹¹ and
a24<10¹⁴ for n≤32. These four extra
checks are separate from (6).

Write `windows.csv` with fields

    index,low,high,model_low,model_high

using units of 10⁻¹⁸ throughout.
Take D_V from (7) and use the saved
h24 upper bounds in (8),(9).
The first pair of endpoints gives,
in index order 0 to 3,

    s ± D_V,
    r₀ ± D_R,
    (r₀−s) ± (D_V+D_R),
    B(s) ± H₃₂.

For the second pair use (2) for
the first three rows and put two
zeros for the last. Use adverse
endpoints independently for each
quotient with positive arguments
and for the difference t_r−log(ρ)/δ.
Round lower endpoints down and upper
endpoints up, once at the end.
Test time and delay predictions by
the largest absolute difference
between any point of one saved
interval and any point of the other.
Compare both saved maximum endpoints
to the predicted gain range.

### Independent calculations

Use rational arithmetic. In
`maximum.py` propagate the bounds
directly and use positive terms.
Compute log(16) from

    8 Σ_{j=0}^{31} 1/[(2j+1)3^(2j+1)]

with tail ≤9/(65·3⁶⁵). For log(ρ)
take x=(ρ−1)/(ρ+1) and sum
2x^(2j+1)/(2j+1) for j=0,…,7
with tail ≤2x¹⁷/[17(1−x²)].
These are obtained by integrating
the geometric series for 1/(1−x²).
For exp(l₀−1) use T₄₈ and at most
twice the next term for the tail.

In `check.py` sum the contributions
to each cₙ and Hₙ independently
from the inputs. Use Horner's rule
with

    log(16)=4 Σ_{j≥1} 2^(−j)/j

through j=128 and bound the tail
by 8/(129·2¹²⁹). For log(ρ)
use the alternating powers of ρ−1
through degrees eight and nine.
Obtain exp(l₀−1) by taking reciprocals
of the alternating bounds T₄₉(1−l₀)
and T₄₈(1−l₀). The omitted absolute
terms decrease in both alternating
series. Require that both ends of
each auxiliary enclosure give the
same requested rounding.

Both programs check all forecasts.
Keep any misses visible, distinguishing
(6), the extra precision checks,
each of the two time tolerances
and the height. Compare every saved
integer in the independent replay.
Use `--details` on the checker for
additional reporting only.

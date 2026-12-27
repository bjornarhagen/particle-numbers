# 481 · Can two drops replace a calibrated clock?

[473](../473-trigger/) used one drop to half brightness
with an accurate clock. Suppose each camera has its own
unknown positive clock rate. We predict that two drops
at each of three sites give the whole count. The rate
must be constant between the two drops. We pay for this
freedom with finer measurement precision.

## What to read

Keep [457's damped wave, push and smoothness limits](../457-nodes/PLAN.md#what-to-look-for).
Write R=5/2, k=n/R and n≥10⁶ with no upper limit.
The starting field exp(i[kx+ψ(x)]) has velocity −5/4
times itself. The first four derivatives of exp(iψ)
have magnitude ≤1/4 in distance x. The extra phase ψ
is smooth and periodic. Put d=ψ′, p=k+d(x), h=1/p.

Place three cameras a third of a lap apart. Allow each
a fixed position error of .005 in distance. Monitor raw
brightness B=|u(t,x)|² continuously from launch, with
continuous report error up to .001t². Record the first
times t₁,t₂ at which reported brightness reaches

    cos² a,  cos² b,      a=π/8,  b=π/4.

The displayed elapsed times at one site are

    τᵢ=λ(tᵢ+ξᵢ),    λ>0 unknown,   |ξᵢ|≤.001tᵢ³.

Only λ must agree within the pair. The budgets are
in true equation units. They include threshold and
timing errors. We assume an identified launch instant,
known dynamics and exact processing. Unknown clock rate
does not grant a way to set a fixed digital resolution
for all possible counts.

### Two corrections to the crossing

Use C(q)=cos q, S(q)=sin q. Define

    F(q)=−S(q)−q C(q)/4,
    G(q)=13q S(q)/32+C(q)[q²/32−S(q)²/8].

For α=a,b set

    Aα = 1+α cot(α)/4,
    gα = [−C(α) Aα²/2−Aα F′(α)+G(α)]/S(α),
    Dα = Aα/α,    Eα = gα/α.

Use these two combinations

    D = Da−Db = 4/π + √2/4,
    H = Eb−Ea+Db D.

At each camera compute

    z=1−2τ₁/τ₂,       p̂=D/z+H/D.                             (1)

Round R times the average of the three p̂ to get n.
The clock rate cancels. A free cosine with no damping,
push or force would give z=0 for every count. In this
wave the initial velocity after removing damping
contributes 4/π and the raw brightness decay contributes
√2/4 to D. This gives an absolute scale. H also includes
the force and matters to the last few turns.

## Deriving the crossing times

Write q=pt. Up to q=.796, t≤2·10⁻⁶ and t≤.8/k.
The characteristic estimate [in 472](../472-ceiling/PLAN.md#keep-the-force-in-the-first-picture)
uses only this small upper bound on time in deriving
its 8t³ error. In raw brightness it gives

    |B−exp(−t/2) W²| ≤ 8t³,
    W=C(q)−h S(q)+h²[5q S(q)/32−C(q) S(q)²/8].

Thus |B−C(q)²|<.00002 since h≤.000002501.
The first crossings are in |q−α|≤.01 for both
levels. Indeed cos² is decreasing throughout and
its slope magnitude exceeds .68 within each bracket.
By [473](../473-trigger/PLAN.md#a-local-picture-up-to-the-event)
we also have |B′+p sin(2q)|<6. Hence

    .68/h < −B′(t) < 1.001/h

in those brackets. These statements about the
true motion apply also when locating the first
crossing of a noisy, possibly nonmonotone report.

Let

    M=C(q)+h F(q)+h² G(q),    q*α=α−h Aα+h² gα.

We have |exp(−t/4)W−M|≤.1h³ by expanding the
exponential. Bound the three remainders in units
of h³ by .2³/6, .2²/2 and .25·.2. At q*α the
terms of orders one and two in h in M−C(α) vanish
by the definitions of Aα,gα. Both Aα<1.25 and
0<gα<2. In particular |q*α−α|≤1.251h.
Using |F′|≤1.45, |F″|≤1.7, |G′|≤1.5 the remaining
error on this scale is below

    1.251³/6+1.25·2+2h+1.45·2+.85·1.251²+1.5·1.251 <10.

It follows at uα=h q*α that

    |B(uα)−C(α)²| ≤ [8·.8³+2.01·10.1]h³ < 25h³.               (2)

The derivative bound now gives |ptᵢ−q*α|≤37h³
for perfect reports. With all the stated errors,

    |τᵢ/(λh)−q*α| ≤ [(25h+.001·.8²)/.68+.001·.8³] h²
                       < .0016 h².

### Inverting the ratio

Consequently Yα=τᵢ/(λαh) is

    Yα=1−Dα h+(Eα+eα)h²,   |ea|≤.0041,    |eb|≤.0021.

Use 1.62<D<1.63, −1.32<H<−1.27,
0<Db<1.53, 0<Eb<1.1 and Yb>.99999.
Since z=1−Ya/Yb, writing z=Dh+(H+r)h² gives

    r Yb = eb−ea + [H Db−D(Eb+eb)]h − H(Eb+eb) h².

Thus |r|<.0063. We have z>0 and

    |p̂−p| ≤ [|r|+|H(H+r)|h/D]/[D−|H+r|h] < .004.

The [three-site slope average](../471-early/PLAN.md#why-averaging-three-works)
has magnitude below .185. Each position error costs
at most .005/4 in d. The total count error is below
2.5(.185+.005/4+.004)<.476.

## What can go wrong?

**One level or too few sites.** A single level alone
cannot work even on a pure launch. Changing the clock
rate can match its one timestamp at any count. Even
two levels can fail at two opposite cameras. Use
[473's pair of launches](../473-trigger/PLAN.md#how-could-this-fail)
at n,n+1 with ±δ sin(2x/R). Each ring gives the same
two true times at both sites x=0,πR. For δ=.24,.26
the two p values differ by −.016 then .016. The two
estimates (1) must therefore exchange order. They
vary continuously by strict crossing and continuous
dependence of the wave. At some δ the ratios agree
exactly. A change of clock rate matches both times.

**Precision even with a whole ring of cameras.**
Take pure launches at n and n+1. Denote quantities at
the larger count by primes here. Let z,z′ use exact
times. Since h′=h/(1+.4h), the bound on r gives

    .63h² < z−z′ < .68h².

Choose clock rates 1 and t₂/t₂′ to match the second
times. To match the first times too, the larger count
would need its first event reported at true time
s=t₁ t₂′/t₂. But

    0<t₁′−s=t₂′(z−z′)/2 < .273 h′³ < 6 t₁′³.

Thus errors of 6t³ in the timestamps can suffice to
hide a turn. Alternatively keep perfect timestamps.
Set the brightness error to

    [cos²a−B_larger(s)](t/s)²

through t=.5h′, taper its coefficient linearly to zero
by .6h′, then keep zero. This is within 2t² since
s>.38h′ and |B_larger(s)−cos²a|≤1.001·.273h′².
Indeed s stays in the first bracket by (2) and the
time difference just proved. The error slope there
has magnitude at most 4t, so the first crossing is s.
Neither level is crossed early outside its bracket by
the same comparison with cos². These ambiguities
allow different unknown clock rates between launches.
The powers t³ and t² in the two budgets matter.

## Checks before scoring

For n=10⁶, 1,346,269, 102,334,155, 10¹², 10¹⁸ in order
use the [five profiles of 473](../473-trigger/PLAN.md#checks-before-scoring)
j=0,…,4. At θ=x/R these add 0, .26 sin(2θ),
−.26 sin(2θ), .1 sin(3θ), −.1 sin(3θ), respectively.
Use exact sites at θ=0,2π/3,4π/3 with clock rates
1/7,1,19/3 respectively. For each n,j take s=−1,0,1
then w=−1,0,1 in nested loops. At each site use

    σᵢ=uα+εᵢ s·.0003h uα²,
    τᵢ=λ(σᵢ+εᵢ w·.0008 σᵢ³),   ε₁=1, ε₂=−1.

These are possible reports from the full wave. At
σᵢ the necessary brightness change divided by σᵢ²
is below 25h/.38²+1.001²·.0003<.001 by (2).
As in the precision example keep that coefficient
constant across each bracket and interpolate between
them. This gives the two first events.

In `tests.csv` give 225 rows

    n,j,s,w,shift,first,call,alone,omit

Give the three-site estimate in turns minus n and
the first camera estimate minus n. Round down in
units of 10⁻⁹. Use unrounded values for the nearest
integer calls, also giving the three-site result
if H/D is omitted. Predict every call correct,
|shift|<.302, alone=n+1 at j=1 and n−1 at j=2,
n otherwise. Predict omit=n+2 throughout.

In `controls.csv` give one row per n in the same order

    n,rate,gap,move,naive,bits

Use both pure counts n,n+1 with times uα. Let
z*=1−2ua/ub and L=ub/ub′. Give k(L−1),
k²(z*−z*′), (ua′−ua/L)/ua′³ and (4/π)/(k z*)
respectively in the same 10⁻⁹ units. The last
uses only the inward velocity part of D. Predict
(.399,.401), (.649,.652), (4.20,4.24) and (.78,.79)
respectively. For gap require the same interval for
the exact dynamics. Allow 300/k on either side
since |z−z*|≤150h³ by 37h³ on each q, using
q₁<.403 and q₂>.775. Give the least integer l≥0
with 2⁻ˡ≤.001[.38/(k+.4)]³, a sufficient timestamp
resolution expressed in true time units for the
pair. Predict 70,72,91,130,190 bits.

Use independent standard Python programs. The driver
uses Machin's formula, integer root, cotangents and
direct ratios of the displayed times. The checker
uses arctangents of 1/2 and 1/3, bisection for the
root, sine and cosine from half-angle formulas, and
matches coefficients directly in the squared raw
brightness series. It forms differences of times
after factoring out the shared scale. Verify scalar
guards and all decisions with rational enclosures.
Keep misses and leave disagreements or inadequate
precision open. Check both tables by default, with
extra reporting under `--details`.

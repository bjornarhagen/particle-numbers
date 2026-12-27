# 645 · Later echoes do not erase the decision

**In the ideal model of
[641](../641-echoes/), the receiver
can be read at any time after the
main profile of the first echo has
arrived in full.** Its tail can
still be present. This includes the times
when later echoes are arriving.
No switch has to disconnect the
receiver. Its energy can still move.
The bound on that motion is small
enough to preserve the decision.

This is a mathematical result for
the specified lossless equations.
The first two launches must still
be timed correctly. We assume a
readout that does not draw energy.
There is no claim about a damped
device, its lifetime or learning.

## Contract and failure test

Take 641's launch profile and fixed
geometry, d=D=T=π/√2, r²=1/32,
δ=.01, X=Y−s, 4≤Y≤12, s=−1,0,1.
For 0<h≤1/512 use the same decoder
and R=√(2E)/(.02h). Let t₀=2T+h.
We will prove

    |R(t₀)−|s−Y/32|| ≤ 38h,
    |R(t)−R(t₀)| ≤ .0125+1.7h     for t≥t₀.

The ideal score is at least .125
from the two cuts .5 and 1. The
remaining margin is at least
.1125−39.7h, or .0349609375 at
h=1/512. This covers the planned
±.01 absolute score error for
every allowed input and read time.

**The full first margin fails.**
In the narrow pulse limit take Y=4
and s=−1, then subtract .123 from
the score at each reading. The first
two completed echoes give

    1+4/32−.123 = 1.002            decrease
    1.002−4/1024 = .99809375      increase

Both inequalities are strict.
Hence the same failure occurs for
all sufficiently small positive h.
The second echo matters even though
the machine passes the .01 test.

The [plan](PLAN.md) was frozen after
the finite-window tests. The proof
uses two ideas from the research
team. Bound the entire future motion
by an integral, and use a receiver
clock that makes its free rotation
exact. No long trajectory simulation
or statistical inference is involved.

## Two exact identities

Use fᵢ,gᵢ for incident and outgoing
waves, bᵢ=fᵢ+gᵢ, I=Σbᵢ². The scalar
g without a subscript denotes r².
In this proof a=2C². Write Ω=√2 and

    V=C′+i(C²−1)/√2,    |V|=√(2E).

From C″=C(1−C²−2I) we get

    V′=iΩCV−2CI.

Thus multiplying by exp(−iψ), with
ψ′=ΩC, cancels free rotation. In
particular the change in |V| over
any interval is at most ∫2|C|I.
There is no error from accumulating
phase for an arbitrarily long time.

For each endpoint omit its index
and write q=b−2fᵢ=gᵢ−fᵢ. By 641,
q′=−ab, and simple expansion gives

    a(b²−4fᵢ²)=−(q²)′−a q²,
    a(gᵢ²−fᵢ²)=−(q²)′/2.

These estimates use displacement
squares. String energy in 641 uses
squares of derivatives.

## Keep C near one for all time

First allow any 0≤g≤1/16 to
cover the alternative gains below.
On an interval where .999≤C≤1.001
write c=.999, B=1.001, m=1.996,
M=2.005 and ρ=1.005. Then
m≤a≤M and M/m≤ρ. On any subinterval
starting at u the identities give

    ∫bᵢ² ≤ 4ρ∫fᵢ² + qᵢ(u)²/m,
    ∫gᵢ² ≤ ρ∫fᵢ² + qᵢ(u)²/(2m).

Take u=0 so qᵢ(u)=0. Each fresh
incident pulse has squared integral
δXh/4 or δYh/4. The fresh second
pulse finishes before any return.
All later input on that guide is
r g₂(t−T). Its squared integral
through any time is bounded by g
times the outgoing squared integral
through that time. Hence

    ∫f₂² ≤ .03h/(1−ρg),
    ∫I ≤ 4ρ(.0325+.03/(1−ρg))h,
    |V| ≤ 2B∫I < .53h.

Since |C²−1|≤Ω|V| and
.53Ω/512 < 1−.999², C cannot
reach either assumed boundary.
Continuity closes the argument.
On each successive interval of
length T the past outgoing signal
is already known. Bounded C,C′ and
linear endpoint equations with this
finite input permit continuation.
The integrals above are bounded as
the final time increases. In
particular |V| has a limit because
the variation on its tail vanishes.

## Through the first echo

Now fix g=1/32. Let U₁,U₂ be twice
the fresh incident waves at 0,T.
Define

    J=U₁²+U₂²+g U₂(t−T)².

Each term has disjoint support.
Their integrals are at most .13h,
.12h and .00375h. Our comparison
uses J only in the analysis. The
actual returned wave is r g₂(t−T)
and contains a tail.

### Bound the endpoint tails

Since ∫p=√(2/3), the pulse areas
of U₁,U₂ are bounded by
h√(.13·2/3), h√(.12·2/3).
The integrating factor solution of
q′=−a(q+2fᵢ) gives a bound M times
these areas on each fresh response.
Thus |q₁|≤.591h and |q₂|≤.568h
up to the start of its echo.
After a pulse and before new input
the amplitude falls at least as
fast as exp(−mt). In particular
exp(m(T−h))>82.

During [2T,t₀], twice the returning
wave is r[U₂(t−T)+2q₂(t−T)].
Its effect adds to the previous
tail, giving

    |q₂|/h ≤ .568/82 + |r|·.568 + 2|r| M·.568h < .11.

With Q=q₁²+q₂² it follows that
Q/C≤.68h² through t₀, improving to
.0122h² at t₀ since |q₁|≤.591h/82²
there. Also

    ∫q₁²/h² ≤ .591²(h+1/(2m)) < .089,
    ∫q₂²/h² ≤ .568²(h+1/(2m))+.11²h < .082.

Only the echo can contribute to
the difference between 4Σfᵢ² and J.
Expanding its square, and using
∫U₂≤.283h, gives

    2B ∫|4Σfᵢ²−J| ≤ 2B·4g(.283·.568+.082)h² < .061h².

### Compare with three linear impulses

For each t≤t₀ take u=min(t,T)
and set ψ(u)=Ω(u−T). This fixes an
irrelevant constant phase using only
the interval already covered. Write
z=exp(−iψ). Compare zV with the
integral of −2 exp(−iΩ(v−T))J(v)
from v=0 to t.
First, replacing I by 4Σfᵢ² in the
exact rotating frame changes the
integral by

    ∫z(−2C)(I−4Σfᵢ²)
    = ∫z(Q′/C+2CQ)
    = zQ/C + ∫zQ(2C+C′/C²+iΩ).

The endpoint term is evaluated at t.
The factor multiplying zQ inside
the integral has magnitude below
2.46, since |C′|≤.53h. This part
therefore costs at most
2.46·.171h² < .421h², in addition
to the endpoint term. Replacing
4Σfᵢ² by J costs another .061h².

Temporarily assume |V|≤.27h up to
t, which gives |C−1|≤.192h.
Replacing C by one in the prefactor
costs at most .5075·.192h² < .098h².
The phase difference at time v≤t
is at most Ω·.192h|v−u|, bounded
by Ω·.192h|v−T|. The first
and third pulses are within 2.23
of T, and the second within h.
This bounds the phase error in
the integral by

    2Ω·.192(.13375·2.23+.12h)h² < .163h².

In the comparison integral, moving
each phase to its pulse start costs
at most .5075Ωh² < .72h², even when
only part of a pulse has arrived.
The resulting real contributions
alternate in sign. In units of
.02h the running sum goes from
0 to X, to X−Y, to X−Y+gY. It
stays between −13 and 13. Thus

    |V| ≤ .26h + (.68+.421+.061+.098+.163+.72)h² < .27h.

This strict inequality closes the
temporary assumption by continuity
from V(0)=0.

At t₀ all three pulses have the same
finite-width phase factor

    P=∫₀¹ p(u)² exp(−iΩhu) du.

Factoring out the midpoint phase
gives 1≥|P|≥cos(Ωh/2)≥1−h²/4.
The real sum at the end has magnitude
.02h|s−gY|≤.0275h. Thus the effect
on its magnitude is ≤.0275h³/4,
below .00002h². Use this in place
of .72h² and the sharper endpoint
term .0122h². The total is below

    (.0122+.421+.061+.098+.163+.00002)h² < .76h².

Dividing by .02h proves the first
score estimate.

## All later times

Still take g=1/32. Let G be the
integral of g₂² over all time.
The global estimate gives

    G ≤ ρ·.03h/(1−ρg).

The incoming squared integral from
T+h onward is gG. From t₀ onward
it is g times the outgoing squared
integral from T+h onward. Applying
the endpoint identities at T+h,
then at t₀, gives

    ∫[t₀,∞) f₂² ≤ g(ρgG + .568²h²/(2m)),
    ∫[t₀,∞) I ≤ 4ρg(ρgG + .568²h²/(2m)) + .0122h²/m.

Here Q(t₀)≤.0122h² follows directly
from the two q bounds at t₀.
Multiplying by 2B/(.02h) bounds
the entire variation of R by
.0125+1.7h. This proves the second
claim for every time, including
partial returns. No assumption on
the phase of those returns is needed.

## The infinite train and gain controls

Again allow 0≤g≤1/16. At any fixed
number k of completed echoes the
short-pulse formula from 641 gives

    R → |s−Y Aₖ|,
    Aₖ=g−g²+g³−...+ (−1)^(k+1)g^k.

For clarity, every fixed return
adds r times the last outgoing
displacement. The q correction to
each is O(h), so through any fixed
number of echoes the squared impulse
error is O(h²) after integration.
The clock phase error is O(h) on
each fixed window. The ideal echo
squares carry a factor g each, and
the half-period phase reverses sign.
Inside an arriving pulse the last
increment is multiplied by the
fraction of ∫p² received, between
zero and one.

We must also control times growing
with 1/h. Write ‖·‖₁ for integrated
absolute displacement. The integrating
factor gives

    ‖q₂‖₁ ≤ 2ρ‖f₂‖₁,     sup|q₂| ≤ 2M‖f₂‖₁,
    ‖f₂‖₁ ≤ .142h + |r|(1+2ρ)‖f₂‖₁.

Apply these first on finite windows.
Since |r|(1+2ρ)<1, the resulting
O(h) bounds hold globally. The first
guide has the same order directly.
Let Fₖ be the squared integral of f₂
after (k+1)T+h. Then F₀=O(h) and

    Fₖ₊₁ ≤ gρ Fₖ + O(h²)

with a constant independent of k.
Thus Fₖ=O(h(gρ)^k+h²). The bound
on ∫I starting at the same time
has that order too. The remaining
variation in R is O((gρ)^k+h).
Choose k large, then h small. This
justifies taking the infinite train
limit before shrinking h and also
covers read times tending to infinity
as h shrinks. The result is

    lim[h→0] lim[t→∞] R(t) = |s−Y g/(1+g)|.

In particular the nominal effective
gain is 1/33 at late times.

### A sharper way to break the margin

For any effective gain A in these
controls, the minimum signed distance
to a wrong answer is

    min(4A, .5−12A).

For example the lower value 4A
comes from the closest decrease to
the cut 1. The other term comes
from the largest unchanged score
approaching .5. The increase branch
has both constraints. The range
0≤YA≤.75 keeps each score linear
in A on its branch.

Every completed or partial echo
after the first has limiting gain
between g−g² and g, attained at
echoes two and one. The uniform tail
argument excludes a worse limiting
case at times tending to infinity.
Therefore the limiting worst margin
over all such times is

    min(4g(1−g), .5−12g).

At g=1/32 it is 31/256, slightly
below the first .125. The increasing
and decreasing terms cross at
g=2−√(31/8) ≈ .031498. This optimum
has margin between .122 and .123.
Even retuning the split cannot cover
.123 noise with these cuts. Larger
g≥1/24 already fails or ties on
Y=12 unchanged at the first echo.
The rational 4/127 in the
[controls](controls.csv) lies close
to the optimum. These gain comparisons
are limits. The finite-width proof
above uses g=1/32.

## After-plan deduction about launch cost

Does reducing the input strength
invalidate the proof?
Let 0<δ≤.01, κ=δ/.01. Normalize
fᵢ,gᵢ,bᵢ,qᵢ by dividing by √κ
and V by κ. The normalized string
equations and launch profiles are
identical, and the normalized V
still satisfies the rotating equation
using the normalized I. The actual
C′ and C²−1 now equal κ times the
corresponding parts of normalized V
with the same √2 conversion. Every
upper bound on their magnitudes
therefore remains valid. The same
proof applies to R=√(2E)/(2δh).

This also bounds peak slopes after
launch. In normalized variables
we have sup|q₂|=O(h) from the
integrated absolute bounds above.
Write A for the fresh second input.
On every finite window,

    sup|f₂| ≤ sup|A| + |r|(sup|f₂|+sup|q₂|),
    sup|g₂′| ≤ sup|A′| + |r| sup|g₂′| + M sup|b₂|.

The first gives sup|b₂|=O(1), since
b₂=2f₂+q₂ and |r|<1. The second
then gives sup|g₂′|=O(1/h), since
sup|A′|=O(1/h). The other traveling
waves obey the same order by the
incident formula and fixed joint
matrix, or directly on guide one.
Spatial slopes are sums of signed
traveling derivatives. Undoing the
normalization gives O(√δ/h) at all
times on each string.

The launch energy scales as δ/h,
the initial peak string slope as
√δ/h and the required absolute
tolerance in √(2E) as .02δh for
the ±.01 score budget. For example,
choose δ proportional to h to cap
launch energy, paying a tolerance
proportional to h². Choose δ
proportional to h² to cap the
slopes too, paying a
tolerance proportional to h³.
Both choices still require short
pulses and a calibrated decoder.
This says nothing about the cost
of the precision or bandwidth in
a particular instrument.

## What the code checks

The [driver](persistence.py) and
[replay](check.py) independently
check the polynomial identities,
constant bounds, [seven width
budgets](tests.csv) and 49 limiting
gain rows. Both use exact fractions.
One bounds π by Machin's formula
and the exponential by a positive
Taylor sum. The other uses
atan(1/2)+atan(1/3)=π/4, directed
square roots and a binomial lower
bound. It checks both output cuts
directly for all three labels at
the two endpoints of the Y interval.

Both passed. These are arithmetic
checks. The comparison argument,
limit order and scaling deduction
are mathematical reasoning in this
guide. They have no formal proof
checker. The CSV columns for bounds,
gains and margins use 10⁻¹² units.
The [plan](PLAN.md) specifies
rounding and Boolean fields.

    python run.py 645
    python -B experiments/645-persistence/check.py --details

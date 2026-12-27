# 648 · Friction eventually erases the decision

**Every positive receiver damping
coefficient eventually forces the
same answer for every input.** Even
if the first six echoes look fine,
the receiver energy tends to zero.
The decision rule then reports
unchanged. The fixed reflection
still sends back real echoes.

This breaks a physical assumption
behind [645](../645-persistence/).
Its lossless theorem passed every
applicable check here.

## Six returns

Use the two ideal strings of
[641](../641-echoes/). Each incoming
pulse pushes a common receiver.
The round trip on the second string
takes T=π/√2, half a small receiver
period. A fixed joint reflects
1/32 of the incident energy there.
It sends back part of every outgoing
signal, including the receiver's
response. No program controls the
echoes. We set the initial positions,
amplitudes, geometry and readout.
Only the receiver gets the new
force −γC′, opposing its velocity.

The pulse levels are X=Y−s then
Y=4,7,9,12 in units of .01, with
s=−1,0,1 at each Y. Both pulses
last h and start T apart. At the
middle and end of each of the first
six reflected pulse profiles, read

    E=C′²/2+(1−C²)²/4,
    R=√(2E)/(.02h).

Predict unchanged below .5,
increase between .5 and 1, decrease
above 1. Ties miss. The receiver
and strings stay coupled. Reading
draws no energy in this model.

These counts were identical at
**both** h=1/512 and h=1/8192.
Each row per width has 12 histories.
Read 1 is the end of echo 1.
The first midpoint is shown
separately because it precedes
the promised read window. The
132 readings cover read 1 and
then ten more per history.

| Damping γ | Midpoint 1 correct | Read 1 correct | Correct at read 1 but later missed | Correct of 132 | Correct even with ±.01 of 132 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 12 | 12 | 0 | 132 | 132 |
| .001 | 12 | 12 | 0 | 132 | 132 |
| .015 | 8 | 12 | 2 | 120 | 116 |
| .03 | 5 | 8 | 0 | 88 | 88 |

* **[No loss](tests.csv).** The
  score moved from read 1 by at
  most .00918 and .01156 at the
  two widths. Every covered reading
  passed both bounds from 645. The
  smallest margin across these
  readings exceeded .119.
* **Larger sensor bias.** With
  Y=4, s=−1 and h=1/8192, subtract
  .123 each time. The first two
  completed echoes gave 1.001846
  then .997993. The correct decrease
  became an increase, as predicted.
  At h=1/512 this bias already
  broke the first reading at .999541.
* **[Damping](controls.csv).** At
  γ=.015 two decreases turned into
  increases. The first observed
  misses occurred at the midpoint
  of echo 3 for Y=4 and the midpoint
  of echo 5 for Y=7. At γ=.03 all
  four decreases were already wrong
  at read 1. At γ=.001 every covered
  answer stayed correct over this
  window. The proof below explains
  why that cannot persist.

## Does ordinary damping predict the scores?

To leading order the receiver gets
velocity kicks at times 0,T,2T,…
with magnitudes .02h times
X,Y,Y/32,Y/32²,… . As in 645, on
any fixed window the endpoint tails
are O(h) and make O(h²) integrated
errors in the squared drive. The
receiver stays O(h) from equilibrium.
Its nonlinear restoring correction
is O(h²). For fixed γ the damped
linear response varies by O(h)
over each pulse, so replacing a
pulse by its kick costs O(h²)
before scaling. Symmetry gives
half a kick at the midpoint.

For the tested γ, a unit initial
velocity gives displacement
exp(−γt/2) sin(wt)/w at time t,
with w=√(2−γ²/4). Add the responses
of all kicks in displacement and
velocity, then take the energy
norm as in the [plan](PLAN.md).
The largest difference from this
limiting score over **all** readings
was .00623 or less at h=1/512 and
.000304 or less at h=1/8192.
All planned numerical predictions
passed. A small decay in a large
first push can matter early because
the second almost cancels it.

## Proof for any positive damping

The [plan](PLAN.md) asked whether
the score tends to zero. We also
obtained a **time bound after the
plan**. For γ>0, all 0<h≤1/512
and every input of 645,

    R(t) ≤ 36 exp(−λt),
    λ = .39γ/(2+γ²).

For 0<γ≤.03 we can use the faster
λ=.49γ. In this range, from time
9/γ onward
even adding .01 to R keeps it below
.5. For γ=.001, .015, .03 these
sufficient times are 9000, 600,
300 model time units since launch.
The bound is conservative. The
simulations below end near 15.55.

### Control the returning force

Put Ω=√2, p=C′, y=(C²−1)/Ω,
L²=p²+y²=2E. Write I=b₁²+b₂²
for squared endpoint displacement.
The exact receiver equations are

    p′=−ΩCy−γp−2CI,     y′=ΩCp.

Since L L′=−γp²−2CIp, we have
L′≤2CI while C stays positive.
At zeros use √(L²+ε²) and let
ε decrease to zero after integration.
The [645 bootstrap](../645-persistence/)
therefore still works. While
.999≤C≤1.001, put

    m=1.996, M=2.005, ρ=1.005, a=2C².

Then m≤a≤M and M/m≤ρ. The same
incident and outgoing estimates
give L≤2.002∫I<.53h. As
Ω·.53h<1−.999² the trajectory
cannot reach either boundary.
Continuation over successive delay
intervals gives a global solution.

We need a little more than finite
total forcing. For 0≤λ≤.15 let
⟨F⟩ mean ∫₀ᵗ exp(λu) F(u) du.
On either string write f,v for
incident and outgoing displacement,
b=f+v and q=v−f. We have q′=−ab
and q(0)=0. Multiply the two exact
identities of 645 by exp(λu) and
integrate. Dropping negative final
boundary terms gives

    ⟨a(b²−4f²)⟩ ≤ ⟨(λ−a)q²⟩ ≤ 0,
    ⟨a(v²−f²)⟩ ≤ λ⟨q²⟩/2 ≤ λ⟨v²+f²⟩.

Thus ⟨b²⟩≤4ρ⟨f²⟩ and
⟨v²⟩≤β⟨f²⟩ with
β=(M+λ)/(m−λ)<1.17.
The fresh f₂ pulse ends before
any reflection arrives. The return
r v₂(u−T) contributes at most
exp(λT)⟨v₂²⟩/32 to ⟨f₂²⟩.
The squared fresh inputs integrate
to at most .0325h and .03h before
weighting. With exp(λh)<1.001
and exp(λ(T+h))<1.4 this gives

    ⟨I⟩ ≤ 4ρ h [.0325·1.001 + .03·1.4/(1−1.17·1.4/32)]
        < .31h.

For the exponential estimates use
T+h<2.23 and exp(x)≤1+x+x²/
[2(1−x/3)] on 0≤x≤.335, by
bounding the series after its
linear term by a geometric sum.

### Transfer damping to both coordinates

Friction acts directly on p.
Add a cross term to the energy
so that its derivative also
controls y. Put

    η=γΩ/[2(2+γ²)],     W²=L²+2ηpy.

We have 0<η≤1/4, hence
.75L²≤W²≤1.25L². Differentiate
to obtain

    W W′ = −D − 2CI(p+ηy),
    D = (γ−ηΩC)p² + ηΩC y² + ηγpy.

Use |ηγpy|≤γp²/4+η²γy².
The remaining p² coefficient
is at least .2495γ, since
ηΩC≤1.001γ/2. The y² coefficient
is at least .499ηΩ since
ηγ≤Ω/2. Consequently

    D ≥ .499γ L²/(2+γ²) ≥ .39γ W²/(2+γ²).

For γ≤.03, rewrite

    D = γW²/2 + γ[.5−C/(2+γ²)] · (p²−y²).

The bracket has magnitude below
.001, giving D≥.49γW². Both
choices of λ are below .15 in
their stated ranges. Finally
|p+ηy|≤W by completing the square.
Hence W′+λW≤2CI, integrated with
the same factor exp(λt). At zeros,
regularizing W adds at most λε
to the right side and this vanishes
on every fixed integration interval.
Since W starts at zero,

    R=L/(.02h) ≤ 2.002·.31 exp(−λt)/(.02√.75)
               < 36 exp(−λt).

At λt≥4.41, exp(λt)>79 by summing
the first nine series terms at 4.41.
Thus R+.01<.5 as claimed. Every
bound uses the full continuing
coupling, including delayed tails.

## Energy and reproduction

The source costs are as in 641.
With K=.01π²/(3h) launch energy
is K(X+32Y/31). The joint rejects
KY/31 from the initial launch.
The rest of its first encounter
supplies the intended pulse.
Later reflections recycle outgoing
energy. Launch costs here range
from 120.08 to 427.63 at h=1/512
and 1921.31 to 6841.98 at h=1/8192.
The ideal strings and the dissipative
term are mathematical assumptions.

The tables account for **receiver**
energy. Put B=2(.01h)². Integrating
the actual drive power −2C C′ I
and the loss γ C′² gives

    work = R² + heat

in units of B. For Y=4, s=−1,
h=1/8192 and γ=.015 at echo 6
completion, work was 1.89406, heat
1.00764 and R about .94150.
B here is only 2.98 × 10⁻¹².
Small absolute changes in receiver
energy can flip a decision. The
test assumes a known h and level
scale and sufficient resolution.

Run `python run.py 648` and
`python -B experiments/648-loss/check.py --details`.
The [driver](loss.py) evolves C−1,
C′, q₁, q₂ and the two power
integrals. It divides time into
blocks of length T. Each stage of
classical fourth-order Runge–Kutta
stores the second outgoing wave
for the corresponding stage one
block later. This is equivalent to
integrating delayed blocks together
in triangular order. It uses 160
and 320 steps per pulse and at
least as many per unit gap.

The independent [checker](check.py)
integrates the complex energy
coordinate −(p+i y)/(.02h) and
both endpoint displacements.
It recomputes preceding blocks in
tandem, passing outgoing slopes
instead of displacements. Modified
midpoint with 2,4,6,8 substeps and
extrapolation uses rates 10 and 20.
It checks squared scores directly
and computes the impulse response
with a matrix exponential series.
Both methods align the pulse edges
and midpoints.

Across 96 trajectories and 1,152
observations, every decision agreed,
including the biased ones. Refinement
differences were below 1.2 × 10⁻⁹
in R and 4.9 × 10⁻⁷ in the two
normalized integrals. Fine replay
differences were below 7.8 × 10⁻¹¹
and 1.8 × 10⁻⁹ respectively.
Receiver balance errors stayed
below 4.9 × 10⁻⁷. These tests
check the finite simulations. The
all-time decay proof above is a
separate mathematical argument.
The [plan](PLAN.md) gives the
table encoding and tolerances.

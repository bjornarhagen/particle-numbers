# 601 · Two outgoing twists leave an inward signal

**A single blank receiver sees the
relative sign.** At the center, a
calibrated measurement of C² at
time 2w distinguished both launches
in each of two examples. Accuracy and
timing matter. On the narrower pulse
the two readings differ by only
2.11 × 10⁻⁹. A small timing error
breaks the calibrated rule on both.

## What reaches the center?

Use [595's outgoing phases](../595-kernel/)
and [these pulse shapes](PLAN.md).
The free carrier has constant intensity
I=1/16. The twists travel apart.
With the receiver present, the
equations are

    □C = (1−C²−2I) C
    □v = (1−2C²−16I) v
    I  = |v|²

with □ the time second derivative
minus the space second derivative.
The receiver starts uniform at ε
and at rest. Its square changes the
coefficient in the carrier equation.
Part of each imaginary lobe scatters
inward. At the center the scattered
parts add for equal signs and cancel
for opposite signs. The intensity
feeds back into C.

At fixed width the first scattered
amplitudes are of order ε², so their
product is of order ε⁴. Acting on a
receiver of order ε, the product
changes C at order ε⁵ and C² at
order ε⁶. This explains why the two
lower coefficients in 595 missed
the difference.

## Exact divided equations

Use ξ=x/w, τ=t/w, q=w², r=(εw)²
and now □ in the scaled coordinates.
For each sign ρ let Hρ=Cρ/ε. Write
vρ=a+i(b+ρc), evolving all three
components Uρ=(a,b,c) under the
same scalar coefficient for that
launch. Initially b carries the
right lobe and c the left. Write

    Uρ = U₀+r Wρ
    U₀ = (cos(θR+θL), sin θR, sin θL)/4

where θR, θL are the positive
outgoing twists. Both U₀ and its
velocity agree with the component
data at launch. Each bare lobe stays
outside the other component's causal
support in our window. In particular
U₀,b Wρ,c = U₀,c Wρ,b = 0. Thus

    Iρ = 1/16+r Rρ
    Rρ = 2U₀·Wρ+r[Wρ,a²+(Wρ,b+ρ Wρ,c)²].

Suppress the minus subscript, set
W₊=W+rD and H₊=H+r²qT. Then

    J = (I₊−I₋)/r²
      = [2U₀+r(W₊+W)]·D
        +2(W₊,b W₊,c+Wb Wc)
    K = (C₋²−C₊²)/r³ = −(H₊+H) T
    A = 2H²+16q R₋
    P = 7q/8−r(H²+2q R₋).

Subtract the two field equations
and divide out the known powers.
The resulting system is regular
even at r=0.

    □W = −A U₋
    □H = P H
    □D = −r A D−[2r q(H₊+H)T+16q J]U₊
    □T = P T−[r(H₊+H)T+2J]H₊

Start with H=1, W=D=T=0 and all
velocities zero. For r>0 the
substitution is exact. At r=0 the
finite limits follow by continuous
dependence for the smooth wave
system on bounded solution intervals.
At zero the equations can be solved
in order H,W,D,T, with linear
equations at each step. A nonzero
limit gives the leading power.

## Numerical tests

At τ=2 the normalized responses
and their convergence agree with
the predictions. The ratio compares
absolute deviations from the limit
at ε=1/8 and ε=1/16.

| w | Quantity | Limit | ε=1 | Ratio |
|---|---|---:|---:|---:|
| 1/8 | J | .00217871 | .00212351 | 3.999 |
| 1/8 | K | .00059356 | .00055405 | 3.998 |
| 1 | J | .00190175 | .00065247 | 3.929 |
| 1 | K | .00447867 | .00025294 | 3.848 |

The early center differences vanish
by finite propagation through τ=1/2.
After arrival the only sampled
negative value was J≈−.00020319
at w=1, ε=1, τ=3. There K was
still positive at .000770414.
The receiver depends on the history
of the interaction. A momentary
change of order in I need not change
the order in C².

At w=1/8 and τ=2, B in the plan
is about 8.86428 × 10⁻⁶. The six
ratios K/B range from 62.50 to
66.97, within the proposed bounds
10 and 180.

## A single observation at ε=1

Assign the lower C² to matching
signs. Use the midpoint at τ=2
as the threshold for each width.
The worst signed distance includes
both signs at τ=2 and 2±δ.

| w | Matching | Opposite | δ=0 | δ=1/64 | δ=1/8 |
|---|---:|---:|---:|---:|---:|
| 1/8 | .99244459151 | .99244459362 | 1.057 × 10⁻⁹ | −.000115 | −.000938 |
| 1 | .91574980146 | .91600274160 | .0001265 | −.000461 | −.004488 |

At the nominal time absolute errors
of 10⁻¹² and 10⁻⁹ fit both margins.
An error of 10⁻⁶ fits only the wide
case. These budgets assume exact
calibration, width and launch data.
For unknown continuous arrival within
±1/64 the two ranges overlap by
continuity if the sampled inequalities
hold. Background drift alone can
then defeat **any** decoder of that
one instantaneous scalar.

## Reproduction

Run `python scatter.py` and
`python check.py --details` with
NumPy. The [plan](PLAN.md) specifies
the two integer tables and tolerances.
The Fourier solver uses 64 and 128
cells per width and four RK4 steps
per cell transit. The local domain
|ξ|≤8 keeps the backward cones of
the measurements clear of the seam.

The replay evolves symmetric means
and half differences with a twelfth
order centered spatial stencil. Its
largest fractions of tolerance were
5.49 × 10⁻⁵ on refinement and
4.74 × 10⁻⁶ against the tables.
It also solves directly for C and
the two real parts of the complex
field at ε=1. The largest checked
absolute discrepancy on that fine
grid was 3.03 × 10⁻¹³. These are
convergence checks, with no rigorous
enclosure of roundoff or mesh error.

## A bound for one ordinary receiver

There is an exact effect in the original
equations even with **one real receiver
at rest, initially uniform**. No response
coefficient needs to be measured for this
part. The comparison assumes the two
candidate preparations are known.

Use the [outgoing twists of 595](../595-kernel/README.md#why-half-a-trip-can-be-necessary).
Write the right and left angles as
θ(x−t) and θ(−x−t), with sign ρ=±1 on
the left. Use smooth 0≤θ≤π supported on [d,d+w]
with 0<d<d+w<24. We work up to t=1/4.
Let Vρ be the unperturbed carrier of
modulus 1/4. The two initial carrier
functions are Vρ and its time derivative
at zero. Start Cρ at ε, 0<ε≤1.

Write Df for half the integral of f
over the past cone down to launch. Put

    u₀ = sin θ(x−t)/4,     z₀ = sin θ(−x−t)/4,
    N₁ = D u₀,             N₂ = D z₀.

Then, pointwise,

    10 ε⁶ D(N₁N₂) ≤ C₋² − C₊² ≤ 180 ε⁶ D(N₁N₂).

At the center x=0 before d both answers
agree. For d<T≤1/4, integration gives

    D(N₁N₂)(0,T) = [∫[d,T] (T−r)² sin θ(r) dr]² / 4096.

Indeed with a=t−x, b=t+x, D integrates
with weight 1/4 in the a,b plane. In
the overlap a,b≥d the right contribution
N₁ is ∫[d,b] (b−r) sin θ(r) dr / 16 and
N₂ uses a instead. Thus the difference
is strictly positive as soon as this
cone contains a positive sine on an
open interval. It can be extremely small.
Halving ε multiplies the leading weak
signal by 1/64.

### Proof of the bound

For a bounded source the integral
operator D costs at most K=1/32 in
supremum norm. If a nonnegative bound
N increases under cone inclusion,
then DN≤KN pointwise. This applies to
D of any nonnegative function.

Suppress ρ for the moment. Write
I=|v|², F=1−2C²−16I. The traveling
V solves the free massless equation
here, so

    v = V + D(Fv),    C = ε + D[(1−C²−2I)C].

Both |v−V|≤.03 ε² and |C/ε−1|≤.05
hold throughout. Under those bounds
|v|≤.28 and |I−1/16|≤.55·.03 ε², so

    1.54 ε² ≤ −F ≤ 2.5 ε².

Substitution improves the two bounds
to K·2.5·.28 ε² and K·1.05 respectively.
Continuity excludes a first failure.

Use the **minus** coefficient F₋
for two auxiliary real waves

    u = u₀ + D(F₋u),    z = z₀ + D(F₋z).

The imaginary part of v₋ is u−z.
Iteration gives |u−u₀|≤2.72 ε² N₁
since 2.5/(1−2.5K)<2.72. Where u₀=0,

    −u ≥ (1.54−2.5·2.72 K) ε² N₁ ≥ 1.3 ε² N₁.

The same bounds hold for z. The two
outgoing free lobes are spacelike
separated, so where u₀≠0, both z₀ and
N₂ vanish. Likewise for z₀. In their
scattered overlap both free lobes are
zero and both scattered tails are
negative. Thus with S=ε⁴ N₁N₂,

    6.76 S ≤ H=4uz ≤ 29.6 S.

It remains to check changes to the
forces. Write ΔA=A₊−A₋.
The auxiliary field v′ with the real
part of v₋ and imaginary part u+z
satisfies v′=V₊+D(F₋v′) and |v′|<.28
by the geometric series. By construction

    ΔI = H + |v₊|²−|v′|².

Use suprema on any past cone and set
M=sup|ΔI| there. The equations for
the differences are

    ΔC = D[B ΔC − 2C₋ ΔI],
    B = 1−C₊²−C₊C₋−C₋²−2I₊,    |B|<2.5,
    v₊−v′ = D[F₊(v₊−v′)+(ΔF)v′].

Hence sup|ΔC|≤2.1 ε M/29.5 ≤ .072 ε M.
Using |ΔF|≤16M+4.2 ε sup|ΔC|
gives sup|v₊−v′|≤.155 M. Thus the
correction to H costs at most .087 M.
As S is increasing under cone inclusion,
M≤29.6 S/(1−.087) at its vertex, giving

    3.8 S ≤ ΔI ≤ 33 S.

In particular DΔI is also nonnegative
and increasing. Iterating the equation
for ΔC gives |ΔC|≤2.28 ε DΔI. Substitution
back into it gives −ΔC≥(1.9−2.5K·2.28)
ε DΔI ≥ 1.7 ε DΔI. Multiplication by
C₊+C₋, between 1.9 ε and 2.1 ε, proves
the claimed bounds. All estimates use
the continuous equations and remain
valid at zeros of the sine profiles.

# 594 · Can the clock pay for two contacts?

Here is an engineered Hamiltonian
observer. A moving clock turns two
contacts on and off, feels the forces
and supplies the work. An additional
pointer compares the stored energies.
These extra coordinates and global
couplings are supplied by design.
The experiment does not explain how
a local clock or comparator could form
spontaneously from the original waves.

The idea of using an extra coordinate
for time is familiar from [extended
phase space](https://mitp-content-server.mit.edu/books/content/sectbyfn/books_pres_0/9579/sicm_edition_2.zip/chapter005.html).
Here the clock has ordinary positive
kinetic energy and a finite mass.
The separate quantum problem of
autonomous control also has to account
for [clock backreaction](https://arxiv.org/abs/1607.04591).
Our construction and error bounds are
classical throughout.

## What is supplied

Use the [585 rectangle](../585-reversal/README.md#an-incoming-collision-in-a-smaller-rectangle)
for the carrier v. Start this device at
T₀=920/64 after the common release.
This keeps the preparation and earlier
release external. Provide two real
receivers C₁,C₂, each 1 at rest.
For the unit mass clock (Q,P) and the
pointer (r,p) the initial data satisfy

    |Q−T₀|≤1/64,   |P−1|≤1/32,
    |r|≤1,         |p|≤σ=10⁻¹⁸.

Q is a mechanical coordinate distinct
from the conserved carrier charge.
Let h=2⁻¹⁶. Choose any nominal start
T in [965/64,985/64]. Prepare three
smooth windows of Q.

| Window | Starts at | Length | Area |
| --- | ---: | ---: | ---: |
| g₁ | T | 2w₁h | w₁h |
| g₂ | T+1/8 | 2w₂h | w₂h |
| b | 16 | 2 | 1 |

The primary test has w₁=w₂=1. For
each window use a ramp S on its first
half and the reflected ramp on its
second, zero outside. In local ramp
coordinates x∈[0,1] let

    S(x) = a(x)/(a(x)+a(1−x)),
    a(x) = exp(−1/x) for x>0, zero otherwise.

Each window has height one, variation
two and exactly half its length in
area by symmetry. There are no jumps.

### The Hamiltonian

Write E_v and E_i for the isolated
carrier and receiver energies. Use
canonical momenta π_v,π_i with two
real components for v. All integrals
are over the periodic ring of length 96.

    E_v = ∫ [(|π_v|²+|v_s|²+|v|²)/2 + 4|v|⁴] ds,
    E_i = ∫ [(π_i²+C_i,s²)/2 + (1−C_i²)²/4] ds,
    V_i = ∫ (C_i²−1)|v|² ds,
    f(p) = 2σp/(4σ²+p²),

    H = P²/2 + E_v + E₁ + E₂ + g₁(Q)V₁ + g₂(Q)V₂
        + b(Q) [p²/2 + f(p)(E₂−E₁)].

The pointer has a gated kinetic term.
Its dynamics stop exactly outside b.
Both its coordinate and momentum can
be chosen without energy cost there.
This ideal memory is a design choice.

H is time-independent and nonnegative.
Only one window is active at once.
With z=1−C_i² and I=|v|² the potentially
negative part of a contact satisfies

    z²/4−g_i z I+4I² = (z/2−g_i I)²+(4−g_i²)I².

With b active, each receiver energy
has coefficient between .5 and 1.5
since |f|≤.5. The Hamiltonian is
invariant under translations of the
ring and rotations of v. Thus the
total ring momentum and carrier charge
are conserved. The clock momentum P
changes because the windows depend
on Q. No extra forcing, reading or
reset occurs between stages.

During a contact with g=g_i(Q) and
C=C_i, Hamilton's equations give

    Q̇ = P,    Ṗ = −g_i′(Q)V_i,
    C_tt−C_ss = −2J,  J = g C I + (C²−1)C/2,
    v_tt−v_ss = −v−16Iv + 2g(1−C²)v.

The smooth windows and integrated
potentials give locally Lipschitz
forces on the one-dimensional field
energy space and clock variables.
The same local wave integral argument
as [569](../569-certificate/README.md#the-continuous-model)
applies with a pair of ordinary
integral equations for Q,P. Positive
energy controls the field norms and
clock speed. The comparator stage
below is separately solvable through
a reparametrization of each free flow.

## How hard does the clock get pushed?

Write u for the initial clock speed.
Allow even |u−1|≤1/16 and widths
.90≤w_i≤1.01 for the stress tests.
Assume up to a possible first exit
that |P−u|≤10⁻⁸. Then .93<P<1.07.
Both contacts finish in the time
range [15,15.625], as checked below.
Their individual durations d and
normalized areas m satisfy

    d ≤ 2.2h,   m = ∫ g(Q(t)) dt / h ≤ 1.09,
    |m−w_i/u| ≤ 1.01·10⁻⁸/.93².

The final bound follows by changing
variables to Q so that dt=dQ/P.

During the contacts the total field
energy, including any interaction,
stays below .193+2·10⁻⁸<.2 by
[586's input bound](../586-changes/README.md#reusing-one-carrier)
and conservation of H. Hence
‖(v,v_t,v_s)‖₂≤√.4<.64.
Compare the actual v to its undisturbed
free path using the [586 norm](../586-changes/README.md#reusing-one-carrier)
R. Until R reaches .0001 both fields
are below .2 in modulus, using the
585 bound with its spare tube.
For elapsed contact time t, the
[582 cone argument](../582-quartic/README.md#keeping-both-fields-bounded)
still gives |C−1|≤.07t² since
0≤g≤1. The extra carrier force has
L² norm at most .181d² during each
contact and zero otherwise. The free
growth bound is below 1 and both
contacts end within two time units
of T₀. Throughout,

    R ≤ exp(2)·2·.181 (2.2h)³ < 10⁻¹².

This closes the field tube. During
both contacts the actual |v| is
below .12 since the free envelope
there is below .11 by [589](../589-slope/).

For one window the change in P²/2
is the integral of −g_i′(Q)V_i dQ.
Throughout that window

    |V_i| ≤ 2.01·.07·.4 (2.2h)² < .3h².

Both windows together can therefore
change clock energy by at most 1.2h²,
even partway through. A speed change
of 10⁻⁸ would cost at least .93·10⁻⁸.
This rules out a first exit through
the two contacts. The pointer window
costs less than .001h² temporarily
and nothing net, as shown below, so
the speed control also holds there.

## Smooth contacts

Write T_i for the actual start and
X(T_i)=∫I₀² for the undisturbed free
wave's fourth moment there. Denote
its intensity after elapsed time t
by I_f(t), so I₀=I_f(0). From [589's
slopes](../589-slope/tests.csv)
and [585's values](../585-reversal/controls.csv)
at time 15, throughout the covered
range

    .00013 < X < .00022,    |X′| < .00005.

Use [589's projected intensity
estimates](../589-slope/README.md#how-contact-changes-the-slopes)
with the free wave. Both free and
actual intensities have L² norm at
most .077 and first derivative norms
at most .154 in time and space.
Also |⟨I₀,I_f,tt⟩|≤.052. The carrier
perturbation contributes at most
.24 R to the intensity error. Thus

    ‖J−gI_f‖₂ ≤ .72t² + .24·10⁻¹²,
    ‖J‖₂ ≤ .08,   ‖C−1‖₂ ≤ .08t².

The last inequality follows from the
wave integral over the past cone.
At the end of a window form

    A± = −(C_t ± C_s)/(2h)
       = h⁻¹ ∫₀ᵈ J(s±(d−t),t) dt,
    e± = A± − m I₀,    μ = h⁻¹ ∫₀ᵈ g t dt.

The denominator uses the **nominal**
h even when the actual area differs.
Define L=2.2h and

    a = (.72 L³/3 + .24·10⁻¹² L)/h.

Translating I_f by at most d−t and
evolving it for t costs at most .154d
in L², so ‖e±‖₂≤.154 Lm+a<.37h.
For the average e of the two errors,
the [opposite shifts cancel to first
order](../589-slope/README.md#resolving-the-small-difference-between-ties).
Each shift has the same weight g.
Taylor expansion in time after
projection against I₀ costs .026t²,
and averaging the spatial shifts
costs .012(d−t)². Consequently

    |⟨I₀,e⟩−μ X′/2|
      ≤ .038 L²m + .077a < .40h².

Let Z_i=E_i/(2h²). Its kinetic and
gradient part is the mean of ‖A±‖₂².
The potential adds at most
(2.01·.08 L²)²/(8h²). Thus

    |Z_i − m²X(T_i) − m μ X′(T_i)| < 1.1h².

Indeed the squared norm errors cost
at most 2m·.40h²+(.37h)². Since
μ≤Lm, the slope term costs at most
1.09² L·.00005. Replacing m by w_i/u
in the leading square costs at most
2·1.09·1.01·10⁻⁸·.00022/.93².
Together these give

    |Z_i − (w_i/u)² X(T_i)| < 2.5·10⁻⁹.

### Who supplies the energy?

This bound implies .00009<Z_i<.001
even at the extreme widths. The change
of isolated carrier energy is

    ΔE_v = ∫₀ᵈ g ⟨1−C²,I_t⟩ dt.

Use |1−C²|≤2.01·.07 L² and
∫|I_t| ds ≤ 2·.4. Hence
|ΔE_v|/(2h²)<.00002. The clock loses
E_i+ΔE_v, strictly positive at each
window. It starts with kinetic energy
near .5. The receiver energy gained
is only of order 10⁻¹³.

## From timing uncertainty to pointer travel

Measure times temporarily in ticks.
Take nominal first starts in [k,k+1]
with phase uncertainty φ ticks and
initial speed uncertainty ε about one.
Write l=1−ε−10⁻⁸ and u₊=1+ε+10⁻⁸.
The actual starts A=64T₁ and B=64T₂
satisfy

    920+(k−920−φ)/u₊ ≤ A ≤ 920+(k+1−920+φ)/l,
    8/u₊ ≤ B−A ≤ 8/l.

Even for k=965,…,984, φ=1 and ε=1/16,
A≥960 and B+64L≤1000. This validates
the time range used above.

Integrate the 589 upper and lower
slopes over the interval from A to B
and divide by 64. These bounds on
X(T₂)−X(T₁) are piecewise affine in
A and B. Their extrema occur at
vertices formed by the timing edges
and the integer lines A=i or B=j.
Add the two width corrections

    (w₂²−1)X(T₂) + (1−w₁²)X(T₁)

using the bounds on X. Multiply the
entire result by 1/u² over the range
of **initial** rates. The clock may
be fast or slow, but the same initial
rate applies to both pulse areas.
Finally allow ±5·10⁻⁹ for the two
smooth contact errors.

### Pointer

When b is active, each receiver follows
its own free Hamiltonian with time
rescaled by 1±b f(p). Each E_i is
conserved exactly. The perturbation
to the clock kinetic energy in this
window is −b[p²/2+f(p)(E₂−E₁)].
It has magnitude less than .001h² by
the bounds on Z_i and returns to zero.
The pointer obeys

    ṗ = 0,    ṙ = b [p + f′(p)(E₂−E₁)],
    f′(p) = 2σ(4σ²−p²)/(4σ²+p²)².

At |p|≤σ we have f′≥.24/σ. Integrating
b over time gives at least 1/1.07.
Thus if |E₂−E₁|≥D and the bound below
is positive, the pointer moves in the
direction of that difference by at least

    (.24 D/σ−σ)/1.07.

After Q passes 18, r is constant.
This storage and gain are highly
idealized. The gain depends on a
momentum scale of 10⁻¹⁸. At p=2σ
the signal term vanishes altogether
and at p=3σ its coefficient is negative.
The clock, gains and signs in the
comparator are built into H, including
direct access to the two whole-ring
energies. A clock at rest before all
windows would do nothing.

## Results and attempts to break them

The [tests](tests.csv) cover all real
nominal first starts from 965/64 to
985/64. The [controls](controls.csv)
vary clock and pulse tolerances. Here
are worst-case bounds with initial
phase error ≤1/64 and speed error
≤1/32. Changes use 10⁻⁶ in normalized
Z units. The width errors may differ
independently.

| Widths | Matching change | Opposite change | Pointer shift guaranteed in correct direction |
| --- | ---: | ---: | ---: |
| Equal, nominal | −6.215 to −1.484 | .238 to 2.115 | >24.91 |
| Each within .01% | −6.309 to −1.402 | .155 to 2.209 | >16.27 |
| Each within .1% | −7.153 to −.657 | −.667 to 3.053 | unresolved |
| Second 10% shorter | −50.755 to −24.710 | −44.270 to −21.359 | both negative |

All [predictions](PLAN.md) passed.
For equal nominal widths the pointer
sign is reliable even for initial
speed error up to 1/16. Its shift
then exceeds 3.21, allowing one unit
of initial position error and one
unit of final reading error. Among
24 cases of uncertain widths, 17
lose the guarantee. The deliberately
short second pulse gives an actual
wrong sign for opposite inputs.

## Two clocks instead of a comparator

An exploratory variant removes r,p
and b. Give each window its own
unit-mass clock with identical initial
positions and speeds. Use nominal
widths and the primary clock errors.
Can their **relative motion** carry
the sign without a term in H that
explicitly compares two energies?

Yes, at a cost in preparation and
waiting. Replace P²/2 by the two
kinetic energies and use g_i(Q_i).
The potential still has the lower
bound with 4−g₁²−g₂²≥2 on the
quartic coefficient after completing
both squares. Each clock runs freely
until its window. The two starts
therefore have exactly 1/(8u) time
between them, inside the same timing
bounds. The speed and field arguments
above apply unchanged. For a simultaneous
speed bootstrap allow 4·10⁻⁸ energy
slack instead of 2·10⁻⁸. The contacts
still cannot overlap.

We need a sharper bound on the energy
change of v **during** each contact.
Let I_a be the actual intensity at
the start. The cone integral gives

    ‖(1−C²)/(2t²) − β(t) I_a‖₂ ≤ .161t,

where β(t)∈[0,1] is the average of
g over the cone up to time t. Indeed
(1−C)/t² is the average of J. At any
point in the cone, J as a translated
spatial field differs from g I_a by
at most .154t+.72t² in norm. The
remaining factor (1+C)/2 adds at
most .035t²·.08.

The [589 projection argument](../589-slope/README.md#how-contact-changes-the-slopes)
still gives |⟨I_a,I_tt⟩|≤.052 since
the carrier force norm remains below
.80 for 0≤g≤1. At t=0, twice
⟨I_a,I_t⟩ differs from the free X′
by less than 10⁻¹². Apply the 589
gradient bound with modulus .12 and
norms .64 for both position and
velocity. Its constant is below one
and R<10⁻¹². Hence

    |ΔE_v|/(2h²)
      ≤ (.00005001/2 + (.052+.161·.154)L) L³/(3h²)
      < 2·10⁻⁹.

The loss of each clock is E_i plus
this carrier change in raw units.
The smallest primary |Z₂−Z₁| is
bounded below by .000000238581.
Even subtracting 4·10⁻⁹ leaves an
absolute difference in clock kinetic
energies above 1.09·10⁻¹⁶. Therefore
the final speed difference exceeds
10⁻¹⁶. **Clock two runs ahead for
matching signs and falls behind for
opposite signs.** Any relative position
error accumulated up to the end of
the windows is below 4·10⁻⁸, using
the speed bounds over two time units.
After another 10¹⁷ time units their
positions differ by over nine units.

This removes the explicit energy
subtractor and its high gain. It still
uses two global clock couplings and
assumes exactly matched initial speeds
and positions. Initial speed mismatch
can mask such a small recoil. Reading
relative position at very large
absolute coordinates is an extra
measurement assumption. There is no
claim that a noisy finite device can
wait that long.

## Checking the calculation

The [driver](clockwork.py) uses exact
fractions, cumulative slope sums and
a sweep over first starts. The
[checker](check.py) sweeps over delays,
integrates overlaps with individual
slabs and evaluates corner combinations
of the width and initial speed errors.
The 20 and 33 rows agree exactly. The
checker also verifies the numerical
constants in the main bounds. The
two-clock extension is analytical.
Both results inherit the original
continuous wave and arithmetic
assumptions of 585 and 589. No new
PDE solver run is needed.

    python run.py 594
    python -B experiments/594-clockwork/check.py --details

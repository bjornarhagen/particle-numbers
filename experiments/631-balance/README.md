# 631 · Does a wave itself compare two incoming signals?

**Yes, for a designed pair of
interactions.** An earlier pulse
leaves a depression in the receiver.
A second pulse pushes the other
way. Reading the intensity once
farther along reveals which was
stronger. The unknown first amplitude
can vary continuously.

The result uses a fixed comparison
rule built into the interactions.
There is no intermediate sensor,
arithmetic on measured values,
external switching or adjustment
of the coupling. It establishes a
temporary analog record. It gives
no mechanism for learning a new
rule from experience.

## The arrangement

Use the static coupling principle
of [570](../570-corridor/). On the
length 96 ring take two real carriers
v,w of the same type and a real
receiver C. Let D=1−C².

    □=∂tt−∂xx,
    □v=(g₁D−1−16v²)v,     □w=(−g₂D−1−16w²)w,
    □C=(D−g₁v²+g₂w²)C.

With h=1/m set f(s)=cos⁸(πs/2)
for |s|≤1, zero elsewhere, and

    g₁=c₁ f(x/h),      g₂=c₂ f(x/h−6).

The two signs of the interaction
are deliberate. The masks are
disjoint and constant in time.
They couple v and w only through
C. The first launch is

    v(x,0)=A f(x/h−4−s),
    w(x,0)=B f(x/h−26−r),    B=A+σ/40.

Take v_t=v_x and w_t=w_x initially.
Use C=1 at rest, unknown A∈[.1,.2],
σ=±1 and independent center errors
|s|,|r|≤1/4. The initial velocities
send both pulses left in the free
wave approximation. The equations
include restoring and nonlinear
forces that change their shapes.

### Energy and preparation

Add half the squared velocities
and gradients to the potential

    [(D−g₁v²+g₂w²)²+(16−g₁²)v⁴+(16−g₂²)w⁴]/4
       +(v²+w²)/2.

Disjoint masks give g₁g₂=0.
The negative potential derivatives
give exactly the forces above.
Consequently the integral is
conserved by periodic integration
by parts and is nonnegative for
the gains here. It controls
the gradient and velocity norms,
the carrier L² norms and the
quartic terms. It also controls
the receiver L² norm by bounding
the integral of |D|. As in
[604](../604-resolution/) these
one-dimensional bounds prevent
amplitude blowup. The C⁷ pulse
profiles suffice for classical
solutions over the times used.

Put L=∫f=35/64, P=∫f²=6435/16384,
and Q=h²LP. Integrating successive
even cosine powers gives
∫f′²=16π²P/15. The initial energy is

    (A²+B²)(16π²P/(15h)+hP/2)+4h(A⁴+B⁴)∫f⁴.

It can depend on the answer. This
is a comparison of sizes, without
an equal-energy encoding. Each
carrier must be prepared in the
correct species, place and direction.
Shortening pulses raises gradient
energy as 1/h. No extra switching
energy is supplied. The apparatus
can exchange momentum since spatial
translation symmetry is broken by
the masks. We read C² only. A device
with direct access to both carriers
could compare them by other means.

## When the record is present

The zero-data wave integral is
half the integral of the source
over the past cone. Replace v,w
temporarily by the free pulses
V,W obtained by replacing x with
x+t in their launch data. Replace C
by one in the source. The integrated
contribution of a fully included
first drive to C−1 is −Q c₁A²/2.
Indeed the integral over pulse time
is hP times A² at each mask site,
and the integral of that mask is
c₁hL. The second drive contributes
+Q c₂B²/2 in the same way.

Use coordinates and times in units
of h in the following table.

| Event | Position | Time |
| --- | --- | --- |
| Support of first free drive | [−1,1] | [1.75,6.25] |
| First record covers second mask | [5,7] | [15,17] |
| Support of second free drive | [5,7] | [17.75,22.25] |
| First record only at reader | [11,13] | [20.5,21.5] |
| Comparison at reader | [11,13] | [31,32] |

For example, at X≥1 the latest
first arrival from the free drive
is no later than 4+.25+1+X+2.
At X≥7 the second drive can arrive
no earlier than 26−.25−1+X−14
and finishes arriving by
26+.25+1+X−10. No signal has time
to wrap around. The **earliest**
limits also constrain the exact
equations. A carrier cannot propagate
faster than one, since its force
vanishes at zero. In particular
the exact w field is absent from
the second mask before 17.75h.
The earlier record has already
arrived there. The latest free
limits do not rule out later tails.
We bound those next.

## Feedback and the pulse tails

Use m≥80, T=32h, |cᵢ|≤1.05
and u=C−1. Bootstrap |u|≤.001
and |v|,|w|≤.23 through T≤.4.
Then each carrier force coefficient
has magnitude below two since

    1+16·.23²+1.05(1.001²−1)<2.

The free pulse has spatial L¹ norm
AhL. In the wave integral for
v−V bound |v| by |V|+|v−V|.
For Z the supremum of |v−V| this
gives Z≤AhLT+T²Z. Thus

    |v−V|≤χ A,      |w−W|≤χ B,      χ=hLT/(1−T²).

Even the largest amplitude .225
times 1+χ is below .23. At each
fixed site the integrated squared
error in the sense of the following
absolute difference satisfies

    ∫₀ᵀ |v²−V²| dt ≤ A²(2χ hL+χ²T)=A²hP ε,
    ε=(2χL+χ²T/h)/P.

The same formula applies to w.
Use each time integral over the
fixed mask and bound absolute
contributions even where the cone
includes only part of the drive.
Write

    M=|c₁|A²+|c₂|B²<.1,      α=2.004 T²/2,
    R=1.001(1+ε)/(1−α).

Since □u=−(C+C²)u−C(g₁v²−g₂w²),
the supremum of |u| is at most
α times itself plus
1.001 Q M(1+ε)/2. Thus

    |u| ≤ Q M R/2 < .001.

All bounds improve the initial
assumptions, closing the bootstrap.
For example at m=80, Q<.000034
and R<1.23. Larger m decreases
both bounds.

For the error in 2u compared to
the free drive, the restoring term
costs at most Q M αR. The drive
correction costs Q M times at most
.001+1.001ε by separating C−1
on the free drive from the squared
carrier error multiplied by C.
The sum costs at most Q M(R−1).
Finally the cost of squaring is
u²/(Q M)≤Q M R²/4<10⁻⁵ if M>0.
For M=0 the receiver stays blank.
At the comparison window this gives

    |C²−1−Q(c₂B²−c₁A²)| ≤ Q M ρ,
    ρ=R−1+10⁻⁵.

In the two earlier record windows
omit the second term c₂B² in the
center and omit |c₂|B² from M.
The same proof holds on those past
cones since the second mask has
yet to contribute there. Thus for
c₁>0 the deficit is within relative
error ρ of Q c₁ A². This records
an interval for the first intensity
before the next interaction. The
gap between masks is free of the
couplings. Small tails can still
interact at the first mask.

## Reading a sign from one preparation

Let the gain errors be bounded
independently by p/100=e. The
comparison inequality yields

    σ(C²−1) ≥ Q[σ(B²−A²)−(e+ρ(1+e))(B²+A²)].

For B=A+σ/40 the bracket is a
concave quadratic in A. Its minimum
over the allowed continuum is attained
at an endpoint. The [1,062 bounds](tests.csv)
use these endpoints at m=80,…,256.
Here are the ranges where our bound
alone guarantees both decisions
through additive error 3·10⁻⁸.

| Gain tolerance | Certified m | Best m in sweep | Guaranteed raw distance at best m |
| ---: | ---: | ---: | ---: |
| 0% | 111…162 | 119 | 4.6568052·10⁻⁸ |
| 1% | 118…158 | 127 | 4.0927879·10⁻⁸ |
| 5% | None | 189 | 1.8285368·10⁻⁸ |

At the planned m=128 and 1%,
ρ≤.071386759700. For σ=−1 and +1
respectively the raw distances
from the threshold one are at
least 4.0537894·10⁻⁸ and
4.1749935·10⁻⁸. These bounds
hold pointwise over the entire
comparison window and hence after
any nonnegative average of total
weight one in that window. The
aperture may span 1/64 in space
and 1/128 in time. It still needs
the specified threshold, timing
and intensity accuracy. The readout
itself is assumed passive.

Shorter pulses decrease Q as h²
and eventually lose the precision
budget. Larger pulses enlarge the
remainder. Outside the certified
range, failure of the bound alone
does not mean a comparison fails.

## Controls and interpretation

The [54 controls](controls.csv)
include direct failures.

* With one mask removed the signal
  has a fixed sign in the comparison
  window. Removing both leaves C
  identically one. Even an exact
  record of just one launch height
  cannot solve the general problem.
  B=.15 can come from A=.125 with
  positive offset or A=.175 with
  negative offset. The same A
  permits both comparisons.
* Reversing the sign of the second
  mask makes both drives negative.
  Giving the second mask one quarter
  strength also forces a negative
  answer on every listed control.
  Even its largest upper bound for
  C²−1 is −6.6873559·10⁻⁸.
* With equal unit gains and equal
  heights the final departure from
  one is at most 2ρ Q A², versus
  at least (1−ρ)Q A² for the
  earlier deficit. Thus less than
  16% of that size remains in this
  reading. The estimate leaves
  open exact cancellation and what
  other information survives.

The receiver performs a comparison
through addition of two oppositely
signed drives. Backreaction and
nonlinear forces are bounded costs
here. The proof needs neither a
change of internal parameters nor
knowledge of A at the reader.
Neither the comparison nor its
guarantee implies indefinite storage.

The [driver](balance.py) computes
the cost in normalized units and
uses the two endpoints of A.
The [checker](check.py) rebuilds
the pulse integrals by reduction,
calculates errors in raw units and
checks all gain corners. Both use
exact rational arithmetic. The
continuous result rests on the wave
estimates above. The primary
[predictions](PLAN.md) passed.

    python run.py 631
    python -B experiments/631-balance/check.py --details

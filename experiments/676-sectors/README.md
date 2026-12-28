# 676 · What should the predictor keep?

**A previous winding can supply one missing bit.** This holds
for a precisely specified family and clock. With a different
clock the extra information required can grow without bound.

## A small state machine

Use [674](../674-closure/)'s family

    zⁿ [√(8/5) + exp(−is)(1.5z + .5/z)],     z=exp(ix).

An overall phase and translation are allowed. A step multiplies
by zᵐ and waits t. The carrier n becomes n+m. The phase s becomes
s+t, apart from an irrelevant rotation and translation.
Let y=s/π modulo one. The measured winding is n+b, where
b=1 if cos(2πy)>0, otherwise 0. Exclude zero cosine at any
required reading. In particular one can change the spatial
origin at will and **no sequence** of these steps will
reveal that change. A marker fixed in space could.

Take t=π/4. At launch also record the bit e that says
sin(2πy)<0. The update follows from the angle addition rules.

    readout = n+b
    for m in partners:
        n = n+m
        b,e = e,1-b
        readout = n+b

These two bits cycle through 11, 10, 00, 01. The carrier
requires its own signed integer or a known initial value
and the accumulated inputs. The two-bit update requires
neither a step index nor access to the original wave.

### Getting the bit

**Timing method.** With known carrier, the previous winding
less the previous carrier gives the old b. The current e
is one minus that bit. The current b alone cannot work.
For example y=±1/8 both have b=1 but disagree on the next
step. This proves the minimum for the whole family excluding
the boundaries.

**Intensity method.** Let Iⱼ be the coefficients of
exp(ijx) in the current intensity. In the reference position,

    I₁ = √(8/5) (2 cos s − i sin s)
    I₂ = 3/4
    Im(I₁² conjugate(I₂)) = −(12/5) sin(2s).

Take e=1 when the last expression is positive. Translation
multiplies the coefficients by phases that cancel in this
product. This uses the same type of phase combination as
[97](../97-bispectrum/). Reading two complex coefficients
and retaining one bit are different costs. Five equally
spaced ideal intensity samples recover them because the
intensity has no frequencies outside −2…2. This assumes
a complete noiseless measurement, no disturbance and a
known orientation. Reversing the sign in this test makes
every first prediction wrong in the table.

For the tested centers of the four sectors the statistic
has magnitude (12/5)/√2. Suppose each coefficient error
has complex magnitude ≤.05. Since |I₁|≤2√(8/5)<2.53,
the change in the product is at most

    .05 (2·2.53+.05)·.75 + (2.53+.05)²·.05 < .54.

Thus the sign has room for such error. No fixed allowance
works over the unrestricted phases close to a cut. The
intensity test measures the hidden angle indirectly. All
thresholds and the update law are supplied.

### What if n is withheld?

Subtract the known changes from each observation so the
carrier offset is constant. At any fixed current value
there are four possibilities, one per phase sector.
For example a current reading of zero permits the four
following sequences.

| Current b,e | Carrier | Next three readings with m=0 |
| --- | ---: | --- |
| 1,1 | −1 | 0, −1, −1 |
| 1,0 | −1 | −1, −1, 0 |
| 0,0 | 0 | 0, 1, 1 |
| 0,1 | 0 | 1, 1, 0 |

Hence four messages, or two bits beyond the current number,
are necessary and sufficient for the whole future in this
case. Current plus two earlier windings also suffice. Every
three consecutive bits contain both 0 and 1, so the minimum
adjusted reading gives the carrier and the last two bits give
the state. Two consecutive readings can be equal and then
leave the offset ambiguous.

## What if the clock changes?

Fix the carrier and known input schedule. For L readings
including the first, the binary word changes only at

    y = 1/4−j t/π  or  3/4−j t/π   modulo one,  0≤j<L.

The initial bit confines y to an open semicircle. Each later
pair of cuts either repeats an old pair or inserts one new
point into that semicircle. On this arc the corresponding
bit changes once at that point. Thus two pieces separated by
a cut always have different words. This also proves the
lower bound without trying to infer a precise angle.

Let D be the denominator of 2t/π in lowest terms, infinite
if irrational. The first repeated pair is D ticks later.
There are exactly **min(L,D) words for a given initial bit**.
With a known initial carrier and current winding this needs
⌈log₂ min(L,D)⌉ extra fixed-length bits to specify all L
readings. An index of the current interval suffices. It
needs a phase measurement or another way to locate that
interval. For finite D the complete partition cycles under
the update. For an irrational clock no finite initial message
can predict all future readings. This holds even with exact
parameters. It does not preclude making fresh observations.

For irrational rotation the total of 2L words is a familiar
case of [Rote's work on binary sequences](https://page.mi.fu-berlin.de/rote/Papers/abstract/Sequences%2Bwith%2Bsubword%2Bcomplexity%2B2n.html).
The point here is that the winding of this three-mode field
realizes such a coding. The bit count excludes the clock,
known inputs, measurement precision, interval construction
and the cost of decoding. As the number of pieces grows,
some piece is at most 1/(2 min(L,D)) wide in y. Even a
fixed finite horizon permits arbitrarily close phases on
opposite sides of a cut.

## Attempts to break the rule

* With y=−1/8 and actual clock ratio 1/4+1/130 the four-state
  predictor first failed at step 17. Through step 16 the
  accumulated displacement was below 1/8. At step 17 it passed
  that margin at a vulnerable phase.
* Set c²=4/3 instead of 8/5. The inside test becomes
  cos(2πy)>−1/3. With y=0 and 1/8 the previous and current
  bits are both 1,1. The next bits are 1 and 0. Even an
  arbitrarily small decrease of c near the tuned value
  allows this failure using the same phases.
* The two-bit update assumes the known mode separation,
  carrier accounting and clock. Arbitrary new partners can
  create more modes. No claim extends to such operations.

## Verification

The [driver](sectors.py) moved every coefficient, measured
phase changes and calculated intensity coefficients from
samples. The [checker](check.py) used ellipse containment,
cross terms and explicit histories. All [468 readings](tests.csv)
and [286 partition counts](controls.csv) matched the
[plan](PLAN.md). These are deterministic cases.

For √2−1 the driver used the lower endpoint from integer
square root at scale 10¹⁶. Distinct cuts moved by less
than 64/10¹⁶ and all circular gaps exceeded twice that.
The checker split feasible phase intervals using an upper
approximation from 665857²−2·470832²=1. Put b=470832.
The angle error is below 1/(2b²). All cuts for the
approximation are on a lattice of spacing 1/(4b).
The denominator of the doubled approximation is b/2>64
and 128/(2b²)<1/(4b), so no two cuts can reverse order.

    python run.py 676
    python -B experiments/676-sectors/check.py --details

[Topic guide](../../SHADOWS.md) · [Sources and methods](../../SOURCES.md#study-676)

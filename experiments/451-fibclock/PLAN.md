# 451 · Can the wave set its own Fibonacci clock?

[348](../348-golden/) looks at a golden mark on the ring.
Here the camera stays at one point. The comparison uses a
second wave of **two turns** to say when to look. No Fibonacci
terms or irrational settings go into the instructions.

## The clock

Use [345's pure rotating wave](../345-unitclock/PLAN.md#model-and-predictions)
of radius one and positive integer count n. Write e(a)=exp(2πia)
for a direction in turns, L=√(n²+1) and ‖a‖ for the distance
to the nearest integer. At the origin the arrow turns clockwise
at speed 2(L−1) per scaled cycle. Compare it to a standard
arrow going **counterclockwise at speed 2**. Start them together.
The relative arrow is now e(−2Lt).

1. Start a known two-turn wave against another standard arrow
   going counterclockwise at speed **4**. Wait until they have
   met twice after launch. Record the unknown relative arrow X.
2. At half a cycle from launch record the unknown relative
   arrow V. Here the standard arrow has returned to the start.
3. Predict Fibonacci exactly when

       |1+X|² + |1−V²|² > 4.                                   (1)

This needs the two unknown readings, storage, one complex
square and two separate brightnesses. It also needs a scaled
clock, phase comparisons, a two-turn wave or its calibrated
rate, and counting two crossings of that reference. No movement
around the ring is needed. An unknown common launch phase
cancels if each standard starts aligned with its own wave.
Otherwise take and store an extra initial reading per unknown
alignment, or budget the resulting error. All comparisons
assume unit arrows and the stated dynamics.

The first meeting clock runs at 2(√5+1) relative turns per
cycle. The second return is at 1/(√5+1)=α/2 with
α=(√5−1)/2. **The golden ratio comes from the chosen reference
count, radius and clock rates.** We supply that apparatus. A
general wave has no obligation to make that choice.

## How special is the time?

Allow any s>0. Use t=s/2 for X and t=1/2 for V, regardless of
which comes first. Include arbitrary constant angle offsets b,d
so X=e(−sL−b) and V=e(−L−d). Set x=‖sL+b‖ and y=‖L+d‖.
Predict the following **only for this family**.

* If x<c y recognizes precisely the positive Fibonacci numbers
  at every count for some fixed finite c>0, both offsets must
  be integers and s must be α or 1−α. With integer offsets,
  **both** times work at c=2.
* Rule (1) works at every count **only** for s=α, b integer
  and 2d integer, and always works there.

In particular the distinction between the two times rests on
the smallest count. No experiments were run in choosing these
predictions. The calculations below guided the controls.

### Why both times pass the angle comparison

With integer offsets y=v=L−n=1/(L+n). Put u=‖αn‖. For both
settings |x−u|≤s v. By [348's integer gap](../348-golden/README.md#why-fibonacci),
when n is Fibonacci,

    u/v ≤ 1.25 / [√5 (√2−1)] < 1.36.

Off the list u/v ≥ 3.75/(√5/2) > 3.35. Since both settings
are below .62, x<2v works with room to spare.

Rule (1) compares cos(2πx) with cos(4πy), so it means
x<‖2(L+d)‖. With 2d integer this is x<2v at all n≥2.
At n=1 the second angle folds to 1−2v between .17 and .18.
Here x lies between .12 and .13 for α, but .45 and .47
for 1−α. These bounds follow by squaring, for instance
using 1.414<√2<1.415 and 2.236<√5<2.237. This rules out the
complementary clock for the brightness rule. To produce that
clock for comparison, change speed 4 to 8. The second meeting
is at 1/(√5+3)=(1−α)/2.

### Why every other setting fails

Both rules involve the same left side x. For rational s the
right and left sides are eventually affine functions of v on
each residue class of n modulo the denominator. Indeed, v
tends to zero from above and each distance function is
piecewise linear. Even ties then give eventually periodic
answers. An infinite set with unbounded gaps cannot result.

If s is irrational, a strictly positive limiting right side
also forbids unbounded gaps. Choose a smaller positive radius.
Some integer multiple of s is a nonzero step modulo one with
size below half that radius, by putting sufficiently many
fractional parts in equal bins and subtracting two in one bin.
Finitely many successive copies of this step reach within
half the radius of any point. Thus every sufficiently long
block of counts contains an n with ‖sn+b‖ below half the
radius. The change s v tends to zero. From then on every such
block contains a yes. Therefore the limiting right side has
to be zero. This requires d integer in the angle comparison
and 2d integer for (1). Both tests now reduce for large n to
x<c v with c=2 for (1).

Write F₀=0, F₁=1, Fⱼ₊₂=Fⱼ₊₁+Fⱼ. Along this list the distance
‖sFⱼ+b‖ must tend to zero. Subtract nearest integers mⱼ.
The integers mⱼ₊₂−mⱼ₊₁−mⱼ then tend to −b, so b is integer.
Remove it. The new nearest integers must eventually follow
the Fibonacci recurrence. They have the form pFⱼ+qFⱼ₋₁
with integer p,q since we can run the recurrence backwards
to indices 1 and 2. Dividing by Fⱼ gives

    s=p+qα,         q≠0.

Here αFⱼ−Fⱼ₋₁=(−1)^(j−1) αʲ and
√5 Fⱼ αʲ=1−(−α²)ʲ, by the recurrence and α²=1−α.
Consequently along Fibonacci numbers x/v has upper limit
s+2|q|/√5. Acceptance needs c at least this large.

If Q=|q|≥2, arbitrarily late Fⱼ are multiples of Q. The
recurrence on consecutive pairs modulo Q permutes a finite
set and hence returns to (0,1). Now take n=Fⱼ/Q. These n
are eventually off the list. Consecutive terms are coprime
by the recurrence. The fraction Fⱼ₋₁/Q is therefore at least
1/Q from every integer. As αn differs from that fraction by
only αʲ/Q in magnitude, ‖αn‖ cannot tend to zero even on a
subsequence, as it must on the Fibonacci list. Yet sn differs
from an integer by ±αʲ. Hence x/v has upper limit at most
s+2/(Q√5), strictly below c. This contradicts rejection.

Finally let Q=1. The counts 2Fⱼ lie strictly between Fⱼ₊₁
and Fⱼ₊₂ for j≥3. On the parity where the approximation error
opposes s v, x/v tends to |s−8/√5|. Rejection forces

    s+2/√5 ≤ c ≤ |s−8/√5|,     giving s ≤ 3/√5.

Among positive integers shifted by ±α, allowing p=0 too, only
α and 1−α lie in this range. The weak necessary inequalities
include all possible limiting ties. The surviving settings
were tested strictly above at c=2.

## Accuracy costs

Take integer offsets and the angle rule at c=2. Measure
independent direction errors in turns, bounded in magnitude
by E on both arrows. The distance to the nearest decision
tie, in the larger of the two errors, is exactly

    A=max(|x−2v|/3, v−1/4).                                    (2)

The first bound follows from the sum of the two error
contributions. The second holds since a tie requires the
second distance at most 1/4. To attain the first, move x
and v equally in opposite directions to x′=2(x+v)/3,
v′=(x+v)/3. If x′ exceeds 1/2, take (1/2,1/4) instead.
All these distances can be reached by rotating towards or
away from zero. Independent time errors in scaled cycles,
with each relative arrow sampled at its actual time, give
the corresponding tie distance

    T=A/(2L).                                                     (3)

Errors strictly below the distances preserve the answer.
Equality fails on a true term and still rejects an outsider.
Strictly larger budgets allow the opposite answer. A phase
uncertainty of E₀ turns in the first return clock contributes
E₀/[2(√5+1)] time uncertainty for the speed 4 clock, assuming
the correct second return and exact rates. Multiple errors
share a budget. Rate errors and failure to count the right
return are separate issues.

For (1) at α replace A by |x−‖2L‖|/3. This follows from the
distance to the nearest line where one angle equals either
sign of twice the other modulo one. The difference can move
by exactly three times the common budget in either direction.
The two formulas agree at n≥2. At n=1 this new budget is above
.01 and there are failures just beyond it, since the closest
tie lies away from either fold.

For either clock we predict the lower limit as M grows of
M min_{n≤M} A to be

    a(s)=(2−s−2/√5)/6.

The corresponding lower limit of M² min_{n≤M} T is a(s)/2.
On Fibonacci counts of one parity x/v tends to s+2/√5
and n v tends to 1/2. The opposite parity gives a larger
margin. For any competing sequence off the list with nA
bounded, u is O(1/n). Let m be nearest to nα. Then
|m²+mn−n²|≥4 by 348, so √5 n u≥4−u². Thus the lower
limit of nA off the list is at least (8/√5−s−2)/6,
larger than a(s). The fixed early counts cannot limit
the scaled minima, since each has positive margin and the
scales diverge. Taking M along the tight Fibonacci parity
attains the bounds. This argument applies to the lamp too
since only the first count changes.

## Checks before scoring

Use all counts from 1 through F₂₄=46,368. No input tables.
In order of clock speed k=4,8, and then j=10,…,24, save
30 rows of `tests.csv` with columns

    k,j,M,hits,light,x,v,A,nA,T,nT

Here M=Fⱼ. Report the total yes answers through M by the
angle rule and by (1), x and v at M, the minimum A through
M and first count nA attaining it, and the same for T.
Record x,v,A,T in units of 10⁻¹⁵ rounded down. Check all
labels against the generated list, including count one.
Predict j−1 hits at each endpoint, the same number for
the lamp at speed 4 and one fewer at 8. Check at speed 4
that the lamp minima equal the angle minima at all endpoints.
Verify formula (2) against the reachable distance intervals
and check the two opposite sides of the lamp comparison.

At speed 4 predict both minima occur at Fⱼ if j is odd
and Fⱼ₋₁ if j is even. At speed 8 predict nA=Fⱼ for even j,
Fⱼ₋₁ for odd j, but nT=Fⱼ for **every** j. The slower decline
of angular margin compared with timing margin may let the
previous term win only for angles. Keep all misses.

For each k and the following modes in order, test the angle
rule at c=2 over the full range. Keep the half-cycle sample
fixed unless stated. In `controls.csv` save

    k,mode,yes,missed,extra,first_miss,first_extra

Report totals, with zero for an absent first count. These
are challenges to the design, not training data.

| Mode | Change | Prediction |
|---:|---|---|
| 0 | None | No errors |
| 1 | Use s=1/2 | Accept precisely one and every even number |
| 2 | Round s to .618 or .382 | Reject F₂₀, accept 500 |
| 3 | Omit the first standard arrow, b=−s | Reject F₂₀, accept F₂₀+1 |
| 4 | Use s+1 | Miss F₂₁ at speed 4, F₂₀ at speed 8 |
| 5 | Use 2s | Accept F₂₁/2 at both speeds |
| 6 | Both offsets 1/4 | Accept every count |

Include the exact tie at k=8, mode 3, n=2. Here
(1−α)(√5−1)=2√5−4=2v<1/2. The strict test must say
no, even though two is Fibonacci.

The driver encloses angles by direct dyadic root bounds,
uses folded distances and (2), and constructs targets by
forward addition. The independent checker obtains X from
the square of its unwrapped displacement using the two
meeting rates. It compares signed displacements to integer
intervals, locates the lamp side from the sum and difference
of phases, finds the nearest tie along the possible tie
segment and checks membership by descending nearest pairs
as in 348. Use directed rational enclosures with at least
80 bits for roots. Verify all reported floors, strict
comparisons and minimizing counts. If an enclosure leaves
an equality undecided, resolve exactly or report the case
as unresolved. If the methods disagree leave that claim open.
Use standalone standard Python with no third party packages.

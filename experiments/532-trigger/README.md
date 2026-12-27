# 532 · One false peak anywhere

**Four reported heights still suffice when a
single peak can lie before the camera even
decides to start counting.** For every n≥10⁸
we recover n and the camera's chosen wait m.
The detector uses two extra temporary probes
and the reader checks how the waits grow.

For example, take the [trials at 100 million](tests.csv)
with no ripple and negative initial error.

| Fault | Trigger delay from first genuine low | Selected probe | First wait |
| --- | ---: | ---: | ---: |
| None | 1 | 9 | 145,628 |
| False low just before the crossing | 0 | 9 | 152,736 |
| False high just after the first low | 3 | 9 | 133,958 |
| False first probe chosen as median | 1 | 8 | 142,427 |

The reader receives only the selected height
and three later heights. In the last example
the selected height has the wrong value even
when the camera sets the counter. Yet it still
conveys exactly which wait the camera used.

## Scope and procedure

Use [515's smooth waves and continuous camera](../515-stride/).
Allow continuous sensor error ≤n^(−3/2).
The gates still detect all peaks correctly.
In addition, **one** resulting maximum can
be replaced by any real value at acquisition,
or one of the final reports can be replaced
after acquisition. These alternatives share
a single fault allowance. This does not cover
a fault in the continuous signal that creates
or removes a peak, or a local counting error.

Follow [the plan](PLAN.md#prediction). Use
R=5/2, k=n/R, T=πR/2 and F=exp(−T/2).
Wait for two consecutive heights strictly
below F. Call the second return L. A single
low alone could occur so early that all three
probes would be above F. For example, on the
pure even wave change return n/2−12 to zero.

Save the median b₀ of the heights at returns
L+8,L+9,L+10. If values tie, use the earliest
return giving the median. Discard the other
two. Set

    m=floor(54√[π/(1−b₀/F)]),    H=3000.

Starting at the median's actual return, use
waits m, m+H and m+2H to save b₁,b₂,b₃.
Subtract any returns spent finishing the
median from the first countdown. All told
the camera watches about n/2 peaks and uses
a local counter of order √n. Arithmetic on
the stored reports is assumed exact.

## Reader

Let xᵢ=−2 log(bᵢ/F) for positive reports.
Use the [529 pair rule](../529-false/PLAN.md#any-two-correct-positions-should-suffice)
with the new timer and with 5832π/s² replacing
800π/s². Reject each use of a nonpositive
height or an invalid calculation. Test the
following possibilities for agreement.

1. **Ordinary acquisition.** Use any three
   positions whose three pairs agree on m
   and n by that rule. When using positions
   1,2,3 also require the extra check below.
2. **False anchor at acquisition.** Compute
   m from the received b₀. Use all three
   pairs of positions 1,2,3 at this fixed m,
   with the same spacing and phase cuts
   for n. Skip extrapolation. Require the
   same n in all three and the extra check
   below.

For the extra check put A=x₂−x₁ and B=x₃−x₂.
Require B>A>0 and

    |H(2A−B)/(B−A)−m| < .1.                                  (1)

Return any passing answer. Whenever a test
involves only two positions, use those two
values alone, except for m explicitly given
in the second possibility.

### Why the two possibilities agree

The ordinary agreements all give the same
answer because any two triples share a pair.
Compare one ordinary agreement with a false
anchor agreement. If the ordinary triple
includes b₀ it uses the same timer value.
Otherwise both possibilities apply (1) to
the same three later reports, so their m
values agree again. They now share at least
one later pair at a fixed m. By 529's strict
spacing and phase cuts at most one count
can pass for that pair.

If the scheduled anchor was honest, at
least three honest positions survive. The
ordinary test succeeds on them. If the
scheduled anchor was already false, the
actual timer can be computed from its
received value and all later positions
are honest. The second test succeeds.
The rest of the proof establishes these
claims about honest positions.

## Proof of the bounds

Use [515's center and log estimates](../515-stride/README.md#find-the-second-low-return)
with √k>6324. For a genuine unaltered height
at phase center t, the log offset x obeys
|x−(t−T)|<e/k for e=3.78/6324. The phase
kt+Δ(t) at each center is an integer multiple
of π and |Δ′|,|Δ″|≤.25. Thus consecutive
centers are spaced between π/(k+.25) and
π/(k−.25). This also makes the unaltered
log offsets strictly increasing through
time four.

### Even a false median sets a usable wait

Write j for the first low without the single
arbitrary replacement. Then j≤L≤j+3.
Two consecutive lows cannot both be false,
and one false high among the first four
lows leaves two consecutive lows. This
includes a fault that occurs much later.

The center tⱼ has −e<k(tⱼ−T)<3.144 by
the strict low and its predecessor. Every
probe is 8 to 13 returns after j. Hence
its center time and unaltered log satisfy

    0 < k(t−T) < 44,    25.12 < kx < 44.

As in 515, j is floor(n/2) or one later,
so these swings all finish before four.
Using x/2−x²/8≤1−exp(−x/2)≤x/2, any
unaltered probe has

    12.55 < k(1−b/F) < 22.

At least two of the three probes obey these
bounds. Thus the median does too, regardless
of whether the chosen value is false. This
is why we use the later probes and the new
factor 54. They give the familiar range

    19.98√k < m < 28.32√k.

With pᵢ=i m+i(i−1)H/2 the last offset is
p₃<86.4√k. Its center t₃ satisfies

    t₃−T < 44/k+86.4π√k/(k−.25) < 272/√k < .044.

Thus the last swing ends no later than
T+.044+2/k<4, as needed.

### The pair rule with the new timer

The proof in [529](../529-false/README.md#proof-for-any-two-honest-heights)
uses only these bounds on m, on the times
after T, and on genuine heights for the
spacing and phase cuts at fixed m. It
continues to apply to any honest pair
at the correct m.

For extrapolation assume b₀ was honest
when choosing m. The true m still satisfies
1200≤mD≤2800 in 529's notation. Also
|U(m)−x₀|<26/k^(3/2) for the original x₀.
Now put C=2916π. The timer gives a deficit
C/(m+θ)² for 0≤θ<1. Since m>100000,

    m³ |x₀−2C/m²| ≤ 4C+2C²/[m(1−C/m²)] < 40000.

We still have 26·28.32³+40000<700000.
For V(s)=U(s)−2C/s² the derivative bound
on the same search interval becomes

    −s³ V′(s) ≥ 1200H/1.06²−4C > 3000000.

So the same strict test and uniqueness proof
work with 2C=5832π. The later pairs recover
the original m even when b₀ is changed after
the counter was set.

### Why the later triple identifies the wait

For three honest later reports put
u=m+H and v=m+2H. For the two consecutive
legs write w₁,w₂ for the average phase
speeds. Then

    A=πu/w₁+η₁,    B=πv/w₂+η₂,
    |ηᵢ| < 7.56/k^(3/2).

Let U=28.32, M=6324, a=.25/(4·10⁷) and
P=U+H/M, Q=U+2H/M. Then u≤P√k, v≤Q√k.
Since each |wᵢ−k|≤.25,

    k(B−A) > πH−π(P+Q)/[4M(1−a)]−4e > 9400.

The phase curvature gives |w₁−w₂|≤.044/4.
After canceling the common speed,

    k |vA−uB| < 7.56(P+Q)+πPQ·.044/[4(1−a)²] < 500.

The error in (1) is |vA−uB|/(B−A), which
is at most 500/9400<.1.

## Limits and checks

Three forwarded heights beginning with this
same b₀ cannot always suffice. Use even
pure launches at n and n+2 with n≥10¹⁴.
For each count N the true first low is
N/2+1 and the median is at N/2+11. Use
the center damping F exp(−11πR/(2n)) of
the lower count as the common b₀. This
is feasible by [529's cost bound](../529-false/README.md#two-failure-examples)
at offset p=9. The neighboring probes
remain in order by the log gap. As in 529
one can splice the next report from one
launch and the last from the other with
only one post-acquisition replacement per
launch. The argument allows arbitrary
deterministic later choices that always
supply two more genuine reports, with no
other information reaching the reader.

All 360 [trials](tests.csv) recovered m and
n. In faults 6 and 7 the median is itself
false. At the true m, the extrapolation
error of the last pair exceeded 3/k and
failed the ordinary test in every such
trial. This illustrates the reason for
keeping the second possibility. All four
[common-height controls](controls.csv) passed
with costs rounding up to at most .000001389.

The [driver](trigger.py) tests all agreements.
The [checker](check.py) computes the selected
probe by case, brackets the required centers
and certifies a successful path with the
actual wait and count. The separation and
agreement proofs exclude every rival answer.
The controls also check the two neighboring
heights. The arithmetic and error guards
follow [529](../529-false/README.md#verification)
including the 420-bit replay. All additional
square roots of probe products have arguments
above .01. In the tests B−A exceeds 10⁻⁶
for honest later triples. The reader uses
unrounded data. Table heights round down
in units of 10⁻³⁰.

The scripts use the adjacent 529 folder or
the corresponding staged source529.py and
replay529.py files. To run from this folder,

    python -B trigger.py
    python -B check.py --details

## Extra attempts to fool the reader

After the planned tests we took the four
unrounded heights from `trial(n, case, sign, 0)`
at each of these counts in order

    100000000, 100000001, 100000002,
    102334155, 102334156, 1836311903,
    1836311904, 10000000000, 10000000001

Use cases 0, 1 and 4 and both signs. For
each of these 54 records, change one of the
four heights at a time before calling
`decode`. Try all six replacements

* the same position, case and sign at
  the next count in the list, using the
  preceding count at the end
* zero
* −1
* one
* the exact mark F
* the next height in the same record,
  wrapping around at the end.

All 1,296 calls returned the original
wait and count. This extra check exercises
the driver's reader on selected inputs.
The statements for arbitrary replacements
above rely on exact comparisons. The finite
precision guards in these programs apply
to the examples they check.

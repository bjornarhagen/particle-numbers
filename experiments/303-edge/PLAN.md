# 303 · Where can we move the square detector?

Take the critical radius R=M²/√2 of [297](../297-square/).
There the wave with its last mode reversed made a square
look weaker than a nonsquare. With all phases aligned it
succeeded in every trial. Try to explain that success and
measure how far we can move the detector.

## Predictions

Keep the 297 reference with all modes aligned at launch at
the origin. Observe it at x turns around the ring instead,
−1/2≤x≤1/2. This gives mode k phase exp(2πikx). Use the
same location for the whole scan and keep the 297 threshold.
Only the phase of the incoming pure winding can be arbitrary.

* At every fixed **−1/6 ≤ x < 1/6** the rule recognizes all
  squares among 1 through M², for every sufficiently large M.
  In particular alignment works eventually.
* At each other fixed x in the stated range, the decisions for
  M² and M²−1 eventually both reverse. The two exact edges
  should have **different** outcomes.
* The interval that works shifts by about **−1/M** turns.
  Define b=(15/4−π²/144)/(π√3). For every fixed ε>0,
  at all sufficiently large M the good locations include

      |x+1/M| ≤ 1/6 + (b−ε)/M

  and exclude

      |x+1/M| ≥ 1/6 + (b+ε)/M.

  Thus for a detector nominally at zero the largest guaranteed
  symmetric placement tolerance, as a supremum, is
  1/6+(b−1+o(1))/M. Setting its nominal position to −1/M
  improves this to 1/6+(b+o(1))/M. No placement gains more
  at this order. We do not predict exact finite endpoints.

This tests one systematic phase shift. Independent uncertainties
in the modes or position changes during exposure need other
arguments. A shrinking decision margin also matters.

## Why only the last two decisions are at risk

Use 297's notation S(y)=sin(πy)/(πy), S(0)=1. Set w=exp(−2πix)
and δₖ=k²−νₖ. At this radius

    δₖ = (k²−δₖ)²/(2M⁴) = (k/M)⁴/2 + O(M⁻²),     0<δₖ<1/2.

The error is uniform in k. The scaled length X in 297 is the
magnitude of the sum of the rotating averages. The absolute
contribution outside a closest square j² is ≤4H_{M−1}/M
by 297, where H denotes the harmonic sum. Unless n=j² or
j²−1, the closest mode contributes ≤1/π, hence eventual
rejection. For these two cases put n=j²−m, m=0 or 1,
σ=(−1)ᵐ and

    G = 2πM σ (X−2/π).

A strictly positive G is correct in both cases. Write r=M−j.
The main magnitude alone has signed margin bounded below by a
positive constant times r/M. Indeed 1/2−δⱼ≥r/(2M), S decreases
through the threshold with nonzero slope at 1/2, and the
corresponding difference quotients stay positive on the
compact ranges of the two arguments. Thus only r=O(log M)
can cause trouble. From here on use this range.

Rotate the complex response by wʲ exp(−iπδⱼ). It becomes

    σ S(δⱼ−m) + A/(2πM),
    A = Σ_{k≠j} w^(j−k) 2M exp(iπ(δₖ−δⱼ)) sin(πδₖ)
                         / (j²−k²−m+δₖ).

Using S′(1/2)=−4/π and 1/2−δⱼ=2r/M+O((1+r²)/M²)
in the length gives

    G = 16r + Re A + O((1+log² M)/M).

For l=j−k the coefficient of wˡ here is

    (1/l) [1+O((r+|l|+1)/M)].

Divide the denominator by lM, giving
(j+k)/M + (δₖ−m)/(lM), bounded away from zero. Replacing
j/M and k/M by one, and δⱼ and δₖ by 1/2, costs the
displayed error by smoothness. The errors sum to O(1). Thus

    Re A ≥ Σ_{l=1}^{j−1} cos(2πlx)/l − H_r − O(1).

The sum on the right is uniformly bounded below and diverges
to +∞ along any sequence x→0, M→∞. Through the smaller of
j−1 and floor(1/|x|), replacing cos by one costs O(1) since
1−cos y≤y²/2. The remaining sum is bounded by geometric
summation followed by summation by parts. Use |1−w|≥4|x|.
For x=0 the statement is immediate.

Consequently any sequence of wrong answers for increasing M
has a subsequence with fixed r and x converging away from zero.
There we claim

    A = L(x) − Σ_{l=1}^r w^(−l)/l + o(1),
    L(x) = Σ_{l≥1} wˡ/l = −log(1−w).

The series and principal logarithm agree by integrating the
geometric series inside the disk, then taking radial limits.
The tails are uniformly small away from zero by summation by
parts. For negative l the claim is immediate. For positive l use

    d(u) = (1−u)⁴/2,
    B(u) = 2 exp(iπ(d(u)−1/2)) sin(πd(u))/(2−u)   for 0≤u≤1,
    B(u) = 0                                     for u>1.

For fixed r, replace the positive-l coefficient by B(l/M)/l.
After dividing the denominator by lM this changes each by
O(1/(Ml)), since k/M=1−l/M−r/M. Extending through M costs
O(1/M). Write H(u)=(B(u)−1)/u with its limiting value at zero.
The difference from L for the new sum is
Σ_{l≥1} wˡ H(l/M)/M. It is O(1/M) by geometric summation
and bounded variation of H. This proves the claim.

Since Re L=−log(2|sin(πx)|)≥−log 2, every fixed r≥1 has
limiting signed margin after scaling at least
16r−log 2−H_r>0. Thus only j=M can fail at large M, and away
from x=0 the two signed margins for it tend locally uniformly
to −log(2|sin(πx)|). At x=0 both grow like log M. This
explains why only the **two edges** require a finer comparison.

## A correction that distinguishes left from right

Set j=M. Put P(w)=Σ_{l≥1} wˡ/l². Uniformly on compact sets
away from x=0 the next term is

    A = L + [B′(0) w/(1−w) − (1/2−m)P(w)/2]/M + o(1/M).

Indeed δₖ=d(l/M)+O(1/M²) and δ_M=1/2+O(1/M²).
Expand the divided denominator 2−l/M+(δₖ−m)/(lM) by one
more term. The leading sum uses B(l/M)/l as above. The
correction multiplied by M is the sum of

    −wˡ B(l/M)(d(l/M)−m) / [(2−l/M)l²],     1≤l<M.

The errors after multiplication sum to O(log(M)/M).
The convergent 1/l² bound gives the P term.

For the leading sum, multiply Σ_{l≥1} wˡ H(l/M) by 1−w.
The first term is w H(1/M). The rest sums weighted first
differences of H. It is O(1/M) by a second summation by
parts. Indeed H′ has bounded variation, since B vanishes
to fourth order at one and H(u)=−1/u beyond. The absolute
second differences sum to at most the variation of H′
divided by M by integrating the shifts of H′. Now
H(0)=B′(0)=1/2−2πi.

Here 1/2−δ_M=1/(2M²)+O(M⁻⁴). Expand the length about its
nonzero main term, retaining the square of the perpendicular
component. This yields

    G = Re L + [4 + Re(B′(0)w/(1−w) − (1/2−m)P(w)/2)
                   + σ(Im L)²/8]/M + o(1/M).

For x=s/6 with s=±1,

    L = −isπ/3,      w/(1−w) = −1/2−is√3/2,     Re P(w) = π²/36.

For the last formula use the Fourier series of the periodic
function π²(y²−y+1/6) on [0,1]. Its mean vanishes and two
integrations by parts give coefficients 1/(2l²) at nonzero
frequencies. The absolutely convergent series agrees with
the function, for example by the averaging kernels of
[300](../300-aperture/).

At x=s/6+u/M for bounded u we therefore predict

    M G → 15/4 − s π√3 (1+u) + σ π²/144,

meaning the difference from the expression tends to zero
uniformly on bounded u sets. The shift in Re L contributes
−sπ√3 u. At u=0 both margins are positive at the negative
edge and negative at the positive edge.

The smaller margin is at m=1. This gives the stated interval
bounds. Any sequence violating one of them has a subsequence
approaching an edge, by the first comparison. At distances
much greater than 1/M the nonzero derivative of Re L controls
the sign. At bounded scaled distances the last expansion
applies with a strict gap thanks to ε. This also proves the
supremum estimates. The width between the two exclusions
bounds twice any symmetric tolerance.

## Checks fixed before scoring

Use the [critical law](../297-square/) and analytic time
integration in `edge.py`. Record `offsets.csv` with M, x,
input count, number wrong, the first wrong input, the least
signed margin outside the last pair where available, both
last responses, and the scaled quantities G for the pair.
A signed margin here is X−2/π on squares and 2/π−X otherwise.

1. At M=8,16,32,64,128 take x=0, ±1/8, ±1/6, ±1/4.
   Test **every** n from 1 through M². For M≥32 predict no
   errors except both last decisions wrong at x=1/6,1/4,−1/4.
   For smaller M predict success at alignment only, leaving
   the other signs as controls with all misses recorded.
2. For M=256,1024,4096 and both edge signs s test just the
   last pair at x=s/6+(s v−1)/M with v=0,.65,.69,.72.
   Predict from M≥1024 both right for 0 and .65, just the
   last nonsquare wrong at .69, and both wrong at .72.
   Require M G to be within .05 of 15/4−π√3 v+σπ²/144
   for both at M=4096. These finite rates are guesses.
3. At x=0 and 1/8 compare G with log M and with
   −log(2 sin(π/8)) respectively on the full sweeps.
   At M=128 predict the errors are smaller than 3 and .10
   respectively. The bounded correction at zero need not vanish.

Use standard Python. Compute δₖ without subtracting close
frequencies. Check independently in `check.py` with the
implicit δ equation iterated from zero at least twelve times
(the contraction is ≤1/M² on [0,1/2]), a different phase
origin and separate summation. Verify summaries and both
endpoint responses within 2 × 10⁻¹¹ in X units, and check
G after undoing its scaling to that tolerance. Require every
signed decision to clear zero by more than this tolerance.
Any unresolved comparison leaves the associated claim open.
Keep failed predictions and numerical disagreements. Use exact
fractions for the intended locations. The numerical tests assess
finite M. The asymptotic statements depend on the proof.
No pilot beyond the published comparisons in 297 informed
these tests.

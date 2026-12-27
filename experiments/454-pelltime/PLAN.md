# 454 · Which sequence needs the opposite arrow?

[451](../451-fibclock/) recognized Fibonacci numbers with
two looks at the same point. What happens if we ask about
the related sequences in [348](../348-golden/)?

Choose an integer h≥1. Start with 0 and 1 and repeatedly
take h times the last term plus its predecessor. Write Gⱼ
for term j, with G₀=0. For h=1 this gives Fibonacci. For h=2
it gives Pell, starting 0, 1, 2, 5, 12, 29, 70, 169.

## Predictions

Use the same radius-one rotating unknown as in 451. Write
L=√(n²+1), v=L−n and ‖z‖ for distance to the nearest integer.
Compare to an aligned standard arrow turning the other way
at two turns per scaled cycle. At times s/2 and 1/2 the
relative arrows have gone through sL and L clockwise turns.
Allow constant angular offsets b and d in the two readings.
Use the one rule

    x=‖sL+b‖,       y=‖L+d‖,       yes if x<c y.                (1)

We require the same s>0 and finite c>0 for every positive
integer n, with exact observations unless errors are stated.
Put D=h²+4, α=(√D−h)/2 and B=4 for h=1, B=min(h,4) otherwise.

* **Without offsets**, predict h=2 is the only list for which
  no time and multiplier work. For h=1 just s=α and 1−α can
  work, as in 451. For h≥3 predict that only s=α can work.
  At all those successful settings use c=(B+1)/√D.
* For **Pell with any offsets** predict d must be an integer
  and b a half integer with fractional part 1/2. Predict just
  two possible s, both attainable, shown below.

| Counterclockwise reference speed k | s | c |
| ---: | --- | --- |
| 6 | (2−√2)/2 | 1 |
| 2 | √2/2 | 4/3 |

To take the first look, start a known **one-turn** wave
against an aligned standard arrow at speed k and wait for
their first meeting. Their closing speed is 2(√2−1)+k.
The waiting time is the indicated s/2. As in 451 we need
the chosen reference, known rate standards, initial
alignment and both readings at the same point. These are
two simple ways to supply the timing. We claim no general
preference of a cloud for any h.

For k=6 the half turn lets us compare two brightnesses.
Let X,V denote the two relative arrows **before offsets**.
The yes condition is

    |1+X|² + |1+V|² < 4.                                      (2)

Indeed cos(2πx)=−cos(2πsL) and cos(2πy)=cos(2πL).
Thus x<y gives (2). The same brightness rule at k=2
corresponds to c=1 instead of 4/3.

## A gap and its two signs

For m nearest to nα put u=|nα−m| and K=|m²+h mn−n²|.
By [348's proof](../348-golden/PLAN.md#the-integer-gap-between-the-two-groups),

    K=1 on the list,       K≥B off the list,
    |K−√D n u|≤u².

The signed error Gⱼα−Gⱼ₋₁=(−1)^(j−1) αʲ by the recurrence.
Thus u/v tends to 2/√D along the terms on either parity,
since n v tends to 1/2. Off the list there are sequences
with K=B and either sign, on which u/v tends to 2B/√D.
For B=h start from (n,m)=(1,1) and for B=4 use (2,0).
At each step (n,m) becomes (hn+m,n). The error is multiplied
by −α and hence m becomes nearest. The absolute norm K is
unchanged.

### No offsets

If (1) recognizes the list then ‖sGⱼ‖ tends to zero. The
nearest integers must eventually follow the recurrence
since their recurrence errors are integers tending to zero.
Run them backwards to indices 1 and 2. They have the form
pGⱼ+qGⱼ₋₁ for integers p,q. Dividing through gives
s=p+qα. If q=0 the comparison eventually reads s v<c v
on every count. That cannot work. Along the two parities
of true terms the larger limiting ratio x/v is s+2|q|/√D.
It must be at most c.

For Q=|q|≥2 the recurrence on pairs modulo Q is a permutation,
so Gⱼ is divisible by Q infinitely often. Take n=Gⱼ/Q at
these indices. The distance of αn to the nearest integer
is at least 1/Q−αʲ/Q because consecutive terms are coprime.
These counts are eventually off the list. Yet x/v has upper
limit at most s+2/(Q√D), strictly below c.

So |q|=1. Using the K=B chain of the opposing sign gives

    s+2/√D ≤ c ≤ |s−2B/√D|,       so s ≤ (B−1)/√D.

For h=2 the bound is 1/√8, less than α=√2−1, the smallest
possible positive time factor. For h=3 the bound is 2/√13
and for h≥4 it is at most 3/√20. Both are below 1−α since
α≤(√13−3)/2 there. The h=1 case is in 451.

For sufficiency at s=α, use u−αv≤x≤u+αv. From
[348](../348-golden/PLAN.md#two-directions-and-a-sharp-multiplier),
√D u/v≤2√2 on the list, ≥2B−1/2 off it. For h≥3 we
have α√D=1+α²<1.1 and B≥3. Thus √D x/v is strictly
below B+1 on the list and strictly above B+1 off it.
For h=1 both allowed s satisfy s√D<1.4, and B=4 gives
the same separation.

## How a half turn rescues Pell

Take h=2 throughout this section. With arbitrary b,d the
[periodicity and small-step arguments of 451](../451-fibclock/PLAN.md#why-every-other-setting-fails)
still exclude rational s and require d integer. The nearest
integers mⱼ to sGⱼ+b now satisfy

    mⱼ₊₂−2mⱼ₊₁−mⱼ → −2b.

Hence 2b is integer. Integer b has already failed. Absorb
whole turns so b=1/2. Now 2mⱼ−1 are odd integers eventually
following the Pell recurrence. Running it backwards preserves
oddness, giving 2s=P+Qα with P,Q odd integers by the same
argument as above. On the Pell list consecutive terms have
opposite parity. Therefore P Gⱼ+Q Gⱼ₋₁+1 is even, and
the larger limiting value of x/v on the two branches is
s+|Q|/√8.

If |Q|≥3 again divide Gⱼ by |Q| when possible. The quotient
has the parity of Gⱼ. Thus P n+sign(Q)Gⱼ₋₁+1 is even
and these eventual outsiders have x/v with upper limit at
most s+1/(|Q|√8). This again forbids recognition.

Let |Q|=1. The half turn now effectively compares αn to
integers m with **n+m odd**. Write w for the nearest such
distance. Before adding the drift s v the distance in (1)
is w/2. On the Pell list w=u, since the preceding term
has the required parity. On every other count

    K=|(m+n)²−2n²| ≥ 7.

Indeed the signed expression is ±1 modulo eight. The only
smaller possible absolute value is one, which requires Pell
by 348. The argument applies to the nearest allowed m since
0≤m≤n. For n=1 take m=0 and for n≥2 use w≤1 and
0<αn<n−1. This is why the half turn matters. The earlier
outsiders at K=2 can never have this parity.

The value seven occurs by starting at (1,2) and iterating
the recurrence on pairs. It preserves the odd sum, and
eventually the second entry is nearest even without a parity
constraint. Both signs occur. Hence

    s+1/√8 ≤ c ≤ |s−7/√8|,       so s ≤ 3/√8.

Among positive s=(P±α)/2 with P odd, only the two tabulated
values remain. For sufficiency use

    w/(2v)−s ≤ x/v ≤ w/(2v)+s.

On Pell counts w/v≤1 by the earlier 2√2 bound. Otherwise
√8 n w≥K−w²≥6, so w/(2v)≥6/√8. These bounds strictly
separate the two classes for the indicated c at each speed.

At speed 2 with the unmodified lamp, predict **exactly
the even-index Pell terms** pass. On even indices the error
opposes the drift and x/v≤max(1/2,s)<1. On odd indices
the error adds to it. There is no fold since u/2+s v<1/2
for n≥2 and equality at n=1. With m<αn, the norm identity
gives √8 n u=1+u². Therefore x/v≥s+1/√8>1.

## Tests before scoring

These predictions come from the derivations and small
examples by hand. No pilot runs or input tables.

1. For n=1,…,65,536, h=1,2,3,4,5,8,13,32 and s=α,
   use zero offsets and c=(B+1)/√D. In order of h record
   `tests.csv` with fields

       h,wanted,yes,missed,extra,first_miss,first_extra

   Use counts of terms, positive reports, omitted terms and
   extra counts. Use zero for a missing first count. Predict
   no mistakes except h=2. There predict the first miss at
   **5** and first extra at **7**. Verify that x/v at five
   is greater than x/v at seven, so no multiplier can fix
   this particular clock.
2. For each Pell clock k=6 then 2 use the tabled c, b=1/2
   and d=0 over 1,…,65,536. At upper limits M=Gⱼ for
   j=6,…,13, then M=65,536 (j=0), record `controls.csv`
   in this order with fields

       k,j,M,wanted,yes,missed,extra,A,nA,T,nT,lamp_miss,lamp_extra,
       raw_miss,raw_extra,rounded_miss,rounded_extra

   Use one header line. The first four totals after M use
   the full rule. For each additional comparison give counts
   missed and extra. Use the brightness rule (2) for lamp,
   remove the half turn for raw, and change just s to .293
   or .707 respectively for rounded. Check each label of
   the lamp against the predicted list. Predict the raw
   rule misses 1 and accepts 3 at k=6, misses 2 and accepts
   4 at k=2. At k=6 the raw comparison ties at n=1 since
   s√2=√2−1=v. Predict rounding misses 985 and accepts
   500 at both speeds.

The smallest independent angular and timing errors that
permit a tie on the full rule through M are the minima of

    A=max(|x−c v|/(1+c), v−1/(2c)),      T=A/(2L).

As in [451](../451-fibclock/PLAN.md#accuracy-costs) the tie
segment is (ct,t), 0≤t≤1/(2c) here since c≥1. Its nearest
point has t=(x+v)/(1+c) clipped to that interval. Earlier
errors refer to independent errors on the two relative
readings, one error type at a time, with perfect rates.
Save both minima in units of 10⁻¹⁵ rounded down and the first
counts nA and nT attaining them.

Risk these forecasts at the eight recurrence endpoints.
At k=6 predict nT=M and nA=M on odd indices, Gⱼ₋₁ on even
indices. At k=2 predict both equal M on odd indices and
on even indices both from the K=7 chain starting at (1,2).
Specifically take H₂=1, H₃=4, Hⱼ₊₂=2Hⱼ₊₁+Hⱼ and predict
both equal Hⱼ. This branch has the opposing sign and the
smaller gap to the threshold.

The driver uses dyadic square root bounds, folded distances,
forward recurrences, the sum of raw distances for the lamp
and the formulas for A and T. The independent checker uses
the squared unwrapped displacement, integer-interval tests,
the integer norm for the term labels, the two cosine factors
of the sum of cosines for the lamp and projection onto the
tie segment. Use at least 80 bits for roots. Certify the
orders, decisions and displayed floors. Resolve ties
exactly or report them as unresolved. Keep all misses.
Disagreement leaves the affected claim open. Both programs
use standard Python. Verify all rows by default and give
extra reporting under `--details` in the checker.

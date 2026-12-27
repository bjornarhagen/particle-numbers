# 554 · How many bits does the causal camera need?

Keep [543's model](../543-causal/PLAN.md)
with 10⁷≤n≤N, a known N, and the full
continuous sensor allowance n^(−3/2).
The measured peaks before quantization
still define the permitted starting window.
Keep the accurate gates and local counter.
Quantize each measured peak once, including
the pilot, rounding to the nearest multiple
of 1/B, ties up. Send only the two selected
quantized heights. No extra channel error.

## Predictions

For **p=ceil(1.5 log₂N)+11**, B=2ᵖ, seek a
finite integer algorithm recovering the
label j, count n and selected index on every
allowed input. No real-arithmetic tests
after quantization. Bound counter size,
intermediate widths, work and constants.
Try to preserve the proof margins with all
rounding errors included.

For any selection and reader sending the
same type of message, predict a lower bound
**p>1.5 log₂N−12** when N≥2·10⁷. Keep the
wait list below, but let the camera choose
any wait in it. On every even count in the
upper half of this range use pure launches
at H=n/2 and exact center dampings. For a
fixed start and wait, both coordinates are
monotone with n. Bound the number of grid
cells visited by the pair, summing over
both starts and the geometric list. This
is a claim about uniform rounding of raw
heights in this model.

### Finite coordinates and tests

Put W=p+ceil(log₂ p)+10 and G=2ᵂ. For a
reported integer b representing b/B set

    t=(B−8b)/(B+8b).

Compute G-scaled sums S(x,σ) for
atanh (σ=1) and atan (σ=−1). Start at
r=floor(Gx), v=r. For l=0,…,p−1 add
floor[v/(2l+1)] and replace v by
floor(σv r²/G²). Form

    P=4[S(1/2,−1)+S(1/3,−1)],
    C=4S(t,1)+12S(1/3,1),
    Y=round[B(C/P−5/4)].

Y/B represents x(b)/π with
x(b)=−2 log[(b/B)/F]. In 543's tests
use Y/B for the normalized coordinate,
so r=mₕB/(Y′−Y) and similarly for pilot
and adjacent-gap estimates. Compare the
squares in all root tests. The first
threshold includes equality, using j=0
if none. In both angular cuts use

    (355/113) |rY/B+N′/2−I|

for candidate count N′ and index I. Keep
543's widths, strict cutoffs, two branches
and even-index rule. Search only labels
with uₕ²≤N and counts in [10⁷,N]. All
remaining comparisons are exact rational
ones, ties for nearest integers rounded up.

## Cases

Use n=10⁷,10⁷+1 and R uⱼ² for j=1,2,5,8,10,
in order. Take the least power of two N≥n.
For each use [543's five profiles and
four starting offsets](../543-causal/PLAN.md#cases).
Use its nominal peak formula with signs
σ,−σ,σ,−σ at 0,1,L,m+i respectively,
with σ=−1,1 and amplitude .99 n^(−3/2).
For each σ take shifts s=−1,0,1. For a
nominal height v prescribe the sensor report

    [floor(Bv)+1/2+s/8]/B.

Thus the three trials straddle an exact
quantizer tie. Verify feasibility of the
prescribed reports. Choose the start before
generating the last reading. Predict all
840 cases work, and every reversal of σ
at each threshold count changes j. Record
tests.csv in the order above with columns

    N,n,p,case,a,sign,shift,H,j,m,L,branch,i,b,far,decoded,count,index

Give the two sent integers and the three
decoded quantities. Check the three shifts
meet the specified tie behavior.

## Controls

For N=2^b with b=25,32,40,48,56,60,
use p_bad=floor(1.5 log₂N)−12. Search the
first 1,000 even counts n from 3N/4 for
which n,n+2,n+4 share the ideal wait
of 543 and all four rounded heights at
0,1,m,m+1, starting at the pure H=n/2.
Use the unrounded center gap to choose j
in this control. Predict success for each
N. Two choices cannot distinguish all
three counts. Predict the same three
counts are separated using the new
finite camera at p. Record six rows of
controls.csv with columns

    N,p_bad,n,j,m,b0,b1,bm,bnext,p,separate

Give heights in units of 2^(−p_bad).
Use separate for the number of distinct
p-bit messages, checking the decoded
values too. Flag unsuccessful searches.

## Verification

Use independent generation and true peak
checks with 539's arithmetic primitives.
Independently implement integer coordinates,
camera and reader. Check all margins and
every saved integer, replaying all rows by
default with extra output on --details.
Separate proof, sample outcomes and cost
estimates. Report missed predictions.

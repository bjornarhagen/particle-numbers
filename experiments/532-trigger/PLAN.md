# 532 · A false height before the trigger

Extend [529](../529-false/) to allow a single
arbitrary change to **any** reported maximum,
including one that controls peak selection.
Keep [515's camera](../515-stride/), R=5/2,
k=n/R, T=πR/2, F=exp(−T/2), the same smooth
wave, n≥10⁸ and continuous raw brightness
error at most n^(−3/2).

Each full swing is detected correctly with
the .04, .10, .04 gates. A fault may replace
one resulting maximum by any real number
before the camera uses it, or replace one
of the final stored reports after acquisition.
There is at most one such replacement total.
There are no missing, invented or reordered
swings. The counter and arithmetic are exact.

## Prediction

Recover m and n from **four** ordered heights
alone with these camera settings.

1. Wait for two consecutive reports strictly
   below F. Call the second return L.
2. At offsets 8, 9 and 10 from L, measure
   three heights. Choose the median b₀ at its
   actual return, taking the earliest matching
   return in a tie. Discard the other two.
3. Set m=floor(54√[π/(1−b₀/F)]). Take three
   more reports at offsets

       pᵢ(m)=i m+i(i−1)H/2,  i=1,2,3,  H=3000

   from the chosen median's return. Account
   for any returns since it when setting the
   first countdown.

Use only the four reports b₀ through b₃.
Do not send L, the median's index, m or
any extra information.

## Why it might work

Let j be the first low without the fault.
Seek j≤L≤j+3. At least two of the three
median inputs should have the right scale
even when the third is arbitrary. Predict

    19.98√k < m < 28.32√k.

Show the final swing finishes by time four.

Set xᵢ=−2 log(bᵢ/F) on positive inputs. For
any claimed later triple of honest heights,
put A=x₂−x₁, B=x₃−x₂. Seek B>A>0 and

    |H(2A−B)/(B−A)−m| < .1.

Compare the two adjacent average frequencies
with each other, using the .25 phase curvature
bound. This gives a check on m without b₀.

Test two possibilities.

* When b₀ is honest at scheduling, use [529's
  triangle rule](../529-false/PLAN.md#any-two-correct-positions-should-suffice).
  Replace 20 by 54 in the timer and 800π/s²
  by 5832π/s² in its extrapolation test.
  Keep the other constants. For a triangle
  containing all three later reports also
  require the adjacent check above.
* If a fault could already have affected the
  anchor b₀ before setting m, all three later
  reports must be reliable. Read m from the
  transmitted b₀ using the timer. Require
  the adjacent check, and require that all
  three later pairs at this m give the same
  n by [529's spacing and phase cuts](../529-false/PLAN.md#any-two-correct-positions-should-suffice).
  Skip extrapolation in this possibility.

Reject a possibility if a required operation
is undefined or a required test fails. Seek
agreement on m by sharing either the timer
or the full later triple. Seek agreement on
n by sharing a pair at the same m.

## Trials and controls

Use n=10⁸,10⁸+1,10¹⁰,10¹⁰+1. Use cases 0,
1 and 4 of [529](../529-false/PLAN.md#constructed-reports)
with sign −1 then +1. Through the clean
threshold and trigger use true peak heights
before any replacement. For each subsequent
genuine probe or saved height, use 529's
constructed report at its actual return J,
with sign unchanged for the probes and
alternating as in 529 for b₁,b₂,b₃.

Test the following faults. In the list a,b,c
are the three probe reports in order before
the replacement.

| Fault | Replacement |
| ---: | --- |
| 0 | None |
| 1 | 0 at j−1 |
| 2 | 1 at j |
| 3 | 1 at j+1 |
| 4 | 0 at j−2 |
| 5 | 0 for a |
| 6 | √(bc) for a |
| 7 | √(ab) for c |
| 8 | 1 for c |
| 9 | a for b |
| 10 | c for b |
| 11 through 14 | Replace stored positions 0 through 3 in turn, multiplying by exp(−π/(2k)) as in 529 |

Predict recovery in every row. For faults
6 and 7 predict that using 529's modified
extrapolation at the correct m on the last
two reports fails, with error exceeding
3/k in each case. The second possibility
above should still work.

Predict that three final heights starting
with this b₀ cannot suffice, even if only
post-acquisition faults are allowed. Reuse
529's splicing argument for the new anchor.
Show that triggering on a single low also
risks a nonpositive timer denominator with
the same median and a single early fault.

## Verification

Check the constants, index choices, formulas
and reports with guarded standard Python
and a separate arithmetic replay. Keep misses.
Label uncertified decisions open. Provide
default verification and a --details option.

In tests.csv give 360 rows in order n, case,
sign, fault. Use

    n,case,sign,fault,delay,probe,m,b0,b1,b2,b3,wait,answer

where delay=L−j and probe is the offset
8 through 10 selected at the timer. Round
transmitted heights down in units of 10⁻³⁰.
Use unrounded values for the reader. Give
the recovered wait and count last.

In controls.csv give four rows at even
n=10¹⁴,10¹⁶,10¹⁸,10²⁰ using

    n,anchor,cost0,cost1

for two pure launches at N=n,n+2. Write
A(N)=F exp[−11π/(2(N/R))]. Use A(n)
as the common b₀ and round it down in
units of 10⁻³⁰ for the table. Use the two
costs rounded up in units of 10⁻⁹ in order
of N,

    N^(3/2) (|A(n)−A(N)|+2A(N)/(N/R)²).

Predict each cost below one.

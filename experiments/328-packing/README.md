# 328 · Can one noisy reading always give the count?

**Yes.** Even if every sequence of coin tosses must work,
one reading can recover a count from 1 to N with a number of
bins proportional to N². The camera can read the count by
splitting alternate bits of a number. It needs no list of
possible reports.

As in [324](../324-bins/), each turn advances the ideal
reading by the same chosen fraction of a lap. The first coin
adds a quarter turn on heads, the second a sixteenth, the
third a sixty-fourth and so on. Tails add nothing. Divide the
circle into equal bins and report just the final bin, starting
at zero. The gaps in this error pattern make the result possible.

## How to set the camera

Take B=4^b bins and write M for the square root of B. For
b≥2 use this rule.

* At even b advance by 2M+1 bins per turn.
* At odd b advance by 2M+2 bins per turn.
* Read up to **five sixths of M, rounded down**.

For four bins use a step of two and read up to two.
Every count occupies at least M bins, so at most M counts
could fit. For N≥3 choose M as the smallest power of two
at least 6N/5. This gives fewer than 5.76 N² bins. The
[proof](PLAN.md#an-explicit-position-and-its-first-failure)
works for any such range. It closes the gap in the growth
rate for perfect accuracy left open in 324.

## Read bin 193 on a 256-bin camera

The step is 33, and the allowed counts are 1 through 13.
Here M=16. A report has a high and a low part, each four
bits long. Bin 193 has high part 12 and low part 1 since
193=16×12+1.

The error has the same two parts U and V. Each can be
0, 1, 4 or 5. The low part of the report comes from the
count plus V. It may have carried a 1 to the high part.
Try both carries c. Compute 12−2×1−c+10 modulo 16.
This cancels the count, leaving U+2(5−V). Now alternate
bits give U and 5−V, counting from the right.

| Carry | Result in four bits | U | 5−V | V | Count 1+16c−V |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 0100 | 4 | 0 | 5 | −4 |
| 1 | 0011 | 1 | 1 | 4 | 13 |

Only **13** fits. Check by adding the error 16×1+4 to
13×33. The result is 449, which wraps to bin 193.

Allow just one more count and bin 34 becomes ambiguous.
One turn plus error 1 gives 34. Fourteen turns plus
error 84 gives 546, also bin 34 after two laps.

For odd b the second bit from the right gives the parity
of the count. Remove that contribution and the last error
digit, then use the even rule on a smaller camera. The
[general decoder](PLAN.md#reading-without-a-list) takes
work proportional to the number of bits in a report.

## Could another position do better?

At even b consider steps that leave remainder 1 or M−1
when divided by M. Only our step and its reverse reach
the stated limit within this family. At odd b≥3 the
corresponding family comes from doubling those steps
at the previous depth. There are four winners there.
The [argument](PLAN.md#where-five-sixths-is-optimal)
uses a change of the highest error digit to force a tie
between two counts if the range grows any larger.

The [grid search](capacity.csv) checked all 1,398,100
integer steps across ten cameras. No step outside those
families tied or beat the winners for b≥2.

| Bins | Step used | Counts read perfectly | Best with an odd step |
| ---: | ---: | ---: | ---: |
| 4 | 2 | 2 | 1 |
| 16 | 9 | 3 | 3 |
| 64 | 18 | 6 | 5 |
| 256 | 33 | 13 | 13 |
| 1,024 | 66 | 26 | 21 |
| 4,096 | 129 | 53 | 53 |
| 16,384 | 258 | 106 | 85 |
| 65,536 | 513 | 213 | 213 |
| 262,144 | 1,026 | 426 | 341 |
| 1,048,576 | 2,049 | 853 | 853 |

We also checked every real step up to 4,096 bins with
the starting direction fixed at zero. Through 1,024 bins
we let both settings vary. In neither search could even
one more count fit, even if we ignored tails of probability
zero. The [boundary tests](PLAN.md#all-positions-and-a-free-starting-direction)
reduce these continuous choices to finite searches. The
general optimum outside the proven families remains open.

The grid maxima through 4,096 bins and the fixed-start
real maxima through 256 bins were known from 324. The
[decoder tests](decoder.csv) covered every bin of each
camera in the table, including unused bins. They also
covered 720 selected examples at larger depths up to
b=4,097. All 89 checks passed with no disagreements.

Run `python run.py 328` or
`python -B experiments/328-packing/check.py --details`.
The [driver](packing.py) tests gaps between counts and
splits bits. The [checker](check.py) uses occupied bins
for the real-position searches and reads errors one
base-four digit at a time.

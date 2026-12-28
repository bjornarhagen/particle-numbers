# 653 · Does evidence arrive before the regime switches?

Test a continuous stream of fresh
comparisons after [650](../650-evidence/).
Use no future pairs or past labels.
The project proposed testing the
parity average in [654](../654-pointer/)
alongside causal probability updates.
The two studies share fixed streams.

## Inputs

Use 64 seeds 653101 through 653164.
For each, start one path in A and
one in B. Pair them with the same
draws at every step. Use 512 steps
and hazards H=0,2,10,50 percent.
Use both laws below with q in
increasing order from −2 to 2.
Arm 0 is the original. Arm 1 is
held out from the design of the
fixed readers.

    arm     A                 B
     0      1 16  6 16 1      4  4 24  4 4
     1      2 12 12 12 2      3  8 18  8 3

For each arm, hazard and seed
restart random.Random(seed).
At every step including zero draw
randrange(100). If below H and past
step zero, flip both regimes before
generating the fresh pair. Draw
Y=4.31+randrange(8), s=randrange(3)−1
and randrange(40) for the inverse
cumulative distribution of q.
Set X=Y−s+q and d=Y−X=s−q.
Only d goes to the reader. Neither
time, seed, paired stream, switch,
regime nor s is available except
where explicitly specified.

## Readers

Use policies A and B from 650, with
+1 at d=0 under policy A. Where a
rule chooses A, use that policy,
otherwise B. Every choice uses the
history **before** updating with d.

0. Always B. This also represents
   an erased or blocked parity state.
1. Told the regime and law. Choose A
   in arm 0 regime A only.
2. Matched causal probability reader,
   told arm and H but no realized
   switches. Choose A in arm 0 with
   prior odds above 2. In arm 1 use B
   by pointwise comparison of rewards.
3. Probability reader assuming arm 0
   and H=2 regardless of the truth.
4. Same assuming H=10.
5. Same assuming H=0.
6. Exponential parity average m.
   Choose A if m>1/8.
7. Shifted score d+7/16+m/2 with
   ordinary cuts ±.5, as in 654.
8. Same shift using a signed average
   of d/3 instead of parity.
9. Same as 7 using the other path's
   parity state, deliberately supplied.
10. Same as 7 rounding the parity
    state after each update to 1/31.
11. Same with step 1/255.

For rules 2–5 start with equal odds.
Multiply by the likelihood ratio of
d under the assumed laws. Transfer
fraction H/100 of each posterior
mass to the other regime for the
next prior, using the assumed H.
Rules 6–11 start at zero. After
prediction update m to

    .95 m + .05 cos(πd)

or use d/3 in place of cosine for
rule 8. Round half ties toward +∞.
Shifted scores below −.5 report −1,
above .5 report +1, inside report
0. Count exact decision ties as misses.
Check whether the shift changes only
the answers for d=−1 and d=0 when
m>1/8. Record that condition as the
choice for rules 7–11.

## Outputs and failure tests

Score every prediction two ways.
Count actual hits. Also hold the
past state and current regime fixed,
sum correct weights over every
possible fresh s,q, with denominator
120 per step. Only the sampled
observation updates the reader.
Use this conditional score for the
predictions below. The realized past
is sampled. Treat paired seeds as
units and report disagreements with
actual hits.

In tests.csv write 6,144 integer
rows sorted by arm,H,seed,rule

    arm H seed rule cases onA onB hits expected

Combine the two complementary paths.
Count choices of A in true regimes
A and B separately (onA and onB).
expected is the weighted correct sum.
In controls.csv pool all 64 seeds and
write 480 rows in arm,H,age,rule order

    arm H age rule cases onA onB hits expected

Use age 0 before any switch, 1 at
a switch, 2 for 1–7 steps since,
3 for 8–31 and 4 for 32 or more.
Include empty groups as zeros. Age
is for evaluation only.

* Predict 7/12 for rule 0 in all
  groups with observations, including
  both arms at H=50. The matched
  probability rule must also give
  that at H=50. Arm 1 has no possible
  conditional gain even with labels
  of the regime supplied.
* In arm 0 expect rules 2,6,7 to
  beat 7/12 pooled at H=0,2. Expect
  7 to trail 6 there, beat the signed
  and crossed controls, then drop
  below 7/12 at H=50. Expect misses
  from trusting old evidence at the
  instant of a switch for H=2.
* Challenge the wrong hazard, H=10
  streams, held-out laws and both
  precision budgets. Report failures
  and any reversals. Compare the first
  16 seed pairs with 654 where possible.

Independently regenerate the streams
and check every saved integer. Use
different probability and pointer
updates, including exact arithmetic
for at least one implementation,
and independent fresh scoring.
No fitting to these paths.

# 645 · Can later echoes erase the answer?

[641](../641-echoes/) stopped its
simulations before the second echo.
Check the
entire train by bounding the total
forcing after that window. Try to
break the result before assuming
that the answer persists. This is
an analytic extension. Use no new
trajectory samples.

## Predictions and challenges

Use exactly the nominal geometry
d=D=T and preparation from 641.
Take all Y in [4,12] and all three
signs. For the original r²=1/32
try to prove a decision with ±.01
absolute score error **at every**
t≥2T+h, first for h≤1/16384,
then for h≤1/512 as a stretch goal.
If an estimate falls short, report
the failure separately from physical
counterexamples. Try the sharper
weighted identities

    q=b−2f,   a=2C²,
    a(b²−4f²)=−(q²)′−a q²,
    a(g²−f²)=−(q²)′/2.

Check them algebraically. Bound
the early motion against a harmonic
oscillator, then use a total energy
variation bound that does not drift
with time. Seek the late score limit
|s−Y/33| as h tends to zero. Justify
the order of limits. Try to disprove
the idea that the first margin of
1/8 lasts. At noise .123 expect
a possible error on the second echo
for Y=4, s=−1 despite a correct
first answer. Test gain changes
and look for the best limiting
worst margin, keeping the same cuts.

## Exact checks

Use two standard Python scripts
with independent arithmetic checks
and no imports from each other.
Use fractions and certified bounds
on elementary constants. These
checks audit explicit inequalities.
They cannot validate the mathematical
steps connecting those inequalities
without a separate proof.

In tests.csv take h≤1/N with
N=512,1024,2048,4096,8192,16384,32768.
One row per N, in that order.
Give upper bounds on the first
score error versus the ideal and
the maximum later absolute change.
Report a lower bound on the
remaining margin and whether it
strictly exceeds .01. Use columns

    N first later margin certified

In controls.csv vary the **intensity**
gain g over 0, 1/64, 1/32, 4/127,
1/24, 3/64 and 1/16 in this order.
For each, use completed echo counts
k=1,2,3,4,8,16,0 where 0 means
the infinite train. Report the
ideal effective gain in the score,
minimum signed margin for a correct
decision over all inputs, and
whether the margin strictly exceeds
.01 and .123 respectively. These
are small-h limits only. Columns

    numerator denominator k gain margin low high

Use integer 10⁻¹² units, rounding
upper bounds up, lower bounds down
and gains to nearest with ties to
even. Keep keys and Boolean flags
as integers without scaling. Check
every row and exact decisions before
rounding. State the analysis costs,
scope and limitations.

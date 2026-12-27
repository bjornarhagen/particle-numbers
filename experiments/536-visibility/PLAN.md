# 536 · How many returns remain at the .10 gate?

[533](../533-swings/) found that the camera
ran out of bright returns at n=10,000 and
10,001, but had enough at 121,393 and
121,394. Estimate the last possible failure
from this cause and try to locate it exactly.
Test the predicted transitions by integrating
the pure oscillator.

## Scope and predictions

Use the pure wave and detector of 533. Keep
R=5/2, k=n/R, q=1/√(k²−17/16), T=πR/2,
F=exp(−T/2), and ε=n^(−3/2). Assume a
correct local return counter. A failure
here means the requested final peak is
unavailable at the .10 gate. Recovery from
available heights remains a separate issue
at these small counts.

For each parity find the largest failing n
for each of these error models.

* Modes σ=−1,+1 use exactly 533's noise trace
  σ ε clip(f/.15,−1,1).
* Mode 0 allows any continuous additive
  brightness error within ±ε. Failure
  means some allowed trace fails.

In each mode allow any of the three selection
errors s=−1,0,1. With ℓ the index of the
first measured peak strictly below F, save
b at j=ℓ+2+s. Then the camera requests
another m=floor(30√[π/(1−b/F)]) returns.
Number the returns from 1.

Predict all six last failures lie between
60,000 and 99,999. Specifically predict
95,000 to 99,999 for even counts and
63,000 to 66,999 for odd. Predict s=−1
in every last failure and different last
counts at the two signs within each parity.
Test whether a prescribed sign trace also
attains each worst-case last count. Keep
disagreements.

## Estimate before integration

At offset d=j−n/2 beyond the marker, the
center damping estimate gives

    m ≈ 30√[2n/(R d)].

About βn returns remain after the marker,
where β=2 log(10)/(πR)−1/2. Thus expect
the boundary near 1800/(R d β²). The
smallest possible d looks like 1 for even
counts and 1.5 for odd. An early crossing
in the even case needs a negative error
at the center peak n/2. The next return
has the opposite error in 533, increasing
the wait. Changing n by two reverses the
sign for each trace.

To sharpen this, extend the [489 energy
argument](../489-order/PLAN.md#the-landmarks-of-a-pure-wave)
to n≥60,000. Write Pᵢ for the true maximum
at return i and Eᵢ=exp(−πqi/2). Try to prove

    |Pᵢ/Eᵢ − 1 − q²(9/4−11Eᵢ/16)| ≤ 30q³.                    (1)

Use the rotating angle of (Y,−Y′), where
Y=exp(t/4)f as a function of u=t/q.
The angle speed has a correction
q² exp(−qu/2)Y⁴/(Y²+Y′²). Average cos⁴u
in both the accumulated angle and the
decreasing energy. Bound all omissions.
If (1) fails, use a larger explicit bound
and retain any undecided counts.

Check that the .04 and .10 gates still
count successive returns up to the cutoff
despite continuous noise. Seek guaranteed
visibility through floor(.586n), and for
all requested peaks from n=100,000 even
and 67,000 odd. Then search down in steps
of two from these ceilings. In mode 0 try
the earliest allowed crossing and highest
allowed b with the lowest possible final
report. In the prescribed traces the error
at a bright peak i is σ(−1)ⁱ ε. Address
the floor and gate boundaries explicitly.

## Output and verification

Give controls.csv with six rows ordered
by parity 0,1 then mode −1,0,1. Use

    parity,mode,cap,last,first,j,m,missing

Give cap=100000 or 67000. Use last for
the largest failure and first for its ℓ.
For the witness give the number missing
j+m−v with v the last available return.
In mode 0 use the extreme choices above
with negative errors near the .10 cutoff.
Mark unresolved entries with −1 and
report the uncertainty in the guide.

In tests.csv use the sorted distinct counts
from the four prescribed-trace last failures
and each plus four. If unresolved, use the
largest certified failure in the predicted
range, or the lower edge of that range.
Run both σ and all three s at each count.
Use the same 14 columns, ordering within
a count, rounding and exhaustion codes as
in [533](../533-swings/PLAN.md#measurements).
Predict rows at these last failures match
the analytic visibility decision, that the
corresponding trials four counts later
succeed and that every completed row gives
the right count, index and selection error.

Use [533's two separate integrations](../533-swings/PLAN.md#numerical-checks)
from launch to time about 4.7. Check every
refined peak between 8 and 16 steps per π,
with change below .01ε and unchanged
discrete outputs. Compare analytic and
integrated waits, first lows and visible
return counts wherever certified. Include
the controls in the replay and verify the
analytic margins and all gate and timer
decisions used to establish the last failures
by two independent guarded calculations.
Keep all misses. Provide default verification
with additional output under --details.
Use the adjacent 533 scripts or their staged
aliases source533.py and replay533.py.

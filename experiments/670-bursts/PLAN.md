# 670 · Do bursts matter at the same average flip rate?

The project asked whether the
bit in [663](../663-coin/) can
gain above the fixed-rate cutoff
of 1/27 when flips come in bursts.
The rare-opening slope from
[665](../665-fluctuations/) suggests
that persistent mixtures might help.
No rate sensor or schedule enters
the reader.

## Fixed program and environments

Use 663's observation model,
full high and low actions and
blank initial bit. On even d set
true with probability p, otherwise
keep the old bit. Clear on every
odd d. The coins are fresh and
independent of the task. Predict
using the **previous** bit.

Start the law and the rate fair
and independent. Between queries
first flip the rate with probability
J=j/2048. Then flip the law with
the new rate H. Use independent
draws throughout. At J=0 take the
equal mixture of permanent rates.
At J=1/2 the rate is redrawn and
the law flips independently at
the average H. Compare the latter
to that exact fixed-rate model,
including startup.

    arm    Hslow  Hfast   in thousandths
     0       2     75
     1       0     75
     2       2    200
     3       5    150
     4      10    300
     5       0    500
     6       0      0
     7     500    500

Use j=0,1,16,128,256,512,1024 and
p=1/m for m=32,256,1024. In
tests.csv write 168 rows ordered
by arm,j,m

    arm j m num den first128 first4096

Record **gains over 7/12**.
Use the exact reduced stationary
fraction num/den. For each initial
prefix average use 10⁻¹⁵ units
rounded down, including negatives.
Use integer arithmetic, or prove
the same rounding via an enclosure.

## Test an analytic reduction

For every fixed randomized bit
update take (x,y,z,w) as in 663,
false to true on even and odd,
true to false on even and odd.
Before computing, conjecture the
stationary law-conditional bit
probabilities pooled over rate are
the same as at a constant H* with

    c = 1−2J, σ = 1−Hslow−Hfast, τ = Hfast−Hslow
    T = 1−(x+y+z+w)/2, D = −(x+z−y−w)/10
    k = cT + c²D²/(1−cT)
    1−2H* = σ + τ²k/(1−σk).

Investigate the domain and singular
cases including J=0, frozen bits,
reducibility and endpoint rates.
Try to prove that if any fixed
randomized parity bit helps then
the family above helps with a
sufficiently rare gate. Specifically
test H*<1/27 **in the limit p→0**
with x=p,y=z=0,w=1 as a necessary
and sufficient condition. Use
time-averaged probabilities and
independent initial reader state.

In controls.csv write 56 rows
ordered by arm,j

    arm j rareNum rareDen possible checked positive

Use the reduced H* from this limit
and indicate the strict inequality
by possible=1. For each row test
all 256 transition programs with
x,y,z,w independently drawn from
the grid 0,1/256,1/2,1. For the
frozen program use an initially
false bit. Check both conditional
probabilities against direct flow
balance. Count programs checked
and those with a strictly positive
gain using the true bit for high.

## Predictions

* At j=1 expect both rare gates
  to work on arm 0 in stationarity
  and 1/32 to fail. Expect no
  stationary improvement at the
  same mean with j=1024.
* Expect startup to erase at least
  one positive stationary gain
  over the first 128 decisions,
  and some positive gain to remain
  over 4096 decisions.
* Expect no stationary one-bit gain
  on any of [667](../667-switchboard/)'s
  three rate pairs. Seek the
  sharp critical J on arms 0,1.

Check every recorded field by a
separate implementation. Require
exact agreement. Report any
counterexamples, failed predictions
and limits on the class of readers.

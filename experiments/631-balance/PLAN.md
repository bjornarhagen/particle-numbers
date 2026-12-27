# 631 · Comparing an earlier pulse with a later one

Can a receiver itself compare a
new amplitude to an unfamiliar
earlier one? Extend the stationary
interaction regions of [570](../570-corridor/).
Use two real carriers v,w coupled
only to a real receiver C.

    D=1−C²,   □=∂tt−∂xx,
    □v=(g₁D−1−16v²)v,     □w=(−g₂D−1−16w²)w,
    □C=(D−g₁v²+g₂w²)C.

Use length 96, h=1/m and f(s)
equal to cos⁸(πs/2) on |s|≤1,
zero elsewhere. Fix

    g₁=c₁ f(x/h),     g₂=c₂ f(x/h−6).

Start C=1 at rest. Launch v,w as
A f(x/h−4−s) and B f(x/h−26−r)
with time derivatives equal to
their spatial derivatives. Allow
|s|,|r|≤1/4. Take A anywhere in
[.1,.2] and B=A+σ/40 for σ=±1.
No external switching or reset.

## Predictions

* With m=128 and independent c₁,c₂
  within 1% of one, expect a
  record in C over the whole
  second region through times
  [15,17]h, before w arrives.
  Expect sign(C²−1)=σ across
  x∈[11,13]h and times [31,32]h,
  robust to additive intensity error
  ≤3·10⁻⁸. Allow arbitrary normalized
  nonnegative averaging inside that
  window. Neither launch amplitude
  alone identifies the sign.
* Use the wave integral and the
  support of the moving pulses to
  bound the carrier tails, feedback
  and restoring force. Seek a bound

      |C²−1−Q(c₂ B²−c₁ A²)|
        ≤ Q ρ (|c₂|B²+|c₁|A²),
      Q=h² (∫f)(∫f²).

  Include launch, timing, detection,
  unequal gains and momentum costs.
  Separate engineered subtraction
  from any adaptation of coefficients.
* Challenge with blocked links, sign
  reversal, a weakened second mask,
  and equal heights. Predict equality
  suppresses the response relative
  to the earlier one but do not
  assume exact cancellation. Expect
  short pulses to lose the noise
  budget and wide pulses to weaken
  the remainder guarantee.

## Tables

For m=80,…,256, mismatch p=0,1,5
percent and σ=−1,+1 write 1062
integer rows to tests.csv

    m p sign radius12 minimum15 pass

Give ρ rounded up to 10⁻¹², then
the lower bound on σ(C²−1) over
the specified continuum of A,
positions, times and gains rounded
down to 10⁻¹⁵. Pass means this
last rounded value exceeds the
target noise.

In controls.csv write 54 rows

    mode A20 sign lo15 hi15

for m=128, modes 0,…,5 using
(c₁,c₂)=(1,1),(0,1),(1,0),
(1,−1),(1,1/4),(0,0) respectively,
A20=2,3,4 with A=A20/20 and
σ=−1,0,+1. Give outward bounds
on C²−1 at resolution 10⁻¹⁵.
Use exact rational bounds, replay
independently, and retain misses.
The finite checks complement a
separate continuum proof.

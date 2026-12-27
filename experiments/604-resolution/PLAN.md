# 604 · Exact identity at finite resolution

Can the quarter trip theorem of
[599](../599-fronts/) be badly
conditioned even with a bound on
launch energy? Use the same coupled
equations on the length 96 ring.
Observe the entire |C|² movie and
allow any smooth receiver preparation
with bounded free energy.

## Predictions

Divide the ring into n cells. Put
one smooth real bump of height 1/n
in each, with independent signs and
zero initial velocity. Use one shape
φ on [0,1] between zero and one,
flat to all orders at the ends,
with maximum one and integral 1/2.
For example smooth the indicator
of [1/4,3/4] with a nonnegative
unit mass smooth kernel supported
inside [−1/8,1/8].

* Expect 2^(n−1) inequivalent states
  of uniformly bounded energy, with
  identical energy, momentum, charge
  and arbitrary local intensity
  derivatives at launch. Seek an
  exponential subset uniformly
  separated in gradient norm even
  modulo the global symmetry.
* Predict that for fixed T the entire
  family has movie diameter O(n⁻²)
  uniformly over all those receivers.
  Seek explicit constants allowing
  T to grow logarithmically. Match
  the exponent with a short time
  example at blank C=1.
* For even n constrain successive
  disjoint pairs to opposite signs.
  Try to prove a stronger O(n⁻⁴)
  bound from their small primitive.
  Check boundary terms, nonlinear
  feedback and receiver gradients
  carefully, including receivers
  aligned with the cell pattern.
  Seek a matching lower bound for
  every inequivalent pair at time
  96/n with the blank probe.
* State the effect of bounded
  adversarial errors, the role of
  repetitions and the limitations
  for other noise and data norms.

## Exact finite tests

For m=2,…,13 set n=2m. Encode a
pair as (+,−) or (−,+) with one bit.
Fix the first bit zero and scan in
increasing binary order. Keep a word
if its distance in bits to each
previously accepted word and its
complement is at least m/4.
Record in tests.csv

    m,classes,kept,distance,primitive,adjacent

where classes=2^(m−1), distance is
the minimum over accepted distinct
words allowing complements, primitive
is the largest absolute running sum
of cell signs starting at the first,
and adjacent counts distinct cyclic
lists of adjacent sign products among
kept words. Check coverage, distance,
primitive one and adjacent=kept.

For k=0,…,6 take n=3072·2ᵏ and
then n=3072·2ᵏ+2. In each case
compare the two lower bounds for
cones with q full cells at the base.
Use mode 0 for q=2⌊n/3072⌋ on
all positive versus alternating.
Use mode 1 for q=2 at a differing
adjacent product. Set t=48q/n.
Seek a rigorous bound on the blank
receiver's intensity gap with
leading term t²/(4n²) and absolute
remainder at most 66t⁴/n². In
controls.csv save exact fractions
in that order, 28 rows with

    n,mode,q,time,leading,radius,scaled

where scaled is the lower endpoint
times n² for mode 0 and n⁴ for
mode 1. Expect positive lower
endpoints uniformly. Compare two
calculations of the free-wave
integrals and independently replay
the constant estimates. Use default
and --details checks. These tables
test bounds independently of the
continuous proof.

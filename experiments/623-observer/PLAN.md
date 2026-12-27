# 623 · Can a wave learn the orientation of its source?

Use [621](../621-offset/)'s coupled
equations for a real observer C and
complex source v. Set U=C², I=|v|².
Use a common schedule with interaction
potential g U I. Contact has g=1,
giving 621. Free flight has g=0.
The ring length is 96. All launches
here repeat every 6. Simulate one
period with k=π/3.

## Fresh task

A hidden orientation θ=±1 belongs
to the source. A fresh bit s=±1
arrives in

    v=A exp(i θ k x + iπ/7),   v_t=i s ω v,
    ω=√(1+k²+16A²).

Assume independent balanced θ,s.
By conjugation and a global rotation,
any θ-independent observer should
be unable to predict s above chance
even from the entire intensity movie.
There is no such obstruction if the
observer has acquired information
about θ. Distinguish s from the
direction of travel which depends on
both signs. Never train on s.

## Interaction before the test

Start C=1 at rest. For 1/8 time
expose it to a calibration source
with orientation r and a fixed
reference of known direction,

    v=[exp(i r k x)+exp(2 i k x+iα)/2]/4,
    v_t=0.

Release C and evolve it freely for
delay d. Keep C,C_t untouched.
Discard the first source. Start the
fresh task with g=1 at this fixed
time regardless of state. Read only
after the fresh encounter begins.
No tuning, measurement or feedback
between encounters. The reference
belongs to the preparation.

## Two fixed scores

Let l=1.5, a quarter of the period.
Read only the observer.

    D = U(l)−U(−l)
    M = mean_x U_t(x) [U(x+l)−U(x−l)]

The mean applies to the product.
Predict s by the sign of each score.
Count absolute values ≤10⁻⁹ as
undecided, including every trial.
Report both score gaps and misses.
M requires signed rates, spatial
comparisons and a mean. D only
requires two fixed readings.

### Predictions before trajectory tests

* For sufficiently short calibration
  and test times, with d in [.25,.5],
  expect M to read s for r=θ and
  −s for r=−θ, for any α. Use
  621's seventh derivative and a
  small standing pattern of frequency
  k or 3k acquired during calibration.
  For α=0 expect D to agree too.
* Challenge both sign predictions
  on the actual finite contacts
  at d=.25,.5 and test time .5.
  Expect correct signed magnitudes
  above 10⁻⁹, testing D here only at
  α=0. Attempt to break them with
  longer delays and observation times.
* Predict M independent of α by
  translation, and D fragile to α
  including a reversal or a strong
  offset at fixed sites. Any fresh
  global phase should be irrelevant.
* Predict zero D and M from fresh,
  reset or reference-free uniform
  observers. With a spatially constant
  reference the two source labels
  should still be confounded over
  balanced signs. With the test link
  blocked, expect M=0 even though
  D can have a large offset.

Measure energy cost of both sources,
work at each switch, reset costs,
reaction on both sources, changes
in C and a momentum consistency
check. Distinguish an externally
supplied directional reference and
fixed probes from internal adaptation.
Test transfer to a different amplitude.
Exclude claims of permanent storage.

## Frozen tables

In tests.csv use all 1008 rows
ordered by the following keys

    mode,r,theta,s,phase,delay4,amp100,time2

where mode=0, each sign is −1,1,
phase=0,1,3 for α=phase·π/3,
delay4=1,2,4,6,8,12,16 for d=delay4/4,
amp100=18,25 for A=amp100/100 and
time2=1,2,4 for test time time2/2.

In controls.csv use all 160 rows
in the same order, with r=θ,
phase=0,1, delay4=2,4, amp100=25
and time2=1,4. Use modes

1. unexposed, calibration g=0
2. reset C to 1 at rest after flight
3. omit the reference term
4. replace 2k by zero in the reference
5. test blocked, fresh g=0.

After the keys append

    D,M,train0,on1,off1,train1,stored,reset,
    probe0,on2,off2,probe1,observer,kick,transfer

Use mean energies per length.
Use zero potential at C²=1 and
|v|²=1/16 for uncoupled fields.
The training and probe columns are
source energies before and after.
Include signed work of each on/off
switch. Each observation time counts
as an alternative release. Stored is
free C energy before any reset.
Reset is signed energy change.
Observer is final free C energy.
Kick is RMS change in I from its
fresh uniform value. Transfer is
final C momentum −mean C_t C_x.
Round all observables in units 10⁻¹².
Evaluate decisions on full precision
and check them again after rounding.

Use NumPy, two resolutions each of
a spectral solver and an independent
finite-difference solver. Seek
agreement on observables to 10⁻⁷,
on M to 10⁻⁹, and identical fine
decisions. Check absolute energy
and momentum balance errors <10⁻⁷,
including formation of the calibration
record, removal of the first source
and the fresh encounter. Retain and
report any misses.

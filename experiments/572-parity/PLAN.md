# 572 · Can the receiver contribute its own sign?

Can waves compute parity directly? In [570](../570-corridor/)
the receiver C starts blank. Keep that
three-field evolution and both fixed
masks. Give C a third input τ=±1. Test
a single signed readout of C for σρτ
without any earlier readout or control.

## Two preparations

* Mode 0, uniform. Start C=iτ everywhere
  with C_t=0. The exact result is iτ
  times the real blank solution of 570.
  This supplies a simple phase factor.
* Mode 1, localized. Launch
  C=exp(iτ·.6 f(x+54−δ)), C_t=−C_x
  with 570's compact bump. At δ=0 the
  initial support of C−1 is [−62,−46],
  disjoint from both other disturbances.
  The free phase pulse travels right
  exactly. At t=32 its center reaches
  −22 while v is moving left. Read C
  on Y=[−30,−14] then. Keep periodic
  boundaries [−64,64), and monitor
  deviations at |x|≥56 from the exact
  free C and its velocity. Its free
  support stays inside the line.

With either preparation reversing τ
conjugates C and leaves u,v and |C|²
identical. With independent fair signs
no intensity-only rule can beat chance
on σρτ. Reversing both σ and ρ
conjugates u and leaves C unchanged.

## Signed linear readers

Use the ordinary inner product with
spacing 1/8. Let B be the analytic
free C on Y at 32 for τ=+1, δ=0.
Two readers have the following excluded
directions. Ignore zero directions.

1. Exclude Im B.
2. Also exclude Re B and the spatial
   derivative of Im B.

For each mode and reader use the two
calibration trials n=28, a=−4, amplitudes
.65,.72, σ=τ=+1, δ=0 and ρ=±1.
Project Im C perpendicular to the
excluded directions. Normalize each
projected profile. Set weights to the
normalized difference of these vectors,
matching minus opposite. For every trial
read a **single** inner product of those
weights with Im C on Y. Report +1
when nonnegative. There is no separate
reading of τ or multiplication by a
decoded sign. Record the signed value
divided by b² for comparison. Also
perturb the readout phase by ±1 degree,
using Im(exp(iφ)C) without changing the
weights. This requires a phase reference.

## Grid and predictions

For each mode run the 570 launches at
n=28,56, a=−4,4 and both amplitude pairs.
Set σ=+1 and vary ρ,τ independently.
This gives 64 nominal trials. In each
mode add four sign checks using n=28,
a=−4, amplitudes .65,.72 and σ=−1.
For the localized pulses add 16 trials
with δ=±1/8, n=28,56, a=−4, amplitudes
.65,.72, σ=+1 and all ρ,τ.

* Test conjugation identities to 10⁻⁷
  including velocities. On each of the
  44 pairs differing in τ, predict two
  indistinguishable intensity profiles.
  Any common sign guess has one correct
  answer in each pair.
* Exclude the entire calibration setting,
  including conjugate copies. Expect
  both signed readers above chance on
  the remaining 28 nominal trials per
  mode. Predict uniform reading signs
  unaffected by a one-degree error.
  Seek at least one localized error
  from phase or spatial offsets in
  reader 1. Predict fewer phase errors
  in reader 2. Report both totals.
* The extra spatial exclusion should
  cancel first-order input displacement
  in the free profile. It cannot cancel
  higher orders in general, or prevent
  displacement changing the interaction.
  No fitting to the displaced runs.

## Tables and verification

Save 88 rows per table, ordered by

    mode,den,a,signal,reference,sigma,rho,tau,shift

with shift δ in eighths and amplitudes
in hundredths. Append to tests.csv

    simple,extra,minus1,plus1,minus2,plus2

for the two nominal signed values and
perturbed values for each reader. In
controls.csv append

    blind,carrier,free1,free2,change,edge

for the maximum intensity difference of C
and maximum v state difference under τ
reversal on the sampled grid at 32, then
the two signed readings on the corresponding
analytic free C, the norm of C minus free
C on Y divided by b² and the maximum edge
residual in that trial. All signed readings
are divided by b². Round observables to
nearest units of 10⁻⁸.

Use the two methods and refinements of
570 with NumPy. Require answers at full
precision to agree, differences below
10⁻⁵ times max(1,absolute value), and
relative energy drift below 10⁻⁵.
Check edges relative to the analytic
free solution to 10⁻⁶ at integer times.
Keep any misses and investigate
near-threshold decisions.

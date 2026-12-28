# 654 · Can a pointer carry the evidence into a later decision?

The project proposed a damped
harmonic pointer with two impulse
potentials. Compare the mechanical
version of [653](../653-switching/)'s
parity average with arithmetic and
controls. Let the pointer affect
the measured velocity before an
external read. No branch testing
the pointer value in the decoder.

## Apparatus

Use [632](../632-contrast/) for a
fresh receiver C at rest at one on
each pair. X=Y−s+q and Y, intensities
δX,δY, δ=.01, contacts of length h
starting T=π/√2 apart. Released
pairs are P=2T apart. Define

    D=−C′/(2δh) at release,
    W=(1−C)/(√2 δh) a quarter P later.

Keep the pointer M between pairs,
starting at zero at rest. Fix a=.95,
λ=−log(a)/P and the free equation

    M″+2λ M′+(2+λ²)M=0.

At each release give both coordinates
the momentum kicks from minus the
gradient of the integrated potential

    2δh (C−1)(7/16+M/2).

Observe C velocity without disturbing
it, and apply the exact opposite
impulse immediately, with zero elapsed
time and no observation-dependent
control. Read the shifted D with
ordinary cuts ±.5. Ties count as
errors. A quarter P later use the
write impulse potential

    √2 (1−a) exp(3λP/4) M cos(π W).

Discard C after the write. Account
for timing, actuator and pointer
energy, read precision and resets.
Predict the ideal sequence at release

    M=m, M′=−λm,
    m_next=a m+(1−a)cos(π W).

Test the actual kick and free flows
against this recurrence.

## Matched streams

Use 653's paired streams. In each
pair A and B paths start in opposite
regimes, code 0 and 1, sharing every
integer quantile. Use random.Random
with seeds 653101 through 653116 for
512 steps each. For hazards 0,2,10,50
percent restart the streams. Every
step draw randrange(100), flip both
regimes before trials after step
zero if below hazard, then take
Y=4.31+randrange(8), s=randrange(3)−1.
Use randrange(40) inverse CDF with
increasing q=−2,…,2 and integer masses

    A    1 16  6 16 1
    B    4  4 24  4 4.

At each realized history, current
regime and current Y, integrate
correctness over every fresh s,q.
Only the sampled trial updates
the pointer, after all decisions.
These are conditional expectations
on sampled histories, not independent
replications or a population proof.

## Fixed controls and predictions

Use the same histories, current
levels, read time and ordinary cuts.
Compare exact sign of d=Y−X, the
best decision given regime and d,
the wave D alone, zero pointer
(write blocked or reset before
reading), the opposite path's
pointer, a linear W/3 write in
place of cosine, a supplied pointer
.2 under A and −.2 under B, the
arithmetic recurrence using (d,d)
for (D,W), and the actual cosine
device. Test ±.01 errors on the
shifted score with writes intact.

At h=1/64 expect a gain over 7/12
with no switching, smaller than
the advantage of knowing the law.
In the idealized arithmetic only
d=−1,0 should change when m>.125.
Expect the gain to depend on that
threshold being reached more than
twice as often under A as under B.
Expect a loss in the crossed run
and at 50% hazard. Challenge the
gain with 2% and 10% switching,
the linear control, larger h=1/8
and the .01 error. Check whether
the ordinary wave alone gives any
benefit, and how often a readout
differs from arithmetic.

## Outputs

In tests.csv write 112 rows ordered
by j=1,8 with h=j/64, y=100Y in
increasing order, d=−3 through 3.
Save the following columns

    j y d D W release launch on off outgoing

Here release is C energy alone.
Sum both preparations, both signed
switch-on and switch-off costs and
both departing source energies.

In controls.csv write 256 rows
ordered by j, hazard in percent,
seed and start (0 or 1). Use columns

    j hazard seed start base oracle direct blocked crossed linear
    known arithmetic pointer safe differ hits routeA routeB
    write heat final peak

base through safe are the weighted
correct counts in the order above
out of 512·120. differ is weighted
pointer versus arithmetic disagreement.
hits counts sampled correct decisions
out of 512. routeA and routeB count
times m>.125 in each actual regime.
Sum signed work of write impulses
and energy dissipated by damping.
Save final pointer energy after the
last full period. peak records the
largest absolute total net kinetic
energy change of one forward read
impulse on any sampled step.

Round continuous values to 10⁻¹²
units, keeping keys and counts as
integers. Use both 632 solvers at
two rates and independent pointer
implementations. Require agreement
and refinement below 10⁻⁷ on D,W
and 10⁻⁶ on recorded energies,
energy residuals below 10⁻⁸ and
matching counts. Preserve failed
predictions and report any fragile
decision or needed refinements.

# 570 · Can the fields do the handoff by travel alone?

[567](../567-relay/) uses global switches
and replaces the first field. We now test spatial separation.
Now keep **all three fields** alive,
with two disjoint interaction regions
and no clock, replacement, feedback or
change in the equations after launch.
This adds a third field and spatially
varying couplings to [04](../04-core/).

## Model

Use the 551 bump f(x)=cos¹⁶(πx/16)
inside |x|<8 and zero elsewhere. Put
g=2f(x) and h=2f(x+22). Define
U=1−|u|², D=1−|C|², S=|v|². Each field
obeys y_tt=y_xx plus the listed force

    u       (U−gS)u
    v       (gU+hD−1−16S)v
    C       (D−hS)C.

The first interaction has support
[−8,8], the second Y=[−30,−14].
The gap (−14,−8) has no interactions.
Use a periodic line [−64,64). The
conserved energy density has one half
the squared velocities and gradients
plus

    [(U−gS)²+(D−hS)²+(16−g²−h²)S²]/4 + S/2.

No direct term connects u and C.
Keep 567's initial pulses, v and C=1,
C_t=0. Use n=28,56, displacements
a/8 with a=−4,4, phase amplitude pairs
(.65,.72) and (.72,.65), and both
signs σ,ρ independently. Evolve to
36. On n=28, a=−4, (.65,.72) also
run every sign with g=0, with h=0,
and with v and v_t initially zero.

## Predictions

1. Since v starts in [1,17] and its
   equation is homogeneous in v, the
   earliest possible response of C
   anywhere is time 15. The first
   possible arrival of a disturbance of
   C at x=−22 is time 23. Any influence
   of ρ must also come from [1,17], via
   v. Wraparound to Y needs at least
   128−47=81 units. Test the early
   limits on the grid to 10⁻⁶ in the
   scaled fields. These bounds use
   propagation speed one in the PDE.
   The numerical scheme is not assumed
   to preserve exact compact support.
2. Flip only ρ. Let W=v/b, b=1/n, and
   I=(1−|C|²)/b². Use norm squared equal
   to sum of squares times 1/8. At time
   20 predict distance above .001 in W
   on the open gap. At 30 and 36 predict
   distance above .001 in I over Y.
   Report all misses. Reversing both
   signs should leave v and C unchanged
   and conjugate u, including velocities.
3. For a less timing-sensitive reading
   accumulate I² on Y over the whole
   observation window. Sum squared
   samples with spatial weight 1/8 and
   composite trapezoid in time at 1/4
   spacing. Let R be the fraction on
   the left half x<−22, splitting the
   central site equally. This needs
   no instantaneous trigger or known
   b, but does need a window and two
   accumulators. Compare time spacing
   1/8 as a quadrature control. Use
   R from the 1/4 spacing to calibrate
   on n=28, a=−4, (.65,.72), σ=+1,
   selecting the nearer of the two
   reference fractions, ties to +1.
   Predict better than chance on the
   remaining 28 launches excluding
   calibration and its sign copies.
4. With g=0, predict nonzero C response
   independent of signs. With h=0 or
   v absent, predict no C response.
   Test to 10⁻⁷ for sign leakage.

## Tables

Use keys

    mode,den,a,signal,reference,sigma,rho,t

in ascending order. Amplitudes in
hundredths. Mode 0 for main, 1,2,3
for g=0, h=0 and v absent. Save all
44 launches at t=15,20,23,26,30,33,36
in tests.csv (308 rows), appending

    gap,source,receiver,center,distance,drive

for paired W distance in the open gap,
norms of W on the first and second
interaction supports respectively,
I at −22, paired I distance on Y and
norm of h|W|² on Y.

In controls.csv use the same keys
excluding t, appending in 44 rows

    total,R,finer,answer,early,early_center

for the 1/4 time integral on Y, left
fractions for both time spacings, the
calibrated sign for main (0 for controls)
and maximum absolute I anywhere through
t=15 and at −22 through t=23 at the
1/8 sample times. Use fractions zero
for the two physically blank controls.
Round observables to nearest in units
of 10⁻⁸. Check decisions on unrounded
values.

Use NumPy, Fourier splitting and a
separate scaled finite-difference replay
at two resolutions each. Check relative
energy drift below 10⁻⁵, edges at
|x|≥56 below 10⁻⁷, agreement within
10⁻⁵ times max(1,absolute value), and
identical decisions. Preserve misses.

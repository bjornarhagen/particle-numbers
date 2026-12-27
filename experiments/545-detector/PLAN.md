# 545 · Can one wave record another and leave the fringes intact?

Use the two fields of [04](../04-core/) on
two separate unit rings A and B. Suppress
damping and keep one turn on each ring.
Write the fields at angle s as u exp(is)
and v exp(is), with u,v complex functions
of time. This is an invariant sector of
the continuum equations. There is no
spatial discretization.

    u″ = −(|u|² + g|v|²)u
    v″ = −(2 − g + g|u|² + 16|v|²)v

The first is the signal, the second the
detector. Each ring has its own detector
component. Only fields on the same ring
interact. Take u=a, u′=ia and v=b,
v′=i b √(2+16b²) at launch. Neither
velocity depends on g or the other wave.
Apply g during 0≤t<8, then turn g off.
Observe at t=8+d for d=0,2,6,12. This
models separation by ceasing interaction.
There are no traveling packets here.

## Signal

For the interference runs use a=1 on
both arms. Scan φ=jπ/8 for 0≤j<16 after
interaction. Combine the signal fields
at a fixed site by measuring

    I± = |u_A ± exp(iφ) u_B|²/2.

These are squared classical amplitudes,
with I+ + I− = |u_A|² + |u_B|². Use the
complex coefficient C=2 conj(u_A) u_B /
(I+ + I−). The normalized difference
is Re(C exp(iφ)) and the visibility of
I+ over continuous φ is |C|. Independently
recover both components from the scan.
Test both outputs without conditioning on
any signal result. Save the brightness sum
and the distance of u_A and u_B from free
rotation, √[(|u_A−exp(it)|²+|u_B−exp(it)|²)/2].

## Detector

For calibration only, compare the two
equally likely launches (1,0) and (0,1)
in the signal arms. Also compare (√2,0)
and (0,√2) to preserve the two-arm launch's
initial total signal intensity and charge.
This second comparison changes the energy.
Neither comparison assigns a hidden path
to the both-open wave.

At observation use the two real components
of v on each ring. Record the Euclidean
distance L between the two calibration
vectors in four dimensions. For independent
Gaussian errors of standard deviation .04
on each real reading calculate

    D = 2 P(correct) − 1 = erf(L/(.08√2)).

This is a readout model for the detector
only. Also report if a bounded error of
Euclidean norm at most .04 can be tolerated
with certainty, i.e. L>.08. Reading has
no effect on the field evolution. For the
both-open signal measure |v_A−v_B| directly.

## Predictions

Use g in increasing order, starting with
0,1/64,1/32,1/16 then j/8 for 1≤j≤16.
Within each g use increasing d.

* **Matched seeds**, b_A=b_B=.35. Predict
  exact V=1 and identical detectors for
  every both-open launch. For each of the
  two calibration types predict some
  0<D<.9 and some D>.99. Predict a single
  g with both D>.99, L>.08 and signal
  distance >.1 at d=0 and d=12. If no
  such g exists report the failure. This
  is a test of coexistence of readable
  classical records and signal disturbance
  with full visibility in different launches.
* **Swapped seeds**, choose (.10,.60) or
  (.60,.10) with equal weight independent
  of φ. The initial choice is readable
  from the conserved Im(conj(v)v′) on
  arm A. Treat this as a separate exact
  label, including in the calibration
  readout. Compare the mixed fringe with
  both conditional fringes. Predict a
  mixed visibility below .15 at some g,d
  while each group has visibility above
  .9 in the same run. Sorting on a record
  already present at launch is a classical
  control for an apparent eraser effect.
  Predict that sorting on an independent
  fair coin will leave the mixed fringe
  unchanged. Keep every trial and verify
  that adding the groups restores the
  unsorted intensities at every phase.
* **Silent detectors**, b_A=b_B=0. Predict
  zero detector response and no signal
  disturbance for every g,d. With g=0 all
  three preparations must have zero path
  response and full visibility.

## Output and checks

Write 80 matched rows in tests.csv. In
controls.csv use 80 swapped rows followed
by 80 silent rows. The columns are

    mode,g64,d,total,shift,delta,block_L,block_D,block_safe,
    route_L,route_D,route_safe,cos,sin,selected,mixed

Use mode 0,1,2 for matched, swapped and
silent. Use g64=64g and safe=1 for L>.08
or 0 otherwise. Round the other values
except d to nearest in units of 10⁻⁶.
Use total for the signal brightness sum,
shift for signal distance, delta for the
both-open detector difference, and cos,sin
for Re C, Im C in the listed seed order.
Use selected for visibility at that seed
order and mixed for unconditional visibility.
Use unrounded quantities in the predictions.

Check both charges and the energy per unit
length on each trajectory. Omit the constant
1/4 and write

    E_g = (|u′|²+|v′|²)/2 + |u|⁴/4
          + |v|² + 4|v|⁴ + g(|u|²−1)|v|²/2.

Include the last term as switch-on work
and subtract its value at time 8 as
switch-off work. Use two independent time
integrators in standard Python with
refinement of both. Seek changes below
2·10⁻⁷ in all reported quantities, errors
in the charges and work balance below
2·10⁻⁷ at observations, and agreement
within one unit in the rounded columns.
Check that the predicted symmetries, port
sums and fringe fits hold within 10⁻⁹.

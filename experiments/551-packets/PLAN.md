# 551 · Can a moving detector carry a record away?

Let a signal u moving right meet a detector
v moving left. In [545](../545-detector/)
we switched the interaction off. Here the
main runs keep it on. Use [04's](../04-core/)
equations in one spatial dimension with
zero damping and g=2,

    u_tt = u_xx + (1−|u|²−g|v|²)u,
    v_tt = v_xx + (g(1−|u|²)−1−16|v|²)v.

Use a periodic interval [−48,48) up to time
20. The initial disturbance lies in [−17,17].
Even at speed one a front can reach only
|x|=37 in the continuum.

## Launch

Use f(z)=cos¹⁶(πz/16) for |z|<8 and
zero elsewhere. Put z=x+9 and w=x−9.
Test three possible signal launches.

* Empty reference. Take u=1, u_t=0.
* Phase. Take u=exp(i .7 f(z)), u_t=−u_x.
  Without a probe this is the exact traveler
  of [56](../56-interference/), with z
  replaced by z−t. Also test the conjugate
  launch, reversing both imaginary parts.
* Amplitude. Take u=1+.15 f(z) cos(2z),
  u_t=.15[−(2/√6) f′(z) cos(2z)
  + √6 f(z) sin(2z)]. This approximates a
  right-moving packet in the linearized
  massive mode. Use the nonlinear equations
  throughout.

Take the detector

    v = b f(w) exp(−2iw),
    v_t = b [(2/√5) f′(w)−i√5 f(w)] exp(−2iw)

with b=1/16,1/32,1/64. The carrier's
linear group velocity is −2/√5. No path
label, phase noise or measurement rule
is added to the equations.

## Observables

At t=10,18,20 sample the complex fields
every 1/8 on the common grid starting at
−48. A squared norm is the sum of squared
lengths divided by eight. Use L for the
restriction x≤−2 and R for x≥2. Use the
same probe in a signal run and its empty
reference. Write U=u−u_empty and define
U₀ from runs without a probe.

* Detector record M=‖v−v_empty‖_L. This
  distinguishes the two prepared launches
  with bounded total error smaller than
  M/2 on the local field. It requires phase
  references and access to the sampled
  profile or a calibrated projection.
* Signal change H=‖U−U₀‖_R. Subtracting
  the driven empty reference removes a
  signal that the probe itself generates.
* Localization fractions ‖U‖²_R/‖U‖² and
  ‖v‖²_L/‖v‖². Overlap O is the inner
  product of |U|² and |v|² divided by the
  product of the two squared norms.
* Residual interaction F=g‖(1−|u|²)v‖/‖v‖
  in the actual detector equation. Include
  the detector's own influence on u.

## Predictions and attempts to break them

1. For each signal at t=18 and 20 predict
   more than .75 of U on the right, more
   than .9 of v on the left and O below
   one tenth its value at 10. Use the
   squared fractions above. Report F
   even if the packets appear separated.
2. At both late times predict M>10⁻⁹
   and H>10⁻⁸ in every main case. On
   halving b from 1/32 to 1/64 predict
   that M falls by a factor in (7,9)
   for phase and (1.8,2.2) for amplitude.
   Predict a factor in (3.5,4.5) for H
   for both signals.
3. Compare positive and negative phase
   directly at b=1/16. Predict identical
   v and conjugate u. With g=0 predict
   zero record and zero change for phase
   and amplitude at b=1/16. Seek errors
   under 10⁻⁹. Compare the no-probe phase
   traveler with its exact solution.
4. As a control turn off g at time 16,
   after the encounter. At 18 and 20
   predict the local record still exceeds
   half its value in the unswitched run.
   Use b=1/16,1/64 for both signals.

### Why the powers might differ

The signal is even and the probe odd
under b↦−b. The signal first changes at
order b². Write u=u₀+b²A+… and v=bV+….
The linear equation for V sees |u₀|².
For the pure phase launch this equals
one everywhere, exactly as for the empty
launch. A record in v must then wait
until at least order b³. For an amplitude
signal it could start at order b.

In one independent test of this argument
evolve the coefficient equations for
phase and empty using the exact u₀,

    V_tt = V_xx−V,
    A_tt = A_xx−2 Re(conj(u₀) A)u₀−g |V|²u₀,
    W_tt = W_xx−W−2g [Re(conj(u₀) A)−Re(A_empty)]V.

Use the unit detector launch for V and
zero initial data and velocities for A
and W. Here W is the *difference* of
the cubic detector coefficients. The
detector self-force cancels. At b=1/64
and both late times predict a relative
profile error below .15 in L comparing
(v−v_empty)/b³ with W. Divide by ‖W‖_L.

## Output

Save tests.csv in kind 0 (phase), 1
(amplitude) order, then denominator
16,32,64 and time 10,18,20 for 18 rows.
Save controls.csv in this order.

* Kind 2 compares phase against conjugate
  phase at 16, using the positive phase
  run for all columns except its record.
  Use all three times.
* g=0, kinds 0 and 1, denominator 16,
  all three times.
* Switch at time 16, kinds 0 then 1,
  denominator 16 then 64, times 18,20.

These 17 rows share the columns

    kind,g,stop,den,t,record,scaled,push,right,left,overlap,force

Give the original g and stop=0 when
unchanged. Round M to 10⁻¹¹. Round
scaled=M/bᵖ, push=H/b², right, left,
overlap and force to 10⁻⁷, using p=1
for amplitude and 3 otherwise. Store
integers in the indicated units.

## Numerical checks

Use two independent NumPy solvers, one
Fourier and one finite difference, with
at least two space and time resolutions
each. Check the full complex fields and
the total kinetic, gradient and [potential
energy](../04-core/README.md#model-and-controls).
At the switch allow the exact change
g(1−|u|²)|v|²/2 per unit length. Seek
relative energy drift below 10⁻⁵ for
nonzero-energy runs, disturbance below
10⁻⁷ at |x|≥40 and no-probe phase field
error below 10⁻⁶ at sampled times on
the fine grids. Seek refinement changes
and agreement between solvers within
10⁻⁷ + .005 times the magnitude for
the unrounded reported quantities, using
10⁻¹⁰ instead of 10⁻⁷ for raw M. Use the
fine runs to assess predictions. Keep
missed predictions in the report.

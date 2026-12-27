# 590 · Can a wave meet its own signal after two transfers?

Test the sequence A → B → C → A.
There is a trap in a reciprocal loop.
The original wave can reach the final
coupling directly and affect itself
there. Use a change to the **middle**
coupling and a finite-speed argument
to separate the first full return.

## Model

Take three real fields u,B,C with
the receiver potential of [587](../587-cascade/).
This isolates that part of the model,
with no traveling v. Write U_i=1−y_i².
Add three fixed reciprocal interactions.

    V = Σ U_i²/4 − (g U_u U_B + h U_B U_C + r U_C U_u)/2
    g = .75 f(2x)
    h = m .75 f(2(x+16))
    r = .75 f(2(x+32))

Use the 570 bump f with support radius
8. Each mask has radius 4. Set m to
0, +1 or −1 before launch. Integrate
y_tt=y_xx−∂V/∂y on [−96,96) through
t=80. No switch or injection.

Start B,C at 1, at rest. Let F=f(2x).
Launch only u with a left-moving
packet, using [551's](../551-packets/)
linearized mass and group velocity.

    u   = 1 + a F cos(2x)
    u_t = a [(2/√6) F′ cos(2x) − √6 F sin(2x)].

Use a=amp/100. Observe Z=(u−1)/a
and Z_t at x=−32. Use amp=0 for a
separate linear calculation of the
derivative at zero amplitude. There
the three displacements z obey

    z_i,tt = z_i,xx − 2z_i + 2 Σ mask_ij z_j.

Use initial Z,Z_t given by the two
profiles above and zero others.

## Predictions and causal gate

* Mode 0 uses both outer masks g,r,
  all three m and amp=−12,−6,0,6,12.
  Modes 1 and 2 respectively block g
  and r, use amp=12 and m=0,1. Mode 3
  blocks both, with amp=12 and m=0.
  This gives 20 launches.
* Within each outer-mask setting,
  compare m≠0 to m=0 with the same
  input. The first possible difference
  at x=−32 is t=28. Until 44 any
  such difference must involve
  u → B → C → u. From x=−4 the
  direct route through B reaches the
  nearest edge of h at t=8. An echo
  through B back to g reaches the
  reader no earlier than 8+8+28=44.
  A reverse launch of C at r needs
  24+8+12=44 at least to reach h
  and return to the reader. The
  ordinary u pulse can arrive earlier
  independently of h.
* Use the maximum |ΔZ| on the 1/8
  time mesh over [0,28], (28,44)
  and [44,80]. Expect <10⁻⁶ on the
  first interval. Predict >10⁻⁴ on
  the second in mode 0 for all m≠0,
  <10⁻⁶ in modes 1 and 2. In those
  two blocked modes predict a later
  out-and-back response above 10⁻⁵.
  Compare mode 1,m=0 with mode 3 to
  see if the local return alone can
  change u by >10⁻⁴ on (28,44).
* In the linear model expect ΔZ to
  be odd in m over the first return.
  Before 44 an h-dependent signal to
  the reader must change from B to C
  at the middle region, an odd number
  of conversions there. Test cancellation
  of ΔZ(+1)+ΔZ(−1) to 10⁻⁶. Seek a
  later failure. For finite amplitude
  average the normalized signals from
  ±a to cancel the first correction.
  Predict decreasing maximum error
  from the linear ΔZ as |a| halves
  on the first return interval.

## Tables and checks

Keys in ascending order

    mode amp m

In tests.csv append t8,Z,velocity,
where t8=8t at integer times through
80 and every 1/8 through [28,44].
In controls.csv append

    before first later time8 peak energy impulse

for the three maxima, earliest t8
and signed ΔZ at the largest |ΔZ|
on (28,44), relative energy drift
and maximum absolute momentum balance
residual at integer times. Use zeros
for absent differences including the
peak time in m=0 runs. Round real
values to 10⁻¹⁰. Treat the peak time
as descriptive, compare it between
methods only for first returns
larger than 10⁻⁶.

Use 587's two solver families and
the same verification criteria. Use
linearized energy and momentum for
amp=0. Include all three mask forces
in the momentum balance via Simpson
integration at 1/8. Aim for relative
energy drift and absolute momentum
error below 10⁻⁵, edge deviations
below 10⁻⁷ at |x|≥86 and table
agreement within 10⁻⁵ times max(1,
absolute value). Retain misses.

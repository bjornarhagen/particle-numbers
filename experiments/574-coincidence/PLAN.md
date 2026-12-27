# 574 · A common zero after changing the first pulse

[571](../571-joint/) brought the energy
and momentum roots close without an
observed reversal. In an exploratory
follow-up keep b=44/384=11/96, the
original single moving probe, zero
shift and second pulse amplitude β=.66.
Change the first amplitude α, the same
on both sign products. Use σ=1, ρ=±1.

In the first Fourier resolution the
estimated difference q_A−q_B was .012882,
.002008 and −.009572 at α=.71,.73,.75
respectively. The pilot varied the 73
in 571's launch. At b=1/30 the pilot
with α=.75,.80,…,1 gave no such reversal.
This motivated the following rectangle.
The new test refines a selected case.

## Predictions

Use the same A=E/|Q| and B=P/|Q|
as [566](../566-invariants/). Compare

    G(q,α)=(A₊−A₋, B₊−B₋)

on [14,16] × [.705,.765]. The two
launches use identical parameters
including the release time q, except
for the sign of the second pulse.

* Predict a boundary winding of +1
  counterclockwise in (q,α), with
  Euclidean clearance above .0004.
  Locally the A difference is expected
  to decrease in q and the B difference
  to increase. With the A root moving
  earlier relative to B as α rises,
  this suggests positive orientation.
* Predict an interior root with α between
  .73 and .75. Seek one **directly**
  simulated common q,α pair with
  distance below 10⁻⁸ on both fine
  methods. A zero would match all three
  integral readings including Q. Compare
  complete detector states there too.
  Predict their distance exceeds .001,
  using [565's](../565-release/) scaled
  detector norm at release.
* Give the sufficient assumptions for a
  winding proof about the continuous
  equations. Separate the unverified
  assumptions on the amplitude edges
  from the analytical curvature argument
  in q. Test for discretization errors.
  Keep missed predictions.

## Winding and root search

Use [571's grid sizes, initial rates
and independent methods](../571-joint/).
From 14 onward use 512 steps per time
unit. Measure 25 traces at spacing
.0025 in α. Read the conserved quantities
at release under continued coupling.
These would be unchanged by reading
at time 16 after the common release.

Join successive measured boundary points
in order. Round A,B separately at 10⁻¹⁰
before subtracting, then check winding
and clearance including the segment
interiors. Compare every other and
every fourth boundary sample too.

Start the direct search near the smallest
joint distance on the sampled traces.
Take at most eight local Newton or secant
steps in q and α. Use the exchange rates
for the Fourier time derivative and a
finite difference for the amplitude.
Use independent finite differences in
the replay. Keep candidates in the box
and report failures or singular estimates.
Do not use interpolation for the final
reading. Use one fractional time step
as needed. Round q and α to 10⁻¹² before
the final direct simulation. Test this
same pair on the independent method.

## Tables

In tests.csv use fields

    stage,alpha,q,Aplus,Bplus,Aminus,Bminus,distance,detector

Give 25 rows in order, stage 0, using
the closest native sample on each trace,
earlier on ties. Then give one stage 1
row from the direct search using the
fine Fourier method, retaining its best
pair even on a miss. Give the four
readings, ‖G‖ and the detector distance
at that point. Use zero as a placeholder
for detector at stage 0 only. Round all
quantities after stage at 10⁻¹².

In controls.csv give the 2096 boundary
points starting at (14,.705) in
counterclockwise order. Use fields

    alpha,q,Aplus,Bplus,Aminus,Bminus

Use the same scaling for α,q and
10⁻¹⁰ for the observables.

Verify winding agreement, release and
amplitude estimates within 10⁻⁵, and
observables to 10⁻⁶ at common nodes or
the same direct pair. Check relative
drift below 10⁻⁵ in charge and total
energy, and edge errors below 10⁻⁷
at |x|≥40. Replay all rows with NumPy
by default, providing extra diagnostics
under --details.

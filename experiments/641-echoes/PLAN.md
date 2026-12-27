# 641 · Can a fixed reflection supply the delayed copy?

The preliminary proposal used a
fresh copy of the second intensity
divided by 32. For this audit we proposed two
massless strings and a static change
of impedance. This changes the model
of [632](../632-contrast/). It tests
a physical delay and power split,
without assuming a sensor that can
read the input amplitude.

## Inputs and fixed apparatus

Keep 632's real receiver C, initially
one at rest. Couple each endpoint b
to C by the potential C²b². Each
proximal string has density and
tension one. At x=0 write b=f+g
with incoming f(t+x), outgoing
g(t−x). Thus

    C″=(1−C²−2Σ b²)C,
    b′=2f′−2C²b.

The first string is uniform. At
distance D/2 on the second string
change density and tension to
(1−r)/(1+r) with r=1/√32.
No incoming waves from infinity
after the two initial pulses.
In energy-normalized units at the
step, compensate the second launch
by 1/√(1−r²) so that the transmitted
wave has the desired amplitude.
The outgoing g₂ generates all later
echoes at delay D. Take

    f₁=√(.01X) p(t/h)/2,
    f₂=√(.01Y) p((t−d)/h)/2 + r g₂(t−D)

with g₂(t)=0 at negative times,
p(u)=√(8/3) sin²(πu) on [0,1]
and zero elsewhere. Here d and D
come from initial placement and
geometry. No tuning, external
switch or intermediate readout.
Check launch placement lies on
the correct side of the step even
in the timing controls.

## Predictions before simulation

At t=d+D+h+τ read

    E=C′²/2+(1−C²)²/4,   R=√(E/(2h²δ²)),    δ=.01.

Use the proposed lower and upper
cuts .5 and 1. Below .5 read 0,
above 1 read −1, otherwise +1.
Count exact ties as errors. This
is a timed observation with links
still active. Check whether the
answer persists over a short window.

Write Ω=√2 and T=π/Ω. With X=Y−s,
s=−1,0,1 expect the short-pulse
score to approach

    |r²Y+exp(iΩD)(Y+X exp(iΩd))|.

At d=D=T predict 0 errors for
h=1/512 over the fresh grid.
Challenge larger h, delays and the
assumption of identical echoes.
Expect a failure at h=1/8, failure
with d shifted by .4, greater
resilience to shifting D alone, and
loss without reflection. Include
classification with ±.01 error
in R. Seek an explicit sufficient
bound for small h. Charge launch
energy, rejected energy, transmission
loss and the cost of short pulses.
Test whether late coupling tails can
be ignored. Never assume E itself
conserved during observation.

## Tables

In tests.csv take j=1,4,16,64 in
order for h=j/512, d=D=T.
Within each use increasing y8
for Y=4.25,5.5,6.75,8.125,9.5,
10.75,11.875 in units of 1/8,
then all three s, then t8=0,1,4
for τ=t8/8. Use mode 0. Write
252 rows with columns

    mode j y8 s t8 limit score answer
    launch rejected outgoing1 outgoing2 returned E link

Outgoing means the total energy
leaving that endpoint through the
reading time. Returned counts its
reflected portion incident again
through that time. Include both
endpoint interaction potentials in
link. Use 10⁻¹² units except for
keys and answer. Include all rows.

In controls.csv use the same columns
and order within each mode but j=1,16
only. Use modes 1 to 10, 1260 rows.
Change only the specified input.

1. Block reflection by matching
   impedances, keep fresh pulse
   fixed, reducing launch cost.
2. Keep the total launch energy
   as in mode 0 when blocking, so
   Y actually transmitted grows
   by 32/31, X unchanged.
3. Reverse the sign of r.
4. Suppress the first launch.
5. Rotate first inputs among labels
   at each Y, using the next label
   cyclically.
6. d=T−.02
7. d=T+.02
8. d=T+.4
9. D=T−.4
10. D=T+.4

Build two independent standard Python
integrators, each at two resolutions.
Seek absolute agreement below 10⁻⁶
on measurements including R and
agreement on decisions. Require
energy balance within 10⁻⁶ of
launch energy. Account for finite
sensor time, precision, the launch
cost of supplying d and the geometry
that sets D. Keep numerical and
continuous claims separate.

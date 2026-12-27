# 606 · Can two phase references recover a smooth carrier?

This is a **change of Hamiltonian**.
Replace the original intensity coupling
by a phase-sensitive reciprocal term.
Use an isolated complex carrier v and
one or two complex receivers r_j on
the same ring with standard wave
kinetic and gradient energies. Take
the potential

    4(|v|²−1/16)²
    + Σ [(1−|r_j|²)²/4 + κ |v−r_j|²/2].

Set κ=4. Observe U_j=|r_j|². Each
reference starts uniform at a known
unit vector e_j. With two references
start both at rest. With one also
test the launch e₁=1, r₁′=i.

## Predictions

For the stationary pair expect

    U_j″  = 2κ(e_j·v−1)
    U_j‴ = 2κ e_j·p

at launch, p=v_t. Two independent
directions recover both vectors
pointwise even for smooth nonuniform
fields. One stationary reference
hides a reflection across its axis.
Check conservation of energy and
total angular charge. The two
receivers together start at zero
charge. Count preparation, gradients,
spatial sampling and measurement
precision.

Fix e₁=1. Try e₂=(1−s²,2s)/(1+s²)
for s=1,1/4,1/32,1/256. For each
invert the pair on homogeneous data
with all four real coordinates of
v,p independently in {−1/2,0,1/2}.
Use exact rational Taylor equations.
Stress a componentwise error of
10⁻⁶ on each second and third
derivative by enumerating all corners.
Predict maximum recovery error per
vector in Euclidean norm grows as
1/s for small s. Distinguish this
from raw intensity error. Test a
one-sided quadratic second difference
and cubic third difference for raw
sensor error 10⁻¹² at intervals 1/8,
1/32,1/128,1/512,1/2048,1/8192.
Quantify the worst noise amplification
alone, without removing truncation
bias. Predict that shortening the
interval eventually costs order-one
accuracy for the third derivative.

For one spinning reference, expect
the second and third derivatives
alone to be insufficient. For the
homogeneous nonlinear model compute
the rank of the Jacobian of derivatives
2 through 5 with respect to the four
launch coordinates. Test the same
grid. Expect rank four somewhere,
which by polynomiality gives generic
local recovery. Check for collisions
on this grid and how far derivatives
through order 10 resolve them.

Try to break recovery even with a
full time trace. As a separate tuned
linear control replace the individual
potentials with (|v|²+|r|²)/2 while
keeping κ=4. With z=exp(it) predict

    r = z(1−4iδ sin² t)
    v = r−2iδ z³

give identical U for ±δ despite
different carrier launches. Test
δ=±1/8,±1/4,±1/2. Challenge the
quartic model with the same data.
Do not transfer a linear ambiguity
to the nonlinear model without proof.

## Tables

Use standard-library Python. In
tests.csv give 81 rows in ascending
coordinates x,y,a,b for twice the
real coordinates of v,p. Append

    U2 U3 U4 U5 det rank n3 n5 n10

for the spinning quartic model.
Use exact derivatives and signed
determinant times 10⁶. Count how
many grid launches including the
current one agree through each order.
For controls.csv list 24 rows
ordered by d=1/s, n=1/interval.
Append Euclidean vector error maxima

    jets noise2 noise3

for bounded derivative error and
the two raw noise amplifications.
Save in units of 10⁻¹² rounded to
nearest with ties to even. Include
static reflection, energy and charge,
reconstruction and tuned controls
as assertions and diagnostics.
Use an independent replay with a
different Taylor representation and
Jacobian computation. Retain misses.

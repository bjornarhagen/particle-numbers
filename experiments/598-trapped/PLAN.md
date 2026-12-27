# 598 · Can a passive interaction supply a clock?

In [590](../590-echo/) the same fields
can send a disturbance back to the
original wave. Are there also oscillations
that stay near each interaction? Which
would survive removal of a link?

## Linear spectrum

Use the three real fields in 590 and
the same fixed masks. Keep both outer
masks. Set m=−1,0,1 for the middle one.
In the linearized model let

    H = −∂xx + 2 Id − 2 M(x)

where M is the symmetric matrix of the
three mask coefficients with diagonal
zero. The free propagation threshold
is squared angular frequency λ=2.
Call modes below it trapped. Consider
the 192-unit ring and also the line
for the spectral argument.

Predict exactly one sub-threshold
mode per active mask, counting
multiplicity. Each mask has radius 4.
Try a radius-8 cosine trial in its
attractive channel for the lower count.
For the upper count require that
channel to vanish at the mask center,
then bound its potential gain on the
two halves by derivative energy.
Compare the signs m=±1, with no
prediction of a resolvable splitting.

Also test the homogeneous receiver
operator from [593](../593-stages/) in
the b→0 limit. The source v acts as
an external drive at leading order.
Ignore this drive for the operator.
The receiver links have radius 6
and spacing 14. Try radius-7 trials.
The elementary derivative bound may
fail. For a half-mask potential V
try the sharper estimate

    ∫∫ V(x)V(y) min(x,y)² dx dy < 1

on [0,6]². Derive it and test with
rational upper sums. Retain misses.

## The actual launch

Use the 590 packet and the nonlinear
equations with amp=6,12. Include
amp=0 as the linearized equations.
Use all three m for nine launches.
Follow through t=80 on the original
ring with time samples every 1/8.
Use normalized displacements z and
velocities w as in 590.

Compute an orthonormal basis for the
low eigenspace on each grid. Use the
full spectral projector P to avoid
depending on individual vectors within
a near-degenerate cluster. For initial
and later states measure

    L = (‖Pw‖² + ⟨Pz,H Pz⟩)/2
    Q = (‖w‖² + ⟨z,H z⟩)/2.

Q is the linear energy, not the full
nonlinear invariant. Expect L/Q>10⁻⁴
at launch. In the linear calculation
expect L constant to 10⁻⁵ relative.
At finite amplitude look for a change
above 10⁻³ relative, and try to break
the prediction that at least half
the initial L survives through 80.

## Reading a phase

Let ψ be the normalized projection of
the first cosine trial at x=0. Set
ω=√⟨ψ,Hψ⟩. Read

    q=⟨ψ,z⟩, p=⟨ψ,w⟩.

Also read a single point q=z_u(0),
p=w_u(0) with the same ω. For each
compute the sampled unwrapped argument
of q−i p/ω. Compare elapsed phase
since launch to ωt. Track the maximum
absolute discrepancy in radians and
minimum modulus. Expect the projected
phase to track within .1 radians in
the linear model and the local clock
to make a larger error. Challenge
both at finite amplitude. The method
supplies a frequency, initial phase
and a sample history for counting
cycles. Infer no asymptotic lifetime
from a finite nonlinear run.

## Tables and verification

Use keys m,amp in ascending order.
In tests.csv append t=0,10,…,80
and the following in 81 rows

    L Q q p center velocity

for projected and local readings.
In controls.csv append in nine rows

    modes low middle high fraction minRatio maxRatio
    phase local minAmp minLocal

for count and three lowest sub-cutoff
λ in ascending order (pad with a final
zero if only two), initial L/Q, minimum
and maximum L/L(0), the two phase errors
and two minimum moduli. Round real
observables to units of 10⁻¹⁰.

Use NumPy and independent Fourier
and centered-difference spectral
calculations plus 590's solver grids.
Require eigenpair residuals below
10⁻⁸ in spatial norm on each grid,
relative physical energy drift below
10⁻⁵, and table agreement within
10⁻⁵ times max(1,absolute value).
Record any misses and assess the
sensitivity of phase when amplitude
is small.

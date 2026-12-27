# 559 · Recover a sparse wave from shifted grids

[546](../546-density/) gave the list of
modes to the encoder. Now take it away.
Can the observer recover a launch from
fewer complex samples than the band size?
Use the phase shifts of [Lawlor, Christlieb
and Wang](https://arxiv.org/abs/1207.6368)
and the idea of [several offset scales](https://arxiv.org/abs/1304.4517).
Test a restricted family with deterministic
errors and a matching ambiguity.

## Assumptions

Use the initial data

    u(θ)=Σ cₙ exp(inθ),      uₜ=−5u/4

for [the damped equation](../540-tail/PLAN.md).
Measure the complex field at launch only.
Let N=M rᵗ for integers M≥2, r≥2, t≥1.
Allowed labels are n=0,…,N−1, with at most
one occupied n per residue modulo M. Put
A=1/M. Require A≤|cₙ|≤2A on the occupied
set and Σ|cₙ|≤1. The number of occupied
labels is **unknown** and may be zero.

Use a base grid with M sites θⱼ=2πj/M
and t more grids offset by 2π/(M rˡ)
for l=1,…,t. Allow an unknown common phase
rotation by αₗ on grid l with |αₗ|≤β.
Anchor the base grid at α₀=0. Separately
allow arbitrary complex errors of magnitude
at most η per reading after rotation.

## Prediction

For 0≤β<π/r predict the exact worst-case
threshold for identifying every occupied
label on these grids is

    T=A min(1/2, sin((π/r−β)/2)).

Take a normalized discrete Fourier transform
on each grid, using the base angles in every
transform. Threshold the base magnitudes
at A/2. In an occupied residue compare
each shifted phase to the base phase.
Starting from the known residue, recover
one base-r digit of the quotient at a time
by nearest phase. Use the base transform
for coefficient estimates.

Predict success at η<T and a bound η on
the Euclidean error of **the entire vector**
of coefficients. Check the effects of
positioning errors and weak extra modes.
Predict a collision at η=T even for a
different reader on the same grids.

## Trials

Use M=16,64,256 and Q=N/M=1024, with
(r,t)=(2,10),(4,5),(32,2),(1024,1).
Use β=gπ/(4r) for g=0,1. With K=M/2 and
i=0,…,K−1, put

    mᵢ=(5i+3) mod M,    bᵢ=(29i²+17i−1) mod Q,
    nᵢ=mᵢ+M bᵢ,        cᵢ=A(1+i/K) exp(2πi₀(7i²+1)/17),

where i₀ is the imaginary unit. Use the
following cases, all with the same target.

* 0. No errors.
* 1,2. Take σ=+1,−1 respectively and
  αₗ=σβ on all shifted grids. Perturb
  just the weakest mode's contribution
  on each grid after this rotation.
  Multiply it by cos δ exp(−i₀ σδ) on
  the base and cos δ exp(i₀ σδ) on the
  others, δ=arcsin(.99 T/A). Check that
  each additive error has length .99 T.
* 3. Use αₗ=(−1)ˡ β on shifted grids.
  Before measurement move each individual
  location by (−1)^(j+l) .49 T/N radians.
  Then add .50 T exp(2πi₀(j²+5jl+l²)/19).
* 4. Use the same phase rotations as 3.
  Keep sites exact. Round real and imaginary
  components to nearest with p fractional
  bits, ties up. Use the smallest p such
  that 2^(−p)/√2<T.
* 5. Use the same phase rotations as 3.
  Add a weak mode of coefficient .48 T
  at n₀+1 before measurement. This residue
  may already be occupied. Use exact sites,
  with additive errors as in 3 at .51 T.
  Recover the original strong modes only.

Predict recovery of all K original modes
in every trial. Verify the norm bound
against the original strong vector and
record the loss relative to the true
extended vector in case 5.

Write 144 rows in tests.csv in M,r,g,case
order, case innermost. Include total
complex sample count, p, and raw payload
bits with two further bits per component
including sign if using that precision.
Only case 4 actually rounds the samples.
Report wrong as the number of original
labels missed plus spurious labels. Use
the full error budget in comparing the
strong vector to T. Round T and both
norm errors to nearest in units of 10⁻¹⁰.

    M,r,g,case,sites,p,bits,found,wrong,T,strong,total

## Controls

For each M,r,g use these pairs of waves.
Coefficients not listed are zero. Use no
drift except on the final grid where
specified. Write n=1, D=N/r.

1. Empty versus A at n.
2. A at n versus A exp(−i₀ λ) at n+D,
   with λ=π/r−β. On the last grid use
   opposite rotations +β and −β.
3. A at n versus A at n+D, now allowing
   final rotations +π/r and −π/r. This
   deliberately exceeds the drift bound.
4. Two labels per occupied residue. Put
   A i₀^s at n+sN/4 for s=0,1 in the first
   wave and −A i₀^s at the same formula
   for s=2,3 in the second.

In 1 and 2 predict that taking midpoints
requires errors A/2 and A sin(λ/2)
respectively. Their minimum should be T.
In 3 and 4 predict identical noiseless
records. Compare also on the unshifted
full N-site grid, where all four pairs
should be distinguishable. Use the norm
of the coefficient difference as the
full-grid RMS gap by orthogonality.

Write 96 rows in controls.csv in M,r,g,
code order. Give half the largest complex
distance on the selected grids, then the
full-grid RMS gap, in units of 10⁻¹⁰.

    M,r,g,code,radius,full

## Checks

Use NumPy. Synthesize actual spatial
readings, compare FFT decoding with
an independent direct projection and
phase-sector calculation. Verify all
perturbation magnitudes against ideal
grid data after the specified drift.
Check control collisions by the samples
and independent formulas. Seek agreement
to one last saved unit for real columns,
with 10⁻¹¹ slack for numerical zero and
norm checks. Preserve any failed forecasts.
Replay every row by default and support
--details. Account for phase references,
position, arithmetic, storage, sample
preparation and the cost of knowing the
support restriction.

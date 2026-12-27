# 234 · Can three noisy images determine the whole winding?

Use the free thin ring and time units of [231](../231-kick/).
At time π/P the phase of each output depends on just P equally
spaced inputs. We propose changing **one** of those inputs to
make it a phase reference for all the others. We predict three
images suffice, with no initial image and no frequency cutoff.
We will need bounds on the initial wave and on the camera errors.

Take a single continuously differentiable wave u repeated
identically. Assume exact timing and alignment, instantaneous
phase imprints, a fixed angular frame and

    I=|u|²,    ⟨I⟩=1,    0<ρ≤I≤B,    ⟨|u′|²⟩≤κ.

Brackets denote angular means. κ bounds kinetic energy before
the imprint in the scaled equation. Write u=√I exp(iφ) with
continuous phase on the real line, winding W and R=κ/ρ.
Thus ⟨φ′²⟩≤R, so |W|≤√R by Cauchy–Schwarz.

## What the camera must resolve

Use integers P≥2 and L≥2. Put τ=π/P, δ=2π/P, N=PL,
Δ=2π/N. Assume

    R < ceil(P/2)².

Let the imprint phases be 0,+β,−β. The pattern β equals
α=2π/3 on the first arc [0,δ] except for a transition of
width λΔ at each end. Outside that arc it is zero. For distance
s λΔ from the nearest edge, 0≤s≤1, use β=α(3s²−2s³).
Both β and its derivative are continuous.

Each image has N readings around the ring at τ. The centers
are π+(r+1/2)Δ+jδ for 0≤r<L, 0≤j<P. Each reading may have
an independent absolute error at most ε. We predict either
of these sufficient designs will recover W.

| Camera | Minimum N | λ | Maximum ε |
| --- | ---: | ---: | ---: |
| At the centers | 32 R | 1/2 | 3ρ/(8P) |
| Mean over each full bin of width Δ | 256 R | ρ/(16B) | 3ρ/(32P) |

No time averaging is assumed. In the second row the proof
also covers weighted means with common weights within each
set of 3P readings at fixed r, provided at most λ of the
weight falls in the two transitions combined.

## Read every phase relative to one site

Fix x in [0,δ) and put u_k=u(x+kδ). At x+π+jδ the free
wave is, up to a common unit phase,

    Σ_k conj(C_{j-k}) u_k / √P,     C_k=exp(iπk−iτk²).

Indeed the discrete Fourier calculation of
[231](../231-kick/PLAN.md#what-survives-at-one-finite-delay)
gives the kernel Σ_r C_r exp(i r (j−k)δ)/P. Completing the
square leaves conj(C_{j-k}) times the mean of C. Unitarity
gives this mean magnitude 1/√P since the row has norm one.
The formula holds for both parities of P. The multipliers
agree on all integer modes. The Fourier coefficients of a
C¹ wave are absolutely summable by Cauchy–Schwarz with weights
1+k², so this finite translation formula holds pointwise.

Only u₀ sees the imprint. Split the output sum into the
first term A_j and the remaining sum B_j. For imprint phase
q on that first term, let Y_j(q)=|exp(iq)A_j+B_j|². Define

    S_j = [Y_j(0)+exp(−iα)Y_j(α)+exp(iα)Y_j(−α)]/3.

Since the three phase factors are the cube roots of unity, this
gives A_j conj(B_j). Expanding the sum,

    S_j = (1/P) Σ_{k=1}^{P−1} C_k u₀ conj(u_k) exp(i jkδ).

Thus for k=1,…,P−1 we recover

    Z_k = conj(C_k) Σ_j S_j exp(−i jkδ) = u₀ conj(u_k).

Three real errors bounded by ε change S_j by at most 2ε/3.
The norm of their linear combination is convex, and checking
the eight corners gives that maximum. Each Z_k therefore has
error at most E=2Pε/3 at the sample centers.

## What if each pixel averages a whole bin?

Inside a transition, use the same weights in S_j with the
actual readings Y_j(0),Y_j(β),Y_j(−β). Writing S for the ideal
cross term, the resulting value is

    a Re S + i b Im S = (a+b)S/2 + (a−b)conj(S)/2,
    a=2(1−cos β)/3,    b=2 sin β/√3.

Here b≥a and a+b≤2 on [0,α]. The first follows from
tan(β/2)≤√3 and the second from √3 sin β−cos β≤2.
The Fourier sum for the conjugated term picks out the product
at P−k with a unit multiplier. Both products have magnitude
at most B. Thus the change in Z_k is bounded by

    [1−(a+b)/2 + (b−a)/2] B = (1−a)B ≤ B.

Outside the transitions there is no change. Taking common bin
averages commutes with the linear operations. The measured
products differ from the ideal bin means by at most
E=2Pε/3+λB ≤ ρ/8.

Let χ=2π√(R/N). The phase of u₀ conj(u_k) varies from the
bin center by at most χ. Indeed it changes over two disjoint
intervals of combined length at most Δ, and the full integral
of φ′² is at most 2πR. Apply Cauchy–Schwarz. As χ≤π/8,
the mean product has magnitude at least ρ cos χ by projection
and phase within χ of its central value. A perturbation by E
then changes its phase by at most arcsin(E/(ρ cos χ)), by
the tangent to the error disk. Thus the product phase error is

    η ≤ χ + arcsin(1/(8 cos χ)) < 3π/16.

Use cos(π/8)>3/4 and sin(π/16)>1/6. For point samples E≤ρ/4
and the corresponding phase error is η≤arcsin(1/4)<π/8.

## Lift the phase differences without rounding each one

At each sampled x set v₀=1 and v_k=conj(Z_k)/|Z_k| using the
estimated products. Each v_k has the phase of u_k relative
to u₀ up to an error e_k of magnitude at most η, with e₀=0.
At θ=x+kδ use the link v_{k+1} conj(v_k), indices cyclic.
Its phase agrees modulo 2π with

    d(θ)+e_{k+1}−e_k,       d(θ)=φ(θ+δ)−φ(θ).

Order all N links by θ. Start at the first with any phase
representative and lift the next to the nearest representative
to the preceding one. The true d changes by at most √2 χ
in each step by Cauchy–Schwarz on two intervals of length Δ.
Even across a change of reference group, the total variation
per step including errors is bounded by

    √2 χ + 4η < π.

For points √2 χ≤π/2. For bins √2 χ<π/4. Thus one common
integer multiple of 2π has been added to the displayed phase
formula throughout. Sum the lifted links for any one fixed r,
using all k. The errors telescope exactly, leaving

    2π (W + P times an integer).

Reduce the result in turns modulo P. The interval of integers
from −floor(√R) to floor(√R) contains at most one solution
by the clock condition. This gives W. No initial density image
is required. The prior bounds are essential to this argument.

## What does the imprint cost?

The cubic transition has peak slope 3/2 in unit coordinates
and integrated squared slope 6/5. Thus

    max |β′| = N/(2λ),      ⟨β′²⟩ = 4N/(15λ).

The mean kinetic energy of the two imprinted waves exceeds
the original by ⟨I β′²⟩, between ρ and B times the latter
expression. The cross terms cancel. Narrower transitions can
be extremely expensive. This model assumes that the free
one-dimensional evolution still applies after the imprint.

## Two exact failures

* At R=ceil(P/2)² use planes with modes −floor(P/2) and
  ceil(P/2), with ρ=B=1. The winding difference P is invisible
  to all masks on this clock by [231](../231-kick/). Thus the
  cutoff is sharp for uniform density under a common upper
  energy bound, including odd P.
* Take P=8,N=32 and unit modulus. From the first sample to
  the next let phase rise by π in one wave and fall by π in
  the other. From there to the first sample on the next lap
  let both rise by π. Use the same cubic transition on each
  interval. The waves agree at all input points, so every
  common imprint gives identical output point readings. Yet
  the windings are one and zero. Each has energy
  3N²/[10(N−1)]<16, passing the clock condition. This tests
  angular undersampling separately from clock aliasing.

## Tests fixed before scoring

Use standard Python in `reference.py` and an independent
`check.py`. The bounds and controls below use only synthetic
waves. No camera or imprinted gas has been measured.

1. In `margins.csv` use the plane m=3, the wave
   exp(i(−2θ+4 sin θ)), and [204's](../204-current/) A,B.
   For the first two waves take ρ=B=1 with κ=9,12.
   For A,B use ρ=8/25, B=72/25, κ=173/25,77/25 respectively
   from their initial Fourier amplitudes. For both camera
   designs take the smallest P and then smallest L meeting
   the rules. Check their predecessors fail the respective
   sufficient inequalities. Record P,L,N,ε,λ, the slope and
   bounds on the mean added energy. Compare this lower bound
   with κ, predicting it exceeds κ for all eight designs.
   Check the worst angular margins using squared rational or
   radical inequalities. Check the cubic cost by integration
   and the three-error bound at every corner.
2. In `controls.csv` simulate all eight designs. For the bin
   design challenge the proof with a weighted camera. Put
   equal mass on the quarter and three-quarter points of each
   interior bin. In the first and last bins put mass λ at
   the midpoint of the transition and 1−λ at the bin center.
   These are exact discrete weights. The uniform integral is
   covered analytically. Add signed errors of full size ε to
   every reading. For arms s=0,1,2 in order 0,+β,−β use
   positive sign when

       ((j+1)(r+1)+3s+js) mod 7 < 3

   and negative otherwise. Compare free propagation by
   quadratic phase sums with a discrete Fourier calculation.
   Require every inferred relative phase within π/8 for
   points and 3π/16 for bins. Require each orbit sum within
   10⁻⁸ turns of an integer and the reduced winding correct
   for every orbit. Record the largest absolute relative
   phase error to six decimals. Also sum the principal link
   angles directly at r=0, predicting a wrong integer for
   the wave with sinusoidal phase under both designs.
3. In the same controls test the uniform clock boundary
   examples at every P=2,…,16 and the 32-point failure.
   Verify energy, sample equality up to the clock multiplier,
   and the phase identity exactly. Record both windings and
   the energy upper bound. For the tapered bins test the
   identity for a,b and the leakage bound on the 65 equally
   spaced transition coordinates from zero through one with
   numerical tolerance 10⁻¹².

Keep every failed threshold. Disagreement in an exact phase
or error bound withdraws the dependent claim. A numerical miss
rejects that implementation test. Neither a successful example
nor a failed sufficient bound establishes the optimal camera
design. The proof excludes interactions during propagation,
timing or alignment errors, and unknown changes of preparation.

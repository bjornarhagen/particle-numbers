# A finite wave with two observations at its leading edge

Experimental · [Equations](TRAVELLING.md) · [Decoder](edge_pair.py) · [Full field](edge_field.py) · [Minimum](EDGE_MINIMUM.md)

**Two simultaneous velocity jumps on one string assembly determine the product of two real areas in a single run.** A jump in strain costs finite energy in these equations. Reading the exact limit on one side of that jump requires an ideal observer with a known arrival. The inverse uses nonlinear arithmetic.

## What changes at the front?

Use the [reciprocal string equations](TRAVELLING.md), including both terms that react back on the inputs. Take L=2, ε=1/2 and δ=ε/4=1/8. We change the regularity of the initial carrier and use a direct calculation independent of the earlier small-coupling bound. At t=0 set p₀=q₀=f(−x) with f equal to +1 on (0,1/4), −1 on (1/4,1/2), zero elsewhere. Give u₀ the compact antiderivative in x. All the other u fields and their velocities start at zero. The displacements are continuous. Their piecewise derivatives need no point value on the jumps. This carrier adds energy ∫f²=1/2.

The two incoming v fields are C¹ pulses g,h of heights bounded by one on [0,1],[2,3], with initial time derivatives g′,h′. Denote their signed areas by M,N. In front of x=t, the u fields vanish and the incoming pulses are still free. At the front the displacements keep those values by continuity. In particular u₁=u₂=0. The leftward components (q−p)/2 cross the front continuously and vanish there. The rightward components R=(p+q)/2 carry the jump. Direct differentiation gives

    (∂t+∂x)Rᵢ = (ε/2)(−vᵢ qᵢ₋₁ + pᵢ₊₁ vᵢ₊₁ − uᵢ₊₁ ∂t vᵢ₊₁).

Omit missing indices. On the interior trace p=q=R. In z=t+x this yields

    dR/dz = δ (g R₁, −g R₀+h R₂, −h R₁).

The slots do not overlap, so the vector starting at (1,0,0) rotates first in one plane and then in another. For z≥3 the jumps of p, measured from ahead to just behind, are

    J₀=cos(δM),     J₁=−sin(δM) cos(δN),     J₂=sin(δM) sin(δN).

These are exact for the leading trace. Behind the front the displacements need no longer vanish, and the reciprocal equations generally change both input profiles.

## Why these one-sided values exist

Work with bounded characteristic solutions. The combinations (q±p)/2 and vₜ±vₓ travel at fixed speeds with polynomial sources in the bounded fields and their first-order variables. Add the displacement updates uₜ=−p and ∂t v=vₜ. Integrating along characteristics is a contraction on a bounded ball for a short time by local Lipschitz continuity. The defining spatial derivative relations persist by differentiating the updates in distributions. For the piecewise smooth launches the iterates have one-sided extensions up to each right-moving carrier jump. Transverse integrals are continuous there by dominated convergence, and parallel integrals retain each one-sided limit. Uniform convergence on the pieces preserves both statements.

The square rule along almost every characteristic gives the energy identity of the [smooth model](TRAVELLING.md) in distributions. Interaction terms cancel in pairs. The compact supports on any finite time interval and conserved energy bound v and the last displacement in supremum norm by integrating their spatial derivatives. Descend using ∂ₓuᵢ=qᵢ+εuᵢ₊₁vᵢ₊₁ to bound the other displacements. The derivative equations then have bounded coefficients and at most linear growth in the derivative variables. The integral inequality on characteristics continues the solution to any finite time. The same argument works for a finite ordered chain.

## A decoder stable through zero

Put x=−J₁, y=J₂. Clip y to [−δ²,δ²] and set r=hypot(x,y). Define A(t)=arcsin(t)/t with A(0)=1, clipping the argument first to [−δ,δ]. Return zero for r=0. Otherwise return

    y A(r) A(y/r) / δ².

On ideal data r=|sin(δM)| and y/r=sign(M) sin(δN). No clipping changes the ideal answer. The factors undo the sine distortion, including negative inputs. At M=0 the second area itself is lost but the product is determined.

To bound gain put C=(1−δ²)^(−1/2), B=δ C³/3. Integrating (1−s²t²)^(−1/2) over 0≤s≤1 gives A(t) before clipping. Thus |A|≤C and |A′|≤B with derivative of the same sign as its argument where active. In the x derivative the two terms have opposite signs. Before dividing by δ² one has magnitude at most CB|y| and the other at most CB(y/r)² where active, both at most CBδ². For the y derivative the three bounds are C², CBδ² and CBδ. The result is continuous at zero and piecewise differentiable along coordinate lines, giving

    |error| ≤ (512/11907)|ΔJ₁| + (86528/1323)|ΔJ₂|.

The two coefficients sum to less than 65.45. A terminal jump alone cannot suffice. The pairs (1/4,1/4) and (1/2,arcsin(tan(δ/4)/2)/δ) give the same J₂ and products 0.0625 and about 0.0625229. Both can be prepared by scaling 16t²(1−t)² on each local unit slot.

## Checks and measurement limits

The decoder check includes 7,225 perturbations. A separate program evolves the full equations. Its source step rotates the triple (qᵢ,pᵢ₊₁,∂t vᵢ₊₁) at fixed displacement. The drift transports both characteristic directions by a cell and integrates displacements by a trapezoidal step. The split scheme preserves the discrete derivative energy by construction. It does not impose the continuum spatial-derivative constraints exactly on a finite grid.

Two pulse spellings have M=1/4, N=−1/3. At t=2, increasing resolution from 32 to 256 cells per unit reduced the worst first-cell velocity error from about 1.21×10⁻⁴ to below 2.8×10⁻⁶. At the finest grid the two estimates were −0.0833321 and −0.0833342 for −1/12. These checks support the trace calculation. They are separate from its proof.

Delaying the carrier by 1/8 makes the original cell read zero. A trace is stable to uniform one-sided errors at the correct location, yet a narrow perturbation can change it substantially with arbitrarily small squared integral. Finite-energy preparation does not pay for infinite bandwidth, trigger alignment or a noninvasive instrument. Measuring both initial areas and multiplying them directly remains a simpler benchmark.

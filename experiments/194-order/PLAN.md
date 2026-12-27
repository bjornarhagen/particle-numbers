# 194 · Can the extra zeros come in any order?

[192](../192-ripples/) predicts that a small RMS change of velocity can turn the single zero of [183](../183-slips/) into 2N+1 simple spacetime zeros. Reflection can make two occur at the same time. We now ask about the entire observed sequence of integer windings.

**Claim.** Choose any finite walk starting at 0, ending at −1 and taking steps of size +1 or −1. For every RMS tolerance there is a smooth periodic velocity change within it producing exactly that sequence at distinct event times. Between the last event and all later times the winding is −1. The initial field stays exactly one. The construction uses imaginary and real velocity components. The added real component may have arbitrarily small sup norm as well as RMS.

This is an existence result in the continuum model of 156. The prescribed sequence occurs near one time. We make no claim about how long the intermediate windings last, or whether a finite resolution can see them.

## A second choice of launch data

Keep the notation of [192](../192-ripples/PLAN.md). In particular u is the original field, t₀ the exact event time at position 0, d=exp(−t₀/4)>0, s=Im u_x(t₀,0)>0 and v=Re u_t(t₀,0)<0. We need the verified 156 and 183 bounds and the argument of 192. Take a walk with N upward and N+1 downward steps. Use the smooth compact odd F of the arbitrary-N construction there,

    s z − d F(z) = s ψ(z).

The roots of ψ are the integers j from −N to N, all simple. At each root the event should have sign −(−1)^(N−|j|). Arrange these spatial labels in the desired time order by matching each step with an unused label of the same sign. For definiteness take the smallest unused matching label. Let r_j be its rank in this order starting at one.

Choose a smooth compact real function H whose values at those integers equal r_j. For instance use their interpolation polynomial times the same cutoff η as in 192. Change the initial velocity by the derivative of the periodic primitive

    P_h(x) = −i h [F((x−t₀)/h)−F((x+t₀)/h)]
             + hᵖ H((x−t₀)/h),          1<p<2.

The functions and support radii are fixed before taking h→0. The first term gives an imaginary velocity change of RMS O(√h). The second gives a real velocity change of sup O(h^(p−1)) and RMS O(h^(p−1/2)). Both tend to zero. The explicit tests use p=3/2.

## Recheck the event count

Put Z=exp(t/4)(U−u) where U is the perturbed solution. Through time 13 the primitive has sup O(h) and integral norm O(h²). The wave estimate of 192 still gives

    Z(t,x) = [P_h(x+t)−P_h(x−t)]/2 + C(t,x),
    |C| = O(h²),         |C_t|+|C_x| = O(h).

In particular all zeros lie inside the strip of 183 and satisfy |x|≤Mh for a fixed large M, using the unchanged lower bound on Im u_x and Im u(t,0)=0 there. This also uses 156 to exclude events after time 13. On the strip Re U_t stays below −1/4 since its perturbation is O(h^(p−1)) uniformly. End signs persist. Thus the real zero set is a smooth graph t=T_h(x), which need not be even.

For |z|≤M, x=hz, use Re u_x(t,0)=0 and bounded second derivatives. At t=t₀ the real value of U is O(h²+hᵖ). By the time derivative bound and implicit differentiation,

    T_h(hz)−t₀ = O(hᵖ),      T_h′(hz) = O(h^(p−1)).

In the second formula Re u_x on the graph is O(h) and the directly transported real perturbation contributes O(h^(p−1)) to Re U_x. Thus τ=(T_h(hz)−t₀)/h and ∂z τ=T_h′(hz) tend to zero. In the imaginary graph value Im U(T_h(hz),hz)/h the real primitive makes no direct contribution. The same differentiation as in 192 gives convergence in C¹ on [−M,M] to sψ. All terms from C vanish after scaling and differentiation. Increase M if necessary to contain the full support and all prescribed roots in its interior.

By the simple-root and compact-exclusion argument of 192 there is exactly one simple zero near each j for small h and no others. Write its scaled position as z_j(h)→j. The derivative of the imaginary graph value has the sign of ψ′(j), so the determinant in (time,position) has the opposite sign. This count does not require reflection symmetry.

## Separate the times

On the graph at spatial coordinate hz, the original real part is

    Re u(T_h(hz),hz) = v (T_h(hz)−t₀) + o(hᵖ)

uniformly on [−M,M]. The vanishing horizontal derivative and p<2 remove the spatial term. The real correction from C is also o(hᵖ). Only the positive incoming argument x+t is near the support at +t₀. Therefore the exact real zero identity gives

    (T_h(hz)−t₀)/hᵖ = −d H(z)/(2v) + o(1).

At z=z_j(h) the right side tends to a strictly positive common factor times r_j. For sufficiently small h these finitely many event times are all distinct and in the requested order. An enclosing rectangle in time and space gives the local signed change of winding at each isolated event. The original field had zero winding at time zero. Summing the successive changes gives exactly the requested walk.

The same proof permits placing the centers at ±(t₀+o(h)), including suitably chosen rationals. The scaled arguments change by o(1), with no change to the derivative bounds. A fixed approximation to t₀ with a fixed error does not supply that guarantee as h tends to zero.

## Attempts to break the order

* For N=0,…,6 enumerate every walk with these signed totals. In `words.csv` record step symbols, ordered spatial labels, the interpolation coefficients in ascending powers, recovered order, and smallest and largest winding. Recover the full order by evaluating the polynomial independently at each signed label. Require signs, labels and all ranks to agree. The constant term for N=0 must also work.
* Include N=12,32 with all upward steps first, all downward steps first, and alternating steps starting with a downward step. In particular a walk can reach winding N or −N−1 and end at −1. Test the reverse order with the same spatial labels by negating the real term. A uniform positive rescaling must preserve the order. Prescribe common values to every pair ±j as a control. Check the resulting interpolation polynomial is even. For an exact simultaneity control use an even H and replace the real primitive by

      hᵖ [H((x−t₀)/h)−H((x+t₀)/h)]/2.

  Its derivative is even. The full launch regains reflection-conjugation symmetry. Every off-axis event has a partner at exactly the same time, and the leading time formula remains the same by evenness. Equal assigned ranks without the restored symmetry alone would not establish an exact tie.
* Record these controls in `controls.csv` for every word, using real scale 1/8 for the positive rescaling and H(j)=j² for the tied test. Also check which powers p∈{1,5/4,3/2,7/4,2} satisfy both strict inequalities on p. The end powers should lose at least one step of this proof. This does not preclude other constructions there.

Use rational arithmetic with two independent interpolation methods. A failed sign or rank test withdraws the corresponding construction. These finite checks test the algebra used to choose initial data. They cannot verify the small-h limiting estimates by simulation. The theorem does not give a common numerical width, a tolerance to perturbation at fixed resolution or a uniform bound on the velocity derivatives as h→0. The real velocity can shrink uniformly while its derivatives grow. The purely imaginary construction of 192 has no such order guarantee here.

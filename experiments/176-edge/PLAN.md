# 176 · Does a pair really disappear on one shared time edge?

[165](../165-fold/) rejected an interior quadratic collision in favor of the shared edge at tick 1,848. Its two binary64 implementations disagreed at one bisection point. Test the edge hypothesis using exact error bounds **uniform over an interval of gains** for the [119 discrete wave](../119-launch/PLAN.md) and its bilinear interpolation. The proposed interval is extremely narrow. It should locate one transition and settle the local mechanism without claiming there is only one transition across the coarser sweep.

## Data and search

Use the 27-slot 127Y launch of [142](../142-hidden/) with exactly the intervention from 165. Keep pulse positions 0,1,9,16,17,19, replacing the unit pulse weight at slot 1 by q and fixing mean and variance at their original values. Use h=1/16, d=1/40, γ=3/50, g=γd/2, L=216. For step i let Uᵢ=Uᵢ(q) and Zᵢ=∂Uᵢ/∂q. The exact recurrence is

    (1+g) Uᵢ₊₁ = 2Uᵢ − (1−g)Uᵢ₋₁ + d²(Δₕ Uᵢ+F(Uᵢ)),
    F(u)=(1−|u|²)u.

The current layer is 1, the older layer 1−i d(1+g)v with v from the prescribed velocity formula. Each layer is a polynomial in q for fixed i. The derivative recurrence replaces U by Z and F(U) by DF(U)Z=(1−|U|²)Z−2U Re(conj(U)Z). Its older layer is the derivative of the exact launch and its current layer is zero.

At tick 1,848 take A and B as the fields at sites 2,938 and 2,939. Let D=det(A,B) using real then imaginary coordinate. Start with the midpoint of the opposite probes at distance 2⁻²⁶ from the final center of the [165 search](../165-fold/sweep.csv). Try four Newton updates q−D/D′ using precisions p=112,192,320,448 in order. Round each new q to a dyadic with p bits after the point. The determinant derivative uses the two simulated tangent vectors. Stop if q leaves [.97,.98] or the derivative vanishes. This search is a heuristic only. No search trajectory enters the proof.

At the selected q₀, compute the wave X and tangent Y references through tick 1,940 with p=512. If the center determinant misses its required tolerance, allow one additional Newton step at p=512 followed by one last certification attempt. Record the search values, including the earlier failure. Write σ=2⁻⁵¹² and r=2⁻²⁵⁶. Predict that the interval I=[q₀−r,q₀+r] lies inside (.97281436,.97281437) and contains exactly one crossing of the specified edge. The interval is chosen by search. The tolerances, cells and tests are fixed here before that search.

For every calculation round both coordinates of both older layers to the nearest multiple of 2⁻ᵖ, ties upward. Evaluate each new layer from the rounded ones with no rounding until the final value of each coordinate, also nearest with ties upward. Thus the **complex** rounding error on the proof trajectory is at most σ at each site. Its contribution to the residual in acceleration units is less than 2,000σ.

## Discrete error budget

Use the [123 energy method](../123-reach/PLAN.md#energy-growth) with no spatial weight. Norms are the real L² norms on the grid with weight h. Let P=−Δₕ+5 and Q=P−d²P²/4. The eigenvalues of P lie in [5,1029]. The map u↦u−d²u²/4 is increasing there and Q≥4. For any error e put vᵢ=(eᵢ−eᵢ₋₁)/d, zᵢ=(vᵢ₊₁+vᵢ)/2 and

    Eᵢ = (‖vᵢ‖²+⟨eᵢ₋₁,P eᵢ⟩)/2
       = (‖vᵢ−d P eᵢ/2‖²+⟨eᵢ,Q eᵢ⟩)/2.

Hence max |eᵢ|≤√(2/(4h))√Eᵢ≤3√Eᵢ. Completing the square at layer i for both energies gives

    Eᵢ₊₁+Eᵢ = ‖zᵢ‖² + ‖vᵢ₊₁−vᵢ+dPeᵢ‖²/4 + ⟨eᵢ,Q eᵢ⟩.

Suppose the error satisfies

    (vᵢ₊₁−vᵢ)/d + γ zᵢ + P eᵢ = Hᵢ+Rᵢ,
    ‖Hᵢ‖≤Bᵢ‖eᵢ‖,     max |Rᵢ|≤R.

Pairing with d zᵢ gives the energy difference. Ignore the favorable damping term. By the sum identity 4‖zᵢ‖‖eᵢ‖≤Eᵢ₊₁+Eᵢ and ‖zᵢ‖≤√Eᵢ₊₁+√Eᵢ. Therefore with kᵢ=dBᵢ/4,

    (1−kᵢ)Eᵢ₊₁−(1+kᵢ)Eᵢ ≤ d R√L (√Eᵢ₊₁+√Eᵢ).

Factor the left side and put ξᵢ=√((1+kᵢ)/(1−kᵢ)). Dividing by the sum factor, with the all-zero case immediate, yields

    √Eᵢ₊₁ ≤ ξᵢ √Eᵢ + d R√L/(1−kᵢ).

Take Mᵢ² equal to the maximum squared magnitude of Xᵢ rounded upward on a 2⁻¹⁶ grid, plus one unit of that grid. Require Mᵢ²≤16. This disk contains each exact current value provided |Uᵢ−Xᵢ|≤2⁻⁴⁰. Since DF(u)+5I has eigenvalues 6−|u|² and 6−3|u|², take Bᵢ=max(6,3Mᵢ²−6), giving kᵢ≤1/2. Require the product of the ξᵢ through 1,940 steps at most C=2¹⁶⁰. Round each ξᵢ and each cumulative product upward on a 2⁻⁶⁴ grid. Require max|Yᵢ|≤2¹⁶, checking the squared moduli directly.

Each error starts with √E₀≤500σ because e₀=0 and the older layer has error at most σ per site. Thus every pointwise error is bounded by

    A(R)=3 C (500σ + 1,940 × .75 R).

At the center q₀, use the difference of F+5I between X and U as Hᵢ. Then R=2,000σ gives A(R)<2⁻³²⁸. This closes the radius induction from the exact current layer.

Now control the derivative for **all** q in I. Suppose at the current tick |Zᵢ(q)−Yᵢ|≤1 throughout I. This holds initially. By integrating the derivative in q,

    |Uᵢ(q)−Xᵢ| ≤ r (2¹⁶+1)+2⁻³²⁸ < 2⁻²³⁸.

In the tangent error equation use Hᵢ=(DF(Uᵢ(q))+5I)(Zᵢ−Yᵢ). In addition to rounding there is a source (DF(Uᵢ(q))−DF(Xᵢ))Yᵢ. The derivative matrices differ by at most 3(|Uᵢ|+|Xᵢ|)|Uᵢ−Xᵢ| in operator norm by expanding DF. Thus

    R=2,000σ+24 × 2⁻²³⁸ × 2¹⁶,     A(R)<2⁻⁴⁰.

This closes the assumption through the following tick. The argument avoids multiplying the growth bound C twice. As an arithmetic control, replace the sharp field error 2⁻²³⁸ in the tangent source by 2⁻⁴⁰, still enough for the radius. Predict failure of the same tangent estimate.

## One crossing and the count on each side

On a fixed bond let A(t,q),B(t,q) denote the two site values after linear interpolation in time. The field on the bond vanishes at some spatial coordinate exactly when D=det(A,B)=0 and A·B≤0. Strictly negative dot product gives one interior spatial position x=−A·(B−A)/|B−A|². At such a root the Jacobian det(F_t,F_x) of the bilinear field equals D_t by expansion, since F=A+x(B−A)=0.

For the bond 2,938 at t=1,848 require D_q>0 across I and

    |D(1848,q₀)| < (r/2) inf D_q.

Use the proven center field error and the uniform derivative error for the respective bounds. Thus exactly one q⋆ in the central half of I has D=0. Consider the two strips [1848−1/256,1848] and [1848,1848+1/256]. Require throughout I a strictly negative dot product on both, strictly positive D_t on the earlier strip, strictly negative D_t on the later one and negative D at both outer ends.

These conditions prove no event on these strips for q<q⋆, one shared edge zero at q⋆, and one gain and one loss in that order for q>q⋆. The edge point itself has different one-sided time derivatives, so we assign no ordinary Jacobian there. The separate implicit functions have one-sided derivatives −D_q/D_t. It follows that the continuous time separation divided by q−q⋆ tends to

    D_q (1/D_t⁻ − 1/D_t⁺)

at the common zero from the three-event side. Predict a positive value between 4,300 and 4,500 ticks per unit q, based on the prior [numerical distances](../165-fold/fits.csv). Keep the absolute scale and the linear law as separate tests.

## The rest of the window

The numerical results also suggest a second gain, present throughout I, on bond 2,939 in [1878+103/256,1878+104/256]. Require a negative dot product, D_t>0 and opposite strict endpoint signs on this strip. For the remainder of the window at 1,780≤t≤1,940 and bonds 2,890 through 3,009, exclude zeros cell by cell. Use interval arithmetic enclosing the two linearly interpolated endpoints. It suffices if all four corners have a common strict sign in one coordinate, if D excludes zero, or if A·B>0. Permit bisection in time to depth 20 for all the interval tests. A failure concerning the remainder leaves the local test separate.

Require the chosen gain window, all error tests, and all claimed signs and root counts to be independently checked. Save Newton search data in `search.csv`, step envelopes in `trace.csv`, the six edge vertices and their derivatives plus the regular cell vertices in `nodes.csv`, scalar proof checks in `margins.csv` and the cell counts in `cells.csv`. Full verification reconstructs the final fixed-point trajectory from the exact launch and checks every cell. A fast check may rely on saved summaries and leaves the full cell exclusion to replay. The first Newton passes only select a center. A failed search or certificate is inconclusive. Even a pass makes no claim of uniqueness elsewhere on the grid, on a wider q interval, under grid refinement or in the continuum.

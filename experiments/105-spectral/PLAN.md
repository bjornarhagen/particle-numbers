# 105 · Where the zeta zeros enter the waves

The [84 shell counts](../84-shells/lattice.csv) give a precise connection to Riemann's zeta function. Ask which changes of geometry preserve the connection, and whether a different measurement can remove or create zeros. Use the first ten known positive ordinates throughout. No choice of frequencies from a search for a good match.

## What spectrum are we measuring?

For small waves in [84](../84-shells/), take a single box with sides 2π√D and 2π√(D/c). The linearized equation is hₜₜ = Δh − 2h. For integer signed modes (a,b), the squared frequency is

    ω² = 2 + (a² + c b²)/D.

Hold D fixed across modes. Subtract the mass term 2 and use the dimensionless squared wavenumber

    Q = D(ω²−2)/√c = (a²+c b²)/√c.

The two coefficients have product one. The rescaled geometries have equal area, and the dual form is identical after swapping axes. The physical area at fixed D is 4π²D/√c and changes with c. Omit the constant mode. Count both signs, including both directions of each real wave. Exciting a selected set of waves, changing D to N at each launch as in the main comparison of 84, or following nonlinear evolution would all measure something else.

For s = σ+it form the spectral sum

    Z_c(s) = Σ' Q^(−s).

Here t measures oscillations **in the logarithm of Q**. It is not physical time or an ordinary wave frequency. The sum converges absolutely for σ > 1. On the line σ = 1/2 we must specify an analytic continuation. A finite cutoff is a separate measurement.

## Why particular shapes matter

Use the square c=1 and the rectangle c=2 from 84. Add a slight deformation c=1.01 (a 1% change of the coefficient before area normalization) and the classical example c=5 as controls. For prior work on rectangular Epstein zeta functions see [Bétermin, Šamaj and Travěnec](https://arxiv.org/abs/2110.09368). Their sum has a factor 1/2 and no area normalization. For the c=5 formula see [Zucker and McPhedran, equation 2.10](https://arxiv.org/pdf/0708.1224#page=5).

Write Lⱼ(s) = Σ χⱼ(n)n^(−s) initially for σ > 1. Use periodic weights

| j | +1 residues | −1 residues | Modulus |
|---|---|---|---|
| −4 | 1 | 3 | 4 |
| −8 | 1,3 | 5,7 | 8 |
| 5 | 1,4 | 2,3 | 5 |

Other residues give zero. Use χ₋₂₀ = χ₋₄ χ₅ pointwise. The three exact formulas in our conventions are

    Z₁ = 4 ζ L₋₄
    Z₂ = 2 · 2^(s/2) ζ L₋₈
    Z₅ = 5^(s/2) (ζ L₋₂₀ + L₋₄ L₅).

Here is one explanation of the first two. Count representations of N as a² + c b² in the ring of integers a+b√(−c), for c=1 or 2. These rings have unique factorization since nearest-integer rounding of the two coordinates leaves squared length at most (1+c)/4 < 1. There are 4 or 2 units respectively. For an odd prime p, reducing the ring modulo p gives the polynomial x²+c. Two distinct roots give two conjugate prime ideals of norm p, and no roots give a single prime ideal of norm p². The elementary quadratic residue tests for −1 and −2 give the +1 and −1 rows of the corresponding characters. The prime 2 ramifies, giving one choice at each exponent. Thus a prime power pᵉ contributes e+1 choices of exponent split in the first case, one choice for even e and none for odd e in the second, and one choice for 2. These are exactly the sums of χ(pʲ) for 0 ≤ j ≤ e. Multiplying over primes and including the units gives the representation count

    r_c(N) = number of units · Σ_{d dividing N} χ(d).

The Dirichlet series of this divisor sum is ζ L by absolutely convergent multiplication. Continuation extends the identity. The additional product in Z₅ prevents this same deduction of a zero from ζ alone. The c=1.01 control will test the sensitivity to a small deformation. We make no general assertion that ζ zeros cannot occur on other rectangles.

Every nontrivial zero of ζ is therefore inherited by Z₁ and Z₂. A zero of one of those spectral sums could also come from its other factor. The [Riemann hypothesis](https://dlmf.nist.gov/25.10) concerns ζ. Critical-line claims for these other L-functions would require independent arguments. None of the tests below address all zeros.

## How the readout can remove or create zeros

On the square, dropping the shell Q=1 subtracts 4 from Z₁ everywhere. At **every** nontrivial ζ zero the result is exactly −4. Also try adding weight g > 0 to every mode with both coordinates even. The resulting sum is

    Z_observed(s) = (1 + g · 4^(−s)) Z₁(s).

The extra factor vanishes at σ = log g / log 4 and t = (2j+1)π/log 4 for integer j. At the first positive height use g=√2, 2, 2√2. These choices place additional zeros at σ=1/4, 1/2 and 3/4 respectively. Also test the plain square and all mismatched gains at each of those points, plus the same grid shifted upward in t by 1/8.

Even a prescribed single point with **any** nonzero t can be forced using two nonnegative gains on suitable sublattices. The phases −2t log m of m^(−2s) wind indefinitely around the circle as the positive integer m grows. Their successive increments tend to zero. Choose one phase α between 2π/3 and π and a second β between π and 4π/3. The two vectors straddle the negative real axis and differ by less than π. Give them lengths −sin β / sin(β−α) and sin α / sin(β−α), respectively. Their sum is −1. Multiplying the lengths by the corresponding m^(2σ) gives two positive extra weights on modes whose two coordinates are multiples of the chosen m. Count overlapping gains additively. The identity first holds for the weighted series at σ > 1 and then by continuation at the prescribed point. It is an example of fitting the detector to the answer. No such weights are fitted in the numerical tests.

## Independent numerical predictions

* In `counts.csv`, enumerate the signed directions at N=1,…,160 for c=1,2,5 and check every coefficient of the three product formulas above. Require exact agreement for c=1 and 2 with the two columns of 84. For c=5 the coefficient after removing 5^(s/2) is the sum over d dividing N of χ₋₂₀(d)+χ₋₄(d)χ₅(N/d).
* Start at the first ten positive heights of ζ in [Odlyzko's table](https://www-users.cse.umn.edu/~odlyzko/zeta_tables/zeros1). Refine each rounded height using only the **one-dimensional** theta integral for ζ, keeping 26 places after the decimal point. Call the refined heights γ. Require the refinements to stay within 10⁻⁸ of the listed heights. This is a check at known locations.
* In `zeros.csv`, test every c in {1,2,1.01,5} at (σ,t) = (1/2,γ), (3/10,γ), (7/10,γ), (1/2,γ−1/8), (1/2,γ+1/8). Predict a magnitude below 10⁻¹⁸ at all 20 inherited locations. Test the stronger empirical prediction that every other value exceeds 10⁻⁸. One contrary value rejects the separation at that threshold.
* In `controls.csv` use the gained readout and shifts above, with the same two thresholds. Test the lowest-shell deletion by the exact identity above. Also compute ordinary finite sums at (1/2,γ) for c=1 and c=2 with integer shell cutoffs N ≤ 20, 80, 160. Keep their actual magnitudes. Repeat for the **unsubtracted** squared frequencies 2+N/65 of 84 at fixed D=65. Predict none of these finite sums has magnitude below 10⁻⁸. Examine whether increasing the cutoff consistently improves the match. No conclusion about the continued massive spectral sum is intended.

## Numerical method and cross-checks

Compute the continued function from the actual modes, without multiplying evaluated ζ and L-functions. Put Θ_c(u)=Σ exp(−πuQ), including the constant. Poisson summation for the Gaussian gives Θ_c(u)=Θ_c(1/u)/u. For extra gain g, use

    Θ₊(u) = Θ₁(u) + g Θ₁(4u)
    Θ₋(u) = Θ₁(u) + (g/4) Θ₁(u/4).

Then Θ₊(u)=Θ₋(1/u)/u. Use m₊=1+g and m₋=1+g/4 for the two constant terms. For plain rectangles both thetas equal Θ_c and both constants equal 1. Splitting the Mellin integral at 1 and transforming the lower half gives

    Λ(s) = π^(−s) Γ(s) Z(s)
         = −m₊/s − m₋/(1−s)
           + ∫₁^∞ [(Θ₊(u)−m₊)u^s + (Θ₋(u)−m₋)u^(1−s)] du/u.

For the one-dimensional version use Θ(u)=Σₐ exp(−πua²), m=1 and exponents s/2 and (1−s)/2 throughout, including the pole terms. That completed function is 2π^(−s/2)Γ(s/2)ζ(s).

In 0 < σ < 1 one may put the pole terms inside the integral as −m₊u^(−s) and −m₋u^(s−1). With x=log u these are the tails of a smooth integral on the whole real line folded at x=0. Apply the trapezoidal rule, summing those two geometric tails exactly on the grid. Use spacings 1/24 and 1/32, Gaussian terms through x=6, |a|,|b| ≤ 18 and 80-digit decimal arithmetic. Record real and imaginary parts of

    F(s) = √cosh(πt) Λ(s).

This rescales an exponentially small value. On σ=1/2, |F| equals |Z| by [the gamma modulus identity](https://dlmf.nist.gov/5.4.E4). Away from this line |F| is a rescaled diagnostic with the same zeros. The finite sums and shell deletion use Z units.

Require the two grids to agree within 10⁻²⁰ in F. Check the result independently with a shifted midpoint grid, and check the three analytic products and all other readouts against [Euler–Maclaurin evaluation of Hurwitz zeta](https://dlmf.nist.gov/25.11.iii) where applicable. Use 10⁻⁸ absolute tolerance for the independent ordinary floating-point checks. The numerical tolerances are validation tests, not rigorous error bounds. Keep any failures visible.

## Public reproduction

The original protocol above used [Andrew Odlyzko’s starting values](https://www-users.cse.umn.edu/~odlyzko/zeta_tables/).
This edition omits those inputs. It scans the completed one-dimensional
integral at quarter steps from 0 through 50 and bisects each sign change
110 times. The ten calculated heights round to the same 26 decimal places
as in the earlier calculation. The checker tests their order, range and
zeta residuals without consulting a table. This finite scan cannot establish
that a bracket contains only one zero or that none were missed.

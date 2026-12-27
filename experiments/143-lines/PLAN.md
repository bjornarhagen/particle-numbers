# 143 · Which transitions are forbidden?

[64](../64-balmer/) asked which hydrogen frequencies nearly share a harmonic. Here we ask a different question. Can the ring say **which changes can occur**? Compare a real atomic angular test, a linear measurement imposed on the ring and the actual cubic update. A Fourier mode number, a magnetic quantum number and the winding of a spatial polygon are separate labels.

## Hydrogen and a linear probe

Use the nonrelativistic one-electron description without spin or fine structure. For the electric dipole operator E1, the orbital rules are Δℓ = ±1 and Δm = 0,±1. The change in m depends on the component used. See [NIST's selection rules](https://physics.nist.gov/Pubs/AtSpec/node17.html) and [Fitzpatrick on hydrogen](https://farside.ph.utexas.edu/teaching/qmech/lectures/node122.html). Forbidden here means vanishing in this approximation. We make no statement about other radiation mechanisms.

Take upper principal levels n = 2,…,9. Compare every lower level n′ = 1 or 2 with n′ < n, including all orbital states ℓ = 0,…,n−1, m = −ℓ,…,ℓ and likewise for n′. Count ordered pairs once even if a rule fails. Independently evaluate the angular integrals without normalization factors. With z the cosine of the polar angle, the angular basis is proportional to

    exp(i m φ) (1−z²)^(|m|/2) d^|m| Pℓ(z)/dz^|m|

where Pℓ is a Legendre polynomial. Integrate against z and √(1−z²) exp(±iφ). The φ integral first fixes m′−m, leaving an ordinary polynomial integral in z. Predict exact agreement of its nonvanishing with the orbital rules. Ignore radial strengths and line energies.

On the 27-site ring identify m with the index of exp(i m θ). The two in-plane dipole multipliers exp(±iθ) connect indices differing by ±1 modulo 27. In this range there is no wraparound. Test adding a scalar multiplier to mimic the absent z component, and replacing the in-plane multiplier by exp(±2iθ). Count false positives and misses against the E1 angular test for each choice. Even a classifier given n,n′,m,m′ cannot be perfect. At each such label take the smaller of its allowed and forbidden counts as an unavoidable error. The 2p state with m = 0 and the 2s state have identical labels for a transition to 1s and different E1 permissions.

## An exact line created by the grid

The [72](../72-slips/) equation on N sites with spacing 1, time step 1/4 and damping 1/2 has the update

    17 uⱼ(t+1) = 31uⱼ(t) + uⱼ₋₁(t) + uⱼ₊₁(t)
                 −15uⱼ(t−1) − |uⱼ(t)|² uⱼ(t).

Here t counts steps. Start at u(0) = 1 and uⱼ(1) = 1+b exp(2iθⱼ) with θⱼ = 2πj/N. Equivalently, the initial centered velocity is (64b/15) exp(2iθⱼ). First consider a formal Laurent expansion in powers of exp(2iθ) without identifying any frequencies. The endpoints at step t ≥ 1 are

    A = (1−3^(t−1))/2,    B = (1+3^(t−1))/2.

Only the cubic can produce the next extreme exponents 2A−B and 2B−A. If the current endpoint coefficients are C,D the next ones are −C² conj(D)/17 and −D² conj(C)/17. The neighbor sum changes coefficients inside the old interval but cannot move its endpoints. This argument requires b nonzero.

For N = 3^k the first possible appearance of the **+1** Fourier mode occurs at t = k+1, when 2A and 2B both reduce to 1 modulo N. They are the only such terms and both endpoints have real coefficients for real b. Thus the predicted normalized coefficient (the sum divided by N in the Fourier readout) is

    (−1)^k (b/17)^((N−1)/2) (1+b).

This tiny term can disappear completely even with full nonlinear forcing. Test N = 9,27,81 and b = 1/2,1,−1,2 with exact spatial updates through k+2. Predict that b = −1 delays +1 by exactly one step. The first spatial polygon can be singular here, so do not infer a winding from this calculation. Repeat with the cubic removed, keeping the remaining equation linear. Predict no +1 at any step in the control. Also compare the sizes to the nominal binary64 precision 2⁻⁵². Small size alone does not establish rounding behavior.

For an exact test let Z stand for an Nth root of unity. Compute integer coefficient vectors cyclically in Z with one denominator per layer and evaluate conjugation by reversing exponents. The +1 coefficient is the average of the site values times Z^(−j). At a primitive Nth root it vanishes precisely if all triples of entries at indices a,a+N/3,a+2N/3 coincide. In fact 1+Z^(N/3)+Z^(2N/3) is the minimal polynomial. After substituting Z = 1+X this monic polynomial has constant term 3 and reduces modulo 3 to X^(2N/3), proving irreducibility by Eisenstein. Subtract the third block from the other two to store the residue.

## Changes of integer

For a general rotating kick use the same update with h = 36/N and d and γ as specified below, meaning the [centered recurrence](../115-protect/PLAN.md#the-recurrence) before specializing its coefficients. Start at 1 with velocity B exp(i(qθ+.137)). The first layer has the same form with velocity multiplied by d(1−dγ/2) and added to 1. With g = gcd(q,N), the field repeats every N/g sites. All terms of the update preserve this symmetry. Consequently every regular spatial polygon has winding divisible by g. More generally, if a shift by N/g sites on both initial layers multiplies the field by exp(2πim/g), the recurrence preserves this and the winding is m modulo g. The angle accumulated on one sector is 2πm/g plus a whole multiple of 2π. This exact rule does not generally limit a change to one turn.

1. With γ = 1/2 and B = 3 use q = ±1,±2,±3,±4,±6 on N = 36 and 72 with d = 9/N. At t = .5 in physical units predict winding q. Repeat with the balanced kick i B cos(qθ), which is fixed by reflection, predicting zero winding at every regular reading. Require every recorded winding through time 40 to obey the symmetry constraint. Test the more speculative prediction that the rotating kick still gives q at 40 for |q| ≤ 3 and zero at 40 for |q| = 6. Record the other results without an endpoint prediction. No all-time assertion is intended. An unresolved polygon fails the corresponding measurement.
2. To test loss of symmetry use the rotating kick at the first layer only. Write b = d(1−dγ/2)B, set d = 1/4, γ = 1/2 and use q = 2,3,4,6 on N = 35,36,37. At b = 1 the origin lies outside the translated unit-radius polygon unless it hits a vertex. As b increases, the bond j can cross only when its midpoint angle qθⱼ + πq/N + .137 differs from π by |δ| < πq/N modulo 2π. The chord equation gives b = cos δ / cos(πq/N). At each such crossing the winding increases by one. Group analytically identical crossings by reducing to N/g distinct midpoint angles with g copies each. Test the midpoint of every successive pair of distinct thresholds, plus 1 and 2. Predict only 0 and q for N = 36 but **every** integer from 0 to q for the other two N.

Save `angular.csv`, `modes.csv` and `turns.csv`. Use an independent checker for angular rules, exact coefficients and winding diagnostics. Record unresolved readings for spatial segments within 10⁻⁹ of the origin. The last two experiments use a classical driven launch. The ring has neither a Coulomb center nor a spontaneous-emission model. In particular the kick supplies angular dependence explicitly.

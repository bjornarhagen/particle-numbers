# 283 · Can randomizing two settings make the error vanish?

**Predict a positive average error floor even with exact probabilities.** Use the normalized pure d orbital of [270](../270-dipole/) and fix a target great circle C. Take the five coefficient squares to sum to one in that basis, leaving the basis functions at the scale printed there. Define

    gap(f) = min_{x∈C} |f(x)|.

Score a mistake when the reported |W| is wrong. Count abstention as failure. Each chosen axis gives the full labelled probability distribution for angular momentum. Measurements refer to identical copies. Strategies and decisions are measurable. A strategy may use a random seed independent of the state, choose its first axis, observe those probabilities, then choose a second axis using the first list. No other observations are allowed.

Draw the state from the unitary invariant probability on complex rays in dimension five, called Haar here. We predict constants η>0 and p>0, independent of the strategy, such that

    Pr(mistake and gap≥η) ≥ p.                                     (1)

In particular the conditional risk on that fixed gap class is at least p. This implies a worst-case bound as well. The prediction covers finite independent shots with at most two distinct settings since exact probabilities plus independent randomness can simulate those observations. It makes no claim for general quantum measurements.

In contrast, with **three** adaptive settings and any fixed gap threshold >0, we predict that finitely many independent shots per setting permit any positive error target uniformly on that class. We give no practical sample complexity. For the lower bound we predict a numerical guarantee only for one fixed pair of axes, separately from the uniform existence claim.

## Coordinates for the same prior at every setting

Use a unit coefficient vector modulo common phase. In any first-axis frame, the five probabilities P_j in decreasing m order are uniform on the simplex. Their density in any four independent entries is 24. Given them the four relative phases are independent uniform angles. To see this take five independent circular Gaussians, each with density exp(−|z|²)/π. The joint density is invariant under all unitaries. Squared lengths are independent exponential variables by polar coordinates. Changing to the total and four proportions multiplies volume by the total to the fourth power. Integrating the total gives 4!=24. Subtracting one angle from the others fixes the overall phase.

This calculation always refers to **one** prior, with rotations and frames used as coordinate changes. For (1) we integrate under this unconditional prior and keep mistake mass inside the gap condition. We never impose a fresh conditional prior after a choice of second direction.

## Regular pairs in the four phases

Fix the first axis. Choose a strictly positive P★ as constructed in [273](../273-twoaxes/), [278](../278-oblique/) or [279](../279-perpendicular/) according to its angle to the target normal. It is crucial that P★ works for **all** second choices for that first axis.

Use a smooth local transverse frame near the first axis. By reversal of outcome labels take the second tilt τ in [0,π/2] with a free azimuth on the circle. For τ>0 the second list is equivalent, for known P, to four differences

    G_k=−Σ_{i<k}(F_i−P_i)/(2 q_k sin τ),    q_k=√(k(5−k))/2,    k=1,…,4,

where F is the normalized second list. Use the real meridian convention of 278 by absorbing azimuth into the relative phases. At τ=0 these coordinates extend smoothly to the four adjacent products

    √(P_{k−1} P_k) cos(θ_k−θ_{k−1}).

The limiting coordinates are hypothetical extra information if the second axis repeats the first. A strategy can ignore them. This allows the same lower bound for actual repetition. All coordinates depend smoothly on the tilt, the meridian frame and the phases for positive P, including the limiting reading.

Call a point regular for the **readings** when the four by four phase derivative of G is invertible. This is distinct from a zero-free target. For any positive list these points are dense. At τ=0 this follows from the product of the four sines in the determinant. At τ>0 use the unscaled readings F₁,…,F₄, set θ₀=0 and write a_j=√P_j. In the real meridian rotation O of 278 the determinant has the following Fourier coefficient of exp(i(θ₁+θ₂+θ₃+θ₄)),

    a₀⁴ a₁ a₂ a₃ a₄ ∏_{i=0}⁴ O_{i0}.                                 (2)

Indeed each derivative factor must have total degree +1 in the phase exponent, so every edge goes from a positive index to zero. The four factors i multiply to one, and the remaining minor on 1,…,4 equals the cofactor O₀₀ since O has determinant one. All entries in column 0 are nonzero. A nonzero trigonometric polynomial cannot vanish on an open set by successive one-variable restriction. Changing the phase origin or angular coordinates preserves regularity.

We need pairs at P★ with identical G, both regular for readings, positive gaps and opposite winding magnitudes zero and two.

* In the signed volume cases of 273 and 278 use the nonzero integral already proved. The two open colors U,V cover the phase torus except for a null set. The pushforwards of the signed determinant measures restricted to U,V are negatives of each other by periodicity. One is nonzero, so both are. Each is concentrated on the image of its regular points because the derivative determinant is zero elsewhere. These images are open by the inverse function theorem. They must intersect. Invertible affine coordinate changes preserve this nonvanishing argument. For τ=0 use the same proof in the rescaled coordinates. In 273 the unweighted coefficient has nonzero t⁴ term, t=tan(τ/2), and the transformation to G has determinant a nonzero smooth factor times t⁻⁴. In 278 the near-repetition calculation already gives a nonzero integral in G at τ=0.
* In the reflected cases of 278 and 279 the paired phases are related by an invertible reflection preserving all the readings. At τ=0 it still preserves the limiting products by taking the limit along the chosen meridian. A strict difference of the two target answers persists on a phase neighborhood, so we can choose a regular point there. Differentiating the symmetry gives regularity of its partner.
* In the meridian cases of 279, retain the invertible derivative at the second partner D. The finite-ε solutions from the local inversion proof have invertible derivative by convergence in the scaled coordinates. The same subsequence contradiction therefore proves this stronger property for every tilt τ>0 for all sufficiently small ε. At τ=0 the limiting coordinates agree up to fixed nonzero factors and reordering with map (4) of 279 at d=0. The same strict comparisons persist at small ε and D has full rank. In any of these cases perturb the first partner A to a nearby regular point using (2) or the sine product. Adjust D by local inversion. Both remain regular for the readings with their original strict answers.

## From a pair to average error

At each such pair keep the first axis, P, second tilt and azimuth as parameters. The inverse function theorem at both points gives small parameter neighborhoods and one common open box of G values. Every value in the box has two smooth inverse branches there. They stay on distinct sides of the winding decision, and shrinking all boxes with closure inside the neighborhoods gives a positive common lower bound on the target gap by continuity. Local phase charts can be taken disjoint. Bound both absolute forward phase determinants above by some finite M>0 on the closed boxes.

For every fixed choice of those parameters the Haar phase mass on **each** branch over a measurable subset of the box is at least

    volume(subset) / ((2π)⁴ M).

This is the change of variables formula. The decision is the same for both branches at identical P,G, including when G is ignored at repetition. Thus summing the wrong mass from the two branches gives at least the whole box volume divided by (2π)⁴ M. This argument only needs measurable decisions, including choices discontinuous in the readings.

For a fixed first axis cover the compact second-parameter cylinder by finitely many such neighborhoods. Intersect the corresponding neighborhoods of first axis and P★. Take the smallest of the finitely many phase risk and gap bounds. This leaves a positive risk lower bound and a common open box in P for all second choices, even as the second choice varies with P. Integrating over that box multiplies the bound by 24 times its four-volume. We need no measurable selection of inverse branches as the parameters vary. The actual error event is measurable and each phase integral satisfies the same inequality separately.

Finally cover the compact sphere of first axes by finitely many of the resulting first-axis neighborhoods. Taking both minima gives (1) with fixed positive constants. Arbitrary meridian frame conventions at the poles are harmless because the proof is local on the first sphere and uniform in the second azimuth. Integrating over the independent random seed proves (1) for randomized strategies. Consequently for each strategy there is a state in the gap class whose error probability is at least p. This reasoning needs no prior adapted to that strategy.

## A numerical lower bound for one fixed pair

This part concerns **only** first z, second −x, target the z equator. It gives a conservative positive lower bound by elementary estimates. Use these coefficient vectors, dividing both by √N with N=229/25 and d=6/5,

    A=(1,1,√(3/2)d,1,2i),
    D=((−3+4i)/5,1,√(3/2)d,1,(8+6i)/5).

Both lists should be

    first    (25,25,54,25,100)/229,
    second   (109,500,606,500,1949)/3664.

Indeed the outside coefficients u,z₄ sum to R=1+2i and have equal lengths across the states. D reflects both of A's outside entries through the line of R. Write U=u−z₄, S=v+w, V=v−w with v,w the two interior neighbors of the center. In both states S=2,V=0. Use the four coordinates H=(F₂,F₁+F₃,F₄−F₀,F₁−F₃) of the second list. Before dividing by N they are

    3|R−d|²/8, (|U|²+|V|²)/2, Re((3d+R) conj S)/2, −Re(U conj V).

The equatorial ellipse is (u exp(2iθ)+z₄ exp(−2iθ)−d)/√N. The real-linear map L(z)=uz+z₄ conj z has singular values 1,3 and reverses orientation. The squared lengths |L⁻¹d|² are 4/5 and 884/625 respectively. Thus |W|=2,0, and both gaps exceed 1/32 since the minimum distance is at least |1−|L⁻¹d||/√N.

Use θ₂=0 and order the phases and independent probabilities by indices 0,4,1,3. Predict at both centers the inverse of the phase derivative of H has maximum absolute row sum ≤64.

Take closed boxes of radii a=2⁻²⁴ for P and b=2⁻²⁰ for H in maximum norm, centered on the displayed lists in these coordinates. Use phase boxes of radius ρ=2⁻¹² about each state. All probabilities in the P boxes exceed .09. The fifth probability changes by at most 4a. Therefore the coefficient vector changes in Euclidean norm by at most 8a at fixed phase since √20/.6<8. The phase variation adds at most ρ. The gap on the equator decreases by at most 2(8a+ρ) by the basis norm, so remains above 1/64.

Each H entry is an expectation of a Hermitian matrix of operator norm at most one. It changes by ≤16a at the phase center. Each phase derivative entry is twice the real part of a pairing between the state and its phase derivative through that matrix. Both vectors have norm at most one and both change by ≤8a+ρ. Thus derivative entries change by ≤4(8a+ρ). Subtract the residual H minus desired data multiplied by the inverse center derivative as a map of the phases. Its Lipschitz constant in maximum norm is at most

    64 · 16 (8a+ρ) < 1/2,

and its center displacement is at most 64(16a+b)≤ρ/2. Contraction supplies the two disjoint branches, each unique in its box and with invertible derivative since the rescaled derivative differs from the identity by less than one in norm. Entries of the forward phase derivative are bounded by 2, so its determinant has magnitude at most 4⁴=256 by the row norm bound. This gives the unconditional error mass at gap ≥1/64 for the fixed pair of settings of at least

    24 (2a)⁴ (2b)⁴ / ((2π)⁴ 256) > 2⁻¹⁸³.

This tiny bound expresses existence. It does not estimate the typical error or the optimal uniform constant in (1).

## Why three can reach arbitrary confidence

At a fixed positive gap threshold the two closed classes of rays have distinct |W|=0,2. Winding is locally constant on zero-free loops by the straight homotopy and the degree-two ellipse admits only these magnitudes. The classes are compact since the gap is continuous. If either is empty there is no decision to make.

Use [272](../272-adaptive/) at spin two. Choose first z and real meridian t=1/2 as verified there for degree m=4. At most r=70 rays give any two lists. The menu of 1+40 binom(70,2) third axes separates each list by the highest-outcome probability at one of the axes. This implies a positive common probability tolerance λ on the gap class.

Given two estimated lists, keep all candidates within λ in every entry. Use the first axis in the menu on which every opposite-label pair retained differs by **more** than 2λ in the third reading. Such an axis exists for all sufficiently small λ. Otherwise take bad data as λ decreases to zero. Select one offending pair per menu entry. By compactness and finiteness take simultaneous limits. The resulting pairs share the same two exact lists, yet every third choice fails to separate a pair. This contradicts 272. Failure of a menu entry is a closed condition on the data by compactness of the states and the weak inequalities defining failure. Thus choosing the first usable entry is Borel. Retain candidates within λ also of the estimated third reading and take the common answer if nonempty. Existence of a surviving label is again closed for fixed third axis. Use a fixed default on empty data.

For M independent copies at each setting, each estimated probability has variance ≤1/(4M), conditionally also after choosing the third setting. The union bound over 11 estimates gives error probability ≤11/(4Mλ²) by the second-moment bound. This can be made arbitrarily small uniformly. No lower bound for λ or viable number of copies follows from compactness.

## Checks and rejection

No scoring pilot. The explicit pair was designed analytically to have two independent outer phases, identical inner phases and distinct turning labels. The powers of two for the fixed-pair calculation come from preliminary norm estimates. Use two independent standard-library implementations with no data inputs. Save `stars.csv` and `controls.csv`.

1. Check (2) for a_j=1 before normalization at signed t=±1,±1/2,±1/8,±1/64. Predict the coefficient is 4√6 (t/(1+t²))¹⁰. Compare direct Fourier expansion of the phase determinant with orthogonal cofactors. Verify it vanishes after a first amplitude is removed. Also verify its order at zero exceeds four. The whole rescaled determinant still survives there. Check the adjacent-coordinate derivative product, with opposite examples at phases θ_j=jπ/2 and θ_j=0 where the determinants have magnitudes one and zero before normalization.
2. Check the two fixed lists, gap and winding certificates, the four H entries and both exact phase Jacobians including inverse row norms. As a countercontrol set the last slot of A to 2 real while keeping all other entries. Predict a singular derivative. Verify every box estimate and the numerical lower bound using π<22/7.
3. Check 251 nonempty minors of the proposed two-setting matrix at t=1/2 and predict none vanish. At t=1 predict at least one zero. Verify the third menu count. These finite checks are auxiliary to 272, whose finite-list argument is required.
4. Retain misses. A singular branch or null gap in a required case affects (1) if no other branch is established. A failure only of the explicit inverse bound or the finite example leaves the compact argument separate. A mistake in the Haar integration, parameter cover or handling of arbitrary adaptive choices withdraws the risk claim. No empirical sampling test can replace those steps.

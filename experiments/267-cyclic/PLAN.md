# 267 · Can one angular momentum distribution reveal the turn?

**Prediction.** A single distribution along the specified normal suffices for a pure cyclic state of degree two. The probability of zero alone should determine the winding magnitude, including whether the path hits a zero. The difference between the two outside probabilities should give the sign when the phase turns. Test the same inference in the larger class with zero mean angular momentum. We expect a strict counterexample even when the entire distribution is given.

## The sphere and the physical question

Use the pure angular model of [254](../254-octupole/) and [261](../261-outcomes/PLAN.md#five-probabilities-and-the-winding). For an atomic d orbital at one radius with nonzero radial factor, the sphere records spatial directions. A spin-2 spinor also has five complex coefficients. In the spherical-harmonic representation put these in front of the five orthonormal Y₂ₘ in the same m order. That sphere describes **internal directions** for a spinor at a fixed point. Use mean intensity one in our calculations, which rescales the usual unit-integral angular function by √(4π).

[Xiao and colleagues, Fig. 1 and Methods](https://www.nature.com/articles/s41467-022-32362-5) use the spherical-harmonic and Majorana representations of spin-2 phases and give the cyclic representative (1,0,0,√2,0)/√3 in descending m order. They also study vortices in a gas. Here we trace a great circle on the angular sphere. The eight zeros below belong to the spherical-harmonic function. The four vertices of their Majorana constellation refer to a different polynomial. A circle in the internal representation describes neither a spatial path around a vortex core nor the trajectory of an atom.

In the same paper, [Fig. 3 and its discussion](https://www.nature.com/articles/s41467-022-32362-5#Fig3) illustrate why relative phases and checking a preparation matter. A single population list does not generally certify a cyclic state. We apply no winding claim to measured clouds or a nominal preparation.

## What one axis keeps

Let ω=(−1+i√3)/2, C=(1,ω,ω²), and use the angular field

    f(X,Y,Z)=X²+ω Y²+ω² Z²

up to rotation, conjugation and a common nonzero complex factor. Conjugation here is also a rotation, by swapping Y,Z and reversing X. Choose a unit normal n=(x,y,z) in these axes. Orient the great circle by n×r at position r. Write P_m for the probability of m along n, in units ℏ=1, and put

    q=(x²,y²,z²),    h=Σ qᵢ²,    D=P₂−P₋₂,    Sⱼ=Pⱼ+P₋ⱼ.

Use f as written first. Its diagonal matrix M has squared Frobenius norm 3, with ‖Mn‖²=1 and |nᵀMn|²=|C·q|²=(3h−1)/2. By 261 the central weight before normalization is (3/2)|nᵀMn|². The sum at ±1 before normalization is twice the squared length of the transverse part of Mn. The difference at ±1 is four times the signed area of its real and imaginary vectors, which is n·(Re(Mn)×Im(Mn))=3√3 xyz/2. The angular momentum vector vanishes by 254, so the two differences have ratio −2. Thus

    P₀=(3h−1)/4,      D=−√3 xyz,
    S₁=2(1−2P₀)/3,    S₂=(1+P₀)/3,    P₁−P₋₁=−2D.

Conjugation negates both differences. At n=(−1,1,1)/√3 this gives just m=2 and −1, with probabilities 1/3 and 2/3. Rotating the transverse frame adjusts their relative phase through a full circle. This identifies our rotation family with the cyclic spinor above, allowing an overall phase.

The four factors in the triangle test of 254 multiply to

    (a+b+c)(a+b−c)(a−b+c)(−a+b+c) = 1−2h = (1−8P₀)/3,

where a,b,c are the absolute components of n. Hence

| Central probability | Result on the oriented circle |
| --- | --- |
| P₀<1/8 | W=2 sign D |
| P₀=1/8 | At least one zero on the circle |
| P₀>1/8 | W=0 |

The first row has xyz≠0. In the middle row there are four zeros when D=0 and two otherwise, counting the eight corners (±1,±1,±1)/√3 that lie on the plane.

The three qᵢ are the roots with multiplicity of

    u³−u²+(1−h)u/2−D²/3=0.

Conversely a list obeying the displayed probability relations with three real nonnegative roots arises from the cyclic family. Take square roots of the roots and choose signs to give D. Thus the probabilities can reject that model, while agreement need not prove it.

The first four moments in increasing order are 0, 2, 6D and 6+4P₀. Compare q=(5,5,32)/42 and (20,20,2)/42, with all components of n positive. Equal products give the same first three moments but the triangle tests differ. The fourth moment alone determines magnitude. Conjugation on (1,1,1)/√3 tests loss of the sign from all even moments.

## Challenge with zero mean angular momentum

The real and imaginary quadratic forms of a pure state with zero mean angular momentum commute by [254](../254-octupole/PLAN.md). In common principal axes normalize the complex diagonal to squared length 3. Write it as

    A=α C+β conj C,     |α|²+|β|²=1,
    ρ=2α conj β,        d=|α|²−|β|²,       |ρ|²+d²=1.

Let m=C·q and r=|m|. This m is now a complex number. The transverse area scales by d. The central and transverse weights give

    2P₀ = r² + Re(ρ m²),
    S₁ = (2/3)[1+Re(ρ conj m)−2P₀],       D=−√3 d xyz.

If d≠0 this is an invertible real change of the two coordinates of the cyclic field with orientation sign d. So 254 still gives two turns for r²<1/4, a node at equality and no turns above. The sign of a turn is still sign D. For d=0 the field is real up to phase and every defined winding is zero.

### A false cyclic match

Take q=(19,10,1)/30 and positive normal components. Then

    m=(9+3i√3)/20,     r²=27/100,    ρ=ω/6,    d=√35/6.

These parameters are realized by α=√((1+d)/2), β=conj(ρ)/(2α). This wave gives **zero turns**. But Re(ρ conj m)=0, P₀=9/80 and D²=133/6480 with D<0. Thus it fits all the probability relations. For the proposed cyclic explanation the polynomial is

    u³−u²+31u/120−133/19440.

Check signs alternating at 0,1/10,1/2,1. This gives three distinct positive roots, so all five probabilities also come from a cyclic state with **−2 turns**. The two normal directions in the two sets of principal axes can be rotated to the same laboratory normal.

This ambiguity approaches the cyclic family. Keep arg m=π/6 and take r²=1/4+t/8, ρ=tω and d=√(1−t²) for small signed t. Use qᵢ=(1+2 Re(m conj Cᵢ))/3. The entries stay positive and distinct. We get 2P₀=r²(1−t), on the opposite side of 1/4 from r².
 At t=0 the inferred polynomial has three simple positive roots. Those roots remain real, positive and distinct by continuity for all sufficiently small |t|. Thus nonzero t of either sign gives a false match. Here the limiting target itself is nodal.

### A guarantee that survives the larger class

We predict two turns with the sign of D whenever **D²>1/18**. Indeed

    27 q₁q₂q₃=1−3r²+2 Re(m³)≤1−3r²+2r³.

The last expression decreases for 0≤r≤1 and takes value 1/2 at r=1/2. Since D²=3d²q₁q₂q₃, the test forces r<1/2 and d≠0. The cutoff is sharp for this test. Use cyclic states with real m tending down to 1/2 from above. They have no turns, and D² approaches 1/18. At equality a cyclic state can have a zero.

## Imperfect data

For a pure degree-two state suppose, independently of the probability measurements, that it lies within distance δ of a specified family of cyclic states. Precisely, assume some cyclic template differs by at most δ in the norm from sphere mean intensity after aligning global phase. Normalize both to unit norm. Reported P₀ and individual outside probabilities each have absolute error at most η from the true values. Use a tilde for the reported readings.

The true P₀ differs from the template by at most δ. Expand the difference of expectations of the central projector minus half the identity using the sum and difference of the states, and use operator norm 1/2. The contrast differs by at most 2δ by the same argument with norm one. Hence the template and observed threshold sides agree when |1−8P̃₀|>8(δ+η).

To transfer to the actual angular wave we must also keep its circle away from zero. Let d₀ be the smallest absolute dot product of n with any of the eight unnormalized corners. For the four triangle factors the sum of squares is four, so the absolute product of any other three is at most (4/3)³ᐟ².
 This gives d₀≥√3 |1−8P₀(template)|/8. Every point u of the target circle is at distance at least d₀/√3 from the nearest unit corner. In the original cyclic scale,

    Σ(|uᵢ|−1/√3)² ≤ 3 Σ(uᵢ²−1/3)² = 2 |f(u)|².

The unit-norm template has the extra factor √(5/2). Thus its magnitude along the circle is at least √5 |1−8P₀(template)|/16. A wave error of norm δ has pointwise magnitude at most √5 δ. Indeed the Frobenius norm of its trace-free matrix is √(15/2) δ by 261 and the norm of uuᵀ−I/3 is √(2/3). Straight interpolation avoids zero under the following sufficient rule.

* Require |1−8P̃₀|>24δ+8η to decide the magnitude from the reported side of the threshold.
* To give a nonzero winding its sign also require |D̃|>2δ+2η.

These are conservative deterministic bounds. They require independent knowledge of proximity to the cyclic family. No number of experimental samples or general test for that proximity is supplied.

## Exact tests

The prior 254 comparison and the explicit pairs above guided this plan. These are analytic predictions. No new sweep was used to set the tests. Use two exact implementations without staged inputs. Keep missed forecasts. Store `orbits.csv` and `controls.csv`.

1. Take every nonzero primitive integer vector in [−4,4]³, plus (2047,1024,1024), (2049,1024,1024), and normalize. Use both conjugate forms. For squared vector length N before normalization store P₀, S₁, S₂ and both signed differences multiplied by √(3N), all rational. Compare direct projection in frames against moments computed by acting with angular momentum on quadratic forms. Check each displayed cyclic identity and root factorization. Compare the triangle test with the target ellipse discriminant and turning sign from 254. Count the actual corners in the plane at equality.
2. At every tested vector evaluate the sufficient rule with δ=1/100 and η=1/1000. Use all eight independent signed endpoint errors ±η on P₀ and the outside pair for the cyclic data. Allow reported numbers outside [0,1] in this stress test. Require no mistaken decision about a turn or its sign. Count abstentions. Predict full decisions at all eight endpoints for (1,1,1), (3,1,1) and no decision even on magnitude at either added vector.
3. Require the two equal-product directions to match the first three moments but differ in magnitude. Test the explicit zero-dipole ambiguity by checking the central and transverse projections, the signed split via its sign and square, and the polynomial sign intervals. Also test t=±1/16, ±1/256 in the nearby construction, requiring three positive distinct inferred roots and opposite winding classifications. Here use exact signs of the cubic discriminant and the elementary symmetric functions. For the sharp cutoff test m=1/2 and m=1/2±1/256 with cyclic states. Check the identity for the product and the threshold inequality at every cyclic normal and in the ambiguous pairs.

A violation of any required probability identity, strict decision, model distinction or proof assumption withdraws its dependent inference. The finite grid measures neither the frequency of a random outcome nor performance on experimental data.

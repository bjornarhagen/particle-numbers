# How much has to change for a second reading to become exact?

Experimental · [Approximate reader](NEAR_READERS.md) · [Feedback rule](split_readers.py) · [Associativity](feedback_check.py) · [Program test](CHAIN_TEST.md)

**A change of 1/4,194,304 in a multiplication table can turn a reading of one quarter into a second exact arithmetic view while keeping the original view exact.** This example has twelve coordinates. The small number follows from the chosen basis and the length of the coefficient list.

## Name the price before optimizing

Use vectors in the basis 1,e,…,e^(m−1) with ordinary vector addition. Initially multiply with eᵐ=0. For a different bilinear multiplication measure cost by the **largest sum of absolute changes in a single basis product**. This is also the largest output change in coefficient sum norm over operands of sum norm at most one, by bilinearity and the triangle inequality. It differs from the full coefficient cube of the [local error study](NEAR_READERS.md).

Fix 0<|t|<1. Require the linear functional Fₜ evaluating the stored polynomial at t to preserve both operations exactly. Optionally keep F₀, the original ordinary reading, exact too.

If F₀ is protected, the new product of e and e^(m−1) must have constant coefficient zero and reading tᵐ under Fₜ. Each unit of coefficient change then contributes at most |t|. The cost is at least |t|^(m−1). Without protecting F₀ a unit can contribute one, so the lower bound is |t|ᵐ.

## Attain both prices

With F₀ protected, impose eᵐ=t^(m−1)e. Each high basis power eʲ with m≤j≤2m−2 becomes t^(m−1)e^(j−m+1). The table attains the bound, preserves the original reading and gives the second exact reading. With F₀ free, instead impose eᵐ=tᵐ. Each high basis product becomes tᵐ e^(j−m). The cost again attains the bound, and the original reading fails. Both products are associative because they are ordinary polynomial multiplication modulo a monic polynomial. The lower bounds needed no associativity assumption.

For the protected rule with general coefficient λ in eᵐ=λe, exact unital real readers on the whole algebra are evaluations at the real roots of s(s^(m−1)−λ)=0. Their restriction to the real constants is the identity, since a unital real field map preserves squares, strict order and rationals. Additivity and multiplication then fix all remaining values from the reading of e. Thus even m and nonzero λ give two real views. Odd m and positive λ give three, while odd m and negative λ give just one. At zero feedback only the ordinary view remains.

For m=12 and t=1/4, preserving the original view costs four times as much as replacing it. Rescaling the basis changes these numbers. It is the specified relation and the error norm that make the power law meaningful here. The checks compare all basis products and 1,472 associativity triples using exact arithmetic. The [program witness](CHAIN_TEST.md) makes this small distinction visible without measuring a tiny number at the final gate.

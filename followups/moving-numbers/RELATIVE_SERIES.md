# The full list of relative moments in a weak response

Experimental · [The first three moments](MOMENTS.md) · [Characteristic iteration](relative_series.py) · [Full expansion check](series_check.py) · [A finite five-coefficient reader](FIVE_WORDS.md)

**Three is a cutoff in the earlier approximation.** In the part of the outgoing velocity proportional to both sender amplitudes, the same model carries every divided moment of their separation. Each successive power of the squared coupling adds two. For the quartic carrier the shapes distinguish all of them in an ideal exact profile.

The statement concerns a mixed derivative of the solution with respect to two independent launch amplitudes. An ordinary finite-amplitude run also carries terms outside this derivative. The [finite construction](FIVE_WORDS.md) controls them separately.

## The formula

Keep the [two-stage wave equations](TRAVELLING.md) and the original supports and observation time. Replace the launches by A g and B h. Denote the coefficient of AB in p₂ by R. Set λ=ε²/16 and F(s)=∫₀ˢ f. Use

    Dₖ = ∬ (y−z)ᵏ g(z) h(y) dz dy / k!     and D₋₁=0.

Then

    R(s) = Σ over j≥0 of λ^(j+1) [
             f(s) F(s)^(2j) D₂ⱼ / (2j)!
             − F(s)^(2j+1) D₂ⱼ₋₁ / (2j+1)! ].

At j=0 this is λ f D₀. At j=1 this gives both relative terms of the [fourth-order response](MOMENTS.md). At j=2 it adds f F⁴ D₄/24 and −F⁵ D₃/120 times λ³. None of the steps uses integer labels.

## Derivation

Let S and Y integrate from zero in s and y. Write P=SY and D=S−Y, with D without a subscript denoting an operator. In the first link retain just the term linear in the first sender at B=0. The carrier strain is its free value f to this order. Write v for the first multiplier's A coefficient. The first detector displacement divided by ε/4 is P(fv) at that order. Substitution into the multiplier equation gives

    v = g + λ P(f P(fv)).

At B=0 the second detector is absent. At A=0 the second multiplier is free. Any feedback from the second detector into the first link brings another factor B, and the reaction on the second multiplier brings another A. Consequently the AB coefficient of the final negative velocity is precisely

    −λ (S+Y)[h D(fv)].

The jth coefficient of v in λ is F^(2j) Y^(2j)g/(2j)!. Indeed each application of P after multiplication by f integrates one power of F and one more y coordinate. In D(fv) the S contribution gives F^(2j+1) Y^(2j)g/(2j+1)! and the −Y contribution gives −f F^(2j) Y^(2j+1)g/(2j)!.

Every sample has y=4−s≥3. The S term of the final observation vanishes because h is zero there. The Y term integrates over all h. For r≥1, integrating h times Yʳg gives Dᵣ₋₁ by the separated supports, while ∫hg=0. This proves the formula.

Bounded inputs on the finite rectangle give absolute convergence of the linear recursion by the two factorials from successive integrations. For the nonlinear expansion around A=B=0 one can use the [positive coefficient bound](SENDER_GAP.md) for |ε|<1 after rescaling the fixed smooth launch directions to its envelopes. The majorant uses absolute values before any cancellation and bounds the sum over sender powers as well. The coefficient extraction thus agrees with differentiation.

## Which information is distinguishable?

For the quartic f=16s²(1−s)², F starts at degree three in s. The shapes for even moments start at distinct powers 6j+2. Those for odd moments start at 6j+3, j≥1. None coincide. At any fixed 0<|ε|<1, order the moments by increasing lowest spatial power, D₀, D₂, D₁, D₄, D₃, and so on. Take the first difference in this order. Its lowest spatial power cannot be canceled by later terms. Uniform convergence also holds in a complex neighborhood of s=0 by the same factorial estimates. Thus an exact mixed profile determines the entire moment list.

On the bounded separation interval the full list determines the signed separation distribution. Equality on polynomials extends to all continuous functions by uniform approximation. This does not determine the two senders separately. Even a common translation of both supports leaves the difference unchanged.

The independent check extracts every bilinear term of the original unabridged sixth-order calculation. A second check iterates the linear equations through coupling power fourteen. Reading arbitrarily high derivatives from noisy sensor data would be ill-conditioned. The mathematical distinguishability statement includes no noise stability.

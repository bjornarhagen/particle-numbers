# When a tiny response contains a second product

Experimental · [System](TRAVELLING.md) · [One encounter](BALANCED.md) · [Rational moments](moments.py) · [Independent field expansion](field_series.py) · [Three readings](TRIPLES.md)

**Two pulses can each have zero signed area and still produce a signal proportional, at leading nonzero order, to the product of their first moments.** The first moment weights every part of a pulse by its position. For a zero-area pulse this quantity is independent of the origin. It distinguishes an empty pulse from a positive lobe followed by a negative lobe.

The same calculation reveals a broader rule. The outgoing profile contains three low-order moments of the separation between the two inputs. The mechanism is a correction caused by the mutual forces. Dropping those forces in the free-wave approximation removes the extra readings.

## Notation and result

Use the [reciprocal equations](TRAVELLING.md) with two encounters and no relaunch. Write s=t−x and y=t+x. Give the incident strain f(s) support [0,1], first multiplier g(y) support [0,1] and second multiplier h(y) support [2,3]. Use continuously differentiable pulses extended by zero. At t=2 observe p₂ at x=2−s, 0≤s≤1.

F is the primitive of f from zero, J the primitive of F. Let M=∫g, N=∫h. For a multiplier a, write A for its primitive from the start of the slot and put Bₐ=∫a²A and Cₐ=∫a³. Define three numbers using the actual slot coordinates

    Dⱼ = ∬ (y−z)ʲ g(z) h(y) dz dy / j!      for j=0,1,2.

In particular D₀=MN. The profile has the following expansion, with all functions of s evaluated at the same position.

    p₂ = ε² f D₀/16 + ε⁴ W + O(ε⁶)
    W = −f (M³N+MN³)/1536
        −F (N B_g+M B_h)/128
        −J (N C_g+M C_h)/512
        +f F² D₂/512 − F³ D₁/1536.

The five shapes f, F, J, f F², F³ are independent for the quartic carrier used below. The leading reading is affected by a fourth-order term on exactly the same shape f. A spatial projection cannot separate those two terms. The two last shapes are distinct. The [receiver construction](TRIPLES.md) uses that difference.

If M=N=0 then D₀=D₁=0 and D₂=−(∫z g)(∫y h). Thus the integral of p₂ over [1,2] has leading term

    −ε⁴ (∫f)³ (∫z g)(∫y h) / 1536.

For φ(s)=16s²(1−s)² on [0,1], f=φ and both multipliers local copies of (1−2s)φ(s), the coefficient is −16/111628125. Either missing multiplier makes the exact answer zero. The response after the second multiplication thus distinguishes silence from a moving zero even in a full-window reading. A zero first moment as well removes this term. The next order then needs a new test.

## How both directions enter

The wave operator is 4∂s∂y. At order ε the first detector displacement is FG/4 with G the primitive of g. At the second encounter the first strain thus starts with −ε f M/4. Let H and K be successive primitives of G. Beyond the first slot,

    H(y) = ∫ (y−z)g(z) dz,    K(y) = ∫ (y−z)²g(z) dz / 2.

The [single encounter](BALANCED.md) calculation gives the cubic detector displacement w₃ by integration of 4∂s∂y w₃=fv₂+gq₂ there, where v₂,q₂ denote corrections of order two in that note. For 2≤y≤3 its spatial derivative is

    (∂y−∂s)w₃ = F³ H(y)/384
                  −[f F² K(y)−f M³/3−4F B_g−J C_g]/128.

The term F³ H comes from the opposite propagation direction. The attached second receiver also changes this strain at the same order. Put U(y)=∫₂ʸ h. The quadratic displacement of this receiver is −F M U/16. Applying the single-encounter strain correction with incident strain −f M/4 gives the additional cubic term

    (M/4) [ f U²/32 + F Uh/8 + J(Uh)′/16 ].

The second multiplier's own displacement correction first occurs at order four because its source is ε times a second-order displacement times a first-order strain. Through order four in p₂ the final operation therefore integrates both strain terms against −h/4. The other characteristic on the last observation diagonal has passed the free h support. Use ∫hU²=N³/3 and ∫h(Uh)′=C_h/2. This gives the displayed expression. Under ε↦−ε the first detector reverses and the second is unchanged. The uniform small-coupling expansion follows by iteration of the characteristic equations for bounded data on the finite time interval. A [separate bound](MARGIN.md) gives a quantitative version.

## Checks and interpretation

The separate expansion program integrates bivariate polynomials in s and the local y coordinate, carrying boundary data across the first slot, gap and second slot. It includes the reaction on the first detector. It compares every coefficient through fourth order on five polynomial launch families, including sign reversals and asymmetric shapes. The last two terms depend on relative positions. Translating the common origin leaves both D₁ and D₂ unchanged.

In ordinary mathematics the Dⱼ are the first three divided moments of a cross-correlation. The algebra of multiplying moments is standard. The question here is which parts of the correlation a particular moving detector exposes. We know the leading coefficients, including terms that interfere with the desired readings. This alone does not make the raw response a multiplication rule at finite coupling.

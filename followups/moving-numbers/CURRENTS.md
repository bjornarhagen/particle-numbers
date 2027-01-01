# When a wave undoes its own effect

Experimental · [Series](currents.py) · [Characteristic grid](current_grid.py) · [Discrete test](SPINS.md) · [A contrasting spring law](BALANCED.md)

**A balanced pulse can be invisible to every subsequent full crossing, yet still carry energy.** This holds exactly in a known nonlinear wave equation when both lobes travel along one internal axis with equal and opposite areas. A partial observation can distinguish them from silence.

## Which physics?

Use the classical equation in [Rajeev and Ranken, equations 1.4 and 2.1](https://arxiv.org/pdf/1603.08256#page=2) with speed one and coupling λ=2κ. This field has three internal directions and one spatial dimension. See also [Curtright and Zachos, section II](https://arxiv.org/abs/hep-th/9401006) on pseudodual chiral models. We use the equation as a mathematical model.

    Φₜₜ − Φₓₓ = 2κ Φₜ × Φₓ.
    s = t−x,    y = t+x,    R = Φ_s,    L = Φ_y.
    ∂y R = ∂s L = κ R × L.

A right-moving pulse supplies R(s,0), a left-moving one L(0,y), after translating the initial corner to the origin. Each can start independently on a separate interval. A lone pulse travels freely. The cross product is perpendicular to each argument, so |R| is constant along each right ray and |L| along each left ray. Both directions can change. The ordinary wave energy density (|Φₜ|²+|Φₓ|²)/2 is |R|²+|L|².

The characteristic equations integrate the same source along the two axes. For bounded continuous input they have a unique solution on each finite rectangle. On sufficiently small rectangles the integrals are contractions on a bounded ball. The two length bounds keep the required size uniform. Tiling extends the solution, including toward negative coordinates. The equality of mixed derivatives allows reconstruction of Φ up to a constant.

## A substitution proof at any coupling

Let the incoming right current be f(s)e for a fixed unit vector e. The opposite current may be any bounded continuous vector stream. Write F(s)=∫₀ˢ f. Solve once with constant incoming e over the entire range of F, including negative arguments, and call those solutions U,V. Then

    R(s,y) = f(s) U(F(s),y),     L(s,y) = V(F(s),y).

The chain rule verifies both equations and the initial currents. No inverse of F is involved. The integral of R over the complete right packet is the oriented integral of U between zero and the net area A of f. The opposite outgoing stream is exactly V(A,y). Even if the running area goes forward, backward and forward again, these two readings depend only on its endpoint.

With A=0 the opposite current is unchanged, point for point. The right current still has length |f(s)|. It can meet an arbitrary later sequence of left inputs in the same system. Include them in the original opposing stream. A sensor that cuts a packet short, a force acting midway or a measurement of energy can distinguish the preparations.

With straight incoming axes e₁,e₂ the same change applies in y, with signed area B. Both integrated outgoing currents acquire an identical vector increment D(A,B). Their difference is the original A e₁−B e₂. One linear measurement of that difference gives A+B. The e₃ component of D is generated during the encounter and vanishes under free motion.

## Where multiplication fails to be exact

For the perpendicular axes the series begins

    D₃ = κ A B − κ³ A B (A²+B²)/6 + O(κ⁵).

For unit areas at κ=1/5 the value is about 0.197313. The ideal bilinear value would be 0.2. Thus exact substitution at constant signed area does not by itself give exact unrounded multiplication.

For the series check, expand U,V for the constant inputs in powers of the two characteristic coordinates. At total degree n the power of κ is n. The coefficient of sⁱyʲ in U×V gives the next coefficient in U after division by j+1, and in V after division by i+1. Each current coefficient has norm bounded by the binomial coefficient choosing i from i+j. Indeed the product of two scalar majorants 1/(1−s−y) has coefficients (i+j+1) times that binomial coefficient. Integrating in either variable restores the bound. For q=|κ|(|A|+|B|)<1 the omitted integrated terms after degree n have norm at most |A| qⁿ⁺¹/(1−q). At n=16 the stated example has error below 2.87 × 10⁻⁷.

A separate finite grid used a positive pulse, a sign-changing pulse of the same area and a retraced zero. On 384 intervals the first two readings differed by about 10⁻⁷. The zero left the opposite stream unchanged within numerical precision, even while the integral of the absolute value of its own outgoing third component exceeded 0.25. The continuum statement follows from the change of variables. The next [grid experiment](SPINS.md) examines which identities are exact before taking any limit.

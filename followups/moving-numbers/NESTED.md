# A fixed probe and a growing set of windows

Experimental · [Independent launches and restoration](RESTORATION.md) · [Reader](nested_windows.py) · [Polynomial checks](window_polynomials.py)

**The product experiment can use the same probe at every capacity.** For example, at capacity 1000 a reader uses twelve nested windows on the middle lobe. Its dependence on the input bound comes from the number of windows and the gain. All windows are known before either sender acts.

Keep the [two rotation blocks](RESTORATION.md), each with zero net vector area. Fix the three right areas at δ,−2δ,δ with δ=1/40. For integer capacity N≥1 choose

    q = 2 ceil(log₂ N) + 3,     tⱼ = cos(jπ/q),    j=0,…,(q−1)/2.

Write β(z)=U(z,Y)·e₁ so β(0)=ab/N² for the two signed inputs a,b. In the formulas below B(r) is the integral over the middle lobe from area mark r down to −r. The reader has access to values of an odd function

    P(t) = −B(δt)/(2δ) = (1/2) ∫ from −t to t of β(δx) dx.

Take the odd polynomial through P(tⱼ), of degree at most q. Read its derivative at zero times N² and round. Explicitly use N² Σⱼ wⱼ P(tⱼ) with

    wⱼ = (1/tⱼ) ∏ᵢ≠ⱼ tᵢ²/(tᵢ²−tⱼ²).

This is interpolation in t² of P(t)/t. It uses exactly (q+1)/2 signed integrals. None requires sampling the point t=0.

## Why these windows

Let r=(q−1)/2. The signs of wⱼ are (−1)^(r−j). The [Chebyshev identity](https://dlmf.nist.gov/18.5.E1) T_q(cos θ)=cos(qθ) gives values (−1)ʲ at the sample points and derivative (−1)^r q at zero. Polynomial exactness therefore gives Σ|wⱼ|=q. Any weighted combination of point values on [0,1] exact for the derivative of **all odd polynomials through degree q** must have absolute weight sum at least q, by the same test polynomial bounded by one. This optimality is for that polynomial requirement. The actual launched family may allow a different reader.

## Uniform finite-probe proof

The derivative bounds in the [two-window experiment](RESTORATION.md) satisfy

    dⱼ(m) ≤ j! (1+m)ʲ,        vⱼ(m) ≤ j! (1+m)^(j−1) for j≥1.

In the vⱼ sum each term costs at most (j−1)! (1+m)^(j−1). There are j terms. Use that result in the dⱼ′ sum. Each term costs at most j! (1+m)^(j−1). Integrating j terms gives the bound. Start with d₀=v₀=1.

Taylor expand β(δx) through degree q. Since m≤19 the absolute remainder is at most (|x|/2)^(q+1). Integrating symmetrically kills the odd terms, leaving a polynomial of degree at most q with the correct derivative at zero. Each P sample differs from that polynomial by at most 2^(−q−1)/(q+2). The total bias after multiplying by N² is less than 1/16.

The raw B readings can each have absolute error 1/(50 N² q). Their total effect is bounded by 20 N² q times that error, or 0.4. The combined error remains below 1/2. The bound allows arbitrary signs and correlations, including overlapping windows. It assumes exact area marks, exact gains and exact angle preparation. The inverse cosines in the senders are still required. A physical receiver's precision, bandwidth and disturbance of the currents are open issues.

More windows trade hardware and clock accuracy for a better power of N in the raw error budget. The two-window guarantee can still be better at small capacities. Neither construction establishes an advantage over evaluating the product directly.

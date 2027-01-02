# Is a perfectly directed walk needed?

Experimental · [Equal contact rates](RING_WALK.md) · [Paired samples](RING_SAMPLE.md) · [Verifier](ring_bias.py) · [Control](ring_individual.py)

No. Give a particle of bias d a clockwise probability (1+d)/2 at each hop, independently. Require exchanging B and C to act as spatial reflection, with I,A fixed. At common hop rate this forces dᵢ=dₐ=0 and dᵦ=−d꜀. Equivalently any additive real drift odd under exchange is a multiple of b−c, by evaluating it on the four generators. The scale and even whether the drift is nonzero are free choices.

For particles with biases u,v the relative walk has rates α(1±δ) for δ=(u−v)/2. Reversing both directions leaves observations unchanged for a reflected launch. Reversing only one heavy in a like pair changes |δ| from zero to |dᵦ|. Redrawing the **type** independently and fairly before every step destroys this difference. The symmetry argument would not force anything about a walk with extra internal states or different step lengths.

## Exponential observation

Before contact, let G be the integral of the free return probability to gap zero against exp(−qt), q>0. Diagonalizing the two cyclic shifts on the n Fourier modes and pairing conjugates gives

    G = (1/n) Σ x/(x²+y²)
    x = q + 2α(1−cos θ),   y = 2αδ sin θ,   θ = 2πj/n.

At uniform start the probability of reacting before an independent Exp(q) clock is κ/[nq(1+κG)]. Starting at zero gives κG/(1+κG). Indeed if R is the free resolvent and e the zero-gap indicator, the reacted-before-clock probability vector solves f=κRe(1−f₀). Its zero component uses G, and the mean of Re is 1/(nq) by stationarity.

For n≥3 there is a nonzero sine. G therefore decreases strictly with |δ|. Increasing drift helps at a uniform start and hurts at a shared site for **every exponential setting**. For the visible probability multiply by the transform of the common newborn delay at the given individual bias magnitude. In comparing two different individual bias magnitudes that delay can also change. The strict ordering across magnitudes here concerns the first reaction. For like and opposite pairs at the same magnitude the delay cancels.

The modes explain the factor 2π. It comes from the periodic coordinates. The linear systems use only rational data for rational rates. No numerical match to a physical constant was sought.

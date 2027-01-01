# One direct reading on a tilted interval

Experimental · [Tilted stock and frequency count](TILTED_PROBES.md) · [Edge construction](tilted_window.py) · [Continuous alternative](tilted_continuous.py)

**A stock with no real Fourier zero can give the hidden number in one continuous average, even at unknown vertical bias.** This uses a different class of observations. The shape of the entire known density enters the calibration.

Use the [tilted interval](TILTED_PROBES.md) T with density exp(θx)/Z for |x|≤1, θ>0. The stock X=T−m is centered. With u=X+S, v=Y+bu, require X independent of (S,Y), |S|≤R<1 and E|Y| finite. For a weight f set y=u+m, g(y)=exp(θy)f(y−m). Conditional on S=s, the requirements E f=0 and E u f=1 become

    ∫ g(y) dy = 0,       ∫ y g(y) dy = Z exp(θs),

both on [s−1,s+1]. The first equation cancels the centering term in the second. They imply E v f(u)=b for every allowed preparation.

## The edge values are forced

Differentiate in s. The two edge values must coincide, and twice their common value must be Z θ exp(θs). Thus with d=1−R, A=Z θ/2 prescribe

    g(y) = A exp(θ(y+1))   on [−1−R,−d],
    g(y) = A exp(θ(y−1))   on [d,1+R].

These edge bands are disjoint. It remains to satisfy just two integrals at s=0. All other shifts then follow by integrating the derivative identities. Let E₀,E₁ be the prescribed zeroth and first moments on the edge portions inside [−1,1]. The central linear choice is

    g(y) = −E₀/(2d) + 3(Z−E₁)y/(2d³),     |y|<d.

For continuity instead join the two ends linearly and correct the two residual moments with multiples of 1−(y/d)² and y[1−(y/d)²] on the center. Their relevant integrals are 4d/3 and 4d³/15, and the cross terms vanish. The independent check implements this version. Extend f continuously outside the observed band as desired.

At θ=0.8, reducing d from 0.3 to 0.05 raises the slope in the first construction from about 134 to 29,555. In the limit θ→0 the prescribed bands vanish in amplitude and the central rule reduces to the linear [uniform reader](WINDOW_NOISE.md). The absence of a real Fourier zero matters for a single sinusoid. It does not prevent this specially shaped observer from using known drift bounds.

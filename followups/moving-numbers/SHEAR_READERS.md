# A Fourier zero lets one fixed reading return the second input

Experimental · [Three scalars](ROLE_LIMIT.md) · [Reader](shear_readers.py) · [Frequency and tilt controls](shear_errors.py)

**For a calibrated blank there is an exact test for when a single average of a fixed function can return b directly for every product a × b.** A frequency must exist at which the blank's horizontal profile cancels completely. This is a statement about one class of readers. The [mixed moment method](ROLE_LIMIT.md) still works without such cancellation, with more arithmetic at the observer.

## The experiment

Start with independent, centered, compactly supported real coordinates X and Y on a positive unit blank. A finished product has u=a+X and v=Y+bu. The ordinary vertical mean is ab. Ask whether some continuous F of at most polynomial growth satisfies

    mean F(u,v) = b     for every real a,b.

Only this one mean is allowed to compute b. The kernel may depend on the known blank. The function F can be nonlinear in the coordinates. The reading is linear in the packet distribution.

## Sufficiency

Suppose φ(k)=mean exp(ikX)=0 at a real frequency k. Necessarily k≠0. Use

    f(u) = (1−cos(ku))/u,   f(0)=0,    F(u,v)=v f(u).

The apparent singularity is removable. The program evaluates 2 sin²(ku/2)/u. The Y term averages to zero and

    mean F = b [1−Re(exp(ika) φ(k))] = b.

For X equally split at ±d choose k=π/(2d). This includes the case where a lobe lands exactly at u=0. Adding independent horizontal spread preserves the zero by multiplication of characteristic functions. A uniform blank on [−d,d] instead has its first positive zero at π/d. The constants reflect the chosen shape and units. A small residual |φ(k)| produces worst-case error |b| |φ(k)| over all translations. Nonzero conditional vertical bias adds its own term.

## Necessity

It suffices to test b=0 and b=1. If one reader succeeds, define

    h(s) = mean over Y of [F(s,Y+s)−F(s,Y)] − 1.

This continuous function has polynomial growth and h(0)=−1. Independence implies mean over X of h(a+X)=0 for every a. If φ never vanished, this would be impossible.

Here are the details of the Fourier argument. Use the transform with negative sign in the exponent. Multiply the last zero identity by a rapidly decreasing test function q(a) and integrate. Substituting s=a+X shows h integrates to zero against every function mean q(s−X). For any smooth compactly supported frequency window W, choose q to be the inverse transform of W(ξ)/φ(−ξ). The quotient is smooth with compact support since X is bounded and the denominator never vanishes. Repeated integration by parts gives rapid decrease, so all exchanges of integrals are justified. Direct substitution gives mean q(s−X) equal to the inverse transform of W.

Take a smooth W with W(0)=1. Replacing W(ξ) by W(ξ/R) produces kernels Rw(Rs), where w is its inverse transform and integrates to one. Their integrals against h tend to h(0) by dominated convergence after changing variables, since w decays faster than every power. All these integrals were zero, a contradiction.

This is the Fourier division idea behind [Wiener's Tauberian theorem](https://encyclopediaofmath.org/wiki/Wiener_Tauberian_theorem). We gave the argument for this particular measure and growth condition. For the normalization see [Khoshnevisan's Fourier inversion notes](https://www.math.utah.edu/~davar/ps-pdf-files/Denmark07/Lecture3.pdf#page=3).

## What changes the conclusion

A known tilted blank needs recalibration. Dependence of Y on X can invalidate the proof and the simple reader. The necessity argument uses every horizontal translation and a growth restriction. A bounded range is a different problem. The numerical checks cover both smooth-frequency errors and one exactly correlated counterexample. They illustrate the identities, which do the work for continuous distributions. No claim of a new general Fourier theorem or a natural mechanism for preparing a cancellation is intended.

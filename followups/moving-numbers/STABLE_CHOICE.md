# Does stability select ordinary arithmetic?

Experimental · [The response](RELATIVE_SERIES.md) · [Exponential readings](FULL_READING.md) · [Gain calculation](stable_choice.py) · [Finite check](choice_check.py)

**In this experiment, a uniform bound on measurement gain can single out ordinary arithmetic.** There is no need to assume reflection symmetry. If an additive and multiplicative scalar reading is visible to the smooth senders and has bounded gain, it must be total signed area. It can be read with bounded gain exactly when the accumulated carrier passes through zero with a nonzero slope. Some carriers therefore admit no such reading.

This is a result about one specified measurement of a constructed system. The physical information used here is the complete part of the final velocity proportional to both launch strengths. Its extraction from actual runs and the cost of reading finite integers are [separate questions](CROSSING_WINDOW.md).

## What counts as a reading?

Use the [convolution algebra](FULL_READING.md) of compactly supported finite real signed measures on the line. The first and second pulses use local coordinates x=1/2−z and u=y−5/2. Each is supported in the unit interval centered at zero. Their actual separation is d=2+x+u. The recovered distribution of x+u is the convolution of the two local profiles.

Let T be a real-valued map on this algebra preserving addition and convolution as addition and multiplication. Require at least one nonzero answer on products of smooth pulses supported strictly inside the two local intervals. Without this requirement a rule that reads only the atomic part of a measure could ignore every experiment.

Use the [mixed response](RELATIVE_SERIES.md) divided by λ=ε²/16, for fixed 0<ε<1. Denote this normalized profile by V. We require some finite L satisfying

    |T(g) T(h)| ≤ L ‖V(g,h)‖∞

for all such smooth pulses. Here g,h name densities in their local coordinates. Bounded sets of pulse amplitude and slope suffice if we can always scale both inputs down. This is only a bound relative to silence. We allow nonlinear decoders. No continuity of T is assumed in advance.

## How the experiment constrains the algebra

The unit mass δ₀ reads one. Real multiples of it must have their usual real value because a unital field map from the reals to the reals preserves squares, hence order, and fixes the rationals. Thus T is real linear.

Fix one smooth interior pulse h₀ with T(h₀) nonzero. The kernel for V is bounded on the observation interval and the bounded range of separations. The gain bound therefore gives |T(g)|≤C∫|g| for smooth g inside the slot. This is continuity in the integral norm within that slot.

Write w(a)=T(δₐ). It is positive since w(a)w(−a)=1 and w(a)=w(a/2)². It multiplies under addition of positions. Small translations of h₀ vary continuously in the integral norm and stay inside the slot. Their readings are w(a)T(h₀), so w is continuous at zero. Consequently w(a)=exp(ca) for some real c.

Continuity on the slot extends to smooth densities on any one compact interval. Split a density by a fixed smooth partition of unity into finitely many pieces fitting in translated slots. Translation multiplies their readings by fixed finite factors. For an arbitrary compact signed measure μ, approximate μ*h₀ in integral norm by finite weighted sums of translates of h₀ on a common compact interval. Such sums follow by partitioning the support of μ into small intervals, since translations of h₀ are continuous in integral norm. Taking readings and canceling T(h₀) gives

    T(μ)=∫ exp(cx) dμ(x).

This is the familiar link between convolution and exponentials. For background see [Székelyhidi on spectral synthesis](https://arxiv.org/abs/2306.17438) and the [Laplace transform](https://dlmf.nist.gov/1.14). The present test uses the particular transfer coefficients of the wave equation.

## Which exponent survives?

Let K(d) be the normalized profile for one unit of weight at separation d. In the [series](RELATIVE_SERIES.md), replace Dₖ by dᵏ/k! and remove the initial λ. Fix a first pulse tending to a unit point mass at the center, and approximate any finite signed sum of point masses by the second pulse. The gain inequality passes to the limit by uniform convergence on compact intervals.

    |Σ aᵢ exp(c(dᵢ−2))| ≤ L ‖Σ aᵢ K(dᵢ)‖∞,     3/2 < dᵢ < 5/2.

As in the [ordinary gain argument](ORDINARY_GAIN.md), this defines a linear functional on the span of the kernels with norm at most L. Extend it by Hahn–Banach to the space of continuous profiles and call the extension A. The equality A(K(d))=exp(c(d−2)) extends to all real d by analyticity. The even coefficients force

    A(f F^(2j)) = exp(−2c) (2j)! c^(2j) / λʲ.

Here F is the primitive of f. For |f|≤1 all these shapes have norm at most one. If c is nonzero, the absolute values on the right eventually exceed every bound. A larger fixed bound on |f| only changes an exponential factor and gives the same contradiction. Hence c=0.

The [simple zero criterion](SIMPLE_ZERO.md) is then necessary and sufficient. For the carrier given there, the normalized reading has gain one at the center. The even coefficient at j=0 forces gain at least one under the same amplitude constraint.

## Scope

The conclusion holds for the fixed parameters, all smooth signed pulses and the whole mixed velocity profile. The necessity also applies to any hypothetical exact bounded-gain reader of the full nonlinear velocity on arbitrarily weak pulses, by dividing the gain inequality by the square of their common strength and taking a limit. Sufficiency for the full nonlinear equation does not follow from this limit.

A finite alphabet, additional fields, prior information about the shapes, or an error tolerance can change the answer. The alternative exponential perspectives remain legitimate arithmetic on the ideal distributions. The obstruction is to uniformly stable exact access through this observation.

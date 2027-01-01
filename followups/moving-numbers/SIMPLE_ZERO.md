# When one point isolates ordinary multiplication

Experimental · [Mixed response](RELATIVE_SERIES.md) · [Obstruction](ORDINARY_GAIN.md) · [Finite proof](simple_zero.py) · [Independent iteration](simple_zero_check.py)

**Changing only the common carrier can turn an unbounded-gain problem into a one-point measurement.** For the mixed derivative of the two-stage wave experiment, an exact uniformly bounded-gain reader of the product of areas exists precisely when the accumulated carrier F has a zero at which the carrier f itself is nonzero. This classification is for arbitrary smooth signed senders and a continuous carrier in the mixed-response formula. It concerns the full velocity profile at time two, fixed nonzero coupling below one and gain in the supremum norm.

## Both directions

If F(s₀)=0 and f(s₀)≠0, all the terms in the [mixed response](RELATIVE_SERIES.md) except λ f(s₀)D₀ vanish there. Divide by λ f(s₀). The gain is 1/|λ f(s₀)|. No shape information about the senders is needed.

Conversely suppose f vanishes wherever F vanishes. If f is identically zero there is no signal. Otherwise use the [bounded functional argument](ORDINARY_GAIN.md), which applies to any continuous carrier in this formula. Write H=F/max|F|. The continuous profiles f(1−H²)^m must have the same nonzero reading 1/λ for all m. They converge uniformly to zero. Near the compact zero set of F the magnitude of f is arbitrarily small. Outside that neighborhood |H| is bounded away from zero. This contradicts bounded gain, including for nonlinear readers.

## An interior crossing

For s in [0,1] take v=2s−1 and

    f(s)=(1−v²)²(1−7v²),     F(s)=32s³(1−s)³(2s−1).

Extend f by zero. Differentiating F gives f. The coefficient 7 comes from this derivative. The extrema in v² occur at 0, 3/7 and 1, giving values 1, −32/49 and 0. The amplitude bound matches the nonnegative quartic. At s=1/2 the accumulated area crosses zero with slope one. A sensor at x=3/2 at time two therefore reads the mixed area product after multiplying by 1/λ.

See the [finite-width extension](CROSSING_WINDOW.md) for a bound on the placement and width of the sensor.

## A separate finite-pulse calculation

Use any two smooth pulses in the original slots, each bounded by one with slope bounded by five. Let their areas be 2a/(15N), 2b/(15N) for signed integers |a|,|b|≤N with N≥1. These include the [original triples](TRIPLES.md), with other coordinates free. Set ε=1/2, α=1/(20N) and send α times each pulse. Observe the actual negative velocity p₂ at the same point. Multiply it by 1440000 N⁴ and round once.

The [absolute series estimate](SENDER_GAP.md) uses only |f|≤1 for the free carrier. Its k=1 bound gives 0.29 ε⁴ for the entire series beyond the leading term at unit sender strengths. All terms linear in each sender beyond the leading term cancel at this point. By the two sign symmetries [used for five coefficients](FIVE_WORDS.md), every remaining term has combined sender degree at least four. Their sum is bounded by 0.29 ε⁴ α⁴. Multiplying by the stated gain leaves at most 0.163125. Measurement noise bounded by 2 × 10⁻⁷/N⁴ adds at most 0.288. Together they preserve the integer.

The nonnegative carrier also permits finite approximate readings on limited input sets. The exact distinction here is for the complete mixed response, with no moment cutoff. The finite guarantee controls nonlinear leakage but does not remove it. Location errors and changes in the preparation are separate questions.

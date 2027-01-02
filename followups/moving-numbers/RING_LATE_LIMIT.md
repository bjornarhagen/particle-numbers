# A difference that survives larger rings

Experimental · [First encounter](RING_FIRST_MEETING.md) · [Contact delay](RING_MERGE.md) · [Finite clock](RING_CLOCK_LAWS.md) · [Verifier](ring_late_limit.py) · [Control](ring_late_limit_check.py)

Launch three copies of I or three of A at equal spacing on an n-site ring, n divisible by three. Each hops at rate one in its persistent direction. Each co-located pair reacts at rate one. II keeps one of the two headings fairly. AA becomes I with a fresh fair heading. After that, only the time of the last reaction matters. Read the chance that weight one remains at t.

With independent fair starting signs and t/n² → u > 0 the difference **A minus I tends to 3(S−Z)/16**, where S and Z are the pair and triple first-encounter survival limits. At u = 1/15 the two readings tend to 0.586572 for I and 0.671340 for A. These are model probabilities.

## From first meeting to first reaction

Write S₁,Z₁ for same-direction survival without a reaction by t, with two or three particles. Subscript ∞ means immediate reaction. For either F = S or Z, and 8 ≤ b < t,

    F∞(t) ≤ F₁(t) ≤ F∞(t−b) + 1.2/√b.

If a pair meets by t−b, its unreacted tail from coincidence is bounded by the [parallel pair estimate](RING_MERGE.md). An earlier reaction with a third particle also ends survival. Taking b → ∞ with b/n² → 0 proves the same limit for both rates.

For opposite directions, let h = mn for an integer m ≥ 1. The probability of no reaction within h from any gap is at most

    ε = exp(−h/4) + (2/3)^m.

Without killing, the number of relative jumps is Poisson with mean 2h. Its lower tail below h is at most exp(−h/4) by the exponential moment bound. The first mn jumps include m departures from coincidence in any full circuit count. To survive them the walkers must win m independent races with probability 2/3 each. This union bound needs no independence between the two events.

## All three start in the same direction

Follow tags on the three original I particles. On merging, the product carries both tags. For any chosen two tags, until they join, their carriers still hop at rate one each and react with one another at rate one at coincidence. Meeting the third cannot alter the direction. Thus the expected number of pairs of tags still apart is 3S₁. It is also 3Z₁ + 2U, with U the chance of exactly two particles left. Hence

    Pᵢ(equal) = 1 − 3S₁/2 + Z₁/2.

For A the first merger continues the original direction with probability 1/2. On forced reversal, let V be the chance that only the first reaction has occurred. The last pair now opposes, so a first reaction before t−h leaves at most ε risk of delay.

    Pₐ(equal) = 1 − 3S₁/4 − Z₁/4 − V/2
    0 ≤ V ≤ Z₁(t−h) − Z₁(t) + ε.

## Two start one way and one the other

For r > 0 the two majority walkers meet by h with probability at most

    g = 2 exp(h(exp(r)+exp(−r)−2) − rn/3).

Their lifted gap must move at least n/3 in one direction. Apply the exponential martingale for the difference of two unit Poisson processes, stopped at that displacement or h, to both signs.

Except with probability g+ε, an opposite pair reacts first by h. More precisely we need this first reaction by h before any majority meeting. Use potential independent walks, exclude any majority meeting up to h on these walks, and bound delay using one chosen opposite pair. At the first reaction the survivor points either way fairly under either input. If it follows the majority, continue the original majority pair's paths and reaction clocks. They had no earlier opportunity to react on the good event. If it follows the minority it usually completes within another h. For this last bound one can drop the future restriction on the original majority walks and apply the Markov property at the first reaction. Extending the fair coin and majority experiment over the exceptional paths gives, for t ≥ 2h,

    1 − S₁/2 − g − 2ε ≤ P(mixed) ≤ 1 − S₁/2 + g + ε.

With m near √n and r = n/(6h), both errors vanish and h/n² tends to zero. Continuity of the sine sums then also gives V → 0. Weighting the equal case by 1/4 and the mixed case by 3/4 gives

    Pᵢ → 1 − 3S/4 + Z/8
    Pₐ → 1 − 9S/16 − Z/16.

The control checks the tagged and reversal identities against the full finite generator for every placement on four small rings. The result depends on the specified reaction and heading rules. The scale n² comes from the relative motion of two walkers facing the same way.

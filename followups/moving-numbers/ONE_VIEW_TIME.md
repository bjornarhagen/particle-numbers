# Does a receiver without a deadline finish quickly?

Experimental kinetic calculation · [Four chambers](ONE_VIEW.md) · [Rate assumptions](CONTACT_ERRORS.md) · [Verifier](one_view_time.py) · [Control](pair_time_checks.py)

**The work takes exactly 4W contacts, and the time at fixed peak density grows on the scale of W in the specified mixing model.** The final pair sets a lower bound even when the first reactions are extremely fast. There is no physical rate measurement here.

Assume four closed, well-mixed chambers of common volume V. Each eligible unordered pair binds at rate κ/V independently, with the same κ for both types for clarity. Ignore preparation and delays in recording the signal. Measure time in V/κ units.

## One chamber

Start with i≥1 identities and 2m particles of type B. When j BB events remain, their rate is j(2j−1), unaffected by II. The mean time through the last BB is

    Σ 1/[j(2j−1)] from 1 to m = 2(H₂ₘ−Hₘ) < 2 log 2

for positive m, with H the harmonic sum. The last BB alone takes one unit on average. It leaves at least two identities. Clearing n identities down to one takes mean 2(1−1/n), by summing reciprocal pair counts. At most i+m identities remain after the BB stage, since II may already have spent some.

For m>0 the total mean is at least the BB mean plus one and at most the BB mean plus 2(1−1/(i+m)). The verifier solves the competing two-reaction recurrence with exact fractions for 650 starting pairs. At i=33,m=16 the mean is 2.7342 units, below the simple 3.3147 bound.

## A conservative deadline for all four chambers

For a sum of independent exponential waits whose slowest rate is one, condition on all the faster waits. The probability of still waiting at time s is at most exp(−s) times the product of λ/(λ−1) over the faster rates λ. This follows by applying the unit-rate tail to the remaining time, even if that expression exceeds one.

For BB the product telescopes to 3m/(2m+1) ≤ 3/2. For II from n≥2 it gives 3(n−1)/(n+1) ≤ 3. Empty stages cost zero. Use a time allowance log(1200) for the first stage and log(2400) for the second. Each failure probability is at most 1/800. Summing over all eight allowances gives at least 99% probability of finishing within **14.874 V/κ**. A fixed time cutoff is optional. The actual reader checks the observed weight.

The four chambers together start with weight 12W+4, and each particle weighs one or two. Total weight never increases. Thus choosing V proportional to W+1 keeps peak density bounded. There is at least one BB event whenever W>0. Its final wait alone establishes the matching lower scale. Allowing unequal rate constants replaces V/κ by the appropriate scale for each stage. Volume, mixing, perfect selectivity, particle preparation and readout accuracy remain experimental assumptions.

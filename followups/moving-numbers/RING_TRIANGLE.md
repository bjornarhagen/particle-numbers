# A sharp gap when the starts are far enough apart

Experimental · [Same and mixed headings](RING_LATE_LIMIT.md) · [Early timing comparison](RING_SIGN_CHANGE.md) · [Verifier](ring_triangle.py) · [Control](ring_triangle_check.py)

Start three copies of I or A with independent fair headings. Keep both rates one. Write G for the probability of weight one under **A minus I**. The limiting magnitude of G is at most **1/8** whenever the shortest cyclic separation d satisfies d²/n → ∞. The bound holds for any sequence of fixed observation times in this regime. It is sharp. The sign convention here is reversed from the early timing comparison.

## Where the bound comes from

With probability 1/4 all headings agree. At their first reaction I always continues and A continues half the time. So the laws can differ on at most half these histories. In detail, the difference conditional on agreement is (U−V)/2. Here U is the chance of two particles left in the continuing experiment, V is that chance with forced reversal. The two agree on whether the first reaction has occurred.

With mixed headings couple both experiments up through the first reaction. If an opposing pair reacts first, its output direction is fair for either label and the remaining motion up to the last reaction can coincide. The only risk is a majority pair reacting first. For h = mn, its probability is at most

    2h/d² + exp(−h/4) + (2/3)^m.

The first term uses the maximal inequality for the lifted parallel gap, a martingale of variance 2h. The others bound failure of a chosen opposing pair by h. Use independent free paths up to the first reaction. Thus at **every fixed deadline** the magnitude is at most 1/8 plus 3/4 times this error. Choose n ≪ h ≪ d² to make the error vanish. This argument also bounds the total variation distance between the *whole weight histories* by the same amount. It requires the same preparation and observation rule under both labels.

## Which geometries approach the bound?

For three fixed positive gap fractions and t/n² → u > 0, let Sᵢ be the three [pair survival limits](RING_FIRST_MEETING.md) and Z the triple survival limit. The tag count gives U → (ΣSᵢ−3Z)/2. V tends to zero. For mixed signs each majority pair has unconditional probability 1/4 and contributes a conditional reading tending to 1−Sᵢ/2. Therefore

    I → 1 − ΣSᵢ/4 + Z/8
    A → 1 − 3ΣSᵢ/16 − Z/16
    G → (ΣSᵢ−3Z)/16 = lim U/8.

There is a simpler way to make U approach one. Take even k growing, n = k⁸, sites 0, k⁶ and n/2, h = k¹⁰, t = k¹⁴. The near pair with equal headings reacts by t/2 with probability tending to one by the [parallel pair bound](RING_MERGE.md). Each far parallel pair meets by t with probability at most 2t/(n/2−k⁶)². The same estimate applies to each far pair of tags in the continuing process. Forced reversal after the near merger completes with probability tending to one since t/2 ≥ h.

Thus U → 1 and V → 0. In the mixed cases, the near majority pair finishes almost surely in the limit. Each far majority pair finishes with limiting probability 1/2. The readings tend to **1/2 for I and 5/8 for A**. This proves sharpness by a single sequence of finite experiments. It requires long times and large separations. For the [earlier opposite sign](RING_SIGN_CHANGE.md) the nearest pair instead has d²/n → 0. At fixed n both labels eventually leave one particle.

The verifier illustrates the separate fixed-fraction formula. The control checks the vanishing upper bounds along the integer sequence.

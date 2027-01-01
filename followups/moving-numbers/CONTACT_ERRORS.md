# How much orientation leakage can the compact receiver tolerate?

Experimental rate model · [Selective contacts](CONTACT_REDUCTION.md) · [Verifier](contact_errors.py) · [Control](contact_races.py)

**For 99% exact recovery on a twelve-letter match at t=2, the reverse rate must be below about 1.33 × 10⁻¹⁰ of the forward rate for the linear preparation.** For the two-input gate the ratio is about 3.97 × 10⁻¹⁸. These are calculated requirements. We have no measured interaction rates.

## A race with one extra contact

Assume full delivery and a closed, well-mixed vessel of volume V. Use the [pair-count propensity model](https://pmc.ncbi.nlm.nih.gov/articles/PMC2693469/). Take rates αab/V for AB, βab/V for BA, and γc(c−1)/(2V) for CC, with α,γ positive. Identity removal can proceed independently and finishes eventually. Common rescaling of all rates changes the time scale. It leaves the AB probability p=α/(α+β) at each orientation choice unchanged.

Only BA changes D=b−a and every such event increases it by one. Exact recovery of the intended terminal packet therefore requires no BA. A clean run has exactly

    M = c+2 min(a,b)−1

orientation choices from a seeded start. At each choice the conditional probability of the right orientation is p, regardless of intervening CC and identity contacts. Exact probability of recovery is p^M. For M>0 the required ratio for target probability h is β/α ≤ exp(−log(h)/M)−1.

The linear case has 75,495,423 such choices at length twelve. With a fixed positive reverse fraction the chance of exact recovery tends to zero as M grows. Fast mixing or extra time alone cannot fix this.

## False matches are directional

For D>0 a false C is impossible. For D<0 put x=2b+c−1 and y=−D using the initial counts. For x≥1 the probability of a terminal C alone is

    choose(x+y−1,y) p^x (1−p)^y.

To see this, track J=2a+c and K=2b+c. AB lowers both by one. BA lowers only J by two. CC leaves both fixed. Another orientation choice is eventually available exactly when both are at least two. If one sign is absent then c≥2 is needed to regenerate it. When J=K=1 only C remains among the active particles.

A false match therefore needs x forward contacts and y reverse contacts, ending in a forward one. Every such interleaving is feasible since the remaining final forward step keeps both counters at least two until it happens. If x=0 no such run exists. The last-contact exception matters. On a genuine match, reversing the last A+B leaves B alone, which also reads w=2. The exact-packet success probability above does **not** describe a sensor that confuses B and C.

The smallest example is 2A+B. BA then AB produces a false C with probability (1−p)p. With y=1 the probability is largest at p=x/(x+1), approaching 1/e as x grows. This constant follows from optimizing a sequence of trials. It has no measured physical significance here. The control integrates the exact competing rates recursively for 990 small cases.

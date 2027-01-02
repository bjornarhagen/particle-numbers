# Which part of the rare delay would an experiment see?

Experimental control · [Rare-delay model](PIVOT_TIME.md) · [Always-available comparisons](SINGLE_OBSERVER.md) · [Verifier](rare_control.py) · [Control](timeout_control.py)

The large change in mean time comes from runs that a finite experiment may discard. In the alternating reference experiment fix H≥1 and let ε decrease to zero from above. Let T be the comparison time. For any fixed x>0,

    Pr(T > x/ε) / ε → (H−J_H) exp(−2x) + (H−1) exp(−x),

where J_H is the Hth harmonic number. The two terms are the two possible forced waits after a wrong choice. A first voluntary mistake in position zero has total leading probability ε(H−J_H) and leaves a wait at rate 2ε. A first voluntary mistake at one gives ε(H−1) and a wait at ε. All other waits in these histories have rate at least one. Histories with two voluntary mistakes have probability O(ε²), and the no-mistake history has an exponentially small tail on this scale.

## A timeout changes what we estimate

Stop a trial after an independent exponential timeout of rate cε, with c>0, if still unfinished. Record time spent, including unfinished trials. Its limiting mean is

    J_H + J_(H−1) + (H−J_H)/(2+c) + (H−1)/(1+c).

During a forced wait the competing clocks add their rates. The chance of timeout before reaching that wait on a single-mistake path tends to zero. The same finite-path bounds used for the [original mean](PIVOT_TIME.md) control all other contributions. At H=10 the limiting untruncated mean is 18.2935, becoming 12.6149 for c=1 and 7.1654 for c=10. At any fixed time cutoff the expected capped time instead converges to the capped zero-error value by bounded convergence.

An independent implementation computes the transform E[exp(−sT)] by summing transition rates times successor transforms and dividing by total rate plus s. The expected capped duration is one minus that transform, divided by s. The exact recursion at ε=10⁻¹⁰ matches 45 limiting predictions within 10⁻⁶. The control expands every branch at H=2.

## A design without the effect

In the single-packet reader that tests agreement **after** allowing all partners, every remaining heavy can meet the reference. Give each such pair a unit rate. Even an additional route of rate ε with identical products and destinations simply changes mean comparison time after selection from J_H to J_H/(1+ε). More generally, for fixed H with a positive lower bound on an available rate at every unfinished state and a bounded number of events, means are continuous in the rates by finite recursion. The singular case admits a reachable state whose last useful rate tends to zero.

A timeout is an added control and can leave the trial unfinished. It does not repair incorrect votes. The comparison concerns which mean an observer estimates.

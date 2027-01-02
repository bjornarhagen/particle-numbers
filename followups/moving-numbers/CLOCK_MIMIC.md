# A slower reaction or a variable observation clock?

Experimental · [Two heavy particles](FINITELY_TIMED.md) · [Shared-reference test](SHARED_RANDOMNESS.md) · [Verifier](clock_mimic.py) · [Control](clock_covariance.py)

**At a single setting a variable clock can imitate a slower reaction exactly.** Even the full histogram of stopped weights can be identical.

Start with one heavy pair. A hidden contact of rate r produces I, A and one heavy. The next two total rates are three then one, so the observed weight is 4, 3 or 2. Weigh at an independent exponential time of rate q in units of the light-pair rate. The probabilities are

    u(q)=Pr(2)=3r/[(q+1)(q+r)(q+3)],
    Pr(3)=q u(q),      Pr(4)=1−(1+q)u(q).

For fixed rates one can recover q as Pr(3)/Pr(2). Set p=Pr(2)+Pr(3). Then r=pq(q+3)/[3−p(q+3)]. This uses two frequencies, so it costs more than keeping only the drop bit.

## The ambiguity

With r=1 let the clock rate independently take values one and three with equal probability in each trial. The histogram is (7,9,48)/64 in increasing weight order. Exactly the same law results from a fixed rate r=5/7 and a fixed clock q=9/7.

This direction of bias is general. Suppose r is fixed but the positive clock rate Q varies. Write U=E[u(Q)] and give Q a new probability law weighted by u(Q)/U. Its new mean is q*=E[Q u(Q)]/U. Under that law the new mean of 1/u(Q) is 1/U. The reciprocal function is strictly convex on positive q. Thus 1/U≥1/u(q*) with strict inequality for a nonconstant clock. At q* the probability u increases continuously from zero with r. A unique effective rate r*≤r therefore gives the two observed probabilities U and q*U, and hence the entire histogram. This does not apply if the clock realization itself is recorded.

## A false shared signal

Run two copies of the same pair, independently conditional on the same Q. Their two drop indicators have covariance Var[1−Pr(4|Q)]. The example above gives exactly 1/64 even without sharing a particle reference. Conversely if both arms face the same distribution of Q, the average chance of a drop still increases strictly with r. A relative order can survive even when absolute calibration fails.

The verifier checks 3,150 rational mixtures. The separate calculation compares the formulas to 30 full table distributions and checks the shared-clock example. Varying a measurement window and asking which limits remain valid was prompted by the [detector discussion in a separate mathematical setting](https://github.com/openai/math/blob/main/lean/docs/391.md). The calculation here concerns a finite collision model and contains no gravitational dynamics.

# What can we remove from the four experiments?

Experimental lower bounds · [Reader](ONE_VIEW.md) · [Unordered cells](NO_ORIENTATION.md) · [Verifier](one_view_bounds.py) · [Control](one_cell_histories.py)

**Four chambers are necessary at linear scale when only changes of weight are visible.** At least one chamber must allow more than one unordered pair. Both bounds are attained by the same reader. A sensor that reports contacts even when weight stays constant is a different interface.

Observation starts after complete delivery of the prepared samples. Pulses, when allowed, report only the local consuming stage. There is no separate population count or record of the preparation products. [Counting those contacts](PREPARATION_PULSES.md) changes the conclusion.

## Why three changes of weight are insufficient

Use a fixed number k of independent chambers, ordinary positive polynomial preparations on identical copies with fixed stocks, complete delivery, fixed contact selections, arbitrary delays and no final signal. A chamber starts with weight at most C(W+1) for a fixed C where W is the original weight. Grant W itself to the observer. Starting weights are functions of W alone.

Every allowed cell in the binary table either leaves weight unchanged or lowers it by one. If only changes are visible, the record in each chamber consists of identical unit drops. Choose one complete run per input. At fixed W their final drop vectors must be incomparable under componentwise order. Otherwise the smaller history can be replayed by delaying the extra drops in each chamber of the larger one. Waiting longer cannot disambiguate.

Delete one coordinate. Incomparability makes this projection injective, giving at most (C(W+1)+1)^(k−1) records. But at weight W=4m the number of possible packets is

    Σ (s+1)(W−2s+1) over 0 ≤ s ≤ W/2,

by splitting s into b,c and W−2s into i,a. Even the terms s≤m give at least (m+1)³ packets. Thus k≥4. This is a bound on independently delayed, fixed experiments with linearly bounded starting weight. Adaptive interventions or superlinear preparations need their own analysis.

## Why one unordered contact type per chamber fails

Compare two positive packets differing only in their B,C split. Every ordinary preparation preserves equality of i,a,b+c across this pair, since w,u,v agree and determine those coordinates. Equal support is also preserved since coefficients are nonnegative.

* BB, CC and BC have no visible weight change.
* II or AA counts only an already shared coordinate.
* I with any different type removes I while the other partner survives, so only i and presence matter.
* With AB or AC choose the orientation retaining B or C. Every event then removes A, again giving equal histories.

This covers all ten choices even if different chambers choose different cells. The control checks 640 preparations and choices. No number of these single-cell experiments gives guaranteed recovery. The pair BB and II works because the invisible events create the stock for visible ones.

## What if we monitor only the two signed readings?

Let H=I+A+B+C. Both signed readings of H vanish. For inputs X and X+H every ordinary preparation gives equal signed readings, and the larger preparation contains the smaller componentwise. Reproduce any complete smaller run inside the larger one, leaving the additional particles untouched. Signed readings agree at every step, even with event reporting. The extra particles can be delayed past any finite decision. This excludes guaranteed general recovery by the signed readings alone under the same delivery and scheduling assumptions. Prior promises on the input family can change the answer.

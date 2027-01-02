# Can we use only one input copy per trial?

Experimental · [One clock and a common stock](RING_FIXED.md) · [Three frequencies](RING_THIN.md) · [Verifier](ring_stock.py) · [Control](ring_reflection.py)

Yes, if two different preparations are available. Compare X+I+Y with X+I+2Y, where all Y have the same type. Each trial uses only one original X. Keep the fixed exponential setting 1/5, choosing the retention probability from each preparation’s weight as before. This exchanges the extra input copy for two sets of trials, extra stock and a second retention setting. It still needs repeated copies.

Call Y type B. The ordinary three frequencies give the prepared light and heavy totals and a. The sole light, if there is only one, is supplied I. If just one heavy is present the heavy product is known to be zero. Otherwise the two products retrieved across preparations are

    r=(b+1)c,    s=(b+2)c.

Thus c=s−r. The total gives b. This identifies all four counts relative to the common stock. Independently changing the meaning of Y between the two groups breaks the equation.

## Why one fixed additive stock fails with one copy

Suppose any fixed stock has heavy counts s,t. Choose two inputs with the same light counts and heavy counts (t+1,s) and (t,s+1). After adding that stock the heavy counts are reflections. The entire anonymous weight laws coincide. For s≠t the original unordered heavy counts even differ. For s=t the ambiguity is the orientation itself, which matters across separately measured packets. Arbitrary fixed extra lights do not remove this obstruction.

This lower bound concerns one additive setting, one copy per trial, no retained marks, reflection-invariant motion and measurement, and no other view of the unprepared input except its weight. Doubling the input in [the other procedure](RING_FIXED.md) changes the parity constraint. It removes this particular ambiguity.

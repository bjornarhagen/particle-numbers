# Can the observer know the answer before someone says stop?

Experimental construction · [Trace obstruction](OBSERVATION_STOP.md) · [Linear preparation](BLIND_COMPARISON.md) · [Verifier](two_directions.py) · [Control](direction_traces.py)

**Yes. Use two independent preparations with the input ports exchanged. Inside each chamber permit only two C particles to meet.** Contact orientation no longer matters inside the receiver. Each chamber still requires a correctly ordered preparation and complete delivery.

Write Z(X,Y)=X(2I+B)+Y(A+2C) and D=b−a there. Its sign compares the two word indices including the length term. Prepare 2Z(X,Y) and 2Z(Y,X). In each, CC gives I+A+B. Observe

    J = (4v−w−3u)/6 = a−b−c.

This uses only the three scalar readings. Every event increases J by two. Each chamber starts with an even number of C, so all C disappear if available contacts continue. Since CC leaves b−a unchanged, the limiting readings are −2D and 2D.

| Current left and right readings | Safe conclusion |
| --- | --- |
| Left positive | The first index is smaller |
| Right positive | The first index is larger |
| Both zero | Equal words |
| Anything else | Wait |

Neither reading can pass its own final value. Both can reach zero together only when both limits are zero. Every run that makes progress eventually gives an answer. The observer needs neither lengths, common integer preparation t≥2, elapsed time nor a last event signal. The indices are tⁿ+z, so the order need not be dictionary order.

The control checks 19,030 pairs of intermediate states against a calculation from the words. The chambers need no synchronization. A measurement retained from earlier in the same run can only underestimate a current reading.

Doubling clears the parity left by consuming pairs. Without it an odd population leaves one C, and even a match can stop with both readings −1. The price includes four copies of each operand across the two doubled preparations, separate chambers and exact arithmetic observation. Large residual populations survive. This receiver solves the uncertainty of [the compact consumer](OBSERVATION_STOP.md) by giving up compression. It cannot test whether the input samples were complete.

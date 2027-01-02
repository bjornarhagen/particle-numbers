# Six copies suffice and five cannot suffice in the specified experiment

Experimental proof · [Single launch](RING_TRIGGER.md) · [Verifier](ring_six_copies.py) · [Control](ring_toggle.py)

The input is an unknown packet of up to 2²⁰ light particles. Decide whether the number of A particles is odd. Both error probabilities must be at most 1%. The observer can use repeated copies, ordinary weight data and known stock. The stock can include a random bit known to the observer. Inputs cannot be inspected or copied inside an experiment. The only access to each copy is through the [given motion and contact law](RING_WALK.md) with fair order. Timing and placement may depend on allowed observations, never on the unknown labels.

## Six-copy protocol

Draw **one fair bit for the entire batch**. Include one extra I in every trial for zero or one extra A in every trial for one. These particles toggle the input parity by the known bit. Use six independent launches from the preceding construction conditional on this bit. Declare the toggled parity odd if any trial ends below weight four. Undo the toggle in the answer.

If x bounds the even probability from above and y bounds the odd probability from below, either input has error at most

    [1−(1−x)⁶ + (1−y)⁶]/2.

This is below 0.81% using the preceding verified bounds. Without the random toggle, seven launches with a fixed extra I also suffice. The six-copy guarantee averages over the known random preparation. It need not hold conditional on either value separately.

## Why this is close to the information limit

Compare two packets that differ at one light and have equal size. Couple their motion, pair clocks, order draws and observer randomness. So long as there is only a light label discrepancy, all trajectories of positions and all weights agree. At any light-light reaction involving the discrepancy the single difference transfers to the outgoing light by XOR. It cannot branch. At its first contact with a heavy, the heavy acts first with probability one half. In that case the discrepancy disappears completely. If no such contact happens before reading, the observer has seen identical records anyway.

Thus the probability of identical observations in one copy under this coupling is at least one half. With r separate copies one can keep the records identical with probability at least 2⁻ʳ by successive conditioning. Choices shared between copies or adapted to preceding weight readings do not break that event. On identical records the same decision must be wrong for one of the inputs. The larger of the two error probabilities is at least 2^(−r−1). At five copies this gives 1/64, above 1%.

This lower bound excludes controlling contact order, using a second label-dependent motion for I and A, duplicating the unknown within a trial, or reading a hidden species directly. It concerns **copies**. The size of the launch, reaction rate, time, knowledge of the common toggle and access to identical heavy stock remain costs. The idealized test in the audit exposes only the random contact order through its effect on reversal and checks the limiting error.
